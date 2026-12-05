// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <compare>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>

#include <dune/geometry/quadraturerules.hh>
#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/rangecast.hh>
#include <dune/localfunctions/lobatto/localbasis.hh>
#include <dune/localfunctions/lobatto/orders.hh>
#include <dune/localfunctions/lobatto/orientation.hh>
#include <dune/localfunctions/lobatto/points.hh>

namespace Dune {
namespace Impl {

  //! The projection that defines the coefficients of a sub-entity in the hierarchical interpolation
  enum class LobattoProjection
  {
    L2,         //!< L2 projection
    H1Seminorm, //!< projection w.r.t. the H1 seminorm
    Sampling    //!< collocation at the sample points, see lobattoInteriorPoints
  };

  // Key of the orientation independent projection data of a sub-entity
  struct LobattoProjectionKey
  {
    LobattoProjection projection;
    GeometryType::Id type;                  // canonical geometry type of the sub-entity
    std::array<unsigned int,3> orders;      // orders in the free directions of the sub-entity
    int quadratureOrder;

    friend auto operator<=> (const LobattoProjectionKey&, const LobattoProjectionKey&) = default;
  };

  /**
   * \brief Orientation independent data of the projection onto the shape functions of a sub-entity
   *
   * The shape functions associated to a sub-entity, restricted to the sub-entity and
   * parametrized with respect to its globally ordered vertices, coincide with the interior
   * shape functions (bubbles) of the Lobatto element on the reference element of the
   * sub-entity. Hence, the Gram matrix of the projection and the quadrature points do not
   * depend on the orientation and can be shared.
   *
   * The coefficients of the projection of a function `r` are `G^{-1} b` with
   *
   * - L2:          `b_l = sum_q weights[q] r(x_q) psi_l(x_q)`,
   * - H1 seminorm: `b_l = sum_q rhsWeights[q*size+l] r(x_q)`.
   *
   * For the sampling projection, the coefficients are `V^{-1} b` with `b_q = r(x_q)` and the
   * collocation matrix `V_{ql} = psi_l(x_q)` at the `size` sample points.
   *
   * The `points` are given in the coordinates of the reference element of the sub-entity.
   */
  template<class D, class R>
  struct LobattoProjectionData
  {
    unsigned int size = 0;                      // number of shape functions of the sub-entity
    std::vector<std::array<D,3>> points;        // quadrature points
    std::vector<D> weights;                     // quadrature weights (L2)
    std::vector<R> rhsWeights;                  // weights of the right-hand side (H1 seminorm)
    std::vector<R> factor;                      // Cholesky factor of G, or R of the QR decomposition of V, row major
    std::vector<R> householder;                 // Householder vectors of the QR decomposition, row k for step k
    std::vector<R> beta;                        // their scaling factors
    std::vector<unsigned int> permutation;      // column permutation of the QR decomposition

    // Solve `G x = b` or `V x = b` in place
    void solve (std::vector<R>& b) const
    {
      if (!permutation.empty())
        return solveQR(b);
      const unsigned int n = size;
      for (unsigned int i = 0; i < n; ++i) {
        R t = b[i];
        for (unsigned int k = 0; k < i; ++k)
          t -= factor[i*n+k] * b[k];
        b[i] = t / factor[i*n+i];
      }
      for (unsigned int i = n; i-- > 0;) {
        R t = b[i];
        for (unsigned int k = i+1; k < n; ++k)
          t -= factor[k*n+i] * b[k];
        b[i] = t / factor[i*n+i];
      }
    }

    // Compute the Cholesky factor of the symmetric positive definite matrix `G` (row major)
    void factorize (std::vector<R> G)
    {
      using std::sqrt;
      const unsigned int n = size;
      for (unsigned int j = 0; j < n; ++j) {
        R s = G[j*n+j];
        for (unsigned int k = 0; k < j; ++k)
          s -= G[j*n+k] * G[j*n+k];
        if (!(s > R(0)))
          DUNE_THROW(MathError, "Lobatto interpolation: Gram matrix is not positive definite");
        G[j*n+j] = sqrt(s);
        for (unsigned int i = j+1; i < n; ++i) {
          R t = G[i*n+j];
          for (unsigned int k = 0; k < j; ++k)
            t -= G[i*n+k] * G[j*n+k];
          G[i*n+j] = t / G[j*n+j];
        }
      }
      factor = std::move(G);
    }

    // Compute the QR decomposition with column pivoting `V P = Q R` of the square matrix `V`
    // (row major) by Householder reflections. Throws if `V` is numerically singular.
    void factorizeQR (std::vector<R> V)
    {
      using std::abs;
      using std::sqrt;
      const unsigned int n = size;
      householder.assign(n*n, R(0));
      beta.assign(n, R(0));
      permutation.resize(n);
      for (unsigned int j = 0; j < n; ++j)
        permutation[j] = j;

      for (unsigned int k = 0; k < n; ++k) {
        // pivot: the remaining column of largest norm
        unsigned int pivot = k;
        R maxNorm(-1);
        for (unsigned int j = k; j < n; ++j) {
          R norm(0);
          for (unsigned int i = k; i < n; ++i)
            norm += V[i*n+j] * V[i*n+j];
          if (norm > maxNorm) {
            maxNorm = norm;
            pivot = j;
          }
        }
        if (pivot != k) {
          for (unsigned int i = 0; i < n; ++i)
            std::swap(V[i*n+k], V[i*n+pivot]);
          std::swap(permutation[k], permutation[pivot]);
        }

        // reflection v = x - alpha e_1 with alpha = -sign(x_0) |x|
        const R norm = sqrt(maxNorm);
        const R alpha = V[k*n+k] > R(0) ? -norm : norm;
        R* v = &householder[k*n];
        for (unsigned int i = k; i < n; ++i)
          v[i] = V[i*n+k];
        v[k] -= alpha;
        R vv(0);
        for (unsigned int i = k; i < n; ++i)
          vv += v[i] * v[i];
        beta[k] = vv > R(0) ? R(2) / vv : R(0);

        // apply to the remaining columns
        V[k*n+k] = alpha;
        for (unsigned int i = k+1; i < n; ++i)
          V[i*n+k] = R(0);
        for (unsigned int j = k+1; j < n; ++j) {
          R t(0);
          for (unsigned int i = k; i < n; ++i)
            t += v[i] * V[i*n+j];
          t *= beta[k];
          for (unsigned int i = k; i < n; ++i)
            V[i*n+j] -= t * v[i];
        }
      }

      // rank check: the diagonal of R is non-increasing in magnitude
      const R tolerance = R(100 * n) * std::numeric_limits<R>::epsilon() * abs(V[0]);
      if (n > 0 && !(abs(V[(n-1)*n+(n-1)]) > tolerance))
        DUNE_THROW(MathError, "Lobatto interpolation: the sampling matrix is numerically singular");
      factor = std::move(V);
    }

    // The ratio of the largest and the smallest diagonal entry of R in the QR decomposition,
    // a lower bound of the condition number of V
    R diagonalRatio () const
    {
      using std::abs;
      const unsigned int n = size;
      return n == 0 ? R(1) : abs(factor[0]) / abs(factor[(n-1)*n+(n-1)]);
    }

  private:
    void solveQR (std::vector<R>& b) const
    {
      const unsigned int n = size;
      // b <- Q^T b
      for (unsigned int k = 0; k < n; ++k) {
        const R* v = &householder[k*n];
        R t(0);
        for (unsigned int i = k; i < n; ++i)
          t += v[i] * b[i];
        t *= beta[k];
        for (unsigned int i = k; i < n; ++i)
          b[i] -= t * v[i];
      }
      // R y = b, x = P y
      std::vector<R> y(n);
      for (unsigned int i = n; i-- > 0;) {
        R t = b[i];
        for (unsigned int k = i+1; k < n; ++k)
          t -= factor[i*n+k] * y[k];
        y[i] = t / factor[i*n+i];
      }
      for (unsigned int j = 0; j < n; ++j)
        b[permutation[j]] = y[j];
    }
  };

  template<class D, int dim>
  void lobattoAppendProjectionPoint (std::vector<std::array<D,3>>& points,
                                     const FieldVector<D,dim>& x)
  {
    std::array<D,3> point{};
    std::copy(x.begin(), x.end(), point.begin());
    points.push_back(point);
  }

  template<class Basis, class D, class R, int dim>
  void lobattoAssembleL2Projection (const Basis& basis,
                                   const QuadratureRule<D,dim>& rule,
                                   LobattoProjectionData<D,R>& data, std::vector<R>& gram)
  {
    const unsigned int n = data.size;
    std::vector<R> values(n);
    for (const auto& qp : rule) {
      basis.template forEachInteriorMode<0>(qp.position(), [&](unsigned int k, const auto& jet) {
        assert(k < n);
        values[k] = jet.v;
      });
      lobattoAppendProjectionPoint(data.points, qp.position());
      data.weights.push_back(qp.weight());
      for (unsigned int k = 0; k < n; ++k)
        for (unsigned int l = 0; l < n; ++l)
          gram[k*n+l] += qp.weight() * values[k] * values[l];
    }
  }

  template<class Basis, class D, class R, int dim>
  void lobattoAssembleH1Projection (const Basis& basis,
                                   const QuadratureRule<D,dim>& rule, int quadratureOrder,
                                   LobattoProjectionData<D,R>& data, std::vector<R>& gram)
  {
    const unsigned int n = data.size;
    std::vector<FieldVector<R,dim>> gradients(n);

    // Row q of rhsWeights holds the weights of quadrature point q, indexed by the mode.
    auto appendWeights = [&] {
      data.rhsWeights.resize(data.rhsWeights.size() + n, R(0));
      return data.rhsWeights.data() + data.rhsWeights.size() - n;
    };

    // Gram matrix of gradients and the volume term -int_S r Laplace(psi_l).
    for (const auto& qp : rule) {
      lobattoAppendProjectionPoint(data.points, qp.position());
      R* weights = appendWeights();
      basis.template forEachInteriorMode<2>(qp.position(), [&](unsigned int k, const auto& jet) {
        assert(k < n);
        std::copy(jet.g.begin(), jet.g.end(), gradients[k].begin());
        R laplacian(0);
        for (int axis = 0; axis < dim; ++axis)
          laplacian += jet.h[axis][axis];
        weights[k] = -R(qp.weight()) * laplacian;
      });
      for (unsigned int k = 0; k < n; ++k)
        for (unsigned int l = 0; l < n; ++l)
          gram[k*n+l] += qp.weight() * (gradients[k] * gradients[l]);
    }

    // Boundary term int_{boundary S} r d_nu psi_l. The edge residual vanishes at its endpoints.
    if constexpr(dim >= 2) {
      const auto& ref = referenceElement<D,dim>(Basis::Data::type());
      for (int facet = 0; facet < ref.size(1); ++facet) {
        const auto geometry = ref.template geometry<1>(facet);
        const auto normal = ref.integrationOuterNormal(facet);
        for (const auto& qp : QuadratureRules<D,dim-1>::rule(ref.type(facet,1), quadratureOrder)) {
          const auto x = geometry.global(qp.position());
          lobattoAppendProjectionPoint(data.points, x);
          R* weights = appendWeights();
          basis.template forEachInteriorMode<1>(x, [&](unsigned int k, const auto& jet) {
            assert(k < n);
            FieldVector<R,dim> gradient;
            std::copy(jet.g.begin(), jet.g.end(), gradient.begin());
            weights[k] = R(qp.weight()) * (gradient * normal);
          });
        }
      }
    }
  }

  template<class Basis, class D, class R>
  void lobattoAssembleSampling (const Basis& basis, GeometryType type, const std::array<unsigned int,3>& orders,
                                LobattoProjectionData<D,R>& data, std::vector<R>& matrix)
  {
    constexpr int dim = Basis::Traits::dimDomain;
    const unsigned int n = data.size;
    data.points = lobattoInteriorPoints<D>(type, orders);
    if (data.points.size() != n)
      DUNE_THROW(Exception, "Lobatto interpolation: " << data.points.size() << " sample points for "
        << n << " shape functions on " << type);
    for (unsigned int q = 0; q < n; ++q) {
      FieldVector<D,dim> x;
      std::copy(data.points[q].begin(), data.points[q].begin()+dim, x.begin());
      basis.template forEachInteriorMode<0>(x, [&](unsigned int k, const auto& jet) {
        assert(k < n);
        matrix[q*n+k] = jet.v;
      });
    }
  }

  // Compute the projection using the bubble modes of a standalone reference entity.
  template<class D, class R, GeometryType::Id id>
  std::unique_ptr<const LobattoProjectionData<D,R>> lobattoComputeProjectionData (const LobattoProjectionKey& key)
  {
    constexpr GeometryType type = id;
    constexpr int dim = type.dim();
    assert(key.type == id);

    // The interior orders per free direction, see LobattoShapeData
    LobattoOrders<dim> orders(1u);
    if constexpr(type.isSimplex())
      orders.set(0, 0, key.orders[0]);
    else {
      for (int k = 0; k < dim; ++k)
        orders.setInterior(k, key.orders[k]);
    }

    using Basis = LobattoLocalBasis<D,R,id>;
    const auto shapeData = std::make_shared<const typename Basis::Data>(orders);
    const Basis basis(shapeData, {});
    const auto& interior = shapeData->entities.back();
    assert(interior.codim == 0);

    auto data = std::make_unique<LobattoProjectionData<D,R>>();
    data->size = interior.size;
    std::vector<R> gram(interior.size * interior.size, R(0));
    if (key.projection == LobattoProjection::Sampling) {
      lobattoAssembleSampling(basis, type, key.orders, *data, gram);
      data->factorizeQR(std::move(gram));
      return data;
    }
    const auto& rule = QuadratureRules<D,dim>::rule(type, key.quadratureOrder);
    if (key.projection == LobattoProjection::L2)
      lobattoAssembleL2Projection(basis, rule, *data, gram);
    else
      lobattoAssembleH1Projection(basis, rule, key.quadratureOrder, *data, gram);
    data->factorize(std::move(gram));
    return data;
  }

  // The key describes the reference entity. Its parent element and builder are immaterial.
  template<class D, class R>
  class LobattoProjectionCache
  {
    using Data = LobattoProjectionData<D,R>;

    struct Entry
    {
      std::once_flag initialized;
      std::unique_ptr<const Data> data;
    };

  public:
    template<class Compute>
    static const Data& get (const LobattoProjectionKey& key, Compute&& compute)
    {
      auto& entry = findOrInsert(key);
      std::call_once(entry.initialized, [&] { entry.data = compute(); });
      return *entry.data;
    }

  private:
    // Entries stay alive for the lifetime of the cache, including after a failed build.
    static Entry& findOrInsert (const LobattoProjectionKey& key)
    {
      static std::mutex mutex;
      static std::map<LobattoProjectionKey, Entry> cache;
      std::lock_guard lock(mutex);
      return cache.try_emplace(key).first->second;
    }
  };


  /**
   * \brief Hierarchical projection-based interpolation into the Lobatto shape functions
   *
   * The interpolation is computed hierarchically: the vertex coefficients are given by
   * the function values at the vertices. Then, for each edge, face, and the element
   * interior (in this order) the coefficients of the associated shape functions are
   * obtained by a projection of the residual `r = f - f_h` onto these shape functions,
   * where `f_h` is the interpolant computed so far.
   *
   * - `LobattoProjection::L2`: L2 projection on the sub-entity.
   * - `LobattoProjection::H1Seminorm`: projection w.r.t. `int_S grad u . grad v`, with the
   *   gradient in the coordinates of the reference element of the sub-entity. The
   *   right-hand side is integrated by parts, so only function values of `f` are needed:
   *   `int_S grad r . grad psi = - int_S r Laplace(psi) + int_{boundary S} r d_nu psi`.
   *   This is the projection-based interpolation of Šolín et al., Section 3.1, which uses
   *   the H1 seminorm also on edges (instead of the H^{1/2}_{00} norm).
   *
   * - `LobattoProjection::Sampling`: interpolation at the sample points of the sub-entity
   *   (see \ref lobattoInteriorPoints), i.e., the residual is matched at these points by
   *   solving with the collocation matrix of the shape functions of the sub-entity. The
   *   interpolant equals `f` at all sample points of the element, see
   *   \ref lobattoInterpolationPoints. For the full spaces `Q_p` (cubes) and `P_p`
   *   (simplices) of uniform order, this is the polynomial of nodal interpolation at
   *   the Gauss-Lobatto tensor grid and at the simplex point set, respectively.
   *
   * The L2 projection is a variant of this scheme that is cheaper to set up.
   *
   * The projection on an edge or face only depends on the trace of `f` on it. The
   * quadrature points are placed with respect to the global orientation of the
   * sub-entity, so neighboring elements compute identical coefficients for shared
   * sub-entities. The projections use the measure of the reference element of the
   * sub-entity, which is exact for affine element geometries.
   *
   * The factorized Gram matrices and the quadrature points of the projections do not
   * depend on the orientation. They are computed on first use and cached globally, see
   * \ref LobattoProjectionData. The cache is safe for concurrent use.
   *
   * \tparam LocalBasis  The Lobatto local basis
   * \tparam projection  The projection used on the sub-entities
   */
  template<class LocalBasis, LobattoProjection projection = LobattoProjection::L2>
  class LobattoLocalInterpolation
  {
    static constexpr int dim = LocalBasis::Traits::dimDomain;
    using D = typename LocalBasis::Traits::DomainFieldType;
    using R = typename LocalBasis::Traits::RangeFieldType;
    using Domain = typename LocalBasis::Traits::DomainType;
    using ProjectionData = LobattoProjectionData<D,R>;
    using Slots = std::array<std::atomic<const ProjectionData*>, LocalBasis::maxEntities>;

  public:
    explicit LobattoLocalInterpolation (const LocalBasis& localBasis)
      : localBasis_(localBasis)
    {}

    LobattoLocalInterpolation (const LobattoLocalInterpolation& other)
      : localBasis_(other.localBasis_)
    {
      copySlots(other);
    }

    LobattoLocalInterpolation& operator= (const LobattoLocalInterpolation& other)
    {
      localBasis_ = other.localBasis_;
      copySlots(other);
      return *this;
    }

    //! Interpolate the function `f` into the Lobatto shape functions
    template<class F, class C>
    void interpolate (const F& f, std::vector<C>& out) const
    {
      const auto& data = localBasis_.data();
      const auto& ref = referenceElement<D,dim>(data.type());

      out.resize(localBasis_.size());
      std::vector<typename LocalBasis::Traits::RangeType> values(localBasis_.size());
      std::vector<R> rhs;

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& vertices = localBasis_.entityVertices(e);
        if (entity.dim == 0)
          out[entity.offset] = C(Impl::rangeCast(f(ref.position(vertices[0],dim))));
        else
          interpolateEntity(e, LobattoEntityEmbedding<D,dim>(ref, entity, vertices), f, out, values, rhs);
      }
    }

  private:
    using Values = std::vector<typename LocalBasis::Traits::RangeType>;

    template<class F, class C>
    void interpolateEntity (std::size_t e, const LobattoEntityEmbedding<D,dim>& embedding,
                            const F& f, std::vector<C>& out, Values& values, std::vector<R>& rhs) const
    {
      const auto& entity = localBasis_.data().entities[e];
      const ProjectionData& pd = projectionData(e);
      assert(pd.size == entity.size);
      rhs.assign(entity.size, R(0));

      for (std::size_t q = 0; q < pd.points.size(); ++q) {
        const Domain x = embedding.global(pd.points[q]);
        const R residual = sampleResidual(e, x, f, out, values);
        if constexpr(projection == LobattoProjection::Sampling)
          rhs[q] = residual;
        else if constexpr(projection == LobattoProjection::L2) {
          const R weighted = pd.weights[q] * residual;
          for (auto k : entity.functionIndices())
            rhs[k - entity.offset] += weighted * values[k][0];
        }
        else {
          const R* weights = &pd.rhsWeights[q*entity.size];
          for (unsigned int l = 0; l < entity.size; ++l)
            rhs[l] += weights[l] * residual;
        }
      }

      pd.solve(rhs);
      for (auto k : entity.functionIndices())
        out[k] = C(rhs[k - entity.offset]);
    }

    template<class F, class C>
    R sampleResidual (std::size_t e, const Domain& x, const F& f,
                      const std::vector<C>& coefficients, Values& values) const
    {
      localBasis_.evaluateFunctionOnClosure(e, x, values);
      R residual = R(Impl::rangeCast(f(x)));
      localBasis_.data().forEachStrictSubEntity(e, [&](const LobattoEntity& sub) {
        for (auto k : sub.functionIndices())
          residual -= R(coefficients[k]) * values[k][0];
      });
      return residual;
    }

    void copySlots (const LobattoLocalInterpolation& other)
    {
      for (std::size_t e = 0; e < slots_.size(); ++e)
        slots_[e].store(other.slots_[e].load(std::memory_order_acquire), std::memory_order_release);
    }

    // The projection data of the `e`th entry of `data().entities`
    const ProjectionData& projectionData (std::size_t e) const
    {
      const ProjectionData* pd = slots_[e].load(std::memory_order_acquire);
      if (!pd) {
        const auto& entity = localBasis_.data().entities[e];
        // the sample points do not depend on a quadrature order
        const int quadratureOrder = projection == LobattoProjection::Sampling ? 0 : 2*int(localBasis_.data().maxOrder);
        LobattoProjectionKey key{projection, entity.type, {}, quadratureOrder};
        for (int k = 0; k < entity.dim; ++k)
          key.orders[k] = entity.order[k];
        pd = &LobattoProjectionCache<D,R>::get(key, [&] { return compute(key); });
        slots_[e].store(pd, std::memory_order_release);
      }
      return *pd;
    }

    static std::unique_ptr<const ProjectionData> compute (const LobattoProjectionKey& key)
    {
      std::unique_ptr<const ProjectionData> pd;
      lobattoForEachSubEntityType<LocalBasis::Data::type()>([&](auto subType) {
        if (!pd && key.type == subType.value)
          pd = lobattoComputeProjectionData<D,R,subType.value>(key);
      });
      if (!pd)
        DUNE_THROW(NotImplemented, "Lobatto interpolation on sub-entities of type " << GeometryType(key.type));
      return pd;
    }

    // Own the oriented basis so copying interpolation preserves its lifetime and orientation.
    LocalBasis localBasis_;
    mutable Slots slots_{};
  };

} // end namespace Impl


/**
 * \brief Interpolation policy of the Lobatto elements: hierarchical L2 projection (default)
 *
 * See \ref Impl::LobattoLocalInterpolation.
 */
struct LobattoL2Interpolation
{
  template<class LocalBasis>
  using LocalInterpolation = Impl::LobattoLocalInterpolation<LocalBasis, Impl::LobattoProjection::L2>;
};

/**
 * \brief Interpolation policy of the Lobatto elements: hierarchical H1-seminorm projection
 *
 * See \ref Impl::LobattoLocalInterpolation.
 */
struct LobattoH1SeminormInterpolation
{
  template<class LocalBasis>
  using LocalInterpolation = Impl::LobattoLocalInterpolation<LocalBasis, Impl::LobattoProjection::H1Seminorm>;
};

/**
 * \brief Interpolation policy of the Lobatto elements: hierarchical interpolation at sample points
 *
 * The interpolant matches the function at the points of `interpolationPoints()` of the
 * finite element. See \ref Impl::LobattoLocalInterpolation and \ref Impl::lobattoInteriorPoints.
 */
struct LobattoSamplingInterpolation
{
  template<class LocalBasis>
  using LocalInterpolation = Impl::LobattoLocalInterpolation<LocalBasis, Impl::LobattoProjection::Sampling>;
};

} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH
