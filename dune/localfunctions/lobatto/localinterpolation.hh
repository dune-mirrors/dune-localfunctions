// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH

#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <compare>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>

#include <dune/geometry/quadraturerules.hh>
#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/rangecast.hh>
#include <dune/localfunctions/lobatto/localbasis.hh>
#include <dune/localfunctions/lobatto/orders.hh>

namespace Dune {
namespace Impl {

  //! The projection that defines the coefficients of a sub-entity in the hierarchical interpolation
  enum class LobattoProjection
  {
    L2,         //!< L2 projection
    H1Seminorm  //!< projection w.r.t. the H1 seminorm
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
   * The `points` are given in the coordinates of the reference element of the sub-entity.
   */
  template<class D, class R>
  struct LobattoProjectionData
  {
    unsigned int size = 0;                      // number of shape functions of the sub-entity
    std::vector<std::array<D,3>> points;        // quadrature points
    std::vector<D> weights;                     // quadrature weights (L2)
    std::vector<R> rhsWeights;                  // weights of the right-hand side (H1 seminorm)
    std::vector<R> factor;                      // Cholesky factor of the Gram matrix G, row major

    // Solve `G x = b` in place
    void solve (std::vector<R>& b) const
    {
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
  };

  // Compute the projection data for a sub-entity with the canonical geometry type `id`
  template<class D, class R, GeometryType::Id id>
  std::unique_ptr<const LobattoProjectionData<D,R>> lobattoComputeProjectionData (const LobattoProjectionKey& key)
  {
    constexpr GeometryType type = id;
    constexpr int m = type.dim();
    assert(key.type == id);

    // the reference element of the sub-entity with its interior orders
    LobattoOrders<m> orders(1u);
    if constexpr(type.isCube()) {
      for (int k = 0; k < m; ++k)
        orders.setInterior(k, key.orders[k]);
    }
    else
      orders.set(0, 0, key.orders[0]);
    using Basis = LobattoLocalBasis<D,R,id>;
    const auto data = std::make_shared<const typename Basis::Data>(orders);
    const Basis basis(data, {});
    const auto& interior = data->entities.back();
    assert(interior.codim == 0);
    const unsigned int n = interior.size;
    const unsigned int offset = interior.offset;

    auto pd = std::make_unique<LobattoProjectionData<D,R>>();
    pd->size = n;
    std::vector<R> G(n*n, R(0));

    const auto& rule = QuadratureRules<D,m>::rule(type, key.quadratureOrder);
    auto addPoint = [&](const FieldVector<D,m>& x) {
      std::array<D,3> s{};
      for (int k = 0; k < m; ++k)
        s[k] = x[k];
      pd->points.push_back(s);
    };

    if (key.projection == LobattoProjection::L2) {
      std::vector<typename Basis::Traits::RangeType> values;
      for (const auto& qp : rule) {
        basis.evaluateFunction(qp.position(), values);
        addPoint(qp.position());
        pd->weights.push_back(qp.weight());
        for (unsigned int k = 0; k < n; ++k)
          for (unsigned int l = 0; l < n; ++l)
            G[k*n+l] += qp.weight() * values[offset+k][0] * values[offset+l][0];
      }
    }
    else {
      // Gram matrix of the gradients and the right-hand side after integration by parts:
      //   int_S grad r . grad psi_l = - int_S r Laplace(psi_l) + int_{boundary S} r d_nu psi_l
      std::vector<typename Basis::Traits::JacobianType> jacobians;
      std::vector<typename Basis::Traits::RangeType> second;
      std::vector<R> laplace(n);
      for (const auto& qp : rule) {
        basis.evaluateJacobian(qp.position(), jacobians);
        std::fill(laplace.begin(), laplace.end(), R(0));
        for (int k = 0; k < m; ++k) {
          std::array<unsigned int,m> order{};
          order[k] = 2;
          basis.partial(order, qp.position(), second);
          for (unsigned int l = 0; l < n; ++l)
            laplace[l] += second[offset+l][0];
        }
        addPoint(qp.position());
        for (unsigned int l = 0; l < n; ++l)
          pd->rhsWeights.push_back(-R(qp.weight()) * laplace[l]);
        for (unsigned int k = 0; k < n; ++k)
          for (unsigned int l = 0; l < n; ++l)
            G[k*n+l] += qp.weight() * (jacobians[offset+k][0] * jacobians[offset+l][0]);
      }

      // The residual vanishes at the end points of an edge, since the vertex coefficients
      // interpolate the function values.
      if constexpr(m >= 2) {
        const auto& re = referenceElement<D,m>(type);
        for (int i = 0; i < re.size(1); ++i) {
          const auto geometry = re.template geometry<1>(i);
          const auto normal = re.integrationOuterNormal(i);
          for (const auto& qp : QuadratureRules<D,m-1>::rule(re.type(i,1), key.quadratureOrder)) {
            const auto x = geometry.global(qp.position());
            basis.evaluateJacobian(x, jacobians);
            addPoint(x);
            for (unsigned int l = 0; l < n; ++l)
              pd->rhsWeights.push_back(R(qp.weight()) * (jacobians[offset+l][0] * normal));
          }
        }
      }
    }

    pd->factorize(std::move(G));
    return pd;
  }

  // Global cache of the projection data, shared by all Lobatto elements with the same number types
  template<class D, class R, class Compute>
  const LobattoProjectionData<D,R>& lobattoProjectionData (const LobattoProjectionKey& key, Compute&& compute)
  {
    static std::mutex mutex;
    static std::map<LobattoProjectionKey, std::unique_ptr<const LobattoProjectionData<D,R>>> cache;
    std::lock_guard<std::mutex> lock(mutex);
    auto& entry = cache[key];
    if (!entry)
      entry = compute();
    return *entry;
  }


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
    {
      for (auto& slot : slots_)
        slot.store(nullptr, std::memory_order_relaxed);
    }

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
      const auto& re = referenceElement<D,dim>(data.type());

      out.resize(localBasis_.size());
      std::vector<typename LocalBasis::Traits::RangeType> values(localBasis_.size());
      std::vector<R> b;

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& V = localBasis_.entityVertices(e);
        const int m = entity.dim;

        // vertex coefficients by function evaluation
        if (m == 0) {
          out[entity.offset] = C(Impl::rangeCast(f(re.position(V[0],dim))));
          continue;
        }

        // parametrization of the sub-entity with respect to its global orientation
        auto position = [&](const std::array<D,3>& s) {
          Domain x = re.position(V[0],dim);
          for (int j = 0; j < m; ++j) {
            Domain t = re.position(V[j+1],dim);
            t -= re.position(V[0],dim);
            x.axpy(s[j], t);
          }
          return x;
        };

        const ProjectionData& pd = projectionData(e);
        const unsigned int n = entity.size;
        assert(pd.size == n);
        b.assign(n, R(0));

        // only the shape functions of the closure of the sub-entity are nonzero on it
        const std::uint32_t closure = data.closure[e];
        const std::uint32_t lower = closure & ~(std::uint32_t(1) << e);

        for (std::size_t q = 0; q < pd.points.size(); ++q) {
          const Domain x = position(pd.points[q]);
          localBasis_.evaluateFunctionOnClosure(e, x, values);

          // residual of the interpolant computed so far
          R r = R(Impl::rangeCast(f(x)));
          for (std::size_t e2 = 0; e2 < e; ++e2) {
            if (!((lower >> e2) & 1u))
              continue;
            const auto& entity2 = data.entities[e2];
            for (unsigned int k = entity2.offset; k < entity2.offset + entity2.size; ++k)
              r -= R(out[k]) * values[k][0];
          }

          if constexpr(projection == LobattoProjection::L2) {
            const R wr = pd.weights[q] * r;
            for (unsigned int l = 0; l < n; ++l)
              b[l] += wr * values[entity.offset+l][0];
          }
          else {
            const R* w = &pd.rhsWeights[q*n];
            for (unsigned int l = 0; l < n; ++l)
              b[l] += w[l] * r;
          }
        }

        pd.solve(b);
        for (unsigned int l = 0; l < n; ++l)
          out[entity.offset+l] = C(b[l]);
      }
    }

  private:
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
        LobattoProjectionKey key{projection, entity.type, {}, 2*int(localBasis_.data().maxOrder)};
        for (int k = 0; k < entity.dim; ++k)
          key.orders[k] = entity.order[k];
        pd = &lobattoProjectionData<D,R>(key, [&] { return compute(key); });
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

    LocalBasis localBasis_;
    mutable Slots slots_;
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

} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOCALINTERPOLATION_HH
