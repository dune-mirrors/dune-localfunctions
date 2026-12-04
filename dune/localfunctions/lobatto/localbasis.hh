// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>
#include <dune/common/indices.hh>
#include <dune/common/math.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/common/localbasis.hh>
#include <dune/localfunctions/common/localkey.hh>
#include <dune/localfunctions/lobatto/lobatto1d.hh>

namespace Dune {
namespace Impl {

  // --------------------------------------------------------------------------
  // Decoding of face orientations
  // --------------------------------------------------------------------------

  /**
   * \brief Global vertex order of a 2d face for each face orientation index
   *
   * For a triangle or quadrilateral face, the global orientation is given by the vertex
   * `A` with the smallest global id, its neighbor `B` with the smaller id and its other
   * neighbor `C` (see `Experimental::FaceOrientations` and Šolín et al., Section 3.5.2).
   * The returned table maps the orientation index (modulo 8) of a face to the face-local
   * indices of `(A,B,C)`.
   *
   * The table is computed from `Experimental::FaceOrientations` itself by enumerating all
   * vertex permutations of a face of a tetrahedron or hexahedron. Hence it is consistent
   * with the encoding by construction.
   */
  template<bool cube>
  const std::array<std::array<unsigned char,3>,8>& lobattoFaceVertexOrderTable ()
  {
    static const auto table = []{
      constexpr int nv = cube ? 4 : 3;      // number of face vertices
      constexpr int faceIndex = 0;
      const GeometryType elementType = cube ? GeometryTypes::hexahedron : GeometryTypes::tetrahedron;
      const auto& re = referenceElement<double,3>(elementType);

      std::array<std::array<unsigned char,3>,8> t{};
      for (auto& row : t)
        row = {0,1,2};
      std::array<bool,8> filled{};

      // face-local neighbors of face vertex k
      auto neighbors = [](int k) -> std::array<int,2> {
        if constexpr(cube)
          return {k^1, k^2};
        else
          return {(k+1)%3, (k+2)%3};
      };

      std::array<int,nv> faceIds;
      std::iota(faceIds.begin(), faceIds.end(), 0);
      do {
        // assign the permuted ids to the face vertices and larger ids to all other vertices
        std::array<int,8> ids;
        ids.fill(nv + re.size(3));
        for (int k = 0; k < nv; ++k)
          ids[re.subEntity(faceIndex,1,k,3)] = faceIds[k];
        int next = nv;
        for (int v = 0; v < re.size(3); ++v)
          if (ids[v] >= nv)
            ids[v] = next++;

        Experimental::FaceOrientations<3> orientations(elementType, ids, Indices::_1);
        std::size_t j = orientations.faceOrientationIndex(faceIndex,1) & 7u;

        // compute the global vertex order directly from the ids
        int A = int(std::min_element(faceIds.begin(), faceIds.end()) - faceIds.begin());
        auto [n0,n1] = neighbors(A);
        int B = faceIds[n0] < faceIds[n1] ? n0 : n1;
        int C = faceIds[n0] < faceIds[n1] ? n1 : n0;
        std::array<unsigned char,3> abc{(unsigned char)A, (unsigned char)B, (unsigned char)C};

        if (filled[j] && t[j] != abc)
          DUNE_THROW(Dune::Exception, "Inconsistent face orientation encoding");
        t[j] = abc;
        filled[j] = true;
      } while (std::next_permutation(faceIds.begin(), faceIds.end()));

      return t;
    }();
    return table;
  }


  // --------------------------------------------------------------------------
  // Values with derivatives (jets)
  // --------------------------------------------------------------------------

  struct LobattoEmpty {};

  // Value of a function together with its gradient (if d >= 1) and Hessian (if d >= 2)
  //
  // The jet is trivially default constructible and a default constructed jet is
  // uninitialized, so that large tables of jets are cheap to declare.
  template<class R, int dim, int d>
  struct LobattoJet
  {
    R v;
    [[no_unique_address]] std::conditional_t<(d >= 1), std::array<R,dim>, LobattoEmpty> g;
    [[no_unique_address]] std::conditional_t<(d >= 2), std::array<std::array<R,dim>,dim>, LobattoEmpty> h;

    static LobattoJet one ()
    {
      LobattoJet j;
      j.v = R(1);
      if constexpr(d >= 1) j.g.fill(R(0));
      if constexpr(d >= 2)
        for (auto& row : j.h)
          row.fill(R(0));
      return j;
    }
  };

  // Product rule
  template<class R, int dim, int d>
  LobattoJet<R,dim,d> operator* (const LobattoJet<R,dim,d>& a, const LobattoJet<R,dim,d>& b)
  {
    LobattoJet<R,dim,d> r;
    r.v = a.v * b.v;
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = a.v * b.g[i] + b.v * a.g[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = a.v * b.h[i][j] + b.v * a.h[i][j] + a.g[i] * b.g[j] + a.g[j] * b.g[i];
    }
    return r;
  }

  // Negation
  template<class R, int dim, int d>
  LobattoJet<R,dim,d> operator- (const LobattoJet<R,dim,d>& a)
  {
    LobattoJet<R,dim,d> r;
    r.v = -a.v;
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = -a.g[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = -a.h[i][j];
    }
    return r;
  }

  // Jet of `f(u(x),w(x))` for affine functions `u` and `w` with gradients `gu` and `gw`.
  // The values `f` are the partial derivatives of `f` at `(u(x),w(x))`, ordered as
  // `f, f_u, f_w, f_uu, f_uw, f_ww`, see `LobattoPolynomials::Partials`. If `constW`,
  // the function `w` is constant and `gw` is ignored.
  template<int d, bool constW = false, class R, int dim, class Partials>
  LobattoJet<R,dim,d> lobattoJetFromPartials (const Partials& f, const FieldVector<R,dim>& gu,
                                              const FieldVector<R,dim>& gw)
  {
    LobattoJet<R,dim,d> r;
    r.v = f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = constW ? f[1] * gu[i] : f[1] * gu[i] + f[2] * gw[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = constW ? f[3] * gu[i] * gu[j]
                             : f[3] * gu[i] * gu[j] + f[4] * (gu[i] * gw[j] + gw[i] * gu[j]) + f[5] * gw[i] * gw[j];
    }
    return r;
  }

  // Product of the jet `J` with `f(s(x))` for an affine function `s` with gradient `a`.
  // The values `f[k]` are the derivatives of `f` at `s(x)`.
  template<int d, class R, int dim>
  LobattoJet<R,dim,d> lobattoMultiply (const LobattoJet<R,dim,d>& J, const std::array<R,d+1>& f,
                                       const FieldVector<R,dim>& a)
  {
    LobattoJet<R,dim,d> r;
    r.v = J.v * f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = f[0] * J.g[i] + J.v * f[1] * a[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = f[0] * J.h[i][j] + J.v * f[2] * a[i] * a[j]
                    + f[1] * (J.g[i] * a[j] + a[i] * J.g[j]);
    }
    return r;
  }

  // Product of the jet `J` with `f(x_k)`. The values `f[l]` are the derivatives of `f` at `x_k`.
  // (The axis is selected arithmetically, without indexed writes, so the jets can stay in registers.)
  template<int d, class R, int dim>
  LobattoJet<R,dim,d> lobattoMultiplyAxis (const LobattoJet<R,dim,d>& J, const std::array<R,d+1>& f, int k)
  {
    LobattoJet<R,dim,d> r;
    r.v = J.v * f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = f[0] * J.g[i] + (i == k ? J.v * f[1] : R(0));
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = f[0] * J.h[i][j]
                    + (j == k ? f[1] * J.g[i] : R(0))
                    + (i == k ? f[1] * J.g[j] : R(0))
                    + (i == k && j == k ? J.v * f[2] : R(0));
    }
    return r;
  }


  // --------------------------------------------------------------------------
  // Orientation-independent data of the shape functions
  // --------------------------------------------------------------------------

  // A sub-entity of the reference element with associated shape functions
  struct LobattoEntity
  {
    unsigned char codim;            // codimension of the sub-entity
    unsigned char index;            // index of the sub-entity
    unsigned char dim;              // dimension of the sub-entity
    std::array<unsigned char,3> maxIndex{}; // maximal polynomial index per free direction
    unsigned int offset;            // index of the first associated shape function
    unsigned int size;              // number of associated shape functions
  };

  /**
   * \brief Data of a set of Lobatto shape functions that is independent of the orientation
   *
   * Each shape function associated to a sub-entity of dimension `m` is characterized by
   * a multi-index `(n_1,...,n_m)` of polynomial indices with respect to the globally
   * oriented coordinates of the sub-entity.
   */
  template<int dim, bool cube>
  struct LobattoShapeData
  {
    //! Whether the reference element is a cube (or a simplex)
    static constexpr bool isCube = cube;

    std::vector<LobattoEntity> entities;
    std::vector<std::array<unsigned char,3>> multiIndices;
    std::vector<LocalKey> localKeys;
    unsigned int maxOrder = 1;

    //! Bit `e'` of `closure[e]` is set if `entities[e']` is a sub-entity of (or equal to) `entities[e]`
    std::vector<std::uint32_t> closure;

    template<class Orders>
    explicit LobattoShapeData (const Orders& orders)
    {
      constexpr unsigned int pMax = LobattoPolynomials<double>::maxOrder;
      const auto& re = referenceElement<double,dim>(type());

      for (int c = dim; c >= 0; --c) {
        for (int i = 0; i < re.size(c); ++i) {
          const int m = dim - c;

          // polynomial order in each free direction
          std::array<unsigned int,3> p{};
          for (int k = 0; k < m; ++k) {
            p[k] = (c == 0 && cube) ? orders(0,0,k) : orders(i,c,0);
            if (p[k] < 1 || p[k] > pMax)
              DUNE_THROW(Dune::RangeError, "Lobatto local basis: order " << p[k] << " of sub-entity (" << i
                << "," << c << ") not in the supported range 1,...," << pMax);
            maxOrder = std::max(maxOrder, p[k]);
          }

          // all multi-indices of this sub-entity, ordered in shells of increasing degree
          std::vector<std::array<unsigned char,3>> mi;
          if (m == 0)
            mi.push_back({0,0,0});
          else if constexpr(cube) {
            // n_k in 2,...,p_k
            std::array<unsigned char,3> n{2,2,2};
            bool empty = false;
            for (int k = 0; k < m; ++k)
              empty |= (p[k] < 2);
            while (!empty) {
              mi.push_back(n);
              int k = 0;
              for (; k < m; ++k) {
                if (++n[k] <= p[k]) break;
                n[k] = 2;
              }
              if (k == m) break;
            }
            auto degree = [m](const auto& a) { return *std::max_element(a.begin(), a.begin()+m); };
            std::stable_sort(mi.begin(), mi.end(), [&](const auto& a, const auto& b) {
              return degree(a) < degree(b); });
          }
          else {
            // n_k >= 1 with n_1 + ... + n_m <= p-1
            const int q = int(p[0]) - 1;
            std::array<unsigned char,3> n{1,1,1};
            if (q >= m) {
              while (true) {
                mi.push_back(n);
                int k = 0;
                for (; k < m; ++k) {
                  ++n[k];
                  int s = 0;
                  for (int l = 0; l < m; ++l) s += n[l];
                  if (s <= q) break;
                  n[k] = 1;
                }
                if (k == m) break;
              }
            }
            auto degree = [m](const auto& a) { return std::accumulate(a.begin(), a.begin()+m, 0); };
            std::stable_sort(mi.begin(), mi.end(), [&](const auto& a, const auto& b) {
              return degree(a) < degree(b); });
          }

          if (mi.empty())
            continue;

          LobattoEntity e;
          e.codim = (unsigned char)(c);
          e.index = (unsigned char)(i);
          e.dim = (unsigned char)(m);
          for (int k = 0; k < m; ++k)
            e.maxIndex[k] = (unsigned char)(cube ? p[k] : p[k]-1);
          e.offset = (unsigned int)(multiIndices.size());
          e.size = (unsigned int)(mi.size());
          entities.push_back(e);

          for (std::size_t j = 0; j < mi.size(); ++j) {
            multiIndices.push_back(mi[j]);
            localKeys.emplace_back(i, c, (unsigned int)(j));
          }
        }
      }

      // closure of the sub-entities, by inclusion of their vertex sets
      static_assert(Dune::power(3,dim) <= 32, "Entity masks need at most 32 bits");
      std::vector<std::uint32_t> vertices(entities.size(), 0u);
      for (std::size_t e = 0; e < entities.size(); ++e)
        for (int k = 0; k < re.size(entities[e].index, entities[e].codim, dim); ++k)
          vertices[e] |= 1u << re.subEntity(entities[e].index, entities[e].codim, k, dim);
      closure.assign(entities.size(), 0u);
      for (std::size_t e = 0; e < entities.size(); ++e)
        for (std::size_t e2 = 0; e2 < entities.size(); ++e2)
          if ((vertices[e2] & vertices[e]) == vertices[e2])
            closure[e] |= 1u << e2;
    }

    static constexpr GeometryType type ()
    {
      return cube ? GeometryTypes::cube(dim) : GeometryTypes::simplex(dim);
    }

    unsigned int size () const
    {
      return (unsigned int)(multiIndices.size());
    }
  };


  // --------------------------------------------------------------------------
  // The local basis
  // --------------------------------------------------------------------------

  /**
   * \brief Hierarchic Lobatto shape functions on cubes and simplices
   *
   * The shape functions follow
   *
   *   P. Šolín, K. Segeth, I. Doležel: "Higher-Order Finite Element Methods",
   *   Chapman & Hall/CRC, 2004, Chapter 2 and Section 3.5.2.
   *
   * Each shape function is associated to a sub-entity `S` (vertex, edge, face, or the
   * element interior) of dimension `m` with globally ordered vertices `V_0,...,V_m`
   * (for cubes, `V_1,...,V_m` are the neighbors of `V_0` in `S`). It has the form
   *
   * - cube:    `prod_{fixed axes k} l_{v_k}(x_k) * prod_{j=1}^m l_{n_j}(xi_j(x))`,
   *            where `xi_j` is the coordinate along the edge `V_0 -> V_j`, `n_j >= 2`,
   * - simplex: with the multi-index `n_j >= 1`, `n_1+...+n_m <= p-1`, and the barycentric
   *            coordinates `a,b,c,d` of `V_0,...,V_3`,
   *   - vertex:   `a`,
   *   - edge:     `a b phi_{n_1-1}(b-a)`,
   *   - face:     `F_ij(a,b,c) = E_i(a,b) I_j^{2i}(c, a+b+c)` with `i = n_1+1`, `j = n_2`,
   *   - interior: `T_ijk(a,b,c,d) = F_ij(a,b,c) I_k^{2(i+j)}(d, a+b+c+d)` with `k = n_3`,
   *
   *   where `E_i(a,b) = a b (a+b)^{i-2} phi_{i-2}((b-a)/(a+b))` is the homogenized Lobatto
   *   function and `I_j^alpha` the scaled integrated Jacobi polynomial, see
   *   \ref LobattoPolynomials::evaluateScaledLobatto and
   *   \ref LobattoPolynomials::evaluateIntegratedJacobi. The face and interior functions
   *   are the integrated Jacobi bubbles of
   *
   *     F. Fuentes, B. Keith, L. Demkowicz, S. Nagaraj: "Orientation embedded high order
   *     shape functions for the exact sequence elements of all shapes",
   *     Comput. Math. Appl. 70 (2015), Eqs. (5.8), (7.6), (7.7).
   *
   *   All shape functions of a sub-entity have the same trace as the corresponding
   *   functions of the standalone sub-entity element with the same vertex order.
   *
   * For edges and faces, the vertex order is determined by the global face
   * orientation passed as `Experimental::FaceOrientations`. With this choice, the traces
   * of the shape functions on shared edges and faces coincide in neighboring elements.
   *
   * \tparam D     Type to represent the field in the domain
   * \tparam R     Type to represent the field in the range
   * \tparam dim   Dimension of the reference element
   * \tparam cube  Whether the reference element is a cube (or a simplex)
   */
  template<class D, class R, int dim, bool cube>
  class LobattoLocalBasis
  {
    using Poly = LobattoPolynomials<R>;

  public:
    //! Orientation independent data of the shape functions
    using Data = LobattoShapeData<dim,cube>;

    //! Maximal number of sub-entities of the reference element
    static constexpr std::size_t maxEntities = cube ? Dune::power(3,dim) : Dune::power(2,dim+1)-1;

    using Traits = LocalBasisTraits<D,dim,FieldVector<D,dim>,R,1,FieldVector<R,1>,FieldMatrix<R,1,dim> >;
    using Orientations = Experimental::FaceOrientations<dim>;

    LobattoLocalBasis (std::shared_ptr<const Data> data, const Orientations& orientations)
      : data_(std::move(data))
    {
      setOrientations(orientations);
    }

    //! Update the global orientation of the sub-entities
    void setOrientations (const Orientations& orientations)
    {
      const auto& re = referenceElement<double,dim>(Data::type());
      for (std::size_t e = 0; e < data_->entities.size(); ++e) {
        const auto& entity = data_->entities[e];
        const int c = entity.codim, i = entity.index, m = entity.dim;
        auto& V = vertices_[e];
        if (m == 0)
          V[0] = (unsigned char)(re.subEntity(i,c,0,dim));
        else if (c == 0) {
          // element interior: canonical order
          for (int j = 0; j <= dim; ++j)
            V[j] = (unsigned char)(cube ? (j == 0 ? 0 : 1 << (j-1)) : j);
        }
        else if (m == 1) {
          bool flip = orientations.faceOrientationIndex(i,c) & 1u;
          V[0] = (unsigned char)(re.subEntity(i,c,flip ? 1 : 0,dim));
          V[1] = (unsigned char)(re.subEntity(i,c,flip ? 0 : 1,dim));
        }
        else {
          assert(m == 2 && c == 1 && dim == 3);
          const auto& abc = lobattoFaceVertexOrderTable<cube>()[orientations.faceOrientationIndex(i,c) & 7u];
          for (int j = 0; j < 3; ++j)
            V[j] = (unsigned char)(re.subEntity(i,c,abc[j],dim));
        }
      }
      updateDirections();
    }

    //! Number of shape functions
    unsigned int size () const
    {
      return data_->size();
    }

    //! Polynomial order of the shape functions
    unsigned int order () const
    {
      return data_->maxOrder;
    }

    //! Evaluate all shape functions
    void evaluateFunction (const typename Traits::DomainType& x,
                           std::vector<typename Traits::RangeType>& out) const
    {
      out.resize(size());
      evaluate<0>(x, [&](unsigned int i, const auto& jet) { out[i] = jet.v; });
    }

    /**
     * \brief Evaluate the shape functions associated to the closure of a sub-entity
     *
     * Only the entries of `out` of the shape functions associated to the sub-entities in
     * `data().closure[e]` are set. All other shape functions vanish on `data().entities[e]`.
     * The vector `out` must have the size \ref size().
     */
    void evaluateFunctionOnClosure (std::size_t e, const typename Traits::DomainType& x,
                                    std::vector<typename Traits::RangeType>& out) const
    {
      assert(out.size() == size());
      evaluate<0>(x, [&](unsigned int i, const auto& jet) { out[i] = jet.v; }, data_->closure[e]);
    }

    //! Evaluate the Jacobians of all shape functions
    void evaluateJacobian (const typename Traits::DomainType& x,
                           std::vector<typename Traits::JacobianType>& out) const
    {
      out.resize(size());
      evaluate<1>(x, [&](unsigned int i, const auto& jet) {
        for (int k = 0; k < dim; ++k)
          out[i][0][k] = jet.g[k];
      });
    }

    //! Evaluate partial derivatives of total order <= 2 of all shape functions
    void partial (const std::array<unsigned int,dim>& order,
                  const typename Traits::DomainType& x,
                  std::vector<typename Traits::RangeType>& out) const
    {
      const unsigned int totalOrder = std::accumulate(order.begin(), order.end(), 0u);
      out.resize(size());
      if (totalOrder == 0)
        evaluateFunction(x, out);
      else if (totalOrder == 1) {
        const int k = int(std::find(order.begin(), order.end(), 1u) - order.begin());
        evaluate<1>(x, [&](unsigned int i, const auto& jet) { out[i] = jet.g[k]; });
      }
      else if (totalOrder == 2) {
        int k0 = -1, k1 = -1;
        for (int k = 0; k < dim; ++k) {
          if (order[k] == 2) k0 = k1 = k;
          else if (order[k] == 1) (k0 < 0 ? k0 : k1) = k;
        }
        evaluate<2>(x, [&](unsigned int i, const auto& jet) { out[i] = jet.h[k0][k1]; });
      }
      else
        DUNE_THROW(NotImplemented, "Partial derivatives of order > 2 of Lobatto shape functions");
    }

    //! Access to the orientation independent data
    const Data& data () const
    {
      return *data_;
    }

    //! Shared pointer to the orientation independent data
    const std::shared_ptr<const Data>& dataPtr () const
    {
      return data_;
    }

    //! The globally ordered vertices of the `e`th entry of `data().entities`
    const std::array<unsigned char,4>& entityVertices (std::size_t e) const
    {
      return vertices_[e];
    }

  private:
    template<int d>
    using Jet = LobattoJet<R,dim,d>;

    // Evaluate the shape functions of the sub-entities in `entityMask` (bit e for
    // data().entities[e]) together with derivatives up to order d and pass the result to
    // `sink(i, jet)`
    template<int d, class Sink>
    void evaluate (const typename Traits::DomainType& x, Sink&& sink, std::uint32_t entityMask = ~0u) const
    {
      if constexpr(cube)
        evaluateCube<d>(x, sink, entityMask);
      else
        evaluateSimplex<d>(x, sink, entityMask);
    }

    // Decode the free directions of all sub-entities from their ordered vertices
    void updateDirections ()
    {
      kernelMax_.fill(-1);
      for (std::size_t e = 0; e < data_->entities.size(); ++e) {
        const auto& entity = data_->entities[e];
        const auto& V = vertices_[e];
        for (int j = 1; j <= entity.dim; ++j) {
          auto& dir = directions_[e][j-1];
          if constexpr(cube) {
            // axis and orientation of the edge V_0 -> V_j
            const int k = std::countr_zero((unsigned int)(V[j] ^ V[0]));
            dir.index = (unsigned char)(k);
            dir.flip = (V[0] >> k) & 1;
          }
          else {
            // pair of vertices (u,v) with u < v, such that lambda_{V_j} - lambda_{V_0} = +-(lambda_v - lambda_u)
            const int u = std::min(V[0], V[j]), v = std::max(V[0], V[j]);
            dir.index = (unsigned char)(pairIndex(u,v));
            dir.flip = V[0] > V[j];
            if (entity.dim == 1)
              kernelMax_[dir.index] = std::max(kernelMax_[dir.index], int(entity.maxIndex[0]) - 1);
          }
        }
      }
    }

    // Index of the pair of vertices (u,v) with u < v
    static constexpr int pairIndex (int u, int v)
    {
      return u*(2*dim+1-u)/2 + (v-u-1);
    }

    // Evaluate the shape functions on cubes
    //
    // The Lobatto functions are evaluated once per coordinate direction. For an edge
    // V_0 -> V_j in the negative direction of axis k, the reflection symmetry
    // l_n(1-x_k) = (-1)^n l_n(x_k), n >= 2, is used.
    template<int d, class Sink>
    void evaluateCube (const typename Traits::DomainType& x, Sink& sink, std::uint32_t entityMask) const
    {
      const unsigned int p = data_->maxOrder;

      // Lobatto functions l_n(x_k) and their derivatives
      std::array<std::array<std::array<R,d+1>, Poly::maxOrder+1>, dim> lk;
      for (int k = 0; k < dim; ++k)
        Poly::template evaluate<d>(p, R(x[k]), lk[k]);

      for (std::size_t e = 0; e < data_->entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data_->entities[e];
        const auto& dirs = directions_[e];
        const unsigned int V0 = vertices_[e][0];
        const int m = entity.dim;

        // blending function in the fixed directions
        unsigned int freeAxes = 0;
        for (int j = 0; j < m; ++j)
          freeAxes |= 1u << dirs[j].index;
        auto blend = Jet<d>::one();
        for (int k = 0; k < dim; ++k)
          if (!((freeAxes >> k) & 1))
            blend = lobattoMultiplyAxis<d>(blend, lk[k][(V0 >> k) & 1], k);

        for (unsigned int i = entity.offset; i < entity.offset + entity.size; ++i) {
          const auto& n = data_->multiIndices[i];
          bool negate = false;
          for (int j = 0; j < m; ++j)
            negate ^= dirs[j].flip && (n[j] & 1);
          auto jet = negate ? -blend : blend;
          for (int j = 0; j < m; ++j)
            jet = lobattoMultiplyAxis<d>(jet, lk[dirs[j].index][n[j]], dirs[j].index);
          sink(i, jet);
        }
      }
    }

    // Evaluate the shape functions on simplices
    //
    // Edge functions: the kernel functions phi_r(lambda_v - lambda_u) are evaluated once
    // per pair of vertices u < v. For lambda_u - lambda_v, the symmetry
    // phi_r(-s) = (-1)^r phi_r(s) is used.
    //
    // Face and interior functions (integrated Jacobi bubbles): the factors E_i, I_j and
    // I_k are tabulated once per sub-entity and combined per shape function.
    template<int d, class Sink>
    void evaluateSimplex (const typename Traits::DomainType& x, Sink& sink, std::uint32_t entityMask) const
    {
      // barycentric coordinates and their gradients
      std::array<R, dim+1> lambda;
      std::array<FieldVector<R,dim>, dim+1> gradLambda;
      lambda[0] = R(1);
      gradLambda[0] = FieldVector<R,dim>(R(-1));
      for (int k = 0; k < dim; ++k) {
        lambda[k+1] = R(x[k]);
        lambda[0] -= R(x[k]);
        gradLambda[k+1] = R(0);
        gradLambda[k+1][k] = R(1);
      }

      // kernel functions for all pairs of vertices that span an edge with shape functions
      // in entityMask
      std::uint32_t pairMask = ~0u;
      if (entityMask != ~0u) {
        pairMask = 0u;
        for (std::size_t e = 0; e < data_->entities.size(); ++e)
          if (((entityMask >> e) & 1u) && data_->entities[e].dim == 1)
            pairMask |= 1u << directions_[e][0].index;
      }
      std::array<std::array<std::array<R,d+1>, Poly::maxKernelOrder+1>, numPairs> phi;
      std::array<FieldVector<R,dim>, numPairs> gradS;
      for (int u = 0; u <= dim; ++u) {
        for (int v = u+1; v <= dim; ++v) {
          const int P = pairIndex(u,v);
          if (kernelMax_[P] < 0 || !((pairMask >> P) & 1u))
            continue;
          Poly::template evaluateKernel<d>(kernelMax_[P], lambda[v] - lambda[u], phi[P]);
          gradS[P] = gradLambda[v];
          gradS[P] -= gradLambda[u];
        }
      }

      for (std::size_t e = 0; e < data_->entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data_->entities[e];
        const auto& V = vertices_[e];
        const auto& dirs = directions_[e];
        const int m = entity.dim;

        if (m >= 2) {
          evaluateSimplexBubbles<d>(entity, V, lambda, gradLambda, sink);
          continue;
        }

        // vertex function lambda_{V_0}, or edge function
        // lambda_{V_0} lambda_{V_1} phi_{n-1}(lambda_{V_1} - lambda_{V_0})
        auto blend = Jet<d>::one();
        for (int j = 0; j <= m; ++j) {
          std::array<R,d+1> f;
          f[0] = lambda[V[j]];
          if constexpr(d >= 1) f[1] = R(1);
          if constexpr(d >= 2) f[2] = R(0);
          blend = lobattoMultiply<d>(blend, f, gradLambda[V[j]]);
        }

        if (m == 0) {
          sink(entity.offset, blend);
          continue;
        }

        const int P = dirs[0].index;
        for (unsigned int i = entity.offset; i < entity.offset + entity.size; ++i) {
          const int r = data_->multiIndices[i][0] - 1;
          const bool negate = dirs[0].flip && (r & 1);
          sink(i, lobattoMultiply<d>(negate ? -blend : blend, phi[P][r], gradS[P]));
        }
      }
    }

    // Evaluate the integrated Jacobi bubbles of a face or the interior of a simplex
    //
    // With the barycentric coordinates a,b,c(,d) of the ordered vertices V_0,...,V_m of the
    // sub-entity and the multi-index (n_1,...,n_m), i = n_1+1, j = n_2, k = n_3, the shape
    // functions are
    //
    //   F_ij(a,b,c) = E_i(a,b) I_j^{2i}(c, a+b+c),               (face, m = 2)
    //   T_ijk(a,b,c,d) = F_ij(a,b,c) I_k^{2(i+j)}(d, a+b+c+d),   (interior, m = 3)
    //
    // see LobattoPolynomials::evaluateScaledLobatto and evaluateIntegratedJacobi.
    template<int d, class Sink>
    void evaluateSimplexBubbles (const LobattoEntity& entity, const std::array<unsigned char,4>& V,
                                 const std::array<R, dim+1>& lambda,
                                 const std::array<FieldVector<R,dim>, dim+1>& gradLambda,
                                 Sink& sink) const
    {
      constexpr unsigned int pMax = Poly::maxOrder;
      using Partials = typename Poly::template Partials<d>;

      const int m = entity.dim;
      const unsigned int p = entity.maxIndex[0] + 1;   // order of the sub-entity
      const unsigned int iMax = p - (m-1);

      std::array<Partials, pMax+1> partials;
      std::array<Jet<d>, pMax+1> E;                     // E[i]
      std::array<Jet<d>, (pMax+1)*(pMax+2)/2> I2, I3;   // I2[offset2[i]+j], I3[offset3[i+j]+k]
      std::array<unsigned int, pMax+1> offset2, offset3;

      const R a = lambda[V[0]], b = lambda[V[1]], c = lambda[V[2]];
      const auto& ga = gradLambda[V[0]];
      const auto& gb = gradLambda[V[1]];
      const auto& gc = gradLambda[V[2]];

      // E_i(a,b)
      Poly::template evaluateScaledLobatto<d>(iMax, a, b, partials);
      for (unsigned int i = 2; i <= iMax; ++i)
        E[i] = lobattoJetFromPartials<d>(partials[i], ga, gb);

      // I_j^{2i}(c,t) with t = a+b+c
      const R t = a + b + c;
      FieldVector<R,dim> gt = ga;
      gt += gb;
      gt += gc;
      // t = a+b+c is the constant 1 in the interior of a triangle (but not in a tetrahedron)
      const bool constT = (m == dim && dim == 2);
      unsigned int n = 0;
      for (unsigned int i = 2; i <= iMax; ++i) {
        const unsigned int jMax = p - i - (m-2);
        Poly::template evaluateIntegratedJacobi<d>(jMax, 2*i, c, t, partials);
        offset2[i] = n - 1;
        for (unsigned int j = 1; j <= jMax; ++j)
          I2[n++] = constT ? lobattoJetFromPartials<d,true>(partials[j], gc, gt)
                           : lobattoJetFromPartials<d>(partials[j], gc, gt);
      }

      if (m == 2) {
        for (unsigned int f = entity.offset; f < entity.offset + entity.size; ++f) {
          const auto& mi = data_->multiIndices[f];
          const unsigned int i = mi[0] + 1, j = mi[1];
          sink(f, E[i] * I2[offset2[i] + j]);
        }
        return;
      }

      // I_k^{2(i+j)}(d,t3) with t3 = a+b+c+d, which is the constant 1 in the interior of
      // a tetrahedron (only its value is used, without division)
      assert(m == 3 && dim == 3);
      const R dd = lambda[V[3]];
      const auto& gd = gradLambda[V[3]];
      const R t3 = t + dd;
      n = 0;
      for (unsigned int ij = 3; ij + 1 <= p; ++ij) {
        const unsigned int kMax = p - ij;
        Poly::template evaluateIntegratedJacobi<d>(kMax, 2*ij, dd, t3, partials);
        offset3[ij] = n - 1;
        for (unsigned int k = 1; k <= kMax; ++k)
          I3[n++] = lobattoJetFromPartials<d,true>(partials[k], gd, gd);
      }

      for (unsigned int f = entity.offset; f < entity.offset + entity.size; ++f) {
        const auto& mi = data_->multiIndices[f];
        const unsigned int i = mi[0] + 1, j = mi[1], k = mi[2];
        sink(f, (E[i] * I2[offset2[i] + j]) * I3[offset3[i+j] + k]);
      }
    }

    // A free direction of a sub-entity: the axis (cube) or pair of vertices (simplex),
    // and whether it is reversed
    struct Direction
    {
      unsigned char index = 0;
      bool flip = false;
    };

    static constexpr int numPairs = dim*(dim+1)/2;

    std::shared_ptr<const Data> data_;
    std::array<std::array<unsigned char,4>, maxEntities> vertices_{};
    std::array<std::array<Direction,3>, maxEntities> directions_{};
    std::array<int, numPairs> kernelMax_{};   // maximal kernel index per edge (simplex)
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH
