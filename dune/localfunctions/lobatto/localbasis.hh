// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH

#include <algorithm>
#include <array>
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

#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/common/localbasis.hh>
#include <dune/localfunctions/lobatto/cachekeys.hh>
#include <dune/localfunctions/lobatto/cubekernel.hh>
#include <dune/localfunctions/lobatto/orientation.hh>
#include <dune/localfunctions/lobatto/prismkernel.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>
#include <dune/localfunctions/lobatto/simplexkernel.hh>

namespace Dune {
namespace Impl {

  // The evaluation kernel of the Lobatto shape functions on the reference element of `id`
  template<class R, GeometryType::Id id>
  struct LobattoKernelSelector
  {
    static constexpr GeometryType geometryType = id;
    static_assert(lobattoSupports(geometryType), "Lobatto elements are not implemented on this reference element");
    using type = std::conditional_t<geometryType.isCube(), LobattoCubeKernel<R,geometryType.dim()>,
                 std::conditional_t<geometryType.isPrism(), LobattoPrismKernel<R>,
                                    LobattoSimplexKernel<R,geometryType.dim()>>>;
  };


  // --------------------------------------------------------------------------
  // The local basis
  // --------------------------------------------------------------------------

  /**
   * \brief Hierarchic Lobatto shape functions on cubes, simplices, and prisms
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
   * - simplex: with the barycentric coordinates `a,b,c,d` of `V_0,...,V_3`,
   *   - vertex:   `a`,
   *   - edge:     `a b phi_{n_1-2}(b-a)` with the Lobatto index `n_1 >= 2`, which restricts
   *               to `l_{n_1}` on the edge,
   *   - face and interior, with the multi-index `n_j >= 1`, `n_1+...+n_m <= p-1`:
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
   * - prism: products of triangle functions in `(x_0,x_1)` and Lobatto functions in
   *   `x_2`, see \ref LobattoPrismKernel.
   *
   * All shape functions of a sub-entity have the same trace as the corresponding
   * functions of the standalone sub-entity element with the same vertex order.
   *
   * For edges and faces, the vertex order is determined by the global face
   * orientation passed as `Experimental::FaceOrientations`. With this choice, the traces
   * of the shape functions on shared edges and faces coincide in neighboring elements.
   *
   * The multi-indices of the shape functions are described in \ref LobattoShapeData.
   * The shape functions are evaluated by a kernel class per element shape,
   * \ref LobattoCubeKernel, \ref LobattoSimplexKernel, or \ref LobattoPrismKernel.
   *
   * \tparam D   Type to represent the field in the domain
   * \tparam R   Type to represent the field in the range
   * \tparam id  Canonical geometry type of the reference element, see \ref lobattoGeometryId
   */
  template<class D, class R, GeometryType::Id id>
  class LobattoLocalBasis
  {
    static constexpr int dim = GeometryType(id).dim();

    using Kernel = typename LobattoKernelSelector<R,id>::type;

  public:
    //! Orientation independent data of the shape functions
    using Data = LobattoShapeData<id>;

    //! Maximal number of sub-entities of the reference element
    static constexpr std::size_t maxEntities = Data::maxEntities;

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
      lobattoEntityVertices(*data_, orientations, vertices_);
      kernel_.update(*data_, vertices_);
      variantKey_ = {data_.get(), lobattoPackedOrientation(*data_, orientations)};
    }

    /**
     * \brief Identity of the oriented shape functions, for caching their evaluations
     *
     * Bases with equal keys have equal shape functions (up to rounding), see \ref LobattoVariantKey.
     */
    const LobattoVariantKey& variantKey () const
    {
      return variantKey_;
    }

    /**
     * \brief Identity of the shape functions of the sub-entity `data().entities[e]`
     *
     * Sub-entities with equal keys have equal shape functions (up to rounding), also in bases
     * with different orders on the other sub-entities, see \ref LobattoEntityKey. The shape
     * functions of the sub-entity are those with the indices `data().entities[e].functionIndices()`.
     */
    LobattoEntityKey entityKey (std::size_t e) const
    {
      const auto& entity = data_->entities[e];
      LobattoEntityKey key{id, entity.codim, entity.index, entity.order, {}};
      if (!lobattoOrientationInvariant(entity))
        key.vertices = vertices_[e];
      return key;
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
     * `data().closureMask(e)` are set. All other shape functions vanish on `data().entities[e]`.
     * The vector `out` must have the size \ref size().
     */
    void evaluateFunctionOnClosure (std::size_t e, const typename Traits::DomainType& x,
                                    std::vector<typename Traits::RangeType>& out) const
    {
      assert(out.size() == size());
      evaluate<0>(x, [&](unsigned int i, const auto& jet) { out[i] = jet.v; }, data_->closureMask(e));
    }

    // Implementation detail of LobattoLocalInterpolation, not part of the local basis interface.
    // Visit the cell's bubble modes in coefficient order. The index passed to the
    // visitor starts at zero within the cell, and the jet uses reference coordinates.
    template<int d, class Visitor>
    void forEachInteriorMode (const typename Traits::DomainType& x, Visitor&& visit) const
    {
      const auto& interior = data_->entities.back();
      if (interior.codim != 0)
        return;
      const auto mask = std::uint32_t(1) << (data_->entities.size() - 1);
      evaluate<d>(x, [&](unsigned int i, const auto& jet) {
        visit(i - interior.offset, jet);
      }, mask);
    }

    /**
     * \brief Evaluate the shape functions of the sub-entity `data().entities[e]`
     *
     * `out[j]` is the value of the shape function `data().entities[e].offset + j`.
     */
    void evaluateEntityFunction (std::size_t e, const typename Traits::DomainType& x,
                                 std::vector<typename Traits::RangeType>& out) const
    {
      const auto& entity = data_->entities[e];
      out.resize(entity.size);
      evaluate<0>(x, [&](unsigned int i, const auto& jet) { out[i - entity.offset] = jet.v; },
                  std::uint32_t(1) << e);
    }

    /**
     * \brief Evaluate the Jacobians of the shape functions of the sub-entity `data().entities[e]`
     *
     * `out[j]` is the Jacobian of the shape function `data().entities[e].offset + j`.
     */
    void evaluateEntityJacobian (std::size_t e, const typename Traits::DomainType& x,
                                 std::vector<typename Traits::JacobianType>& out) const
    {
      const auto& entity = data_->entities[e];
      out.resize(entity.size);
      evaluate<1>(x, [&](unsigned int i, const auto& jet) {
        for (int k = 0; k < dim; ++k)
          out[i - entity.offset][0][k] = jet.g[k];
      }, std::uint32_t(1) << e);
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
    const LobattoEntityVertices& entityVertices (std::size_t e) const
    {
      return vertices_[e];
    }

  private:
    // Evaluate the shape functions of the sub-entities in `entityMask` (bit e for
    // data().entities[e]) together with derivatives up to order d and pass the result to
    // `sink(i, jet)`
    template<int d, class Sink>
    void evaluate (const typename Traits::DomainType& x, Sink&& sink, std::uint32_t entityMask = ~0u) const
    {
      kernel_.template evaluate<d>(*data_, vertices_, x, sink, entityMask);
    }

    std::shared_ptr<const Data> data_;
    typename Kernel::Vertices vertices_{};
    Kernel kernel_;
    LobattoVariantKey variantKey_;
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOCALBASIS_HH
