// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOCALFINITEELEMENT_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOCALFINITEELEMENT_HH

#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

#include <dune/common/fvector.hh>

#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/common/localfiniteelementtraits.hh>
#include <dune/localfunctions/common/localkey.hh>
#include <dune/localfunctions/lobatto/localbasis.hh>
#include <dune/localfunctions/lobatto/localinterpolation.hh>
#include <dune/localfunctions/lobatto/orders.hh>
#include <dune/localfunctions/lobatto/points.hh>

namespace Dune {
namespace Impl {

  //! Association of the Lobatto shape functions to sub-entities of the reference element
  template<GeometryType::Id id>
  class LobattoLocalCoefficients
  {
    using Data = LobattoShapeData<id>;

  public:
    explicit LobattoLocalCoefficients (std::shared_ptr<const Data> data)
      : data_(std::move(data))
    {}

    //! Number of coefficients
    std::size_t size () const
    {
      return data_->size();
    }

    //! Get the `i`th local key
    const LocalKey& localKey (std::size_t i) const
    {
      return data_->localKeys[i];
    }

  private:
    std::shared_ptr<const Data> data_;
  };


  /**
   * \brief Hierarchic Lobatto finite element of arbitrary order on cubes, simplices, and prisms
   *
   * The polynomial order can be chosen separately for every sub-entity (edges,
   * faces, element interior), see \ref LobattoOrders. The shape functions on edges and
   * faces depend on the global orientation of these sub-entities, which is passed as
   * `Experimental::FaceOrientations`. For a default constructed orientation, the local
   * orientation of the reference element is used.
   *
   * The available interpolation methods are \ref LobattoL2Interpolation (default) and
   * \ref LobattoH1SeminormInterpolation. The basis and interpolation are stored by
   * value. Interpolation owns a snapshot of the oriented basis. Reorientation builds
   * a new snapshot from the same orientation-independent shape data.
   *
   * \tparam D              Type used for domain coordinates
   * \tparam R              Type used for function values
   * \tparam id             Geometry type of the reference element (the line may be given as
   *                        `simplex(1)` or `cube(1)`)
   * \tparam Interpolation  Policy that selects the local interpolation
   */
  template<class D, class R, GeometryType::Id id, class Interpolation = LobattoL2Interpolation>
  class LobattoLocalFiniteElement
  {
    static constexpr int dim = GeometryType(id).dim();
    static constexpr GeometryType::Id canonicalId = lobattoGeometryId(id);

    using Data = LobattoShapeData<canonicalId>;
    using LB = LobattoLocalBasis<D,R,canonicalId>;
    using LC = LobattoLocalCoefficients<canonicalId>;
    using LI = typename Interpolation::template LocalInterpolation<LB>;

  public:
    //! Export number types, dimensions, etc.
    using Traits = LocalFiniteElementTraits<LB, LC, LI>;

    //! Type encoding the global orientation of the sub-entities
    using Orientations = Experimental::FaceOrientations<dim>;

    //! Construct a finite element with order `p` on all sub-entities
    explicit LobattoLocalFiniteElement (unsigned int p = 1, const Orientations& orientations = {})
      : LobattoLocalFiniteElement(LobattoHomogeneousOrders<dim>(p), orientations)
    {}

    //! Construct a finite element with given orders on the sub-entities
    /**
     * \param orders        Polynomial orders, see \ref LobattoOrders for the required interface
     * \param orientations  Global orientation of the sub-entities
     **/
    template<class Orders>
      requires requires(const Orders& o) { o(0u,0,0u); o.max(); }
    explicit LobattoLocalFiniteElement (const Orders& orders, const Orientations& orientations = {})
      : LobattoLocalFiniteElement(Data::shared(orders), orientations)
    {}

    //! Construct a finite element with the same orders as `other` but a different orientation
    /**
     * This constructor is cheap, since the orientation-independent data is shared.
     * Anisotropic orders of quadrilateral faces refer to the oriented faces (see
     * \ref LobattoOrders), so they are kept in the frame of the new orientation.
     **/
    LobattoLocalFiniteElement (const LobattoLocalFiniteElement& other, const Orientations& orientations)
      : LobattoLocalFiniteElement(other.basis_.dataPtr(), orientations)
    {}

    //! Returns the local basis, i.e., the set of shape functions
    const typename Traits::LocalBasisType& localBasis () const
    {
      return basis_;
    }

    //! Returns the assignment of the degrees of freedom to the element sub-entities
    const typename Traits::LocalCoefficientsType& localCoefficients () const
    {
      return coefficients_;
    }

    //! Returns object that evaluates degrees of freedom
    const typename Traits::LocalInterpolationType& localInterpolation () const
    {
      return interpolation_;
    }

    /**
     * \brief The sample points of the element in the coordinates of the reference element
     *
     * There is one point per shape function. Point `j` belongs to the same sub-entity as
     * shape function `j` (see `localCoefficients()`), so the points of a sub-entity are
     * those with its local keys. They are the vertices, and on edges, faces, and the
     * interior the Gauss-Lobatto points (cube directions) and the interior barycentric
     * lattice points (simplices) of the orders of the sub-entity, see
     * \ref Impl::lobattoInteriorPoints. The points on a sub-entity are placed with respect
     * to its global orientation, so neighboring elements have the same points on it, in
     * the same order.
     *
     * The points do not depend on the interpolation policy. With
     * \ref LobattoSamplingInterpolation, the interpolant matches the function at these points.
     */
    std::vector<FieldVector<typename Traits::LocalBasisType::Traits::DomainFieldType,dim>> interpolationPoints () const
    {
      return Impl::lobattoInterpolationPoints<typename Traits::LocalBasisType::Traits::DomainFieldType>(basis_);
    }

    /**
     * \brief Identity of the oriented shape functions, for caching their evaluations
     *
     * Elements with equal keys have equal shape functions (up to rounding). The key depends on
     * the orders and on the orientation of the edges and faces whose shape functions change with
     * it, see \ref LobattoVariantKey. The shape functions of single sub-entities are identified
     * by `localBasis().entityKey(e)`.
     */
    const Impl::LobattoVariantKey& variantKey () const
    {
      return basis_.variantKey();
    }

    //! The number of shape functions
    std::size_t size () const
    {
      return basis_.size();
    }

    //! The reference element that the local finite element is defined on
    static constexpr GeometryType type ()
    {
      return Data::type();
    }

  private:
    LobattoLocalFiniteElement (std::shared_ptr<const Data> data, const Orientations& orientations)
      : basis_(data, orientations)
      , coefficients_(data)
      , interpolation_(basis_)
    {}

    LB basis_;
    LC coefficients_;
    LI interpolation_;
  };

} // end namespace Impl


/**
 * \brief Hierarchic Lobatto finite element of arbitrary order on cubes
 *
 * See \ref Impl::LobattoLocalFiniteElement for details.
 *
 * \tparam D              Type used for domain coordinates
 * \tparam R              Type used for function values
 * \tparam dim            Dimension of the reference cube
 * \tparam Interpolation  Interpolation policy, \ref LobattoL2Interpolation, \ref LobattoH1SeminormInterpolation or \ref LobattoSamplingInterpolation
 */
template<class D, class R, int dim, class Interpolation = LobattoL2Interpolation>
using LobattoCubeLocalFiniteElement = Impl::LobattoLocalFiniteElement<D,R,Impl::lobattoGeometryId(GeometryTypes::cube(dim)),Interpolation>;

/**
 * \brief Hierarchic Lobatto finite element of arbitrary order on simplices
 *
 * See \ref Impl::LobattoLocalFiniteElement for details.
 *
 * \tparam D              Type used for domain coordinates
 * \tparam R              Type used for function values
 * \tparam dim            Dimension of the reference simplex
 * \tparam Interpolation  Interpolation policy, \ref LobattoL2Interpolation, \ref LobattoH1SeminormInterpolation or \ref LobattoSamplingInterpolation
 */
template<class D, class R, int dim, class Interpolation = LobattoL2Interpolation>
using LobattoSimplexLocalFiniteElement = Impl::LobattoLocalFiniteElement<D,R,Impl::lobattoGeometryId(GeometryTypes::simplex(dim)),Interpolation>;

/**
 * \brief Hierarchic Lobatto finite element of arbitrary order on the prism
 *
 * The shape functions span `P_p(T) x P_q([0,1])` on the reference prism, the product of
 * the reference triangle `T` and the unit interval, with the interior orders `p` in the
 * plane and `q` in the vertical direction, see \ref LobattoOrders. See
 * \ref Impl::LobattoLocalFiniteElement and \ref Impl::LobattoPrismKernel for details.
 *
 * \tparam D              Type used for domain coordinates
 * \tparam R              Type used for function values
 * \tparam Interpolation  Interpolation policy, \ref LobattoL2Interpolation, \ref LobattoH1SeminormInterpolation or \ref LobattoSamplingInterpolation
 */
template<class D, class R, class Interpolation = LobattoL2Interpolation>
using LobattoPrismLocalFiniteElement = Impl::LobattoLocalFiniteElement<D,R,GeometryTypes::prism,Interpolation>;

} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOCALFINITEELEMENT_HH
