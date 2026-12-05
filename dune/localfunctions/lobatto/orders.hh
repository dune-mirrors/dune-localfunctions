// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_ORDERS_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_ORDERS_HH

#include <algorithm>
#include <array>
#include <cassert>
#include <compare>
#include <cstdint>
#include <limits>

#include <dune/common/exceptions.hh>

namespace Dune
{
  namespace Impl
  {
    constexpr std::uint8_t checkedLobattoOrder (unsigned int p)
    {
      constexpr unsigned int maxStoredOrder = std::numeric_limits<std::uint8_t>::max();
      if (p == 0 || p > maxStoredOrder)
        DUNE_THROW(RangeError, "Lobatto order " << p << " is outside the storage range 1,..." << maxStoredOrder);
      return static_cast<std::uint8_t>(p);
    }
  }

  /**
   * \brief Polynomial orders of a Lobatto finite element on all sub-entities of the element
   *
   * Hierarchic shape functions are associated to the sub-entities (vertices, edges,
   * faces, and the element interior) of the reference element. This class stores the
   * polynomial order of the shape functions associated to each sub-entity with
   * codimension `c < dim`. Vertices always have order 1.
   *
   * - The element interior may have an anisotropic order, i.e., one order per
   *   coordinate direction. For cube elements all directions are used. For prism
   *   elements, direction 0 is the order in the plane of the triangle and direction 2
   *   the order in the vertical direction (direction 1 is not used). For simplex
   *   elements the order in direction 0 is used.
   * - Edges have a single order. Triangle faces have a single order.
   * - Quadrilateral faces (`dim == 3`, `c == 1`) have one order per direction
   *   `k = 0,1` of the face, with respect to the globally oriented face: direction `k`
   *   is the direction from the vertex `V_0` with the smallest global id to its
   *   neighbor `V_{k+1}`, where `V_1` is the neighbor with the smaller global id (see
   *   `Experimental::FaceOrientations`). Thus, anisotropic face orders refer to a
   *   particular global orientation, and two elements sharing a face agree on them.
   *   An element that is reoriented with the same orders keeps the face orders in the
   *   new oriented frame.
   *
   * Orders are stored as bytes. Constructors and setters reject values outside
   * `1,...,255` before storing them. The finite element checks the supported range
   * `1,...,19` when it builds its shape data. For a conforming discretization
   * the order on a sub-entity should not exceed the orders of the adjacent
   * elements (minimum rule).
   *
   * The class implements the following interface used by the Lobatto finite elements:
   * - `operator()(i,c,k)`: order of the `i`th sub-entity of codim `c` in direction `k`
   * - `max()`: maximal order over all sub-entities
   *
   * \tparam dim  Dimension of the reference element
   */
  template<int dim>
  class LobattoOrders
  {
    static_assert(1 <= dim && dim <= 3, "LobattoOrders are implemented for dim = 1,2,3 only");

    // maximal number of sub-entities of a given codimension in a reference element
    static constexpr std::size_t maxSubEntities = (dim == 3) ? 12 : 4;

    // number of stored directions of the sub-entities of codimension 0 < c < dim: two
    // for the at most 6 faces of a 3d element, one otherwise
    static constexpr unsigned int directions (int c)
    {
      return (dim == 3 && c == 1) ? 2 : 1;
    }

  public:
    //! The dimension of the reference element
    static constexpr int dimension = dim;

    //! Construct orders that are all equal to 1
    constexpr LobattoOrders ()
      : LobattoOrders(1u)
    {}

    //! Construct orders that are equal to `p` on all sub-entities
    explicit constexpr LobattoOrders (unsigned int p)
    {
      std::array<unsigned int, dim> codimOrders{};
      codimOrders.fill(p);
      *this = LobattoOrders(codimOrders);
    }

    //! Construct orders that are equal to `codimOrders[c]` on all sub-entities of codimension `c`
    /**
     * Example: `LobattoOrders<3>{{pInterior, pFace, pEdge}}`
     **/
    explicit constexpr LobattoOrders (const std::array<unsigned int, dim>& codimOrders)
    {
      for (int c = 0; c < dim; ++c)
        orders_[c].fill(Impl::checkedLobattoOrder(codimOrders[c]));
    }

    //! Return the order of the `i`th sub-entity of codimension `c` in direction `k`
    /**
     * The direction `k` is relevant for the element interior (`c == 0`) and for the
     * faces of 3d elements (`c == 1`, `k < 2`), see the class documentation. For
     * triangle faces both directions have the same order.
     **/
    constexpr unsigned int operator() (unsigned int i, int c, unsigned int k = 0) const
    {
      assert(0 <= c && c <= dim);
      if (c == dim)
        return 1;
      else if (c == 0) {
        assert(i == 0 && k < (unsigned int)(dim));
        return orders_[0][k];
      }
      else {
        assert(k < directions(c) && i * directions(c) < maxSubEntities);
        return orders_[c][i * directions(c) + k];
      }
    }

    //! Set the order of the `i`th sub-entity of codimension `c` to `p`
    /**
     * The order is set in all directions.
     **/
    constexpr void set (unsigned int i, int c, unsigned int p)
    {
      assert(0 <= c && c < dim);
      const auto order = Impl::checkedLobattoOrder(p);
      if (c == 0) {
        assert(i == 0);
        for (int k = 0; k < dim; ++k)
          orders_[0][k] = order;
      }
      else if (directions(c) == 2) {
        assert(2*i+1 < maxSubEntities);
        orders_[c][2*i] = order;
        orders_[c][2*i+1] = order;
      }
      else {
        assert(i < maxSubEntities);
        orders_[c][i] = order;
      }
    }

    //! Set the order of the `i`th sub-entity of codimension `0 < c < dim` in direction `k` to `p`
    /**
     * Only quadrilateral faces may have different orders in their two directions, see the
     * class documentation. For all other sub-entities, set the same order in all directions.
     **/
    constexpr void set (unsigned int i, int c, unsigned int k, unsigned int p)
    {
      assert(0 < c && c < dim);
      assert(k < directions(c) && i * directions(c) < maxSubEntities);
      orders_[c][i * directions(c) + k] = Impl::checkedLobattoOrder(p);
    }

    //! Set the order of the element interior in direction `k` to `p`
    constexpr void setInterior (unsigned int k, unsigned int p)
    {
      assert(k < (unsigned int)(dim));
      orders_[0][k] = Impl::checkedLobattoOrder(p);
    }

    //! Return the maximal order over all sub-entities
    constexpr unsigned int max () const
    {
      unsigned int m = 1;
      for (int k = 0; k < dim; ++k)
        m = std::max<unsigned int>(m, orders_[0][k]);
      for (int c = 1; c < dim; ++c)
        for (auto p : orders_[c])
          m = std::max<unsigned int>(m, p);
      return m;
    }

    friend constexpr auto operator<=> (const LobattoOrders&, const LobattoOrders&) = default;

  private:
    // orders_[0][k]: interior order in direction k,
    // orders_[c][i*directions(c)+k]: order of the i'th sub-entity of codim 0 < c < dim in direction k
    std::array<std::array<std::uint8_t, maxSubEntities>, dim> orders_{};
  };


  /**
   * \brief Polynomial orders of a Lobatto finite element that are equal on all sub-entities
   *
   * This class implements the same interface as \ref LobattoOrders but stores
   * a single order only.
   *
   * \tparam dim  Dimension of the reference element
   */
  template<int dim>
  class LobattoHomogeneousOrders
  {
  public:
    //! The dimension of the reference element
    static constexpr int dimension = dim;

    //! Construct orders that are equal to `p` on all sub-entities
    explicit constexpr LobattoHomogeneousOrders (unsigned int p = 1)
      : p_(Impl::checkedLobattoOrder(p))
    {}

    //! Return the order of the `i`th sub-entity of codimension `c` in direction `k`
    constexpr unsigned int operator() ([[maybe_unused]] unsigned int i, int c,
                                       [[maybe_unused]] unsigned int k = 0) const
    {
      return (c == dim) ? 1 : p_;
    }

    //! Return the maximal order over all sub-entities
    constexpr unsigned int max () const
    {
      return p_;
    }

    friend constexpr auto operator<=> (const LobattoHomogeneousOrders&, const LobattoHomogeneousOrders&) = default;

  private:
    std::uint8_t p_;
  };

} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_ORDERS_HH
