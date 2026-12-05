// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH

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
#include <dune/common/math.hh>
#include <dune/common/rangeutilities.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/localkey.hh>
#include <dune/localfunctions/lobatto/cache.hh>
#include <dune/localfunctions/lobatto/lobatto1d.hh>

namespace Dune {
namespace Impl {

  // --------------------------------------------------------------------------
  // Orientation-independent data of the shape functions
  // --------------------------------------------------------------------------

  // --------------------------------------------------------------------------
  // Supported shapes
  // --------------------------------------------------------------------------

  /**
   * \brief Canonical id of a geometry type in the Lobatto elements
   *
   * The geometry types `simplex(1)` and `cube(1)` are both identified with
   * `GeometryTypes::line`, so that there is a single line element. The topology id of a
   * sub-entity type obtained from a reference element may differ from the one of the
   * corresponding `GeometryTypes` constant in its lowest bit, which `GeometryType`'s
   * comparison ignores. The canonical id is the one of the `GeometryTypes` constant.
   */
  constexpr GeometryType::Id lobattoGeometryId (GeometryType type)
  {
    const unsigned int dim = type.dim();
    if (dim == 1)
      return GeometryTypes::line;
    if (type.isSimplex())
      return GeometryTypes::simplex(dim);
    if (type.isCube())
      return GeometryTypes::cube(dim);
    if (type.isPrism())
      return GeometryTypes::prism;
    if (type.isPyramid())
      return GeometryTypes::pyramid;
    return type;
  }

  //! Whether the Lobatto elements are implemented on the reference element of `type`
  constexpr bool lobattoSupports (GeometryType type)
  {
    return type.dim() <= 3 && (type.isCube() || type.isSimplex() || type.isPrism());
  }

  //! Number of sub-entities (of all codimensions) of the reference element of `type`
  constexpr std::size_t lobattoNumSubEntities (GeometryType type)
  {
    const int dim = type.dim();
    if (type.isSimplex())
      return Dune::power(2,dim+1) - 1;
    if (type.isCube())
      return Dune::power(3,dim);
    if (type.isPrism())
      return 21;
    if (type.isPyramid())
      return 19;
    return 0;
  }

  /**
   * \brief Call `f(std::integral_constant<GeometryType::Id,s>{})` for each type `s` of a
   *        sub-entity of positive dimension of the reference element of `id`
   *
   * This is the set of standalone elements whose interior shape functions are the
   * restrictions of the edge, face, and interior shape functions of the element `id`.
   */
  template<GeometryType::Id id, class F>
  void lobattoForEachSubEntityType (F&& f)
  {
    constexpr GeometryType type = id;
    constexpr int dim = type.dim();
    if constexpr(type.isPrism()) {
      f(std::integral_constant<GeometryType::Id, GeometryTypes::line>{});
      f(std::integral_constant<GeometryType::Id, GeometryTypes::triangle>{});
      f(std::integral_constant<GeometryType::Id, GeometryTypes::quadrilateral>{});
      f(std::integral_constant<GeometryType::Id, GeometryTypes::prism>{});
      return;
    }
    auto shape = [&](auto m) {
      constexpr unsigned int mm = decltype(m)::value;
      if constexpr(type.isCube())
        f(std::integral_constant<GeometryType::Id, lobattoGeometryId(GeometryTypes::cube(mm))>{});
      else
        f(std::integral_constant<GeometryType::Id, lobattoGeometryId(GeometryTypes::simplex(mm))>{});
    };
    shape(std::integral_constant<unsigned int,1>{});
    if constexpr(dim >= 2)
      shape(std::integral_constant<unsigned int,2>{});
    if constexpr(dim >= 3)
      shape(std::integral_constant<unsigned int,3>{});
  }


  // --------------------------------------------------------------------------
  // Orientation-independent data of the shape functions
  // --------------------------------------------------------------------------

  // Globally ordered vertices V_0,...,V_m of a sub-entity of dimension m
  using LobattoEntityVertices = std::array<unsigned char,4>;

  // A sub-entity of the reference element with associated shape functions
  struct LobattoEntity
  {
    GeometryType::Id type;          // canonical geometry type of the sub-entity, see lobattoGeometryId
    unsigned char codim;            // codimension of the sub-entity
    unsigned char index;            // index of the sub-entity
    unsigned char dim;              // dimension of the sub-entity
    std::array<unsigned char,3> order{};    // polynomial order per free direction
    unsigned int offset;            // index of the first associated shape function
    unsigned int size;              // number of associated shape functions

    auto functionIndices () const
    {
      return Dune::range(offset, offset + size);
    }
  };

  /**
   * \brief Data of a set of Lobatto shape functions that is independent of the orientation
   *
   * Each shape function associated to a sub-entity of dimension `m` is characterized by
   * a multi-index `(n_1,...,n_m)` of polynomial indices with respect to the globally
   * oriented coordinates of the sub-entity. The set of multi-indices depends on the
   * type of the sub-entity, for the order `p` (or `p_k` per direction):
   *
   * - line, quadrilateral, hexahedron: `n_k = 2,...,p_k` (Lobatto index),
   * - triangle, tetrahedron: `n_k >= 1` with `n_1 + ... + n_m <= p-1`,
   * - prism: `(n_1,n_2)` from the triangle set for the order `p_1` in the plane, and the
   *   Lobatto index `n_3 = 2,...,p_3` in the vertical direction.
   *
   * Within a sub-entity, the multi-indices are ordered in shells of increasing degree.
   * The degree is `max_k n_k` on cubes, `n_1+...+n_m+1` on simplices, and
   * `max(n_1+n_2+1, n_3)` on prisms.
   *
   * \tparam id  Canonical geometry type of the reference element, see \ref lobattoGeometryId
   */
  template<GeometryType::Id id>
  struct LobattoShapeData
  {
    static_assert(id == lobattoGeometryId(id), "Use the canonical geometry type id, see lobattoGeometryId");
    static_assert(lobattoSupports(id), "Lobatto elements are not implemented on this reference element");

    //! Dimension of the reference element
    static constexpr int dim = GeometryType(id).dim();

    //! Maximal number of sub-entities of the reference element
    static constexpr std::size_t maxEntities = lobattoNumSubEntities(id);

    std::vector<LobattoEntity> entities;
    using MultiIndex = std::array<unsigned char,3>;
    std::vector<MultiIndex> multiIndices;
    std::vector<LocalKey> localKeys;
    unsigned int maxOrder = 1;

    //! Construct the shape data for the orders, see \ref LobattoOrders for the interface of `Orders`
    template<class Orders>
    explicit LobattoShapeData (const Orders& orders)
      : LobattoShapeData(ordersPerDirection(orders))
    {}

    /**
     * \brief The shape data for the orders, shared with all other users of the same orders
     *
     * The shape data is cached globally (see \ref LobattoCache) with the orders per free
     * direction of all sub-entities as key, so that only the orders that are actually used
     * distinguish two `Orders` objects.
     */
    template<class Orders>
    static std::shared_ptr<const LobattoShapeData> shared (const Orders& orders)
    {
      const auto key = ordersPerDirection(orders);
      return LobattoCache<OrdersPerDirection, LobattoShapeData>::get(key, [&] {
        return std::make_shared<const LobattoShapeData>(key);
      });
    }

    // The orders per free direction of all sub-entities, in the order of the traversal
    // of the sub-entities in the constructor
    using OrdersPerDirection = std::vector<unsigned int>;

    // Construct the shape data from the orders per free direction of all sub-entities
    explicit LobattoShapeData (const OrdersPerDirection& orders)
    {
      constexpr unsigned int pMax = LobattoPolynomials<double>::maxOrder;
      const auto& re = referenceElement<double,dim>(type());

      auto nextOrder = orders.begin();
      for (int c = dim; c >= 0; --c) {
        for (int i = 0; i < re.size(c); ++i) {
          const int m = dim - c;
          const GeometryType subType = re.type(i,c);

          // polynomial order in each free direction
          std::array<unsigned int,3> p{};
          for (int k = 0; k < m; ++k) {
            assert(nextOrder != orders.end());
            const auto requested = *nextOrder++;
            if (requested < 1 || requested > pMax)
              DUNE_THROW(Dune::RangeError, "Lobatto local basis: order " << requested << " of sub-entity (" << i
                << "," << c << ") not in the supported range 1,...," << pMax);
            p[k] = requested;
            maxOrder = std::max(maxOrder, p[k]);
          }

          const auto mi = m == 0 ? std::vector<MultiIndex>{{0,0,0}}
                        : subType.isCube() ? tensorModes(m, p)
                        : subType.isSimplex() ? simplexModes(m, p[0])
                        : prismModes(p[0], p[2]);

          if (mi.empty())
            continue;

          LobattoEntity e;
          e.type = lobattoGeometryId(subType);
          e.codim = (unsigned char)(c);
          e.index = (unsigned char)(i);
          e.dim = (unsigned char)(m);
          for (int k = 0; k < m; ++k)
            e.order[k] = static_cast<unsigned char>(p[k]);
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
      static_assert(maxEntities <= 32, "Entity masks need at most 32 bits");
      std::vector<std::uint32_t> vertices(entities.size(), 0u);
      for (std::size_t e = 0; e < entities.size(); ++e)
        for (int k = 0; k < re.size(entities[e].index, entities[e].codim, dim); ++k)
          vertices[e] |= 1u << re.subEntity(entities[e].index, entities[e].codim, k, dim);
      closures_.assign(entities.size(), 0u);
      for (std::size_t e = 0; e < entities.size(); ++e)
        for (std::size_t e2 = 0; e2 < entities.size(); ++e2)
          if ((vertices[e2] & vertices[e]) == vertices[e2])
            closures_[e] |= 1u << e2;
    }

    //! Select the active sub-entities in the closure of entity e, including e itself.
    std::uint32_t closureMask (std::size_t e) const
    {
      return closures_[e];
    }

    //! Visit strict sub-entities in interpolation order.
    template<class F>
    void forEachStrictSubEntity (std::size_t e, F&& visit) const
    {
      const auto mask = closureMask(e);
      for (std::size_t sub = 0; sub < e; ++sub)
        if ((mask >> sub) & 1u)
          visit(entities[sub]);
    }

    static constexpr GeometryType type ()
    {
      return id;
    }

    // The orders that the shape data reads from `orders`, see OrdersPerDirection: the interior
    // orders per direction of the element, two orders of quadrilateral faces (per oriented face
    // direction), and a single order of edges and triangle faces
    template<class Orders>
    static OrdersPerDirection ordersPerDirection (const Orders& orders)
    {
      const auto& re = referenceElement<double,dim>(type());
      OrdersPerDirection result;
      for (int c = dim; c >= 0; --c) {
        for (int i = 0; i < re.size(c); ++i) {
          const int m = dim - c;
          const bool quadrilateral = m == 2 && re.type(i,c).isCube();
          for (int k = 0; k < m; ++k)
            result.push_back((c == 0) ? orders(0,0,interiorDirection(k))
                             : quadrilateral ? orders(i,c,k)
                             : orders(i,c,0));
        }
      }
      return result;
    }

    unsigned int size () const
    {
      return (unsigned int)(multiIndices.size());
    }

  private:
    // The direction of the interior orders (see LobattoOrders) used for the free direction k
    // of the element interior: per axis on cubes, the single order 0 on simplices, and on
    // prisms order 0 in the plane of the triangle and order 2 in the vertical direction.
    static constexpr unsigned int interiorDirection (int k)
    {
      if constexpr(type().isCube())
        return k;
      else if constexpr(type().isPrism())
        return k == 2 ? 2 : 0;
      else
        return 0;
    }

    // Products of the triangle modes for the order pTriangle and the Lobatto indices
    // 2,...,pVertical. Grouped by degree max(n_1+n_2+1, n_3), then ordered by n_3 and by
    // the order of the triangle modes, so that the order does not depend on the orders.
    static std::vector<MultiIndex> prismModes (unsigned int pTriangle, unsigned int pVertical)
    {
      std::vector<MultiIndex> modes;
      const auto triangle = simplexModes(2, pTriangle);
      if (triangle.empty() || pVertical < 2)
        return modes;
      modes.reserve(triangle.size() * (pVertical - 1));
      for (unsigned int n3 = 2; n3 <= pVertical; ++n3)
        for (const auto& t : triangle)
          modes.push_back({t[0], t[1], static_cast<unsigned char>(n3)});

      const auto key = [](const MultiIndex& a) {
        const int planar = a[0] + a[1];
        return std::array<int,4>{std::max(planar + 1, int(a[2])), a[2], planar, a[1]};
      };
      std::sort(modes.begin(), modes.end(), [&](const auto& a, const auto& b) {
        return key(a) < key(b);
      });
      return modes;
    }

    // Enumerate with the first index varying fastest, then group by maximal degree.
    static std::vector<MultiIndex> tensorModes (int dim, const std::array<unsigned int,3>& orders)
    {
      std::vector<MultiIndex> modes;
      if (std::any_of(orders.begin(), orders.begin()+dim, [](auto p) { return p < 2; }))
        return modes;

      std::size_t count = 1;
      for (int k = 0; k < dim; ++k)
        count *= orders[k] - 1;
      modes.reserve(count);

      MultiIndex n{2,2,2};
      while (true) {
        modes.push_back(n);
        int k = 0;
        for (; k < dim; ++k) {
          if (++n[k] <= orders[k])
            break;
          n[k] = 2;
        }
        if (k == dim)
          break;
      }
      const auto degree = [dim](const auto& a) { return *std::max_element(a.begin(), a.begin()+dim); };
      std::stable_sort(modes.begin(), modes.end(), [&](const auto& a, const auto& b) {
        return degree(a) < degree(b);
      });
      return modes;
    }

    // Enumerate positive indices with sum <= p-1, then group by total degree.
    // As on tensors, preserve the first-index-fastest order within each shell.
    static std::vector<MultiIndex> simplexModes (int dim, unsigned int order)
    {
      std::vector<MultiIndex> modes;
      const int maxSum = int(order) - 1;
      if (maxSum < dim)
        return modes;

      // Subtracting one from each index gives all nonnegative indices with sum <= maxSum-dim.
      modes.reserve(Dune::binomial(maxSum, dim));

      const auto sum = [dim](const auto& a) { return std::accumulate(a.begin(), a.begin()+dim, 0); };
      MultiIndex n{1,1,1};
      while (true) {
        modes.push_back(n);
        int k = 0;
        for (; k < dim; ++k) {
          ++n[k];
          if (sum(n) <= maxSum)
            break;
          n[k] = 1;
        }
        if (k == dim)
          break;
      }
      std::stable_sort(modes.begin(), modes.end(), [&](const auto& a, const auto& b) {
        return sum(a) < sum(b);
      });
      return modes;
    }

    std::vector<std::uint32_t> closures_;
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH
