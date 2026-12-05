// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/math.hh>
#include <dune/common/rangeutilities.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/localkey.hh>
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
   * `GeometryTypes::line`, so that there is a single line element.
   */
  constexpr GeometryType::Id lobattoGeometryId (GeometryType type)
  {
    return type.dim() == 1 ? GeometryType::Id(GeometryTypes::line) : GeometryType::Id(type);
  }

  //! Whether the Lobatto elements are implemented on the reference element of `type`
  constexpr bool lobattoSupports (GeometryType type)
  {
    return type.dim() <= 3 && (type.isCube() || type.isSimplex());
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
   * - triangle, tetrahedron: `n_k >= 1` with `n_1 + ... + n_m <= p-1`.
   *
   * Within a sub-entity, the multi-indices are ordered in shells of increasing degree.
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

    template<class Orders>
    explicit LobattoShapeData (const Orders& orders)
    {
      constexpr unsigned int pMax = LobattoPolynomials<double>::maxOrder;
      const auto& re = referenceElement<double,dim>(type());

      for (int c = dim; c >= 0; --c) {
        for (int i = 0; i < re.size(c); ++i) {
          const int m = dim - c;
          const GeometryType subType = re.type(i,c);
          const bool tensor = subType.isCube();

          // polynomial order in each free direction
          std::array<unsigned int,3> p{};
          for (int k = 0; k < m; ++k) {
            const auto requested = (c == 0 && type().isCube()) ? orders(0,0,k) : orders(i,c,0);
            if (requested < 1 || requested > pMax)
              DUNE_THROW(Dune::RangeError, "Lobatto local basis: order " << requested << " of sub-entity (" << i
                << "," << c << ") not in the supported range 1,...," << pMax);
            p[k] = requested;
            maxOrder = std::max(maxOrder, p[k]);
          }

          const auto mi = m == 0 ? std::vector<MultiIndex>{{0,0,0}}
                        : tensor ? tensorModes(m, p) : simplexModes(m, p[0]);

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

    unsigned int size () const
    {
      return (unsigned int)(multiIndices.size());
    }

  private:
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
