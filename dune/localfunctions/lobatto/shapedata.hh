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
    std::array<unsigned char,3> maxIndex{}; // maximal polynomial index per free direction
    unsigned int offset;            // index of the first associated shape function
    unsigned int size;              // number of associated shape functions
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
          const GeometryType subType = re.type(i,c);
          const bool tensor = subType.isCube();

          // polynomial order in each free direction
          std::array<unsigned int,3> p{};
          for (int k = 0; k < m; ++k) {
            p[k] = (c == 0 && type().isCube()) ? orders(0,0,k) : orders(i,c,0);
            if (p[k] < 1 || p[k] > pMax)
              DUNE_THROW(Dune::RangeError, "Lobatto local basis: order " << p[k] << " of sub-entity (" << i
                << "," << c << ") not in the supported range 1,...," << pMax);
            maxOrder = std::max(maxOrder, p[k]);
          }

          // all multi-indices of this sub-entity, ordered in shells of increasing degree
          std::vector<std::array<unsigned char,3>> mi;
          if (m == 0)
            mi.push_back({0,0,0});
          else if (tensor) {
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
          e.type = lobattoGeometryId(subType);
          e.codim = (unsigned char)(c);
          e.index = (unsigned char)(i);
          e.dim = (unsigned char)(m);
          for (int k = 0; k < m; ++k) {
            e.order[k] = (unsigned char)(p[k]);
            e.maxIndex[k] = (unsigned char)(tensor ? p[k] : p[k]-1);
          }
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
      closure.assign(entities.size(), 0u);
      for (std::size_t e = 0; e < entities.size(); ++e)
        for (std::size_t e2 = 0; e2 < entities.size(); ++e2)
          if ((vertices[e2] & vertices[e]) == vertices[e2])
            closure[e] |= 1u << e2;
    }

    static constexpr GeometryType type ()
    {
      return id;
    }

    unsigned int size () const
    {
      return (unsigned int)(multiIndices.size());
    }
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_SHAPEDATA_HH
