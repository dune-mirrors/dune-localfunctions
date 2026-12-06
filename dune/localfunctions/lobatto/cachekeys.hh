// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_CACHEKEYS_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_CACHEKEYS_HH

#include <array>
#include <cassert>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <type_traits>

#include <dune/geometry/type.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>

namespace Dune {
namespace Impl {

  /**
   * \brief Whether the shape functions of a sub-entity do not depend on its orientation
   *
   * This is the case for vertices and the element interior (whose vertex order is fixed), for
   * edges of order <= 2 (`l_2` is even), triangle faces of order <= 3 (the single function is
   * a multiple of `abc`), and quadrilateral faces with orders <= 2 in both directions (the
   * single function `l_2 l_2`). The functions agree up to rounding, since the factors are
   * multiplied in a different order.
   */
  constexpr bool lobattoOrientationInvariant (const LobattoEntity& entity)
  {
    if (entity.dim == 0 || entity.codim == 0)
      return true;
    if (entity.dim == 1)
      return entity.order[0] <= 2;
    if (GeometryType(entity.type).isSimplex())
      return entity.order[0] <= 3;
    return entity.order[0] <= 2 && entity.order[1] <= 2;
  }


  /**
   * \brief Identity of the oriented shape functions of one sub-entity
   *
   * Two sub-entities with equal keys have equal shape functions (up to rounding, see
   * \ref lobattoOrientationInvariant), independent of the orders of the other sub-entities and
   * of the element. The functions depend on the reference element, the sub-entity, its orders
   * in the oriented frame, and its globally ordered vertices. The vertices are set to zero for
   * sub-entities whose shape functions do not depend on the orientation.
   */
  struct LobattoEntityKey
  {
    GeometryType::Id element;           // canonical geometry type of the reference element
    unsigned char codim;                // codimension of the sub-entity
    unsigned char index;                // index of the sub-entity
    std::array<unsigned char,3> order;  // orders per free direction of the sub-entity
    LobattoEntityVertices vertices;     // globally ordered vertices, or zero

    friend auto operator<=> (const LobattoEntityKey&, const LobattoEntityKey&) = default;
  };


  /**
   * \brief Identity of an oriented Lobatto basis
   *
   * Two local bases with equal keys have equal shape functions (up to rounding, see
   * \ref lobattoOrientationInvariant). The key consists of the address of the shared shape data,
   * which identifies the reference element and the orders, and the orientation indices of the
   * edges (1 bit) and faces (3 bits) whose shape functions depend on the orientation.
   *
   * The address is unique for shape data obtained by `LobattoShapeData::shared`, which is never
   * destroyed. All public constructors of the Lobatto elements use it.
   */
  struct LobattoVariantKey
  {
    const void* data = nullptr;         // address of the shared shape data
    std::uint64_t orientation = 0;      // packed orientation indices

    friend auto operator<=> (const LobattoVariantKey&, const LobattoVariantKey&) = default;
  };

  // Packed orientation indices of the edges and faces of `data` whose shape functions depend on
  // the orientation, in the order of `data.entities`
  template<class Data, class Orientations>
  std::uint64_t lobattoPackedOrientation (const Data& data, const Orientations& orientations)
  {
    std::uint64_t packed = 0;
    unsigned int shift = 0;
    for (const auto& entity : data.entities) {
      if (lobattoOrientationInvariant(entity))
        continue;
      const unsigned int bits = entity.dim == 1 ? 1 : 3;
      const auto index = orientations.faceOrientationIndex(entity.index, entity.codim) & ((1u << bits) - 1);
      assert(shift + bits <= 64);
      packed |= std::uint64_t(index) << shift;
      shift += bits;
    }
    return packed;
  }

  inline void lobattoHashCombine (std::size_t& seed, std::size_t value)
  {
    seed ^= value + 0x9e3779b97f4a7c15ull + (seed << 6) + (seed >> 2);
  }

}} // end namespace Dune::Impl


template<>
struct std::hash<Dune::Impl::LobattoEntityKey>
{
  std::size_t operator() (const Dune::Impl::LobattoEntityKey& key) const noexcept
  {
    using Id = std::underlying_type_t<Dune::GeometryType::Id>;
    std::size_t seed = std::hash<Id>{}(Id(key.element));
    std::uint64_t packed = key.codim | (key.index << 8);
    for (int k = 0; k < 3; ++k)
      packed |= std::uint64_t(key.order[k]) << (16 + 8*k);
    Dune::Impl::lobattoHashCombine(seed, std::hash<std::uint64_t>{}(packed));
    std::uint32_t vertices = 0;
    for (int k = 0; k < 4; ++k)
      vertices |= std::uint32_t(key.vertices[k]) << (8*k);
    Dune::Impl::lobattoHashCombine(seed, std::hash<std::uint32_t>{}(vertices));
    return seed;
  }
};

template<>
struct std::hash<Dune::Impl::LobattoVariantKey>
{
  std::size_t operator() (const Dune::Impl::LobattoVariantKey& key) const noexcept
  {
    std::size_t seed = std::hash<const void*>{}(key.data);
    Dune::Impl::lobattoHashCombine(seed, std::hash<std::uint64_t>{}(key.orientation));
    return seed;
  }
};

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_CACHEKEYS_HH
