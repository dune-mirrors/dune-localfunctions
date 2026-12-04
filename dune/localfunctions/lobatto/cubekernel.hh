// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_CUBEKERNEL_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_CUBEKERNEL_HH

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>

#include <dune/common/fvector.hh>

#include <dune/localfunctions/lobatto/jet.hh>
#include <dune/localfunctions/lobatto/lobatto1d.hh>
#include <dune/localfunctions/lobatto/orientation.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>

namespace Dune {
namespace Impl {

  /**
   * \brief Evaluation of the Lobatto shape functions on the reference cube
   *
   * Holds the free directions of the sub-entities decoded from their ordered vertices,
   * see \ref LobattoLocalBasis for the shape functions.
   */
  template<class R, int dim>
  class LobattoCubeKernel
  {
    using Poly = LobattoPolynomials<R>;

    template<int d>
    using Jet = LobattoJet<R,dim,d>;

  public:
    using Data = LobattoShapeData<lobattoGeometryId(GeometryTypes::cube(dim))>;
    using Vertices = std::array<LobattoEntityVertices, Data::maxEntities>;

    // Decode the free directions of all sub-entities from their ordered vertices
    void update (const Data& data, const Vertices& vertices)
    {
      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
        for (int j = 1; j <= entity.dim; ++j) {
          auto& dir = directions_[e][j-1];
          // axis and orientation of the edge V_0 -> V_j
          const int k = std::countr_zero((unsigned int)(V[j] ^ V[0]));
          dir.index = (unsigned char)(k);
          dir.flip = (V[0] >> k) & 1;
        }
      }
    }

    // Evaluate the shape functions on cubes
    //
    // The Lobatto functions are evaluated once per coordinate direction. For an edge
    // V_0 -> V_j in the negative direction of axis k, the reflection symmetry
    // l_n(1-x_k) = (-1)^n l_n(x_k), n >= 2, is used.
    template<int d, class D, class Sink>
    void evaluate (const Data& data, const Vertices& vertices, const FieldVector<D,dim>& x, Sink& sink, std::uint32_t entityMask) const
    {
      const unsigned int p = data.maxOrder;

      // Lobatto functions l_n(x_k) and their derivatives
      std::array<std::array<std::array<R,d+1>, Poly::maxOrder+1>, dim> lk;
      for (int k = 0; k < dim; ++k)
        Poly::template evaluate<d>(p, R(x[k]), lk[k]);

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data.entities[e];
        const auto& dirs = directions_[e];
        const unsigned int V0 = vertices[e][0];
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
          const auto& n = data.multiIndices[i];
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

  private:
    std::array<std::array<LobattoDirection,3>, Data::maxEntities> directions_{};
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_CUBEKERNEL_HH
