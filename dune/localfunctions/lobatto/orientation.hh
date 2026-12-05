// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_ORIENTATION_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_ORIENTATION_HH

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <numeric>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>
#include <dune/common/indices.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>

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
   * vertex permutations of a face of a tetrahedron (triangle faces) or hexahedron
   * (quadrilateral faces). Hence it is consistent with the encoding by construction.
   *
   * \tparam faceType  `GeometryTypes::triangle` or `GeometryTypes::quadrilateral`
   */
  template<GeometryType::Id faceType>
  const std::array<std::array<unsigned char,3>,8>& lobattoFaceVertexOrderTable ()
  {
    constexpr bool cube = GeometryType(faceType).isCube();
    static_assert(GeometryType(faceType).dim() == 2 && (cube || GeometryType(faceType).isSimplex()));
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

  /**
   * \brief Globally ordered vertices of all sub-entities with shape functions
   *
   * For each entry `e` of `data.entities` of dimension `m`, `vertices[e]` is set to the
   * reference element vertices `V_0,...,V_m` of the sub-entity in global order: the
   * canonical order for the element interior, and the order given by the face
   * orientations for edges and faces (for cubes, `V_1,...,V_m` are the neighbors of
   * `V_0` in the sub-entity).
   */
  template<GeometryType::Id id, class Orientations, class Vertices>
  void lobattoEntityVertices (const LobattoShapeData<id>& data,
                              const Orientations& orientations,
                              Vertices& vertices)
  {
    using Data = LobattoShapeData<id>;
    constexpr int dim = Data::dim;
    constexpr bool cube = Data::type().isCube();
    const auto& re = referenceElement<double,dim>(Data::type());
    for (std::size_t e = 0; e < data.entities.size(); ++e) {
      const auto& entity = data.entities[e];
      const int c = entity.codim, i = entity.index, m = entity.dim;
      auto& V = vertices[e];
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
        const auto& table = GeometryType(entity.type).isCube()
          ? lobattoFaceVertexOrderTable<GeometryTypes::quadrilateral>()
          : lobattoFaceVertexOrderTable<GeometryTypes::triangle>();
        const auto& abc = table[orientations.faceOrientationIndex(i,c) & 7u];
        for (int j = 0; j < 3; ++j)
          V[j] = (unsigned char)(re.subEntity(i,c,abc[j],dim));
      }
    }
  }

  // Affine map from oriented entity reference coordinates into the host reference element.
  template<class D, int dim>
  class LobattoEntityEmbedding
  {
    using Domain = FieldVector<D,dim>;

  public:
    template<class Reference>
    LobattoEntityEmbedding (const Reference& ref,
                            const LobattoEntity& entity, const LobattoEntityVertices& vertices)
      : origin_(ref.position(vertices[0], dim))
      , dimension_(entity.dim)
    {
      for (int j = 0; j < dimension_; ++j)
        directions_[j] = ref.position(vertices[j+1], dim) - origin_;
    }

    Domain global (const std::array<D,3>& point) const
    {
      Domain x = origin_;
      for (int j = 0; j < dimension_; ++j)
        x.axpy(point[j], directions_[j]);
      return x;
    }

  private:
    Domain origin_;
    int dimension_;
    std::array<Domain,dim> directions_;
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_ORIENTATION_HH
