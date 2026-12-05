// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

#include <dune/common/fvector.hh>

#include <dune/geometry/type.hh>

#include <dune/localfunctions/lobatto/jet.hh>
#include <dune/localfunctions/lobatto/lobatto1d.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>
#include <dune/localfunctions/lobatto/simplexkernel.hh>

namespace Dune {
namespace Impl {

  /**
   * \brief Evaluation of the Lobatto shape functions on the reference prism
   *
   * The reference prism is the product of the reference triangle in `(x_0,x_1)` and the
   * interval `[0,1]` in `x_2`. Vertex `v` is the vertex `v mod 3` of the triangle on the
   * level `v div 3`. With the barycentric coordinates `lambda_a` of the triangle, the
   * vertical vertex functions `mu_0 = 1-x_2`, `mu_1 = x_2`, and the Lobatto functions `l_n`
   * (see \ref LobattoPolynomials) the shape functions of a sub-entity with globally ordered
   * vertices `V_0,...,V_m`, with triangle vertices `a = V_0 mod 3`, ... and level `c = V_0 div 3`,
   * are
   *
   * - vertex:               `lambda_a mu_c`,
   * - edge in a triangle:   `lambda_a lambda_b phi_{n-2}(lambda_b - lambda_a) mu_c`,
   * - vertical edge:        `lambda_a l_n(xi)`,
   * - triangle face:        `F_ij(lambda_a, lambda_b, lambda_c) mu_c`,
   * - quadrilateral face:   `lambda_a lambda_b phi_{n_h-2}(lambda_b - lambda_a) l_{n_v}(xi)`,
   *                         with the horizontal neighbor `b` of `V_0` and the multi-index
   *                         entries `n_h`, `n_v` of the horizontal and vertical direction,
   * - interior:             `F_ij(lambda_0, lambda_1, lambda_2) l_k(x_2)`, `i = n_1+1`,
   *                         `j = n_2`, `k = n_3`,
   *
   * where `xi` is the vertical coordinate oriented from `V_0`, and `F_ij` are the
   * triangle bubbles of \ref LobattoSimplexKernel. The traces on the triangle faces
   * coincide with the triangle and tetrahedron functions, the traces on the quadrilateral
   * faces with the quadrilateral and hexahedron functions, with the same vertex order.
   */
  template<class R>
  class LobattoPrismKernel
  {
    static constexpr int dim = 3;
    using Poly = LobattoPolynomials<R>;

    template<int d>
    using Jet = LobattoJet<R,dim,d>;

  public:
    using Data = LobattoShapeData<GeometryTypes::prism>;
    using Vertices = std::array<LobattoEntityVertices, Data::maxEntities>;

    // Decode the kind, triangle vertices and levels of all sub-entities from their ordered vertices
    void update (const Data& data, const Vertices& vertices)
    {
      pairOrder_.fill(0);
      pairEntities_.fill(0u);
      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
        auto& info = info_[e];
        info.a = V[0] % 3;
        info.level = V[0] / 3;
        if (entity.dim == 0)
          info.kind = Kind::vertex;
        else if (entity.dim == 1)
          info.kind = (V[1] % 3 == info.a) ? Kind::verticalEdge : Kind::horizontalEdge;
        else if (entity.dim == 2)
          info.kind = GeometryType(entity.type).isSimplex() ? Kind::triangle : Kind::quadrilateral;
        else
          info.kind = Kind::interior;

        if (info.kind == Kind::horizontalEdge || info.kind == Kind::quadrilateral) {
          // the free direction slot and the triangle edge (a,b) of the horizontal direction
          info.horizontal = (info.kind == Kind::quadrilateral && V[1] % 3 == info.a) ? 1 : 0;
          const int b = V[info.horizontal + 1] % 3;
          info.pair = pairIndex(info.a, b);
          info.reversed = info.a > b;
          pairOrder_[info.pair] = std::max<unsigned int>(pairOrder_[info.pair], entity.order[info.horizontal]);
          pairEntities_[info.pair] |= 1u << e;
        }
      }
    }

    template<int d, class D, class Sink>
    void evaluate (const Data& data, const Vertices& vertices, const FieldVector<D,dim>& x, Sink& sink, std::uint32_t entityMask) const
    {
      // barycentric coordinates of the triangle in (x_0,x_1), their gradients and jets
      const std::array<R,3> lambda{R(1) - R(x[0]) - R(x[1]), R(x[0]), R(x[1])};
      const std::array<FieldVector<R,dim>,3> gradLambda{
        FieldVector<R,dim>{R(-1), R(-1), R(0)},
        FieldVector<R,dim>{R(1), R(0), R(0)},
        FieldVector<R,dim>{R(0), R(1), R(0)}};
      std::array<Jet<d>,3> bary;
      for (int a = 0; a < 3; ++a)
        bary[a] = lobattoMultiply<d>(Jet<d>::one(), affine<d>(lambda[a]), gradLambda[a]);

      // Lobatto functions in x_2, with the vertical vertex functions lz[0] = 1-x_2, lz[1] = x_2
      std::array<std::array<R,d+1>, Poly::maxOrder+1> lz;
      Poly::template evaluate<d>(data.maxOrder, R(x[2]), lz);

      // edge factors lambda_u lambda_v phi_r(lambda_v - lambda_u) of the triangle edges u < v,
      // for the active horizontal edges and quadrilateral faces only
      std::array<std::array<Jet<d>, Poly::maxKernelOrder+1>, 3> edgeFactor;
      std::array<std::array<R,d+1>, Poly::maxKernelOrder+1> kernel;
      for (int pair = 0; pair < 3; ++pair) {
        if (!(pairEntities_[pair] & entityMask) || pairOrder_[pair] < 2)
          continue;
        const auto [u,v] = pairVertices(pair);
        const auto blend = lobattoMultiply<d>(bary[u], affine<d>(lambda[v]), gradLambda[v]);
        auto gradDifference = gradLambda[v];
        gradDifference -= gradLambda[u];
        Poly::template evaluateKernel<d>(pairOrder_[pair] - 2, lambda[v] - lambda[u], kernel);
        for (unsigned int r = 0; r + 2 <= pairOrder_[pair]; ++r)
          edgeFactor[pair][r] = lobattoMultiply<d>(blend, kernel[r], gradDifference);
      }

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data.entities[e];
        const auto& info = info_[e];
        const int a = info.a, level = info.level;

        switch (info.kind) {
          case Kind::vertex:
            sink(entity.offset, lobattoMultiplyAxis<d>(bary[a], lz[level], 2));
            break;

          case Kind::verticalEdge:
            // lambda_a l_n(xi), with the vertical coordinate xi oriented from the level of V_0
            for (auto f : entity.functionIndices()) {
              const unsigned int n = data.multiIndices[f][0];
              sink(f, lobattoMultiplyAxis<d>(signed_<d>(bary[a], level == 1 && (n & 1)), lz[n], 2));
            }
            break;

          case Kind::horizontalEdge:
            // phi_r(-s) = (-1)^r phi_r(s) for the edge oriented from the larger triangle vertex
            for (auto f : entity.functionIndices()) {
              const unsigned int r = data.multiIndices[f][0] - 2;
              sink(f, lobattoMultiplyAxis<d>(signed_<d>(edgeFactor[info.pair][r], info.reversed && (r & 1)), lz[level], 2));
            }
            break;

          case Kind::quadrilateral: {
            const int vertical = 1 - info.horizontal;
            for (auto f : entity.functionIndices()) {
              const auto& mi = data.multiIndices[f];
              const unsigned int r = mi[info.horizontal] - 2, n = mi[vertical];
              const bool negate = (info.reversed && (r & 1)) != (level == 1 && (n & 1));
              sink(f, lobattoMultiplyAxis<d>(signed_<d>(edgeFactor[info.pair][r], negate), lz[n], 2));
            }
            break;
          }

          case Kind::triangle: {
            // triangle face on the level of V_0, where lambda_a + lambda_b + lambda_c = 1
            const auto& V = vertices[e];
            LobattoTriangleFactors<R,dim,d> triangle;
            triangle.compute(entity.order[0], lambda[a], lambda[V[1] % 3], lambda[V[2] % 3],
                             gradLambda[a], gradLambda[V[1] % 3], gradLambda[V[2] % 3], true);
            for (auto f : entity.functionIndices()) {
              const auto& mi = data.multiIndices[f];
              sink(f, lobattoMultiplyAxis<d>(triangle.face(mi[0] + 1, mi[1]), lz[level], 2));
            }
            break;
          }

          case Kind::interior: {
            // F_ij(lambda_0, lambda_1, lambda_2) l_k(x_2), with each F_ij computed once
            LobattoTriangleFactors<R,dim,d> triangle;
            triangle.compute(entity.order[0], lambda[0], lambda[1], lambda[2],
                             gradLambda[0], gradLambda[1], gradLambda[2], true);
            std::array<Jet<d>, LobattoTriangleFactors<R,dim,d>::maxFaces> faces;
            std::array<bool, LobattoTriangleFactors<R,dim,d>::maxFaces> computed{};
            for (auto f : entity.functionIndices()) {
              const auto& mi = data.multiIndices[f];
              const unsigned int i = mi[0] + 1, j = mi[1];
              const std::size_t k = triangle.faceIndex(i, j);
              if (!computed[k]) {
                faces[k] = triangle.face(i, j);
                computed[k] = true;
              }
              sink(f, lobattoMultiplyAxis<d>(faces[k], lz[mi[2]], 2));
            }
            break;
          }
        }
      }
    }

  private:
    enum class Kind : unsigned char { vertex, verticalEdge, horizontalEdge, triangle, quadrilateral, interior };

    struct EntityInfo
    {
      Kind kind = Kind::vertex;
      unsigned char a = 0;            // triangle vertex V_0 mod 3
      unsigned char level = 0;        // level V_0 div 3
      unsigned char pair = 0;         // triangle edge of the horizontal direction
      unsigned char horizontal = 0;   // multi-index slot of the horizontal direction
      bool reversed = false;          // horizontal direction from the larger triangle vertex
    };

    // the triangle edges (0,1), (0,2), (1,2)
    static constexpr int pairIndex (int a, int b)
    {
      return a + b - 1;
    }

    static constexpr std::array<int,2> pairVertices (int pair)
    {
      return pair == 0 ? std::array<int,2>{0,1} : pair == 1 ? std::array<int,2>{0,2} : std::array<int,2>{1,2};
    }

    // the derivatives of the identity at the value y
    template<int d>
    static std::array<R,d+1> affine (R y)
    {
      std::array<R,d+1> f;
      f[0] = y;
      if constexpr(d >= 1) f[1] = R(1);
      if constexpr(d >= 2) f[2] = R(0);
      return f;
    }

    template<int d>
    static Jet<d> signed_ (const Jet<d>& jet, bool negate)
    {
      return negate ? -jet : jet;
    }

    std::array<EntityInfo, Data::maxEntities> info_{};
    std::array<unsigned int,3> pairOrder_{};       // maximal order of the horizontal direction per triangle edge
    std::array<std::uint32_t,3> pairEntities_{};   // the entities with shape functions per triangle edge
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH
