// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH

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

    // The prism kernel reads the ordered vertices directly and caches nothing.
    void update (const Data&, const Vertices&) {}

    template<int d, class D, class Sink>
    void evaluate (const Data& data, const Vertices& vertices, const FieldVector<D,dim>& x, Sink& sink, std::uint32_t entityMask) const
    {
      // barycentric coordinates of the triangle in (x_0,x_1) and their gradients
      const std::array<R,3> lambda{R(1) - R(x[0]) - R(x[1]), R(x[0]), R(x[1])};
      const std::array<FieldVector<R,dim>,3> gradLambda{
        FieldVector<R,dim>{R(-1), R(-1), R(0)},
        FieldVector<R,dim>{R(1), R(0), R(0)},
        FieldVector<R,dim>{R(0), R(1), R(0)}};

      // Lobatto functions in x_2, with the vertical vertex functions lz[0] = 1-x_2, lz[1] = x_2
      std::array<std::array<R,d+1>, Poly::maxOrder+1> lz;
      Poly::template evaluate<d>(data.maxOrder, R(x[2]), lz);

      const auto barycentric = [&](int a) {
        std::array<R,d+1> f;
        f[0] = lambda[a];
        if constexpr(d >= 1) f[1] = R(1);
        if constexpr(d >= 2) f[2] = R(0);
        return lobattoMultiply<d>(Jet<d>::one(), f, gradLambda[a]);
      };

      // lambda_a lambda_b phi_r(lambda_b - lambda_a) for r = 0,...,order-2, passed to `visit(r, jet)`
      std::array<std::array<R,d+1>, Poly::maxKernelOrder+1> kernel;
      const auto forEachEdgeFactor = [&](int a, int b, unsigned int order, auto&& visit) {
        const auto blend = barycentric(a) * barycentric(b);
        auto gradDifference = gradLambda[b];
        gradDifference -= gradLambda[a];
        Poly::template evaluateKernel<d>(order - 2, lambda[b] - lambda[a], kernel);
        for (unsigned int r = 0; r + 2 <= order; ++r)
          visit(r, lobattoMultiply<d>(blend, kernel[r], gradDifference));
      };

      // l_n of the vertical coordinate oriented from the level `level`, times `jet`
      const auto multiplyVertical = [&](const Jet<d>& jet, unsigned int n, int level) {
        const bool negate = level == 1 && (n & 1);
        return lobattoMultiplyAxis<d>(negate ? -jet : jet, lz[n], 2);
      };

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
        const int a = V[0] % 3, level = V[0] / 3;

        if (entity.dim == 0) {
          sink(entity.offset, lobattoMultiplyAxis<d>(barycentric(a), lz[level], 2));
        }
        else if (entity.dim == 1 && V[1] % 3 == a) {
          // vertical edge
          const auto blend = barycentric(a);
          for (auto f : entity.functionIndices())
            sink(f, multiplyVertical(blend, data.multiIndices[f][0], level));
        }
        else if (entity.dim == 1) {
          // edge in the triangle on the level V_0 div 3
          std::array<Jet<d>, Poly::maxOrder+1> edge;
          forEachEdgeFactor(a, V[1] % 3, entity.order[0], [&](unsigned int r, const auto& jet) {
            edge[r] = lobattoMultiplyAxis<d>(jet, lz[level], 2);
          });
          for (auto f : entity.functionIndices())
            sink(f, edge[data.multiIndices[f][0] - 2]);
        }
        else if (entity.dim == 2 && GeometryType(entity.type).isSimplex()) {
          // triangle face on the level V_0 div 3, where lambda_a + lambda_b + lambda_c = 1
          LobattoTriangleFactors<R,dim,d> triangle;
          triangle.compute(entity.order[0], lambda[a], lambda[V[1] % 3], lambda[V[2] % 3],
                           gradLambda[a], gradLambda[V[1] % 3], gradLambda[V[2] % 3], true);
          const auto mu = lobattoMultiplyAxis<d>(Jet<d>::one(), lz[level], 2);
          for (auto f : entity.functionIndices()) {
            const auto& mi = data.multiIndices[f];
            sink(f, triangle.face(mi[0] + 1, mi[1]) * mu);
          }
        }
        else if (entity.dim == 2) {
          // quadrilateral face: one of the neighbors V_1, V_2 of V_0 is the vertical one
          const int vertical = (V[1] % 3 == a) ? 0 : 1;
          const int horizontal = 1 - vertical;
          std::array<Jet<d>, Poly::maxOrder+1> edge;
          forEachEdgeFactor(a, V[horizontal + 1] % 3, entity.order[horizontal], [&](unsigned int r, const auto& jet) {
            edge[r] = jet;
          });
          for (auto f : entity.functionIndices()) {
            const auto& mi = data.multiIndices[f];
            sink(f, multiplyVertical(edge[mi[horizontal] - 2], mi[vertical], level));
          }
        }
        else {
          // interior, where lambda_0 + lambda_1 + lambda_2 = 1
          assert(entity.dim == 3);
          LobattoTriangleFactors<R,dim,d> triangle;
          triangle.compute(entity.order[0], lambda[0], lambda[1], lambda[2],
                           gradLambda[0], gradLambda[1], gradLambda[2], true);
          for (auto f : entity.functionIndices()) {
            const auto& mi = data.multiIndices[f];
            sink(f, lobattoMultiplyAxis<d>(triangle.face(mi[0] + 1, mi[1]), lz[mi[2]], 2));
          }
        }
      }
    }
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_PRISMKERNEL_HH
