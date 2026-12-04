// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH

#include <algorithm>
#include <array>
#include <cassert>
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
   * \brief Evaluation of the Lobatto shape functions on the reference simplex
   *
   * Holds the free directions of the sub-entities decoded from their ordered vertices and
   * the maximal kernel index per edge, see \ref LobattoLocalBasis for the shape functions.
   */
  template<class R, int dim>
  class LobattoSimplexKernel
  {
    static_assert(dim >= 2, "The line is handled by LobattoCubeKernel");

    using Poly = LobattoPolynomials<R>;

    template<int d>
    using Jet = LobattoJet<R,dim,d>;

  public:
    using Data = LobattoShapeData<lobattoGeometryId(GeometryTypes::simplex(dim))>;
    using Vertices = std::array<LobattoEntityVertices, Data::maxEntities>;

    // Decode the free directions of all sub-entities from their ordered vertices
    void update (const Data& data, const Vertices& vertices)
    {
      kernelMax_.fill(-1);
      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
        for (int j = 1; j <= entity.dim; ++j) {
          auto& dir = directions_[e][j-1];
          // pair of vertices (u,v) with u < v, such that lambda_{V_j} - lambda_{V_0} = +-(lambda_v - lambda_u)
          const int u = std::min(V[0], V[j]), v = std::max(V[0], V[j]);
          dir.index = (unsigned char)(pairIndex(u,v));
          dir.flip = V[0] > V[j];
          if (entity.dim == 1)
            kernelMax_[dir.index] = std::max(kernelMax_[dir.index], int(entity.maxIndex[0]) - 2);
        }
      }
    }

    // Evaluate the shape functions on simplices
    //
    // Edge functions: the kernel functions phi_r(lambda_v - lambda_u) are evaluated once
    // per pair of vertices u < v. For lambda_u - lambda_v, the symmetry
    // phi_r(-s) = (-1)^r phi_r(s) is used.
    //
    // Face and interior functions (integrated Jacobi bubbles): the factors E_i, I_j and
    // I_k are tabulated once per sub-entity and combined per shape function.
    template<int d, class D, class Sink>
    void evaluate (const Data& data, const Vertices& vertices, const FieldVector<D,dim>& x, Sink& sink, std::uint32_t entityMask) const
    {
      // barycentric coordinates and their gradients
      std::array<R, dim+1> lambda;
      std::array<FieldVector<R,dim>, dim+1> gradLambda;
      lambda[0] = R(1);
      gradLambda[0] = FieldVector<R,dim>(R(-1));
      for (int k = 0; k < dim; ++k) {
        lambda[k+1] = R(x[k]);
        lambda[0] -= R(x[k]);
        gradLambda[k+1] = R(0);
        gradLambda[k+1][k] = R(1);
      }

      // kernel functions for all pairs of vertices that span an edge with shape functions
      // in entityMask
      std::uint32_t pairMask = ~0u;
      if (entityMask != ~0u) {
        pairMask = 0u;
        for (std::size_t e = 0; e < data.entities.size(); ++e)
          if (((entityMask >> e) & 1u) && data.entities[e].dim == 1)
            pairMask |= 1u << directions_[e][0].index;
      }
      std::array<std::array<std::array<R,d+1>, Poly::maxKernelOrder+1>, numPairs> phi;
      std::array<FieldVector<R,dim>, numPairs> gradS;
      for (int u = 0; u <= dim; ++u) {
        for (int v = u+1; v <= dim; ++v) {
          const int P = pairIndex(u,v);
          if (kernelMax_[P] < 0 || !((pairMask >> P) & 1u))
            continue;
          Poly::template evaluateKernel<d>(kernelMax_[P], lambda[v] - lambda[u], phi[P]);
          gradS[P] = gradLambda[v];
          gradS[P] -= gradLambda[u];
        }
      }

      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
        const auto& dirs = directions_[e];
        const int m = entity.dim;

        if (m >= 2) {
          evaluateBubbles<d>(data, entity, V, lambda, gradLambda, sink);
          continue;
        }

        // vertex function lambda_{V_0}, or edge function
        // lambda_{V_0} lambda_{V_1} phi_{n-2}(lambda_{V_1} - lambda_{V_0}) with the Lobatto index n
        auto blend = Jet<d>::one();
        for (int j = 0; j <= m; ++j) {
          std::array<R,d+1> f;
          f[0] = lambda[V[j]];
          if constexpr(d >= 1) f[1] = R(1);
          if constexpr(d >= 2) f[2] = R(0);
          blend = lobattoMultiply<d>(blend, f, gradLambda[V[j]]);
        }

        if (m == 0) {
          sink(entity.offset, blend);
          continue;
        }

        const int P = dirs[0].index;
        for (unsigned int i = entity.offset; i < entity.offset + entity.size; ++i) {
          const int r = data.multiIndices[i][0] - 2;
          const bool negate = dirs[0].flip && (r & 1);
          sink(i, lobattoMultiply<d>(negate ? -blend : blend, phi[P][r], gradS[P]));
        }
      }
    }

  private:
    // Index of the pair of vertices (u,v) with u < v
    static constexpr int pairIndex (int u, int v)
    {
      return u*(2*dim+1-u)/2 + (v-u-1);
    }

    // Evaluate the integrated Jacobi bubbles of a face or the interior of a simplex
    //
    // With the barycentric coordinates a,b,c(,d) of the ordered vertices V_0,...,V_m of the
    // sub-entity and the multi-index (n_1,...,n_m), i = n_1+1, j = n_2, k = n_3, the shape
    // functions are
    //
    //   F_ij(a,b,c) = E_i(a,b) I_j^{2i}(c, a+b+c),               (face, m = 2)
    //   T_ijk(a,b,c,d) = F_ij(a,b,c) I_k^{2(i+j)}(d, a+b+c+d),   (interior, m = 3)
    //
    // see LobattoPolynomials::evaluateScaledLobatto and evaluateIntegratedJacobi.
    template<int d, class Sink>
    void evaluateBubbles (const Data& data, const LobattoEntity& entity, const LobattoEntityVertices& V,
                                 const std::array<R, dim+1>& lambda,
                                 const std::array<FieldVector<R,dim>, dim+1>& gradLambda,
                                 Sink& sink) const
    {
      constexpr unsigned int pMax = Poly::maxOrder;
      using Partials = typename Poly::template Partials<d>;

      const int m = entity.dim;
      const unsigned int p = entity.maxIndex[0] + 1;   // order of the sub-entity
      const unsigned int iMax = p - (m-1);

      std::array<Partials, pMax+1> partials;
      std::array<Jet<d>, pMax+1> E;                     // E[i]
      std::array<Jet<d>, (pMax+1)*(pMax+2)/2> I2, I3;   // I2[offset2[i]+j], I3[offset3[i+j]+k]
      std::array<unsigned int, pMax+1> offset2, offset3;

      const R a = lambda[V[0]], b = lambda[V[1]], c = lambda[V[2]];
      const auto& ga = gradLambda[V[0]];
      const auto& gb = gradLambda[V[1]];
      const auto& gc = gradLambda[V[2]];

      // E_i(a,b)
      Poly::template evaluateScaledLobatto<d>(iMax, a, b, partials);
      for (unsigned int i = 2; i <= iMax; ++i)
        E[i] = lobattoJetFromPartials<d>(partials[i], ga, gb);

      // I_j^{2i}(c,t) with t = a+b+c
      const R t = a + b + c;
      FieldVector<R,dim> gt = ga;
      gt += gb;
      gt += gc;
      // t = a+b+c is the constant 1 in the interior of a triangle (but not in a tetrahedron)
      const bool constT = (m == dim && dim == 2);
      unsigned int n = 0;
      for (unsigned int i = 2; i <= iMax; ++i) {
        const unsigned int jMax = p - i - (m-2);
        Poly::template evaluateIntegratedJacobi<d>(jMax, 2*i, c, t, partials);
        offset2[i] = n - 1;
        for (unsigned int j = 1; j <= jMax; ++j)
          I2[n++] = constT ? lobattoJetFromPartials<d,true>(partials[j], gc, gt)
                           : lobattoJetFromPartials<d>(partials[j], gc, gt);
      }

      if (m == 2) {
        for (unsigned int f = entity.offset; f < entity.offset + entity.size; ++f) {
          const auto& mi = data.multiIndices[f];
          const unsigned int i = mi[0] + 1, j = mi[1];
          sink(f, E[i] * I2[offset2[i] + j]);
        }
        return;
      }

      // I_k^{2(i+j)}(d,t3) with t3 = a+b+c+d, which is the constant 1 in the interior of
      // a tetrahedron (only its value is used, without division)
      assert(m == 3 && dim == 3);
      const R dd = lambda[V[3]];
      const auto& gd = gradLambda[V[3]];
      const R t3 = t + dd;
      n = 0;
      for (unsigned int ij = 3; ij + 1 <= p; ++ij) {
        const unsigned int kMax = p - ij;
        Poly::template evaluateIntegratedJacobi<d>(kMax, 2*ij, dd, t3, partials);
        offset3[ij] = n - 1;
        for (unsigned int k = 1; k <= kMax; ++k)
          I3[n++] = lobattoJetFromPartials<d,true>(partials[k], gd, gd);
      }

      for (unsigned int f = entity.offset; f < entity.offset + entity.size; ++f) {
        const auto& mi = data.multiIndices[f];
        const unsigned int i = mi[0] + 1, j = mi[1], k = mi[2];
        sink(f, (E[i] * I2[offset2[i] + j]) * I3[offset3[i+j] + k]);
      }
    }

    static constexpr int numPairs = dim*(dim+1)/2;

    std::array<std::array<LobattoDirection,3>, Data::maxEntities> directions_{};
    std::array<int, numPairs> kernelMax_{};   // maximal kernel index per edge
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH
