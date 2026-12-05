// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

#include <dune/common/fvector.hh>

#include <dune/localfunctions/lobatto/jet.hh>
#include <dune/localfunctions/lobatto/lobatto1d.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>

namespace Dune {
namespace Impl {

  /**
   * \brief The factors of the integrated Jacobi bubbles of a triangle
   *
   * For barycentric coordinates `a,b,c` (affine functions of the ambient coordinates) this
   * tabulates `E_i(a,b)` and `I_j^{2i}(c,t)` with `t = a+b+c`, for `i >= 2`, `j >= 1` and
   * `i+j <= sumMax`, as jets in the ambient coordinates. The triangle bubble is
   * `F_ij = E_i I_j^{2i}`, see \ref LobattoPolynomials::evaluateScaledLobatto and
   * \ref LobattoPolynomials::evaluateIntegratedJacobi.
   *
   * The jets are not initialized before \ref compute.
   */
  template<class R, int dim, int d>
  class LobattoTriangleFactors
  {
    using Poly = LobattoPolynomials<R>;
    using Jet = LobattoJet<R,dim,d>;
    static constexpr unsigned int pMax = Poly::maxOrder;

  public:
    //! Tabulate the factors. If `constT`, the scale `t = a+b+c` is constant.
    void compute (unsigned int sumMax, R a, R b, R c,
                  const FieldVector<R,dim>& ga, const FieldVector<R,dim>& gb, const FieldVector<R,dim>& gc,
                  bool constT)
    {
      std::array<typename Poly::template Partials<d>, pMax+1> partials;
      const unsigned int iMax = sumMax - 1;

      Poly::template evaluateScaledLobatto<d>(iMax, a, b, partials);
      for (unsigned int i = 2; i <= iMax; ++i)
        E_[i] = lobattoJetFromPartials<d>(partials[i], ga, gb);

      const R t = a + b + c;
      FieldVector<R,dim> gt = ga;
      gt += gb;
      gt += gc;
      std::size_t n = 0;
      for (unsigned int i = 2; i <= iMax; ++i) {
        const unsigned int jMax = sumMax - i;
        Poly::template evaluateIntegratedJacobi<d>(jMax, 2*i, c, t, partials);
        offset_[i] = n;
        for (unsigned int j = 1; j <= jMax; ++j)
          I_[n++] = constT ? lobattoJetFromPartials<d,true>(partials[j], gc, gt)
                           : lobattoJetFromPartials<d>(partials[j], gc, gt);
      }
    }

    //! Maximal number of triangle bubbles, see \ref faceIndex
    static constexpr std::size_t maxFaces = (pMax+1)*(pMax+2)/2;

    //! The triangle bubble `F_ij = E_i I_j^{2i}`
    Jet face (unsigned int i, unsigned int j) const
    {
      return E_[i] * I_[faceIndex(i, j)];
    }

    //! A distinct index `< maxFaces` of the pair `(i,j)`
    std::size_t faceIndex (unsigned int i, unsigned int j) const
    {
      return offset_[i] + j - 1;
    }

  private:
    std::array<Jet, pMax+1> E_;                       // E_[i]
    std::array<Jet, maxFaces> I_;                     // I_[offset_[i] + (j-1)]
    std::array<std::size_t, pMax+1> offset_;
  };


  /**
   * \brief Evaluation of the Lobatto shape functions on the reference simplex
   *
   * Uses the ordered vertices of each entity directly, see \ref LobattoLocalBasis.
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

    // The simplex kernel reads the ordered vertices directly and caches nothing.
    void update (const Data&, const Vertices&) {}

    // Each edge uses one kernel sweep in its oriented barycentric difference.
    // Face and cell functions use the integrated Jacobi factors E_i, I_j and I_k.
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

      std::array<std::array<R,d+1>, Poly::maxKernelOrder+1> edgeKernel;
      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        if (!((entityMask >> e) & 1u))
          continue;
        const auto& entity = data.entities[e];
        const auto& V = vertices[e];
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

        const R difference = lambda[V[1]] - lambda[V[0]];
        auto gradDifference = gradLambda[V[1]];
        gradDifference -= gradLambda[V[0]];
        Poly::template evaluateKernel<d>(entity.order[0] - 2, difference, edgeKernel);
        for (auto f : entity.functionIndices()) {
          const int r = data.multiIndices[f][0] - 2;
          sink(f, lobattoMultiply<d>(blend, edgeKernel[r], gradDifference));
        }
      }
    }

  private:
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
      const unsigned int p = entity.order[0];

      // E_i(a,b) and I_j^{2i}(c,t) with t = a+b+c, for i+j <= p (face) or i+j <= p-1 (interior).
      // t is the constant 1 in the interior of a triangle (but not in a tetrahedron).
      LobattoTriangleFactors<R,dim,d> triangle;
      triangle.compute(m == 2 ? p : p-1, lambda[V[0]], lambda[V[1]], lambda[V[2]],
                       gradLambda[V[0]], gradLambda[V[1]], gradLambda[V[2]], m == dim && dim == 2);

      if (m == 2) {
        for (auto f : entity.functionIndices()) {
          const auto& mi = data.multiIndices[f];
          const unsigned int i = mi[0] + 1, j = mi[1];
          sink(f, triangle.face(i, j));
        }
        return;
      }

      // I_k^{2(i+j)}(d,t3) with t3 = a+b+c+d, which is the constant 1 in the interior of
      // a tetrahedron (only its value is used, without division)
      assert(m == 3 && dim == 3);
      std::array<Partials, pMax+1> partials;
      std::array<Jet<d>, (pMax+1)*(pMax+2)/2> I3;     // I3[offset3[i+j]+(k-1)]
      std::array<std::size_t, pMax+1> offset3;
      const R dd = lambda[V[3]];
      const auto& gd = gradLambda[V[3]];
      const R t3 = lambda[V[0]] + lambda[V[1]] + lambda[V[2]] + dd;
      std::size_t n = 0;
      for (unsigned int ij = 3; ij + 1 <= p; ++ij) {
        const unsigned int kMax = p - ij;
        Poly::template evaluateIntegratedJacobi<d>(kMax, 2*ij, dd, t3, partials);
        offset3[ij] = n;
        for (unsigned int k = 1; k <= kMax; ++k)
          I3[n++] = lobattoJetFromPartials<d,true>(partials[k], gd, gd);
      }

      for (auto f : entity.functionIndices()) {
        const auto& mi = data.multiIndices[f];
        const unsigned int i = mi[0] + 1, j = mi[1], k = mi[2];
        sink(f, triangle.face(i, j) * I3[offset3[i+j] + k - 1]);
      }
    }
  };

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_SIMPLEXKERNEL_HH
