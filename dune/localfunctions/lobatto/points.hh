// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_POINTS_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_POINTS_HH

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <vector>

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>

#include <dune/geometry/referenceelements.hh>
#include <dune/geometry/type.hh>

#include <dune/localfunctions/lobatto/lobatto1d.hh>
#include <dune/localfunctions/lobatto/orientation.hh>
#include <dune/localfunctions/lobatto/shapedata.hh>

namespace Dune {

  /**
   * \brief The `p+1` Gauss-Lobatto points on `[0,1]`, sorted increasingly
   *
   * The points are the end points `0` and `1` and the `p-1` roots of `P_p'(2y-1)`, the
   * derivative of the Legendre polynomial of degree `p`. These are the interior zeros of
   * the Lobatto function `l_{p+1}(y) = y (1-y) phi_{p-1}(2y-1)`, see \ref LobattoPolynomials,
   * since `phi_{p-1}` is proportional to `P_{p-1}^{(1,1)}` and to `P_p'`.
   * The end points are exact, and the points are symmetric: `y_{p-k}` is `1 - y_k` rounded
   * in `R` for `k < p/2`, and `y_{p/2} = 1/2` for even `p`.
   *
   * The interior points are the roots of the Jacobi polynomial `P_{p-1}^{(1,1)}`, computed
   * by Newton's method in the number type `R` from the Chebyshev-Gauss-Lobatto points
   * `-cos(pi k/p)`. Tested for `p <= 64` with `float`, `double` and `long double`.
   *
   * \tparam R  Number type, see \ref Impl::LobattoPolynomials for the requirements;
   *            additionally `cos` and `abs` must be available
   * \param  p  Polynomial order, `p >= 1`
   */
  template<class R>
  std::vector<R> gaussLobattoPoints (unsigned int p)
  {
    if (p < 1)
      DUNE_THROW(RangeError, "Gauss-Lobatto points need an order p >= 1");
    using std::abs;
    using std::cos;
    using Poly = Impl::LobattoPolynomials<R>;

    std::vector<R> y(p+1);
    y[0] = R(0);
    y[p] = R(1);
    std::vector<std::array<R,2>> jacobi(p);
    const R eps = std::numeric_limits<R>::epsilon();
    for (unsigned int k = 1; 2*k < p; ++k) {
      // the root in (-1,0); the root in (0,1) follows by symmetry
      R s = -cos(R(std::numbers::pi_v<long double>) * R(k) / R(p));
      for (int iteration = 0, converged = 0; iteration < 100 && converged < 2; ++iteration) {
        Poly::template evaluateJacobi<1>(p-1, 1, 1, s, jacobi);
        const R delta = jacobi[p-1][0] / jacobi[p-1][1];
        s -= delta;
        if (abs(delta) <= 4 * eps)
          ++converged;  // one more step after convergence
      }
      y[k] = (R(1) + s) / R(2);
      y[p-k] = R(1) - y[k];
    }
    if (p % 2 == 0)
      y[p/2] = R(1) / R(2);
    return y;
  }

  namespace Impl {

    /**
     * \brief The sample points of the interior shape functions of a reference entity
     *
     * The points are given in the coordinates of the reference element of `type`, for the
     * orders `orders[k]` in its free directions (see \ref LobattoShapeData). Their number
     * equals the number of interior shape functions, and they are unisolvent for them:
     *
     * - line, quadrilateral, hexahedron: the tensor product of the interior Gauss-Lobatto
     *   points of the order `orders[k]` in direction `k`, with the first direction
     *   varying fastest,
     * - triangle, tetrahedron: the interior points of the barycentric lattice of the order
     *   `p = orders[0]`, i.e., `x_k = a_k/p` with integers `a_k >= 1` and
     *   `a_1 + ... + a_m <= p-1`, with the first index varying fastest,
     * - prism: the tensor product of the triangle points of the order `orders[0]` and
     *   the interior Gauss-Lobatto points of the order `orders[2]` in the vertical direction,
     *   with the triangle points varying fastest.
     *
     * The vertices of a uniform cube element together with these points of all its edges,
     * faces and the interior form the full Gauss-Lobatto tensor grid.
     */
    template<class D>
    std::vector<std::array<D,3>> lobattoInteriorPoints (GeometryType type, const std::array<unsigned int,3>& orders)
    {
      const int m = type.dim();
      std::vector<std::array<D,3>> points;

      // interior Gauss-Lobatto points of the order p
      auto interiorGL = [](unsigned int p) {
        std::vector<D> y = gaussLobattoPoints<D>(p);
        return std::vector<D>(y.begin()+1, y.end()-1);
      };

      // interior lattice points of the order p on the m-simplex
      auto lattice = [](int m, unsigned int p) {
        std::vector<std::array<D,3>> result;
        if (int(p) <= m)
          return result;
        std::array<unsigned int,3> a{1,1,1};
        while (true) {
          result.push_back({D(a[0])/D(p), m > 1 ? D(a[1])/D(p) : D(0), m > 2 ? D(a[2])/D(p) : D(0)});
          int k = 0;
          for (; k < m; ++k) {
            ++a[k];
            unsigned int sum = 0;
            for (int j = 0; j < m; ++j)
              sum += a[j];
            if (sum <= p-1)
              break;
            a[k] = 1;
          }
          if (k == m)
            break;
        }
        return result;
      };

      if (m == 0)
        points.push_back({D(0), D(0), D(0)});
      else if (type.isCube()) {
        std::array<std::vector<D>,3> y;
        for (int k = 0; k < m; ++k) {
          if (orders[k] < 2)
            return points;
          y[k] = interiorGL(orders[k]);
        }
        std::array<std::size_t,3> i{0,0,0};
        while (true) {
          std::array<D,3> x{};
          for (int k = 0; k < m; ++k)
            x[k] = y[k][i[k]];
          points.push_back(x);
          int k = 0;
          for (; k < m; ++k) {
            if (++i[k] < y[k].size())
              break;
            i[k] = 0;
          }
          if (k == m)
            break;
        }
      }
      else if (type.isSimplex())
        points = lattice(m, orders[0]);
      else if (type.isPrism()) {
        if (orders[2] < 2)
          return points;
        const auto triangle = lattice(2, orders[0]);
        for (D z : interiorGL(orders[2]))
          for (const auto& t : triangle)
            points.push_back({t[0], t[1], z});
      }
      else
        DUNE_THROW(NotImplemented, "Lobatto sample points on " << type);
      return points;
    }

    /**
     * \brief The sample points of a Lobatto basis in the coordinates of its reference element
     *
     * Entry `j` belongs to the same sub-entity as the shape function `j`, so the points are
     * grouped by sub-entity in the order of the local keys. A vertex has its position as
     * sample point. The points of an edge, face, or the interior are the points of
     * \ref lobattoInteriorPoints, mapped by the globally ordered vertices of the
     * sub-entity, as the shape functions. Hence, elements sharing a sub-entity have the
     * same sample points on it, in the same order.
     */
    template<class D, class Basis>
    std::vector<FieldVector<D,Basis::Traits::dimDomain>> lobattoInterpolationPoints (const Basis& basis)
    {
      constexpr int dim = Basis::Traits::dimDomain;
      const auto& data = basis.data();
      const auto& ref = referenceElement<D,dim>(data.type());
      std::vector<FieldVector<D,dim>> points(data.size());
      for (std::size_t e = 0; e < data.entities.size(); ++e) {
        const auto& entity = data.entities[e];
        const auto& vertices = basis.entityVertices(e);
        if (entity.dim == 0) {
          points[entity.offset] = ref.position(vertices[0], dim);
          continue;
        }
        const LobattoEntityEmbedding<D,dim> embedding(ref, entity, vertices);
        const auto local = lobattoInteriorPoints<D>(entity.type, {entity.order[0], entity.order[1], entity.order[2]});
        assert(local.size() == entity.size);
        for (std::size_t q = 0; q < local.size(); ++q)
          points[entity.offset + q] = embedding.global(local[q]);
      }
      return points;
    }

  } // end namespace Impl
} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_POINTS_HH
