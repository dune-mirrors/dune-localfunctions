// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#include <config.h>

#include <algorithm>
#include <array>
#include <barrier>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <unordered_set>
#include <numeric>
#include <string>
#include <thread>
#include <vector>

#include <dune/common/classname.hh>
#include <dune/common/dynmatrix.hh>
#include <dune/common/dynvector.hh>
#include <dune/common/indices.hh>
#include <dune/common/test/testsuite.hh>

#include <dune/geometry/quadraturerules.hh>
#include <dune/geometry/referenceelements.hh>

#include <dune/localfunctions/common/faceorientations.hh>
#include <dune/localfunctions/lobatto.hh>
#include <dune/localfunctions/test/test-localfe.hh>

using namespace Dune;

template<class T>
bool almostEqual (T x, T y, T tol = 1e-10)
{
  using std::abs;
  return abs(x - y) <= tol * std::max(T(1), abs(x) + abs(y));
}

// All permutations of 0,...,n-1, or every `stride`th permutation
std::vector<std::vector<int>> permutations (int n, int stride = 1)
{
  std::vector<std::vector<int>> result;
  std::vector<int> p(n);
  std::iota(p.begin(), p.end(), 0);
  int count = 0;
  do {
    if (count++ % stride == 0)
      result.push_back(p);
  } while (std::next_permutation(p.begin(), p.end()));
  return result;
}

std::string shapeName (GeometryType type)
{
  if (type.isPrism())
    return "prism";
  return std::string(type.isCube() ? "cube" : "simplex") + std::to_string(type.dim()) + "d";
}

template<int dim>
Experimental::FaceOrientations<dim> orientationsFromIds (GeometryType type, const std::vector<int>& ids)
{
  return Experimental::FaceOrientations<dim>(type, ids, Indices::_1);
}


// Independent reference values of the Legendre polynomials and their first three
// derivatives, computed in long double by the classical recurrences
struct LegendreReference
{
  std::vector<long double> P, dP, d2P, d3P;

  LegendreReference (unsigned int nMax, long double s)
    : P(nMax+1), dP(nMax+1), d2P(nMax+1), d3P(nMax+1)
  {
    P[0] = 1; dP[0] = d2P[0] = d3P[0] = 0;
    if (nMax >= 1) { P[1] = s; dP[1] = 1; d2P[1] = d3P[1] = 0; }
    for (unsigned int n = 1; n < nMax; ++n) {
      P[n+1] = ((2*n+1)*s*P[n] - n*P[n-1]) / (n+1);
      dP[n+1] = dP[n-1] + (2*n+1)*P[n];
      d2P[n+1] = d2P[n-1] + (2*n+1)*dP[n];
      d3P[n+1] = d3P[n-1] + (2*n+1)*d2P[n];
    }
  }
};

long double binomialReference (int n, int k)
{
  long double r = 1;
  for (int i = 1; i <= k; ++i)
    r = r * (n-k+i) / i;
  return r;
}

// |x - ref| <= factor * eps * scale with the machine precision eps of R
template<class R>
bool closeTo (R x, long double ref, long double scale, long double factor)
{
  using std::abs;
  const long double eps = std::numeric_limits<R>::epsilon();
  return abs((long double)(x) - ref) <= factor * eps * scale;
}

// Test the Jacobi recurrences
template<class R>
void testJacobi (TestSuite& testSuite)
{
  using Poly = Impl::LobattoPolynomials<R>;
  TestSuite t(std::string("jacobi<") + Dune::className<R>() + ">");

  const unsigned int nMax = 20;
  const std::vector<std::array<int,2>> parameters{{0,0}, {1,1}, {2,2}, {1,0}, {0,1}, {3,1}, {7,1}, {12,1}};
  std::vector<std::array<R,3>> P(nMax+1), Q(nMax);
  std::vector<R> J(nMax+1);

  for (auto [a,b] : parameters) {
    // end point values and the leading coefficient
    Poly::template evaluateJacobi<0>(nMax, a, b, R(1), P);
    for (unsigned int n = 0; n <= nMax; ++n)
      t.check(closeTo(P[n][0], binomialReference(n+a,n), binomialReference(n+a,n), 8*(n+1)), "P_n(1)") << "a=" << a << " b=" << b << " n=" << n;
    Poly::template evaluateJacobi<0>(nMax, a, b, R(-1), P);
    for (unsigned int n = 0; n <= nMax; ++n)
      t.check(closeTo(P[n][0], (n%2 ? -1 : 1)*binomialReference(n+b,n), binomialReference(n+b,n), 8*(n+1)), "P_n(-1)") << "a=" << a << " b=" << b << " n=" << n << ": " << P[n][0] << " vs " << (n%2 ? -1 : 1)*binomialReference(n+b,n);
    Poly::evaluateScaledJacobi(nMax, a, b, R(1), R(0), J);
    for (unsigned int n = 0; n <= nMax; ++n) {
      const long double lead = binomialReference(2*n+a+b,n) / std::pow(2.0L,n);
      t.check(closeTo(J[n], lead, lead, 8*(n+1)), "J_n(1,0) leading coefficient") << "a=" << a << " b=" << b << " n=" << n;
    }

    for (R s : {R(-1), R(-0.9), R(-0.3), R(0), R(0.1), R(0.77), R(1)}) {
      // derivatives: d/ds P_n^{(a,b)} = (n+a+b+1)/2 P_{n-1}^{(a+1,b+1)}
      Poly::template evaluateJacobi<2>(nMax, a, b, s, P);
      Poly::template evaluateJacobi<1>(nMax-1, a+1, b+1, s, Q);
      for (unsigned int n = 1; n <= nMax; ++n) {
        const long double c = (n+a+b+1)/2.0L;
        const long double scale = c * binomialReference(n-1+std::max(a,b)+1, n-1);
        t.check(closeTo(P[n][1], c*Q[n-1][0], scale, 16*(n+1)), "P_n'") << "a=" << a << " b=" << b << " n=" << n << " s=" << s;
        t.check(closeTo(P[n][2], c*Q[n-1][1], scale*n*(n+a+b+2), 16*(n+1)), "P_n''") << "a=" << a << " b=" << b << " n=" << n << " s=" << s;
      }

      // homogeneity of the scaled polynomials
      for (R tt : {R(1), R(0.5), R(0.125)}) {
        Poly::evaluateScaledJacobi(nMax, a, b, R(s*tt), tt, J);
        long double tn = 1;
        for (unsigned int n = 0; n <= nMax; ++n, tn *= tt) {
          const long double scale = tn * binomialReference(n+std::max(a,b),n);
          t.check(closeTo(J[n], tn*(long double)(P[n][0]), scale, 16*(n+1)), "J_n(st,t) = t^n P_n(s)") << "a=" << a << " b=" << b << " n=" << n << " s=" << s << " t=" << tt;
        }
      }
    }
  }

  testSuite.subTest(t);
}

// Test the partial derivatives of the scaled Jacobi polynomials J_n(s,t) = t^n P_n(s/t)
// against the derivatives of P_n
template<class R>
void testScaledJacobiPartials (TestSuite& testSuite)
{
  using Poly = Impl::LobattoPolynomials<R>;
  using PolyRef = Impl::LobattoPolynomials<long double>;
  TestSuite t(std::string("scaled jacobi partials<") + Dune::className<R>() + ">");

  const unsigned int nMax = 20;
  std::vector<typename Poly::template Partials<2>> J(nMax+1);
  std::vector<std::array<long double,3>> P(nMax+1);

  for (auto [a,b] : std::vector<std::array<int,2>>{{0,0}, {1,1}, {3,1}, {12,1}}) {
    for (long double tt : {1.0L, 0.5L}) {
      for (long double sigma : {-1.0L, -0.6L, 0.0L, 0.3L, 1.0L}) {
        const long double s = sigma*tt;
        Poly::template evaluateScaledJacobiPartials<2>(nMax, a, b, R(s), R(tt), J);
        PolyRef::template evaluateJacobi<2>(nMax, a, b, sigma, P);
        for (unsigned int n = 0; n <= nMax; ++n) {
          // J = t^n P, J_s = t^{n-1} P', J_t = n t^{n-1} P - s t^{n-2} P', ...
          auto tp = [&](int k) { return std::pow(tt, (long double)(int(n)-k)); };
          const std::array<long double,6> ref{
            tp(0)*P[n][0],
            tp(1)*P[n][1],
            n*tp(1)*P[n][0] - s*tp(2)*P[n][1],
            tp(2)*P[n][2],
            (n-1.0L)*tp(2)*P[n][1] - s*tp(3)*P[n][2],
            n*(n-1.0L)*tp(2)*P[n][0] - 2*(n-1.0L)*s*tp(3)*P[n][1] + s*s*tp(4)*P[n][2]
          };
          const long double scale = binomialReference(n+std::max(a,b),n) * std::pow(tt,-4.0L);
          const long double nab = n*(n+a+b+1.0L);
          const std::array<long double,6> derivativeScale{1, nab, nab, nab*nab, nab*nab, nab*nab};
          for (int k = 0; k < 6; ++k)
            t.check(closeTo(J[n][k], ref[k], scale*derivativeScale[k], 64*(n+1)), "partial")
              << "a=" << a << " b=" << b << " n=" << n << " s=" << s << " t=" << tt << " k=" << k
              << ": " << J[n][k] << " vs " << ref[k];
        }
      }
    }
  }

  testSuite.subTest(t);
}


// Test the homogenized Lobatto functions E_i(a,b) and the scaled integrated Jacobi
// polynomials I_j^alpha(x,t) used by the simplex bubbles
template<class R>
void testSimplexFactors (TestSuite& testSuite)
{
  using Poly = Impl::LobattoPolynomials<R>;
  using PolyRef = Impl::LobattoPolynomials<long double>;
  TestSuite t(std::string("simplex bubble factors<") + Dune::className<R>() + ">");

  const unsigned int nMax = Poly::maxOrder;
  std::vector<typename Poly::template Partials<2>> F(nMax+1), G(nMax+1);
  std::vector<typename Poly::template Partials<0>> F0(nMax+1);

  // Euler relations of a homogeneous polynomial f of degree n in (u,w)
  auto checkEuler = [&](const auto& f, unsigned int n, long double u, long double w, long double scale,
                        const std::string& name) {
    const long double factor = 64*(n+1);
    t.check(closeTo(R(u*f[1] + w*f[2]), n*(long double)(f[0]), scale, factor), name + ": Euler")
      << "n=" << n << " u=" << u << " w=" << w;
    t.check(closeTo(R(u*f[3] + w*f[4]), (n-1.0L)*f[1], scale*n, factor), name + ": Euler (u)")
      << "n=" << n << " u=" << u << " w=" << w;
    t.check(closeTo(R(u*f[4] + w*f[5]), (n-1.0L)*f[2], scale*n, factor), name + ": Euler (w)")
      << "n=" << n << " u=" << u << " w=" << w;
  };

  // E_i(1-y,y) = l_i(y) and the derivatives along the edge
  for (long double y : {0.0L, 1e-6L, 0.1L, 0.5L, 0.73L, 1.0L-1e-9L, 1.0L}) {
    const LegendreReference L(nMax, 2*y-1);
    for (long double sum : {1.0L, 0.6L, 0.05L}) {
      const long double a = (1-y)*sum, b = y*sum;
      Poly::template evaluateScaledLobatto<2>(nMax, R(a), R(b), F);
      Poly::template evaluateScaledLobatto<0>(nMax, R(a), R(b), F0);
      for (unsigned int i = 2; i <= nMax; ++i) {
        const long double c = std::sqrt(2.0L*(2*i-1));
        const long double si = std::pow(sum, (long double)(i));
        const long double ref[3] = {(L.P[i] - L.P[i-2]) / c, c*L.P[i-1], 2*c*L.dP[i-1]};
        const long double scale = 4*si;
        t.check(closeTo(F[i][0], si*ref[0], scale, 16*(i+1)), "E_i = l_i") << "i=" << i << " y=" << y << " sum=" << sum;
        t.check(F[i][0] == F0[i][0], "E_i with d=0 and d=2 differ") << "i=" << i << " y=" << y;
        t.check(closeTo(R(F[i][2] - F[i][1]), si/sum*ref[1], scale/sum*c*c, 16*(i+1)), "d/dy E_i = l_i'")
          << "i=" << i << " y=" << y << " sum=" << sum;
        t.check(closeTo(R(F[i][3] - 2*F[i][4] + F[i][5]), si/(sum*sum)*ref[2], scale/(sum*sum)*c*c*i*i, 16*(i+1)), "d2/dy2 E_i = l_i''")
          << "i=" << i << " y=" << y << " sum=" << sum;
        checkEuler(F[i], i, a, b, scale*c*c*i, "E_i");
      }
    }
  }

  // I_j^alpha: d/dx I_j^alpha(x,t) = t^{j-1} P_{j-1}^{(alpha,0)}(2x/t-1), the value is the integral
  // of this derivative, and I_j^alpha is homogeneous of degree j
  std::vector<std::array<long double,2>> P(nMax+1);
  for (int alpha : {1, 2, 4, 9, 2*int(nMax)-2}) {
    for (long double tt : {1.0L, 0.7L, 0.1L}) {
      for (long double xi : {0.0L, 1e-7L, 0.2L, 0.5L, 0.9L, 1.0L}) {
        const long double x = xi*tt;
        Poly::template evaluateIntegratedJacobi<2>(nMax, alpha, R(x), R(tt), F);
        Poly::template evaluateIntegratedJacobi<0>(nMax, alpha, R(x), R(tt), F0);
        PolyRef::template evaluateJacobi<1>(nMax-1, alpha, 0, 2*xi-1, P);

        // value by Gauss quadrature of the derivative
        std::vector<long double> integral(nMax+1, 0.0L);
        for (const auto& qp : QuadratureRules<double,1>::rule(GeometryTypes::line, 2*nMax)) {
          std::vector<std::array<long double,2>> Pq(nMax+1);
          PolyRef::template evaluateJacobi<0>(nMax-1, alpha, 0, 2*xi*qp.position()[0]-1, Pq);
          for (unsigned int j = 1; j <= nMax; ++j)
            integral[j] += qp.weight() * x * std::pow(tt, (long double)(j-1)) * Pq[j-1][0];
        }

        for (unsigned int j = 1; j <= nMax; ++j) {
          const long double tj = std::pow(tt, (long double)(j));
          const long double scale = tj * binomialReference(j-1+alpha, j-1);
          const long double factor = 64*(j+1);
          t.check(F[j][0] == F0[j][0], "I_j with d=0 and d=2 differ") << "j=" << j;
          t.check(closeTo(F[j][1], tj/tt*P[j-1][0], scale/tt, factor), "d/dx I_j")
            << "alpha=" << alpha << " j=" << j << " x=" << x << " t=" << tt << ": " << F[j][1] << " vs " << tj/tt*P[j-1][0];
          t.check(closeTo(F[j][3], 2*tj/(tt*tt)*P[j-1][1], scale/(tt*tt)*j*(j+alpha), factor), "d2/dx2 I_j")
            << "alpha=" << alpha << " j=" << j << " x=" << x << " t=" << tt;
          // the quadrature points are double precision
          t.check(std::abs((long double)(F[j][0]) - integral[j]) <= 64*(j+1)*scale
                    * std::max<long double>(std::numeric_limits<R>::epsilon(), 1e-15L), "I_j = integral")
            << "alpha=" << alpha << " j=" << j << " x=" << x << " t=" << tt << ": " << F[j][0] << " vs " << integral[j];
          checkEuler(F[j], j, x, tt, scale/tt*j*(j+alpha), "I_j");
        }
      }
    }

    // t = 0 is admissible
    Poly::template evaluateIntegratedJacobi<2>(nMax, alpha, R(0.3), R(0), F);
    Poly::template evaluateIntegratedJacobi<2>(nMax, alpha, R(0.6), R(0), G);
    for (unsigned int j = 1; j <= nMax; ++j) {
      using std::isfinite;
      t.check(isfinite(F[j][0]) && isfinite(F[j][1]) && isfinite(F[j][5]), "I_j(x,0) finite");
      const long double scale = binomialReference(2*j-2+alpha, j-1);
      t.check(closeTo(G[j][0], std::pow(2.0L,(long double)(j))*F[j][0], scale, 64*(j+1)), "I_j(2x,0) = 2^j I_j(x,0)") << "j=" << j;
    }
  }

  testSuite.subTest(t);
}


// Test the 1d Lobatto and kernel functions against independent reference formulas
template<class R>
void testLobatto1d (TestSuite& testSuite)
{
  using Poly = Impl::LobattoPolynomials<R>;
  TestSuite t(std::string("lobatto1d<") + Dune::className<R>() + ">");

  const unsigned int pMax = 30;   // beyond the order supported by the local bases
  std::vector<std::array<R,3>> l(pMax+1), lr(pMax+1), phi(pMax-1);

  // evaluation points: end points, points close to the end points and to the center,
  // and the zeros (Gauss-Lobatto) and stationary points (Gauss) of l_k
  std::vector<long double> points{0, 1, 0.5L, 1e-9L, 1-1e-9L, 1e-4L, 1-1e-4L, 0.5L+1e-7L, 0.1L, 0.3L, 0.71L};
  for (int n = 2; n <= 16; ++n) {
    for (auto qt : {QuadratureType::GaussLobatto, QuadratureType::GaussLegendre}) {
      const auto& rule = QuadratureRules<double,1>::rule(GeometryTypes::line, 2*n-3, qt);
      for (const auto& qp : rule)
        points.push_back(qp.position()[0]);
    }
  }

  // accuracy of the points themselves (double) limits the precision near zeros
  using std::sqrt;
  const long double epsPoint = std::max<long double>(std::numeric_limits<R>::epsilon(), std::numeric_limits<double>::epsilon());
  const long double pointFactor = epsPoint / std::numeric_limits<R>::epsilon();

  for (long double y : points) {
    const R yR = R(y);
    const long double yy = (long double)(yR);
    const long double s = 2*yy - 1;
    LegendreReference ref(pMax, s);

    Poly::template evaluate<2>(pMax, yR, l);
    Poly::template evaluate<2>(pMax, R(1) - yR, lr);
    Poly::template evaluateKernel<2>(pMax-2, R(s), phi);

    // vertex functions
    t.check(l[0][0] == R(1) - yR && l[0][1] == R(-1) && l[0][2] == R(0), "l_0");
    t.check(l[1][0] == yR && l[1][1] == R(1) && l[1][2] == R(0), "l_1");

    for (unsigned int k = 2; k <= pMax; ++k) {
      const long double c = sqrt(2.0L*(2*k-1));
      const long double f = 16*k*pointFactor;

      // l_k = (P_k - P_{k-2}) / c,  l_k' = c P_{k-1},  l_k'' = 2c P_{k-1}'
      t.check(closeTo(l[k][0], (ref.P[k] - ref.P[k-2]) / c, 1, f), "l_k") << "k=" << k << " y=" << y << ": " << l[k][0] << " vs " << (ref.P[k] - ref.P[k-2]) / c;
      t.check(closeTo(l[k][1], c*ref.P[k-1], c, f), "l_k'") << "k=" << k << " y=" << y << ": " << l[k][1] << " vs " << c*ref.P[k-1];
      t.check(closeTo(l[k][2], 2*c*ref.dP[k-1], c*k*k, f), "l_k''") << "k=" << k << " y=" << y << ": " << l[k][2] << " vs " << 2*c*ref.dP[k-1];

      // reflection: l_k^{(j)}(1-y) = (-1)^{k+j} l_k^{(j)}(y)
      for (int j = 0; j <= 2; ++j) {
        const R sign = (k+j) % 2 ? R(-1) : R(1);
        const long double scale = j == 0 ? 1 : (j == 1 ? c : c*k*k);
        t.check(closeTo(lr[k][j], (long double)(sign*l[k][j]), scale, 2*f), "l_k reflection") << "k=" << k << " j=" << j << " y=" << y;
      }

      // kernel phi_{k-2} = -2c P_{k-1}' / ((k-1)k) and its derivatives w.r.t. s
      const unsigned int r = k-2;
      const long double cr = -2*c / ((r+1)*(r+2));
      const long double scale = c;
      t.check(closeTo(phi[r][0], cr*ref.dP[r+1], scale, f), "phi_r") << "r=" << r << " s=" << s << ": " << phi[r][0] << " vs " << cr*ref.dP[r+1];
      t.check(closeTo(phi[r][1], cr*ref.d2P[r+1], scale*k*k, f), "phi_r'") << "r=" << r << " s=" << s;
      t.check(closeTo(phi[r][2], cr*ref.d3P[r+1], scale*k*k*k*k, f), "phi_r''") << "r=" << r << " s=" << s;

      // product rule l_k = w phi_{k-2}(2y-1) with w = y(1-y)
      const long double w = yy*(1-yy);
      const long double dl = (1-2*yy)*phi[r][0] + 2*w*phi[r][1];
      const long double d2l = -2*phi[r][0] + 4*(1-2*yy)*phi[r][1] + 4*w*phi[r][2];
      t.check(closeTo(l[k][1], dl, c, 4*f), "l_k' by product rule") << "k=" << k << " y=" << y;
      t.check(closeTo(l[k][2], d2l, c*k*k, 4*f), "l_k'' by product rule") << "k=" << k << " y=" << y;
    }
  }

  // exact zeros and derivatives at the end points
  Poly::template evaluate<2>(pMax, R(0), l);
  Poly::template evaluate<2>(pMax, R(1), lr);
  for (unsigned int k = 2; k <= pMax; ++k) {
    const long double c = sqrt(2.0L*(2*k-1));
    t.check(l[k][0] == R(0) && lr[k][0] == R(0), "l_k(0) == l_k(1) == 0") << "k=" << k;
    t.check(closeTo(lr[k][1], c, c, 4*k), "l_k'(1)") << "k=" << k;
    t.check(closeTo(l[k][1], (k%2 ? c : -c), c, 4*k), "l_k'(0)") << "k=" << k;
    t.check(closeTo(lr[k][2], c*(k-1)*k, c*k*k, 8*k), "l_k''(1)") << "k=" << k;
    t.check(closeTo(l[k][2], (k%2 ? -1 : 1)*c*(k-1)*k, c*k*k, 8*k), "l_k''(0)") << "k=" << k;
  }

  // small maximal indices
  std::vector<std::array<R,2>> l1(2, {R(-7),R(-7)});
  Poly::template evaluate<1>(0, R(0.25), l1);
  t.check(l1[0][0] == R(0.75) && l1[0][1] == R(-1) && l1[1][0] == R(-7), "evaluate p=0");
  Poly::template evaluate<1>(1, R(0.25), l1);
  t.check(l1[1][0] == R(0.25) && l1[1][1] == R(1), "evaluate p=1");

  testSuite.subTest(t);
}

// Reference values computed with sympy (from the monomial representation)
void testLobatto1dValues (TestSuite& testSuite)
{
  using Poly = Impl::LobattoPolynomials<double>;
  TestSuite t("lobatto1d values");

  auto phi01 = [](unsigned int k, double y) {
    std::vector<std::array<double,1>> phi(k+1);
    Poly::evaluateKernel<0>(k, 2*y-1, phi);
    return phi[k][0];
  };
  t.check(almostEqual(phi01(2,0.25), -0.233853586673371, 1e-12), "phi_2(0.25)");
  t.check(almostEqual(phi01(2,0.5),   0.935414346693485, 1e-12), "phi_2(0.5)");
  t.check(almostEqual(phi01(3,0.25), -0.662912607362388, 1e-12), "phi_3(0.25)");
  t.check(almostEqual(phi01(4,0.25),  0.696233589348790, 1e-12), "phi_4(0.25)");
  t.check(almostEqual(phi01(4,0.5),  -0.586301969977929, 1e-12), "phi_4(0.5)");
  t.check(almostEqual(phi01(5,0.25), -0.139426314824803, 1e-12), "phi_5(0.25)");
  t.check(almostEqual(phi01(6,0.25), -0.386454636520979, 1e-12), "phi_6(0.25)");
  t.check(almostEqual(phi01(6,0.5),   0.427908248050911, 1e-12), "phi_6(0.5)");

  auto l = [](unsigned int k, double y) {
    std::vector<std::array<double,3>> l(k+1);
    Poly::evaluate<2>(k, y, l);
    return l[k];
  };
  t.check(almostEqual(l(2,0.25)[0], -0.459279326771846, 1e-12), "l_2(0.25)");
  t.check(almostEqual(l(2,0.5)[0],  -0.612372435695794, 1e-12), "l_2(0.5)");
  t.check(almostEqual(l(3,0.25)[0],  0.296463530640786, 1e-12), "l_3(0.25)");
  t.check(almostEqual(l(4,0.25)[0], -0.0438475475012571,1e-12), "l_4(0.25)");
  t.check(almostEqual(l(4,0.5)[0],   0.233853586673371, 1e-12), "l_4(0.5)");
  t.check(almostEqual(l(5,0.25)[0], -0.124296113880448, 1e-12), "l_5(0.25)");
  t.check(almostEqual(l(6,0.25)[0],  0.130543798002898, 1e-12), "l_6(0.25)");
  t.check(almostEqual(l(6,0.5)[0],  -0.146575492494482, 1e-12), "l_6(0.5)");
  t.check(almostEqual(l(2,0.25)[1], -1.22474487139159,  1e-12), "dl_2(0.25)");
  t.check(almostEqual(l(3,0.25)[1], -0.395284707521047, 1e-12), "dl_3(0.25)");
  t.check(almostEqual(l(3,0.5)[1],  -1.58113883008419,  1e-12), "dl_3(0.5)");
  t.check(almostEqual(l(4,0.25)[1],  1.63697510671360,  1e-12), "dl_4(0.25)");
  t.check(almostEqual(l(5,0.25)[1], -1.22638832362042,  1e-12), "dl_5(0.25)");
  t.check(almostEqual(l(5,0.5)[1],   1.59099025766973,  1e-12), "dl_5(0.5)");
  t.check(almostEqual(l(6,0.25)[1], -0.421404540921636, 1e-12), "dl_6(0.25)");
  t.check(almostEqual(l(2,0.25)[2],  4.89897948556636,  1e-12), "d2l_2(0.25)");
  t.check(almostEqual(l(3,0.25)[2], -9.48683298050514,  1e-12), "d2l_3(0.25)");
  t.check(almostEqual(l(4,0.25)[2],  2.80624304008046,  1e-12), "d2l_4(0.25)");
  t.check(almostEqual(l(5,0.25)[2], 13.2582521472478,   1e-12), "d2l_5(0.25)");
  t.check(almostEqual(l(6,0.25)[2],-20.8870076804637,   1e-12), "d2l_6(0.25)");

  testSuite.subTest(t);
}


// Run the generic local finite element tests for several orders and orientations
template<class LFE>
void testLocalFE (TestSuite& testSuite, unsigned int maxOrder, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t(std::string("testFE ") + shapeName(type));

  for (unsigned int p = 1; p <= maxOrder; ++p) {
    for (const auto& ids : permutations(nVertices, stride)) {
      LFE fe(p, orientationsFromIds<dim>(type, ids));
      t.check(testFE(fe, DisableNone, 2), "p=" + std::to_string(p));
    }
  }

  // different orders on the sub-entities
  if constexpr(dim > 1) {
    for (unsigned int p = 1; p <= std::min(maxOrder,4u); ++p) {
      LobattoOrders<dim> orders(p);
      const auto& re = referenceElement<double,dim>(type);
      for (int c = 1; c < dim; ++c)
        for (int i = 0; i < re.size(c); ++i)
          orders.set(i, c, 1 + (i + c + p) % (p + 1));
      if (!type.isSimplex())
        for (int k = 0; k < dim; ++k)
          orders.setInterior(k, 1 + (k + p) % (p + 2));
      for (const auto& ids : permutations(nVertices, 3*stride)) {
        LFE fe(orders, orientationsFromIds<dim>(type, ids));
        t.check(testFE(fe, DisableNone, 2), "variable orders p=" + std::to_string(p));
      }
    }
  }

  testSuite.subTest(t);
}


// Values of the shape functions of sub-entities at test points: (sorted ids of the
// sub-entity, dof index, point index) -> value. The key only depends on the global vertex
// ids, so the map can be shared by elements of different types.
using TraceReference = std::map<std::tuple<std::vector<int>,unsigned int,std::size_t>, double>;

// Evaluate the shape functions associated to the edges and faces of elements with all (or
// every `stride`th) vertex numbering at test points defined by the global vertex ids, and
// compare with the values in `reference`, or add them. The orders are the same for all
// numberings, face orders refer to the oriented faces.
template<class LFE, class Orders>
void collectTraces (TestSuite& t, const Orders& orders, int stride, TraceReference& reference, std::size_t& comparisons)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);

  // weights for test points on the sub-entities, attached to the sorted vertex ids
  const std::vector<std::array<double,4>> weights = {
    {0.6, 0.3, 0.1, 0.0}, {0.2, 0.5, 0.3, 0.0}, {0.1, 0.2, 0.3, 0.4}, {0.4, 0.1, 0.25, 0.25}
  };

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  for (const auto& ids : permutations(nVertices, stride)) {
    LFE fe(orders, orientationsFromIds<dim>(type, ids));
    const auto& coefficients = fe.localCoefficients();

    for (int c = 1; c < dim; ++c) {
      for (int i = 0; i < re.size(c); ++i) {
        // the vertices of the sub-entity sorted by their global id
        const int nv = re.size(i,c,dim);
        std::vector<int> localVertices(nv);
        for (int k = 0; k < nv; ++k)
          localVertices[k] = re.subEntity(i,c,k,dim);
        std::sort(localVertices.begin(), localVertices.end(),
          [&](int a, int b) { return ids[a] < ids[b]; });
        std::vector<int> key(nv);
        for (int k = 0; k < nv; ++k)
          key[k] = ids[localVertices[k]];
        // Different elements can share the vertex ids of a quadrilateral with a different
        // adjacency. Since this cannot happen for neighbors in a grid, the key additionally
        // contains the id of the vertex diagonal to the one with the smallest id.
        if (re.type(i,c).isQuadrilateral()) {
          int a = 0;
          while (re.subEntity(i,c,a,dim) != localVertices[0]) ++a;
          key.push_back(ids[re.subEntity(i,c,3-a,dim)]);
        }

        for (std::size_t q = 0; q < weights.size(); ++q) {
          if (nv < 4 && weights[q][3] != 0.0)
            continue;
          FieldVector<double,dim> x(0.0);
          double sum = 0;
          for (int k = 0; k < nv; ++k) {
            x.axpy(weights[q][k], re.position(localVertices[k],dim));
            sum += weights[q][k];
          }
          x /= sum;

          fe.localBasis().evaluateFunction(x, values);
          for (std::size_t j = 0; j < fe.size(); ++j) {
            const auto& lk = coefficients.localKey(j);
            if (int(lk.codim()) != c || int(lk.subEntity()) != i)
              continue;
            auto [it,inserted] = reference.try_emplace({key,lk.index(),q}, values[j][0]);
            if (!inserted) {
              ++comparisons;
              t.check(almostEqual(it->second, double(values[j][0])))
                << "codim " << c << " sub-entity " << i << " dof " << lk.index()
                << " (" << shapeName(type) << ") ids " << ids[0] << ids[1] << "...: " << it->second << " != " << values[j][0];
            }
          }
        }
      }
    }
  }
}

// Check that the shape functions associated to a sub-entity coincide on this
// sub-entity when viewed from elements with different local vertex orders. This
// is the property that is needed for a conforming global basis.
template<class LFE>
void testTraceConsistency (TestSuite& testSuite, unsigned int p, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  TestSuite t(std::string("trace consistency ") + shapeName(type));

  TraceReference reference;
  std::size_t comparisons = 0;
  collectTraces<LFE>(t, LobattoHomogeneousOrders<dim>(p), stride, reference, comparisons);
  t.check(dim == 1 || p < 2 || comparisons > 0, "Nothing compared");

  testSuite.subTest(t);
}

// The traces on shared edges and faces also coincide between elements of different types:
// prism and hexahedron on quadrilaterals, prism and tetrahedron on triangles.
void testTracesBetweenShapes (TestSuite& testSuite, unsigned int p)
{
  TestSuite t("traces between element shapes p=" + std::to_string(p));
  TraceReference reference;
  std::size_t comparisons = 0;
  const LobattoHomogeneousOrders<3> orders(p);
  collectTraces<LobattoPrismLocalFiniteElement<double,double>>(t, orders, 1, reference, comparisons);
  const std::size_t prismOnly = comparisons;
  collectTraces<LobattoSimplexLocalFiniteElement<double,double,3>>(t, orders, 1, reference, comparisons);
  collectTraces<LobattoCubeLocalFiniteElement<double,double,3>>(t, orders, 37, reference, comparisons);
  t.check(p < 2 || comparisons > prismOnly, "Nothing compared between shapes");
  testSuite.subTest(t);
}

// Traces with anisotropic quadrilateral faces: the face orders refer to the oriented face,
// so they are the same for all vertex numberings, and the traces of hexahedra and prisms
// coincide on quadrilaterals.
void testAnisotropicFaceTraces (TestSuite& testSuite)
{
  TestSuite t("traces with anisotropic faces");
  using Hex = LobattoCubeLocalFiniteElement<double,double,3>;
  using Prism = LobattoPrismLocalFiniteElement<double,double>;
  for (auto [q0,q1] : {std::pair{2u,4u}, std::pair{4u,3u}}) {
    TraceReference reference;
    std::size_t comparisons = 0;
    LobattoOrders<3> hexOrders(4u);
    for (int i = 0; i < 6; ++i) {
      hexOrders.set(i, 1, 0, q0);
      hexOrders.set(i, 1, 1, q1);
    }
    LobattoOrders<3> prismOrders(4u);
    const auto& prism = referenceElement<double,3>(GeometryTypes::prism);
    for (int i = 0; i < prism.size(1); ++i) {
      if (prism.type(i,1).isQuadrilateral()) {
        prismOrders.set(i, 1, 0, q0);
        prismOrders.set(i, 1, 1, q1);
      }
    }
    collectTraces<Hex>(t, hexOrders, 37, reference, comparisons);
    const std::size_t hexOnly = comparisons;
    collectTraces<Prism>(t, prismOrders, 1, reference, comparisons);
    t.check(hexOnly > 0 && comparisons > hexOnly, "Nothing compared");
  }
  testSuite.subTest(t);
}

// The ordered vertices of edges and faces are given by the global vertex ids: for edges by
// increasing id, for faces the vertex A with the smallest id, its neighbor in the face with
// the smaller id, and its other neighbor (see Experimental::FaceOrientations).
template<class LFE>
void testEntityVertexOrder (TestSuite& testSuite, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t("entity vertex order " + shapeName(type));

  // vertices connected by an edge of the reference element
  std::vector<std::vector<bool>> adjacent(nVertices, std::vector<bool>(nVertices, false));
  for (int i = 0; i < re.size(dim-1); ++i) {
    const int u = re.subEntity(i,dim-1,0,dim), v = re.subEntity(i,dim-1,1,dim);
    adjacent[u][v] = adjacent[v][u] = true;
  }

  for (const auto& ids : permutations(nVertices, stride)) {
    // order 3, so that all edges and faces have shape functions
    LFE fe(3, orientationsFromIds<dim>(type, ids));
    const auto& basis = fe.localBasis();
    for (std::size_t e = 0; e < basis.data().entities.size(); ++e) {
      const auto& entity = basis.data().entities[e];
      if (entity.codim == 0 || entity.dim == 0)
        continue;
      std::vector<int> vertices;
      for (int k = 0; k < re.size(entity.index, entity.codim, dim); ++k)
        vertices.push_back(re.subEntity(entity.index, entity.codim, k, dim));
      const auto byId = [&](int a, int b) { return ids[a] < ids[b]; };
      const int A = *std::min_element(vertices.begin(), vertices.end(), byId);
      std::vector<int> expected{A};
      std::vector<int> neighbors;
      for (int v : vertices)
        if (v != A && adjacent[A][v])
          neighbors.push_back(v);
      std::sort(neighbors.begin(), neighbors.end(), byId);
      expected.insert(expected.end(), neighbors.begin(), neighbors.end());

      const auto& V = basis.entityVertices(e);
      for (int j = 0; j <= entity.dim; ++j)
        t.check(V[j] == expected[j]) << "codim " << int(entity.codim) << " sub-entity " << int(entity.index)
          << " vertex " << j << ": " << int(V[j]) << " != " << expected[j];
    }
  }

  testSuite.subTest(t);
}


// Check that polynomials are reproduced by the interpolation
template<class LFE>
void testPolynomialReproduction (TestSuite& testSuite, unsigned int maxOrder)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t(std::string("polynomial reproduction ") + shapeName(type));

  std::vector<int> ids(nVertices);
  std::iota(ids.rbegin(), ids.rend(), 0);

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  std::vector<double> coeffs;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    LFE fe(p, orientationsFromIds<dim>(type, ids));

    // all monomials of the polynomial space of order p
    std::vector<std::array<unsigned int,dim>> exponents;
    std::array<unsigned int,dim> e{};
    while (true) {
      unsigned int total = std::accumulate(e.begin(), e.end(), 0u);
      unsigned int maxE = *std::max_element(e.begin(), e.end());
      const bool inSpace = type.isCube() ? maxE <= p
                         : type.isPrism() ? (e[0] + e[1] <= p && e[dim-1] <= p)
                         : total <= p;
      if (inSpace)
        exponents.push_back(e);
      int k = 0;
      for (; k < dim; ++k) {
        if (++e[k] <= p) break;
        e[k] = 0;
      }
      if (k == dim) break;
    }

    for (const auto& ex : exponents) {
      auto f = [&](const FieldVector<double,dim>& x) {
        double y = 1;
        for (int k = 0; k < dim; ++k)
          y *= std::pow(x[k], ex[k]);
        return y;
      };
      fe.localInterpolation().interpolate(f, coeffs);
      for (const auto& qp : QuadratureRules<double,dim>::rule(type, 3)) {
        fe.localBasis().evaluateFunction(qp.position(), values);
        double fh = 0;
        for (std::size_t j = 0; j < fe.size(); ++j)
          fh += coeffs[j] * values[j][0];
        t.check(almostEqual(fh, f(qp.position()), 1e-8))
          << "p=" << p << ": interpolant " << fh << " != " << f(qp.position());
      }
    }
  }

  testSuite.subTest(t);
}


// Orders of an element with the anisotropic element orders `pe` (per axis of the reference
// element), for the orientation given by `ids`: each edge and each oriented direction
// V_0 -> V_k of a face gets the element order of the axis along which it extends (the
// minimum over the axes for directions that are not parallel to an axis).
template<int dim>
LobattoOrders<dim> orientedOrders (GeometryType type, const std::array<unsigned int,dim>& pe, const std::vector<int>& ids)
{
  const auto& re = referenceElement<double,dim>(type);
  auto orderAlong = [&](int u, int v) {
    const auto xu = re.position(u, dim), xv = re.position(v, dim);
    unsigned int q = 255;
    for (int k = 0; k < dim; ++k)
      if (xu[k] != xv[k])
        q = std::min(q, pe[k]);
    return q;
  };
  // vertices connected by an edge of the reference element
  auto adjacent = [&](int u, int v) {
    for (int i = 0; i < re.size(dim-1); ++i) {
      const int a = re.subEntity(i,dim-1,0,dim), b = re.subEntity(i,dim-1,1,dim);
      if ((a == u && b == v) || (a == v && b == u))
        return true;
    }
    return false;
  };

  LobattoOrders<dim> orders;
  for (int k = 0; k < dim; ++k)
    orders.setInterior(k, pe[k]);
  for (int c = 1; c < dim; ++c) {
    for (int i = 0; i < re.size(c); ++i) {
      std::vector<int> vertices;
      for (int k = 0; k < re.size(i,c,dim); ++k)
        vertices.push_back(re.subEntity(i,c,k,dim));
      const auto byId = [&](int a, int b) { return ids[a] < ids[b]; };
      const int A = *std::min_element(vertices.begin(), vertices.end(), byId);
      std::vector<int> neighbors;
      for (int v : vertices)
        if (v != A && adjacent(A, v))
          neighbors.push_back(v);
      std::sort(neighbors.begin(), neighbors.end(), byId);
      if (dim - c == 2 && re.type(i,c).isCube()) {
        orders.set(i, c, 0, orderAlong(A, neighbors[0]));
        orders.set(i, c, 1, orderAlong(A, neighbors[1]));
      }
      else {
        unsigned int q = 255;
        for (int v : neighbors)
          q = std::min(q, orderAlong(A, v));
        orders.set(i, c, q);
      }
    }
  }
  return orders;
}

// Check that the anisotropic polynomial space of the element orders `pe` is reproduced by
// the interpolation, with the edge and face orders induced by `pe` for each orientation:
// Q_{p_0,p_1,p_2} on hexahedra and P_{p_0}(T) x P_{p_2} on prisms
template<class LFE>
void testAnisotropicReproduction (TestSuite& testSuite, const std::array<unsigned int,3>& pe, int stride)
{
  constexpr int dim = 3;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t("anisotropic reproduction " + shapeName(type) + " (" + std::to_string(pe[0]) + ","
              + std::to_string(pe[1]) + "," + std::to_string(pe[2]) + ")");

  // all monomials of the anisotropic polynomial space
  std::vector<std::array<unsigned int,dim>> exponents;
  for (unsigned int e2 = 0; e2 <= pe[2]; ++e2)
    for (unsigned int e1 = 0; e1 <= pe[1]; ++e1)
      for (unsigned int e0 = 0; e0 <= pe[0]; ++e0)
        if (type.isCube() || e0 + e1 <= pe[0])
          exponents.push_back({e0, e1, e2});

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  std::vector<double> coeffs;
  for (const auto& ids : permutations(nVertices, stride)) {
    const auto orders = orientedOrders<dim>(type, pe, ids);
    LFE fe(orders, orientationsFromIds<dim>(type, ids));

    // the dimension of the space spanned by the shape functions
    t.check(fe.size() == exponents.size()) << "size " << fe.size() << " != " << exponents.size();

    for (const auto& ex : exponents) {
      auto f = [&](const FieldVector<double,dim>& x) {
        return std::pow(x[0], ex[0]) * std::pow(x[1], ex[1]) * std::pow(x[2], ex[2]);
      };
      fe.localInterpolation().interpolate(f, coeffs);
      for (const auto& qp : QuadratureRules<double,dim>::rule(type, 3)) {
        fe.localBasis().evaluateFunction(qp.position(), values);
        double fh = 0;
        for (std::size_t j = 0; j < fe.size(); ++j)
          fh += coeffs[j] * values[j][0];
        t.check(almostEqual(fh, f(qp.position()), 1e-8))
          << "x^(" << ex[0] << "," << ex[1] << "," << ex[2] << "): interpolant " << fh << " != " << f(qp.position());
      }
    }
    t.check(testFE(fe, DisableNone, 2), "testFE");
  }

  testSuite.subTest(t);
}


// The shape functions of order p are also shape functions of order p+1 with the same local key
template<class LFE>
void testHierarchy (TestSuite& testSuite, unsigned int maxOrder)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  TestSuite t(std::string("hierarchy ") + shapeName(type));

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> v0, v1;
  for (unsigned int p = 1; p < maxOrder; ++p) {
    LFE fe0(p), fe1(p+1);
    std::map<std::array<unsigned int,3>, std::size_t> index1;
    for (std::size_t j = 0; j < fe1.size(); ++j) {
      const auto& lk = fe1.localCoefficients().localKey(j);
      index1[{lk.subEntity(), lk.codim(), lk.index()}] = j;
    }
    for (const auto& qp : QuadratureRules<double,dim>::rule(type, 3)) {
      fe0.localBasis().evaluateFunction(qp.position(), v0);
      fe1.localBasis().evaluateFunction(qp.position(), v1);
      for (std::size_t j = 0; j < fe0.size(); ++j) {
        const auto& lk = fe0.localCoefficients().localKey(j);
        auto it = index1.find({lk.subEntity(), lk.codim(), lk.index()});
        if (t.check(it != index1.end(), "local key missing in higher order"))
          t.check(almostEqual(double(v0[j][0]), double(v1[it->second][0])), "shape function changed");
      }
    }
  }

  testSuite.subTest(t);
}


// The shape functions associated to a sub-entity S vanish on all facets that do not contain S
template<class LFE>
void testBoundaryVanishing (TestSuite& testSuite, unsigned int maxOrder, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t(std::string("boundary vanishing ") + shapeName(type));

  // vertex set of a sub-entity as bit mask
  auto vertexMask = [&](int i, int c) {
    unsigned int mask = 0;
    for (int k = 0; k < re.size(i,c,dim); ++k)
      mask |= 1u << re.subEntity(i,c,k,dim);
    return mask;
  };

  const std::vector<std::array<double,4>> weights = {
    {0.6, 0.3, 0.1, 0.0}, {0.2, 0.5, 0.3, 0.0}, {0.1, 0.2, 0.3, 0.4}, {1.0, 0.0, 0.0, 0.0}
  };

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    for (const auto& ids : permutations(nVertices, stride)) {
      LFE fe(p, orientationsFromIds<dim>(type, ids));
      for (int f = 0; f < re.size(1); ++f) {
        const unsigned int facetMask = vertexMask(f,1);
        const int nv = re.size(f,1,dim);
        for (const auto& w : weights) {
          FieldVector<double,dim> x(0.0);
          double sum = 0;
          for (int k = 0; k < nv; ++k) {
            x.axpy(w[k], re.position(re.subEntity(f,1,k,dim),dim));
            sum += w[k];
          }
          x /= sum;
          fe.localBasis().evaluateFunction(x, values);
          for (std::size_t j = 0; j < fe.size(); ++j) {
            const auto& lk = fe.localCoefficients().localKey(j);
            const unsigned int mask = vertexMask(lk.subEntity(), lk.codim());
            if ((mask & facetMask) == mask)
              continue;
            t.check(std::abs(values[j][0]) <= 1e-13, "shape function does not vanish")
              << "p=" << p << " facet " << f << " dof " << j << " (" << lk << "): " << values[j][0];
          }
        }
      }
    }
  }

  testSuite.subTest(t);
}


// The face functions of a tetrahedron restricted to a face coincide with the interior
// functions of a triangle with the globally ordered face vertices
void testTetrahedronFaceRestriction (TestSuite& testSuite, unsigned int maxOrder)
{
  using Tet = LobattoSimplexLocalFiniteElement<double,double,3>;
  using Tri = LobattoSimplexLocalFiniteElement<double,double,2>;
  const auto& re = referenceElement<double,3>(GeometryTypes::tetrahedron);
  TestSuite t("tetrahedron face restriction");

  const std::vector<std::array<double,3>> weights = {
    {0.6, 0.3, 0.1}, {0.2, 0.5, 0.3}, {0.1, 0.1, 0.8}, {1.0/3, 1.0/3, 1.0/3}, {0.5, 0.5, 0.0}
  };

  std::vector<FieldVector<double,1>> vTet, vTri;
  std::size_t comparisons = 0;
  for (unsigned int p = 3; p <= maxOrder; ++p) {
    const Tri tri(p);
    for (const auto& ids : permutations(4)) {
      const Tet tet(p, orientationsFromIds<3>(GeometryTypes::tetrahedron, ids));
      const auto& basis = tet.localBasis();
      for (std::size_t e = 0; e < basis.data().entities.size(); ++e) {
        const auto& entity = basis.data().entities[e];
        if (entity.dim != 2)
          continue;
        const auto& V = basis.entityVertices(e);
        for (const auto& w : weights) {
          FieldVector<double,3> x(0.0);
          for (int k = 0; k < 3; ++k)
            x.axpy(w[k], re.position(V[k],3));
          basis.evaluateFunction(x, vTet);
          tri.localBasis().evaluateFunction({w[1], w[2]}, vTri);
          for (unsigned int l = 0; l < entity.size; ++l) {
            // the interior functions of the triangle are the last ones
            const std::size_t jTri = tri.size() - entity.size + l;
            t.require(tri.localCoefficients().localKey(jTri).codim() == 0, "triangle interior function");
            ++comparisons;
            t.check(almostEqual(vTet[entity.offset+l][0], vTri[jTri][0], 1e-12))
              << "p=" << p << " face " << int(entity.index) << " dof " << l << ": "
              << vTet[entity.offset+l][0] << " != " << vTri[jTri][0];
          }
        }
      }
    }
  }
  t.check(comparisons > 0, "Nothing compared");

  testSuite.subTest(t);
}



// A smooth, non-polynomial test function
template<int dim>
double smoothFunction (const FieldVector<double,dim>& x)
{
  double s = 0, t = 0;
  for (int k = 0; k < dim; ++k) {
    s += (k+1) * 0.7 * x[k];
    t += x[k] * x[(k+1)%dim];
  }
  return std::exp(s) * std::cos(3*t + x[0]);
}

template<int dim>
FieldVector<double,dim> smoothGradient (const FieldVector<double,dim>& x)
{
  double s = 0, t = 0;
  for (int k = 0; k < dim; ++k) {
    s += (k+1) * 0.7 * x[k];
    t += x[k] * x[(k+1)%dim];
  }
  FieldVector<double,dim> g;
  for (int k = 0; k < dim; ++k) {
    // d/dx_k of t = sum_l x_l x_{l+1}, and of 3t + x_0
    const double dt = (dim == 1) ? 2*x[0]
                    : (dim == 2) ? 2*x[(k+1)%dim]
                    : x[(k+1)%dim] + x[(k+dim-1)%dim];
    const double dArg = 3*dt + (k == 0 ? 1 : 0);
    g[k] = std::exp(s) * ((k+1) * 0.7 * std::cos(3*t + x[0]) - std::sin(3*t + x[0]) * dArg);
  }
  return g;
}


// Interpolating a shape function gives the corresponding unit coefficient vector
template<class LFE>
void testInterpolationOfModes (TestSuite& testSuite, unsigned int maxOrder, int stride, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t("interpolation of modes " + name);

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  std::vector<double> coeffs;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    for (const auto& ids : permutations(nVertices, stride)) {
      LFE fe(p, orientationsFromIds<dim>(type, ids));
      for (std::size_t j = 0; j < fe.size(); ++j) {
        auto psi = [&](const FieldVector<double,dim>& x) {
          fe.localBasis().evaluateFunction(x, values);
          return values[j];
        };
        fe.localInterpolation().interpolate(psi, coeffs);
        for (std::size_t k = 0; k < fe.size(); ++k)
          t.check(std::abs(coeffs[k] - (j == k ? 1.0 : 0.0)) <= 1e-10)
            << "p=" << p << " mode " << j << " coefficient " << k << ": " << coeffs[k];
      }
    }
  }

  testSuite.subTest(t);
}


// Symmetries of the reference element as permutations of its vertices
template<int dim>
std::vector<std::vector<int>> referenceSymmetries (GeometryType type)
{
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  if (type.isSimplex())
    return permutations(nVertices);

  // permutation of the triangle times an optional exchange of the two levels
  if (type.isPrism()) {
    std::vector<std::vector<int>> result;
    for (const auto& sigma : permutations(3)) {
      for (int flip = 0; flip < 2; ++flip) {
        std::vector<int> pi(nVertices);
        for (int v = 0; v < nVertices; ++v)
          pi[v] = sigma[v % 3] + 3 * ((v / 3) ^ flip);
        result.push_back(pi);
      }
    }
    return result;
  }

  // permutation sigma of the axes and reflections: bit k of pi(v) = bit sigma(k) of v xor flip_k
  std::vector<std::vector<int>> result;
  for (const auto& sigma : permutations(dim)) {
    for (int flip = 0; flip < (1 << dim); ++flip) {
      std::vector<int> pi(nVertices);
      for (int v = 0; v < nVertices; ++v) {
        int w = 0;
        for (int k = 0; k < dim; ++k)
          w |= (((v >> sigma[k]) & 1) ^ ((flip >> k) & 1)) << k;
        pi[v] = w;
      }
      result.push_back(pi);
    }
  }
  return result;
}

// Values of the linear (simplex), multilinear (cube), or bilinear (prism) vertex functions
template<int dim>
std::vector<double> vertexFunctions (GeometryType type, const FieldVector<double,dim>& xi)
{
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  std::vector<double> N(nVertices, 1.0);
  for (int v = 0; v < nVertices; ++v) {
    if (type.isSimplex())
      N[v] = (v == 0) ? 1.0 - std::accumulate(xi.begin(), xi.end(), 0.0) : xi[v-1];
    else if (type.isPrism()) {
      const std::array<double,3> lambda{1.0 - xi[0] - xi[1], xi[0], xi[1]};
      N[v] = lambda[v % 3] * ((v / 3) ? xi[dim-1] : 1.0 - xi[dim-1]);
    }
    else
      for (int k = 0; k < dim; ++k)
        N[v] *= ((v >> k) & 1) ? xi[k] : 1.0 - xi[k];
  }
  return N;
}

// Interpolate a smooth function on the reference element, viewed from all numberings of
// its vertices by symmetries of the reference element, and compare the coefficients of
// the shared vertices, edges, and faces. This is the property needed for a conforming
// interpolation into a global basis.
template<class LFE>
void testSharedCoefficients (TestSuite& testSuite, unsigned int maxOrder, int stride, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t("shared coefficients " + name);

  // global ids of the physical vertices
  std::vector<int> physicalIds(nVertices);
  for (int v = 0; v < nVertices; ++v)
    physicalIds[v] = (5*v + 3) % nVertices;

  const auto symmetries = referenceSymmetries<dim>(type);
  std::vector<double> coeffs;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    // (sorted physical vertices of the sub-entity, dof index) -> coefficient
    std::map<std::pair<std::vector<int>,unsigned int>, double> reference;
    std::size_t comparisons = 0;
    for (std::size_t sym = 0; sym < symmetries.size(); sym += stride) {
      const auto& pi = symmetries[sym];
      std::vector<int> ids(nVertices);
      for (int v = 0; v < nVertices; ++v)
        ids[v] = physicalIds[pi[v]];
      LFE fe(p, orientationsFromIds<dim>(type, ids));

      // the element geometry maps local vertex v to the physical vertex pi(v)
      auto f = [&](const FieldVector<double,dim>& xi) {
        const auto N = vertexFunctions<dim>(type, xi);
        FieldVector<double,dim> x(0.0);
        for (int v = 0; v < nVertices; ++v)
          x.axpy(N[v], re.position(pi[v],dim));
        return smoothFunction<dim>(x);
      };
      fe.localInterpolation().interpolate(f, coeffs);

      for (std::size_t j = 0; j < fe.size(); ++j) {
        const auto& lk = fe.localCoefficients().localKey(j);
        if (lk.codim() == 0)
          continue;
        std::vector<int> vertices;
        for (int k = 0; k < re.size(lk.subEntity(), lk.codim(), dim); ++k)
          vertices.push_back(pi[re.subEntity(lk.subEntity(), lk.codim(), k, dim)]);
        std::sort(vertices.begin(), vertices.end());
        auto [it,inserted] = reference.try_emplace({vertices, lk.index()}, coeffs[j]);
        if (!inserted) {
          ++comparisons;
          t.check(almostEqual(it->second, coeffs[j], 1e-10))
            << "p=" << p << " symmetry " << sym << " dof " << j << " (" << lk << "): "
            << coeffs[j] << " != " << it->second;
        }
      }
    }
    t.check(comparisons > 0, "Nothing compared");
  }

  testSuite.subTest(t);
}


// An element of order p and an element with the same orders on all edges and faces but a
// higher interior order compute identical coefficients on the edges and faces, also for a
// function that is not in the space. A neighbor of a different order shares these.
template<class LFE>
void testVariableOrderSharedCoefficients (TestSuite& testSuite, unsigned int maxOrder, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  TestSuite t("variable order shared coefficients " + name);
  std::vector<double> uniformCoeffs, variableCoeffs;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    std::array<unsigned int,dim> codimOrders;
    codimOrders.fill(p);
    codimOrders[0] = p + 3;
    const LFE uniform(p);
    const LFE variable{LobattoOrders<dim>{codimOrders}};
    uniform.localInterpolation().interpolate(smoothFunction<dim>, uniformCoeffs);
    variable.localInterpolation().interpolate(smoothFunction<dim>, variableCoeffs);

    using Key = std::array<unsigned int,3>;
    std::map<Key, double> reference;
    for (std::size_t j = 0; j < uniform.size(); ++j) {
      const auto& lk = uniform.localCoefficients().localKey(j);
      if (lk.codim() > 0)
        reference[Key{lk.subEntity(), lk.codim(), lk.index()}] = uniformCoeffs[j];
    }
    std::size_t comparisons = 0;
    for (std::size_t j = 0; j < variable.size(); ++j) {
      const auto& lk = variable.localCoefficients().localKey(j);
      if (lk.codim() == 0)
        continue;
      ++comparisons;
      const double expected = reference.at(Key{lk.subEntity(), lk.codim(), lk.index()});
      t.check(variableCoeffs[j] == expected)
        << "p=" << p << " dof " << j << " (" << lk << "): " << variableCoeffs[j] << " != " << expected;
    }
    t.check(comparisons == reference.size(), "all edge and face coefficients compared");
  }
  testSuite.subTest(t);
}


// Copies, moved, and reoriented elements interpolate like newly constructed ones, also
// after the original element is destroyed
template<class LFE>
void testInterpolationCopies (TestSuite& testSuite, unsigned int p, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t("interpolation copies " + name);

  std::vector<int> ids1(nVertices), ids2(nVertices);
  std::iota(ids1.begin(), ids1.end(), 0);
  std::iota(ids2.rbegin(), ids2.rend(), 0);
  const auto o1 = orientationsFromIds<dim>(type, ids1);
  const auto o2 = orientationsFromIds<dim>(type, ids2);

  auto interpolate = [](const LFE& fe) {
    std::vector<double> c;
    fe.localInterpolation().interpolate(smoothFunction<dim>, c);
    return c;
  };
  auto equal = [](const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size())
      return false;
    for (std::size_t i = 0; i < a.size(); ++i)
      if (a[i] != b[i])
        return false;
    return true;
  };

  const auto expected1 = interpolate(LFE(p, o1));
  const auto expected2 = interpolate(LFE(p, o2));

  std::unique_ptr<LFE> original = std::make_unique<LFE>(p, o1);
  interpolate(*original);   // fill the caches of the original
  LFE copy(*original);
  LFE reoriented(*original, o2);
  LFE assigned(1u);
  assigned = *original;
  original.reset();
  LFE moved(std::move(copy));

  t.check(equal(interpolate(moved), expected1), "moved copy");
  t.check(equal(interpolate(assigned), expected1), "assigned copy");
  t.check(equal(interpolate(reoriented), expected2), "reoriented element");

  // Race first use of the slots in one interpolation object and compare with a fresh one.
  const unsigned int q = p + 4;
  const LFE shared(q, o2);
  std::vector<std::vector<double>> results(4);
  std::barrier start(static_cast<std::ptrdiff_t>(results.size()));
  std::vector<std::thread> threads;
  for (std::size_t i = 0; i < results.size(); ++i)
    threads.emplace_back([&,i] {
      start.arrive_and_wait();
      results[i] = interpolate(shared);
    });
  for (auto& thread : threads)
    thread.join();
  const auto expected = interpolate(LFE(q, o2));
  for (const auto& r : results)
    t.check(equal(r, expected), "concurrent interpolation");

  testSuite.subTest(t);
}


// The projection cache is global. This test must run before any other test interpolates
// with an order-4 line, so that a cache hit can only come from the elements created here.
void testProjectionCache (TestSuite& testSuite)
{
  TestSuite t("Lobatto projection cache");
  using Tri = LobattoSimplexLocalFiniteElement<double,double,2>;
  using Quad = LobattoCubeLocalFiniteElement<double,double,2>;
  using Cache = Impl::LobattoProjectionCache<double,double>;

  const Tri triangle(4);
  std::vector<double> coefficients;
  triangle.localInterpolation().interpolate(smoothFunction<2>, coefficients);

  const Impl::LobattoProjectionKey edge{Impl::LobattoProjection::L2, GeometryTypes::line, {4,0,0}, 8};
  int builds = 0;
  auto buildEdge = [&] {
    ++builds;
    return Impl::lobattoComputeProjectionData<double,double,GeometryTypes::line>(edge);
  };
  const auto& fromTriangle = Cache::get(edge, buildEdge);
  t.check(builds == 0, "triangle edge is in the shared reference cache");

  const Quad quadrilateral(4);
  quadrilateral.localInterpolation().interpolate(smoothFunction<2>, coefficients);
  const auto& fromQuadrilateral = Cache::get(edge, [&] { return buildEdge(); });
  t.check(builds == 0 && fromTriangle == fromQuadrilateral, "edge data are shared across parent shapes and builders");
  testSuite.subTest(t);
}

// Elements with the same orders share their shape data, independently of the type that
// stores the orders and of orders that the element does not read.
void testShapeDataCache (TestSuite& testSuite)
{
  TestSuite t("Lobatto shape data cache");
  using Hex = LobattoCubeLocalFiniteElement<double,double,3>;
  using Tet = LobattoSimplexLocalFiniteElement<double,double,3>;
  auto data = [](const auto& fe) { return fe.localBasis().dataPtr().get(); };

  const Hex hex(3);
  t.check(data(hex) == data(Hex(3)), "same homogeneous order");
  t.check(data(hex) == data(Hex(LobattoOrders<3>(3))), "homogeneous and general orders");
  t.check(data(hex) != data(Hex(4)), "different orders");

  LobattoOrders<3> anisotropic(3);
  anisotropic.set(2, 1, 1, 5);
  const Hex hexA(anisotropic);
  t.check(data(hexA) != data(hex), "different directional face order");
  t.check(data(hexA) == data(Hex(anisotropic)), "same directional face orders");

  // a triangle face reads only the first direction
  LobattoOrders<3> tetOrders(3);
  tetOrders.set(1, 1, 1, 5);
  t.check(data(Tet(3)) == data(Tet(tetOrders)), "unused directional order of a triangle face");
  testSuite.subTest(t);
}

// Values and Jacobians of some shape functions at the points of a quadrature rule
struct LobattoSamples
{
  std::vector<double> values;
  std::vector<double> jacobians;
};

double maxDifference (const LobattoSamples& a, const LobattoSamples& b)
{
  if (a.values.size() != b.values.size() || a.jacobians.size() != b.jacobians.size())
    return std::numeric_limits<double>::infinity();
  double d = 0;
  for (std::size_t i = 0; i < a.values.size(); ++i)
    d = std::max(d, std::abs(a.values[i] - b.values[i]));
  for (std::size_t i = 0; i < a.jacobians.size(); ++i)
    d = std::max(d, std::abs(a.jacobians[i] - b.jacobians[i]));
  return d;
}

// Check that equal variant and entity keys imply equal shape functions, that the entity
// evaluation matches the full evaluation, and that entity keys differing only in the vertices
// give different shape functions (the normalization of invariant entities is not too coarse)
template<class LFE>
void testCacheKeys (TestSuite& testSuite, unsigned int maxOrder, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& rule = QuadratureRules<double,dim>::rule(type, 4);
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t("cache keys " + shapeName(type));
  constexpr double tol = 1e-12;

  using EntityKey = Dune::Impl::LobattoEntityKey;
  using VariantKey = Dune::Impl::LobattoVariantKey;
  std::map<EntityKey, LobattoSamples> entityReference;
  std::map<VariantKey, LobattoSamples> variantReference;

  for (unsigned int p = 1; p <= maxOrder; ++p) {
    std::unordered_set<VariantKey> uniformVariants;
    std::array<unsigned int,dim> codimOrders;
    codimOrders.fill(p);
    codimOrders[0] = p + 2;
    for (bool variable : {false, true}) {
      for (const auto& ids : permutations(nVertices, stride)) {
        const auto orientations = orientationsFromIds<dim>(type, ids);
        const LFE fe = variable ? LFE(LobattoOrders<dim>(codimOrders), orientations) : LFE(p, orientations);
        const auto& basis = fe.localBasis();
        if (!variable)
          uniformVariants.insert(fe.variantKey());

        std::vector<FieldVector<double,1>> values, entityValues;
        std::vector<FieldMatrix<double,1,dim>> jacobians, entityJacobians;
        LobattoSamples full;
        std::vector<LobattoSamples> entities(basis.data().entities.size());
        for (const auto& qp : rule) {
          basis.evaluateFunction(qp.position(), values);
          basis.evaluateJacobian(qp.position(), jacobians);
          for (std::size_t i = 0; i < values.size(); ++i) {
            full.values.push_back(values[i][0]);
            for (int k = 0; k < dim; ++k)
              full.jacobians.push_back(jacobians[i][0][k]);
          }
          for (std::size_t e = 0; e < entities.size(); ++e) {
            const auto& entity = basis.data().entities[e];
            basis.evaluateEntityFunction(e, qp.position(), entityValues);
            basis.evaluateEntityJacobian(e, qp.position(), entityJacobians);
            t.require(entityValues.size() == entity.size && entityJacobians.size() == entity.size, "entity size");
            for (unsigned int j = 0; j < entity.size; ++j) {
              t.check(entityValues[j] == values[entity.offset + j], "entity value equals full evaluation");
              entities[e].values.push_back(entityValues[j][0]);
              for (int k = 0; k < dim; ++k) {
                t.check(entityJacobians[j][0][k] == jacobians[entity.offset + j][0][k], "entity Jacobian equals full evaluation");
                entities[e].jacobians.push_back(entityJacobians[j][0][k]);
              }
            }
          }
        }

        auto [it, inserted] = variantReference.try_emplace(fe.variantKey(), full);
        if (!inserted)
          t.check(maxDifference(it->second, full) <= tol) << "p=" << p << ": equal variant keys, different shape functions";
        for (std::size_t e = 0; e < entities.size(); ++e) {
          auto [eit, einserted] = entityReference.try_emplace(basis.entityKey(e), entities[e]);
          if (!einserted)
            t.check(maxDifference(eit->second, entities[e]) <= tol)
              << "p=" << p << " entity " << e << ": equal entity keys, different shape functions";
        }
      }
    }
    if (p <= 2)
      t.check(uniformVariants.size() == 1) << "p=" << p << ": " << uniformVariants.size() << " variants, expected 1";
  }

  // entity keys that differ only in the vertices
  std::size_t comparisons = 0;
  for (auto it = entityReference.begin(); it != entityReference.end(); ++it) {
    for (auto it2 = std::next(it); it2 != entityReference.end(); ++it2) {
      const auto& a = it->first;
      const auto& b = it2->first;
      if (a.codim != b.codim || a.index != b.index || a.order != b.order)
        break;
      ++comparisons;
      t.check(maxDifference(it->second, it2->second) > 1e-8)
        << "codim " << int(a.codim) << " sub-entity " << int(a.index) << ": different vertices, equal shape functions";
    }
  }
  if (dim > 1)
    t.check(maxOrder < 3 || comparisons > 0, "entities with different orientations compared");

  testSuite.subTest(t);
}


void testOrderValidation (TestSuite& testSuite)
{
  TestSuite t("Lobatto order validation");
  using Quad = LobattoCubeLocalFiniteElement<double,double,2>;
  t.checkThrow<RangeError>([] { Quad(257); }, "large homogeneous order");
  t.checkThrow<RangeError>([] { Quad(0); }, "zero homogeneous order");

  t.checkThrow<RangeError>([] { LobattoOrders<2>({3,257}); }, "large order in codimension constructor");
  t.checkThrow<RangeError>([] { LobattoOrders<2>(257); }, "large order in uniform constructor");

  LobattoOrders<2> orders(3);
  t.checkThrow<RangeError>([&] { orders.setInterior(1, 257); }, "large directional order");
  t.checkThrow<RangeError>([&] { orders.set(0, 1, 257); }, "large order from entity setter");
  t.check(orders(0,0,1) == 3 && orders(0,1) == 3, "invalid setters preserve the stored orders");

  orders.setInterior(1, 255);
  t.check(orders(0,0,1) == 255, "largest byte-sized order");
  t.checkThrow<RangeError>([&] { Quad{orders}; }, "representable order outside the basis range");

  // two orders per face of a 3d element, stored independently of the other faces and edges
  LobattoOrders<3> orders3(2);
  orders3.set(5, 1, 0, 7);
  orders3.set(5, 1, 1, 4);
  orders3.set(4, 1, 6);
  t.check(orders3(5,1,0) == 7 && orders3(5,1,1) == 4 && orders3(5,1) == 7, "directional face orders");
  t.check(orders3(4,1,0) == 6 && orders3(4,1,1) == 6, "isotropic face setter sets both directions");
  t.check(orders3(3,1,0) == 2 && orders3(3,1,1) == 2 && orders3(11,2) == 2, "other sub-entities unchanged");
  t.check(orders3.max() == 7, "maximum includes the directional face orders");
  t.checkThrow<RangeError>([&] { orders3.set(0, 1, 1, 0); }, "zero directional face order");
  testSuite.subTest(t);
}

void testModeOrdering (TestSuite& testSuite)
{
  TestSuite t("Lobatto mode and local key ordering");
  using Index = std::array<unsigned char,3>;
  using Key = std::array<unsigned int,3>;
  const auto check = [&](const auto& fe, const std::vector<Key>& keys, const std::vector<Index>& modes) {
    t.require(fe.size() == keys.size(), "number of local keys");
    for (std::size_t i = 0; i < keys.size(); ++i) {
      const auto& key = fe.localCoefficients().localKey(i);
      t.check(Key{key.subEntity(), key.codim(), key.index()} == keys[i], "local key") << i;
    }
    const auto& indices = fe.localBasis().data().multiIndices;
    t.check(std::equal(modes.rbegin(), modes.rend(), indices.rbegin()), "cell mode ordering");
  };

  LobattoOrders<2> cubeOrders(1);
  cubeOrders.setInterior(0, 3);
  cubeOrders.setInterior(1, 4);
  cubeOrders.set(1, 1, 3);
  check(LobattoCubeLocalFiniteElement<double,double,2>(cubeOrders),
        {{0,2,0}, {1,2,0}, {2,2,0}, {3,2,0}, {1,1,0}, {1,1,1},
         {0,0,0}, {0,0,1}, {0,0,2}, {0,0,3}, {0,0,4}, {0,0,5}},
        {{2,2,2}, {3,2,2}, {2,3,2}, {3,3,2}, {2,4,2}, {3,4,2}});

  LobattoOrders<3> simplexOrders(1);
  simplexOrders.set(0, 0, 5);
  simplexOrders.set(2, 1, 4);
  simplexOrders.set(1, 2, 2);
  check(LobattoSimplexLocalFiniteElement<double,double,3>(simplexOrders),
        {{0,3,0}, {1,3,0}, {2,3,0}, {3,3,0}, {1,2,0}, {2,1,0}, {2,1,1}, {2,1,2},
         {0,0,0}, {0,0,1}, {0,0,2}, {0,0,3}},
        {{1,1,1}, {2,1,1}, {1,2,1}, {1,1,2}});

  // prism interior: order 4 in the plane (triangle modes (1,1), (2,1), (1,2)) and 3 vertically,
  // grouped by the degree max(n_1+n_2+1, n_3), then by n_3
  LobattoOrders<3> prismOrders(1);
  prismOrders.setInterior(0, 4);
  prismOrders.setInterior(2, 3);
  check(LobattoPrismLocalFiniteElement<double,double>(prismOrders),
        {{0,3,0}, {1,3,0}, {2,3,0}, {3,3,0}, {4,3,0}, {5,3,0},
         {0,0,0}, {0,0,1}, {0,0,2}, {0,0,3}, {0,0,4}, {0,0,5}},
        {{1,1,2}, {1,1,3}, {2,1,2}, {1,2,2}, {2,1,3}, {1,2,3}});
  testSuite.subTest(t);
}

// Reference implementation of the hierarchical H1-seminorm projection, with the gradient
// of the function given explicitly
template<class LFE, class F, class G>
std::vector<double> h1ReferenceInterpolation (const LFE& fe, const F& f, const G& gradient, int quadratureOrder)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const auto& basis = fe.localBasis();
  const auto& data = basis.data();
  const auto& re = referenceElement<double,dim>(LFE::type());
  std::vector<double> out(fe.size(), 0.0);
  std::vector<FieldMatrix<double,1,dim>> J;

  for (std::size_t e = 0; e < data.entities.size(); ++e) {
    const auto& entity = data.entities[e];
    const auto& V = basis.entityVertices(e);
    const int m = entity.dim;
    if (m == 0) {
      out[entity.offset] = f(re.position(V[0],dim));
      continue;
    }

    // columns of the Jacobian of the parametrization of the sub-entity
    std::vector<FieldVector<double,dim>> T(m);
    for (int j = 0; j < m; ++j) {
      T[j] = re.position(V[j+1],dim);
      T[j] -= re.position(V[0],dim);
    }
    auto intrinsic = [&](const FieldVector<double,dim>& g) {
      std::vector<double> r(m);
      for (int j = 0; j < m; ++j)
        r[j] = g * T[j];
      return r;
    };

    const unsigned int n = entity.size;
    DynamicMatrix<double> A(n, n, 0.0);
    DynamicVector<double> b(n, 0.0);
    auto assemble = [&](const auto& rule) {
      for (const auto& qp : rule) {
        FieldVector<double,dim> x = re.position(V[0],dim);
        for (int j = 0; j < m; ++j)
          x.axpy(qp.position()[j], T[j]);
        basis.evaluateJacobian(x, J);
        FieldVector<double,dim> gr = gradient(x);
        for (unsigned int k = 0; k < entity.offset; ++k)
          gr.axpy(-out[k], J[k][0]);
        const auto ir = intrinsic(gr);
        for (unsigned int l = 0; l < n; ++l) {
          const auto il = intrinsic(J[entity.offset+l][0]);
          for (unsigned int k = 0; k < n; ++k) {
            const auto ik = intrinsic(J[entity.offset+k][0]);
            for (int j = 0; j < m; ++j)
              A[l][k] += qp.weight() * il[j] * ik[j];
          }
          for (int j = 0; j < m; ++j)
            b[l] += qp.weight() * il[j] * ir[j];
        }
      }
    };
    const GeometryType entityType = entity.type;
    if (m == 1) assemble(QuadratureRules<double,1>::rule(entityType, quadratureOrder));
    else if (m == 2) assemble(QuadratureRules<double,2>::rule(entityType, quadratureOrder));
    else assemble(QuadratureRules<double,3>::rule(entityType, quadratureOrder));

    DynamicVector<double> c(n);
    A.solve(c, b);
    for (unsigned int l = 0; l < n; ++l)
      out[entity.offset+l] = c[l];
  }
  return out;
}

// Compare the H1-seminorm interpolation (integration by parts, function values only) with
// the reference implementation using the gradient of the function
template<class LFE>
void testH1Interpolation (TestSuite& testSuite, unsigned int maxOrder, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t("H1 interpolation " + name);

  std::vector<int> ids(nVertices);
  for (int v = 0; v < nVertices; ++v)
    ids[v] = (5*v + 3) % nVertices;

  std::vector<double> coeffs;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    LFE fe(p, orientationsFromIds<dim>(type, ids));

    // polynomial of degree p: both formulations are exact
    auto poly = [&](const FieldVector<double,dim>& x) {
      double y = 1;
      for (int k = 0; k < dim; ++k)
        y *= std::pow(x[k] - 0.3*k, int(p) / dim + (k < int(p) % dim ? 1 : 0));
      return y;
    };
    auto polyGradient = [&](const FieldVector<double,dim>& x) {
      FieldVector<double,dim> g;
      for (int k = 0; k < dim; ++k) {
        g[k] = 1;
        for (int l = 0; l < dim; ++l) {
          const int e = int(p) / dim + (l < int(p) % dim ? 1 : 0);
          g[k] *= (l == k) ? (e == 0 ? 0.0 : e * std::pow(x[l] - 0.3*l, e-1)) : std::pow(x[l] - 0.3*l, e);
        }
      }
      return g;
    };
    fe.localInterpolation().interpolate(poly, coeffs);
    const auto refPoly = h1ReferenceInterpolation(fe, poly, polyGradient, 2*p);
    for (std::size_t j = 0; j < fe.size(); ++j)
      t.check(almostEqual(coeffs[j], refPoly[j], 1e-9))
        << "polynomial p=" << p << " dof " << j << ": " << coeffs[j] << " != " << refPoly[j];

    // Smooth function: the formulations differ by the quadrature error of the integration
    // by parts, which uses the quadrature order 2p of the interpolation. Compare the
    // interpolation errors of both and of the L2 interpolation.
    fe.localInterpolation().interpolate(smoothFunction<dim>, coeffs);
    const auto ref = h1ReferenceInterpolation(fe, smoothFunction<dim>, smoothGradient<dim>, 2*p+16);
    std::vector<double> coeffsL2;
    Impl::LobattoLocalInterpolation<typename LFE::Traits::LocalBasisType, Impl::LobattoProjection::L2>(fe.localBasis())
      .interpolate(smoothFunction<dim>, coeffsL2);

    std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
    std::array<double,3> err{};
    for (const auto& qp : QuadratureRules<double,dim>::rule(type, 2*p+16)) {
      fe.localBasis().evaluateFunction(qp.position(), values);
      std::array<double,3> fh{};
      for (std::size_t j = 0; j < fe.size(); ++j) {
        fh[0] += coeffs[j] * values[j][0];
        fh[1] += ref[j] * values[j][0];
        fh[2] += coeffsL2[j] * values[j][0];
      }
      const double fx = smoothFunction<dim>(qp.position());
      for (int k = 0; k < 3; ++k)
        err[k] += qp.weight() * (fh[k] - fx) * (fh[k] - fx);
    }
    for (auto& e : err)
      e = std::sqrt(e);
    double maxDiff = 0;
    for (std::size_t j = 0; j < fe.size(); ++j)
      maxDiff = std::max(maxDiff, std::abs(coeffs[j] - ref[j]));
    t.check(err[0] <= 1.5 * err[1]) << "smooth function p=" << p << ": L2 error " << err[0]
      << " of the interpolant, " << err[1] << " with exact H1 projection";
    if (std::getenv("LOBATTO_VERBOSE"))
      std::cout << "H1 interpolation " << name << " p=" << p << ": max coefficient difference to exact H1 "
                << maxDiff << ", L2 errors: H1 (point values) " << err[0] << ", H1 (exact) " << err[1]
                << ", L2 projection " << err[2] << "\n";
  }

  testSuite.subTest(t);
}


// Gauss-Lobatto points: end points, symmetry, order, roots of P_{p-1}^{(1,1)}, and
// agreement with the Gauss-Lobatto quadrature of dune-geometry
template<class R>
void testGaussLobattoPoints (TestSuite& testSuite)
{
  TestSuite t("Gauss-Lobatto points " + className<R>());
  using std::abs;
  const R eps = std::numeric_limits<R>::epsilon();
  t.checkThrow<RangeError>([] { gaussLobattoPoints<R>(0); }, "order 0");

  for (unsigned int p = 1; p <= 64; ++p) {
    const auto y = gaussLobattoPoints<R>(p);
    t.check(y.size() == p+1) << "p=" << p << ": " << y.size() << " points";
    t.check(y.front() == R(0) && y.back() == R(1)) << "p=" << p << ": end points";
    for (unsigned int k = 0; k < p; ++k)
      t.check(y[k] < y[k+1]) << "p=" << p << ": not sorted at " << k;
    for (unsigned int k = 0; 2*k <= p; ++k)
      t.check(y[p-k] == R(1) - y[k]) << "p=" << p << ": not symmetric at " << k;

    // the interior points are roots of P_p', with the reference computed in long double
    std::vector<std::array<long double,2>> jacobi(p);
    for (unsigned int k = 1; k < p; ++k) {
      const long double s = 2*(long double)(y[k]) - 1;
      Impl::LobattoPolynomials<long double>::evaluateJacobi<1>(p-1, 1, 1, s, jacobi);
      // distance to the root by one Newton step
      const long double distance = std::abs(jacobi[p-1][0] / jacobi[p-1][1]) / 2;
      t.check(distance <= 4 * (long double)(eps))
        << "p=" << p << " point " << k << ": distance to the root " << distance;
    }

    if constexpr(std::is_same_v<R,double>) {
      if (2*int(p)-1 <= QuadratureRules<double,1>::maxOrder(GeometryTypes::line, QuadratureType::GaussLobatto)) {
        const auto& rule = QuadratureRules<double,1>::rule(GeometryTypes::line, 2*p-1, QuadratureType::GaussLobatto);
        std::vector<double> positions;
        for (const auto& qp : rule)
          positions.push_back(qp.position()[0]);
        std::sort(positions.begin(), positions.end());
        t.check(positions.size() == p+1) << "p=" << p << ": quadrature with " << positions.size() << " points";
        for (std::size_t k = 0; k < std::min(positions.size(), y.size()); ++k)
          t.check(std::abs(positions[k] - y[k]) <= 4e-15)
            << "p=" << p << " point " << k << ": " << y[k] << " != " << positions[k] << " (quadrature)";
      }
    }
  }
  testSuite.subTest(t);
}


// Number, position and uniqueness of the interpolation points: point j lies in the interior
// of the sub-entity of shape function j, i.e., exactly the vertex functions of the vertices
// of this sub-entity are positive at the point.
template<class LFE>
void checkInterpolationPoints (TestSuite& t, const LFE& fe, const std::string& context)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);

  const auto points = fe.interpolationPoints();
  t.check(points.size() == fe.size()) << context << ": " << points.size() << " points for " << fe.size() << " functions";
  for (std::size_t j = 0; j < points.size() && j < fe.size(); ++j) {
    const auto& lk = fe.localCoefficients().localKey(j);
    std::vector<bool> inSubEntity(nVertices, false);
    for (int k = 0; k < re.size(lk.subEntity(), lk.codim(), dim); ++k)
      inSubEntity[re.subEntity(lk.subEntity(), lk.codim(), k, dim)] = true;
    const auto N = vertexFunctions<dim>(type, points[j]);
    for (int v = 0; v < nVertices; ++v)
      t.check(inSubEntity[v] ? N[v] > 1e-12 : std::abs(N[v]) <= 1e-14)
        << context << ": point " << j << " (" << lk << ") at " << points[j] << ", vertex function " << v << " = " << N[v];
  }
  for (std::size_t i = 0; i < points.size(); ++i)
    for (std::size_t j = i+1; j < points.size(); ++j)
      t.check((points[i] - points[j]).two_norm() > 1e-8) << context << ": points " << i << " and " << j << " coincide";
}

template<class LFE>
void testInterpolationPoints (TestSuite& testSuite, unsigned int maxOrder, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t("interpolation points " + shapeName(type));

  for (unsigned int p = 1; p <= maxOrder; ++p) {
    for (const auto& ids : permutations(nVertices, stride)) {
      LFE fe(p, orientationsFromIds<dim>(type, ids));
      checkInterpolationPoints(t, fe, "p=" + std::to_string(p));

      // documented order of the interior points: first direction fastest
      if (p >= 2 && !type.isPrism()) {
        std::vector<FieldVector<double,dim>> interiorPoints, expected;
        const auto all = fe.interpolationPoints();
        for (std::size_t j = 0; j < all.size(); ++j)
          if (fe.localCoefficients().localKey(j).codim() == 0)
            interiorPoints.push_back(all[j]);
        const auto gl1 = gaussLobattoPoints<double>(p);
        std::array<unsigned int,dim> i;
        i.fill(1);
        while (true) {
          FieldVector<double,dim> x;
          unsigned int sum = 0;
          for (int k = 0; k < dim; ++k) {
            x[k] = type.isCube() ? gl1[i[k]] : double(i[k])/p;
            sum += i[k];
          }
          if (type.isCube() || sum <= p-1)
            expected.push_back(x);
          int k = 0;
          for (; k < dim; ++k) {
            if (++i[k] <= p-1) break;
            i[k] = 1;
          }
          if (k == dim) break;
        }
        bool equal = interiorPoints.size() == expected.size();
        for (std::size_t j = 0; equal && j < expected.size(); ++j)
          equal = (interiorPoints[j] - expected[j]).two_norm() <= 1e-14;
        t.check(equal) << "p=" << p << ": interior points not in the documented order";
      }

      // edge points at the Gauss-Lobatto points, simplex interior points on the lattice a/p
      const auto gl = gaussLobattoPoints<double>(p);
      const auto points = fe.interpolationPoints();
      for (std::size_t j = 0; j < points.size(); ++j) {
        const auto& lk = fe.localCoefficients().localKey(j);
        const auto N = vertexFunctions<dim>(type, points[j]);
        if (int(lk.codim()) == dim-1 && dim > 1) {
          const double y = N[re.subEntity(lk.subEntity(), lk.codim(), 0, dim)];
          t.check(std::any_of(gl.begin(), gl.end(), [&](double g) { return std::abs(g - y) <= 1e-14; }))
            << "p=" << p << ": edge point " << points[j] << " is not a Gauss-Lobatto point";
        }
        if (lk.codim() == 0 && type.isSimplex() && dim > 1) {
          for (double lambda : N)
            t.check(std::abs(lambda*p - std::round(lambda*p)) <= 1e-12 && std::round(lambda*p) >= 1)
              << "p=" << p << ": interior point " << points[j] << " is not an interior lattice point";
        }
      }

      // the full Gauss-Lobatto tensor grid on cubes of uniform order
      if (type.isCube()) {
        const auto y = gaussLobattoPoints<double>(p);
        auto points = fe.interpolationPoints();
        const auto less = [](const auto& a, const auto& b) {
          return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end(),
            [](double u, double v) { return u < v - 1e-12; });
        };
        std::sort(points.begin(), points.end(), less);
        std::vector<FieldVector<double,dim>> grid;
        std::array<unsigned int,dim> i{};
        while (true) {
          FieldVector<double,dim> x;
          for (int k = 0; k < dim; ++k)
            x[k] = y[i[k]];
          grid.push_back(x);
          int k = 0;
          for (; k < dim; ++k) {
            if (++i[k] <= p) break;
            i[k] = 0;
          }
          if (k == dim) break;
        }
        std::sort(grid.begin(), grid.end(), less);
        bool equal = points.size() == grid.size();
        for (std::size_t j = 0; equal && j < grid.size(); ++j)
          equal = (points[j] - grid[j]).two_norm() <= 1e-14;
        t.check(equal) << "p=" << p << ": not the Gauss-Lobatto tensor grid";
      }
    }
  }

  // variable orders
  if constexpr(dim > 1) {
    for (unsigned int p = 2; p <= std::min(maxOrder,5u); ++p) {
      LobattoOrders<dim> orders(p);
      for (int c = 1; c < dim; ++c)
        for (int i = 0; i < re.size(c); ++i)
          orders.set(i, c, 1 + (i + c + p) % (p + 1));
      if (!type.isSimplex())
        for (int k = 0; k < dim; ++k)
          orders.setInterior(k, 1 + (k + p) % (p + 2));
      for (const auto& ids : permutations(nVertices, 3*stride)) {
        LFE fe(orders, orientationsFromIds<dim>(type, ids));
        checkInterpolationPoints(t, fe, "variable orders p=" + std::to_string(p));
      }
    }
  }

  testSuite.subTest(t);
}


// Physical position of the reference point x of an element whose vertex v has the global id
// ids[v]: the vertex with id i is placed at a fixed position depending on i only. On a
// sub-entity, the position only depends on the ids of its vertices.
template<int dim>
FieldVector<double,3> physicalPosition (GeometryType type, const std::vector<int>& ids, const FieldVector<double,dim>& x)
{
  const auto N = vertexFunctions<dim>(type, x);
  FieldVector<double,3> y(0.0);
  for (std::size_t v = 0; v < N.size(); ++v) {
    const int i = ids[v];
    y.axpy(N[v], FieldVector<double,3>{std::sin(1.3*i + 0.2), std::cos(2.1*i + 0.5), std::sin(0.7*i*i + 1.1)});
  }
  return y;
}

// The interpolation points of edges and faces, at the physical positions, for elements with
// all (or every `stride`th) vertex numbering: (sorted ids of the sub-entity) -> points in order.
using PointReference = std::map<std::vector<int>, std::vector<FieldVector<double,3>>>;

template<class LFE, class Orders>
void collectPoints (TestSuite& t, const Orders& orders, int stride, PointReference& reference, std::size_t& comparisons)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  for (const auto& ids : permutations(re.size(dim), stride)) {
    LFE fe(orders, orientationsFromIds<dim>(type, ids));
    const auto points = fe.interpolationPoints();
    for (int c = 1; c < dim; ++c) {
      for (int i = 0; i < re.size(c); ++i) {
        std::vector<int> key;
        for (int k = 0; k < re.size(i,c,dim); ++k)
          key.push_back(ids[re.subEntity(i,c,k,dim)]);
        std::sort(key.begin(), key.end());
        // as in collectTraces, distinguish quadrilaterals with the same vertex ids but a
        // different adjacency by the id of the vertex diagonal to the smallest id
        if (re.type(i,c).isQuadrilateral()) {
          int a = 0;
          while (ids[re.subEntity(i,c,a,dim)] != key[0]) ++a;
          key.push_back(ids[re.subEntity(i,c,3-a,dim)]);
        }
        std::vector<FieldVector<double,3>> entityPoints;
        for (std::size_t j = 0; j < fe.size(); ++j) {
          const auto& lk = fe.localCoefficients().localKey(j);
          if (int(lk.codim()) == c && int(lk.subEntity()) == i)
            entityPoints.push_back(physicalPosition<dim>(type, ids, points[j]));
        }
        auto [it,inserted] = reference.try_emplace(key, entityPoints);
        if (!inserted) {
          ++comparisons;
          bool equal = it->second.size() == entityPoints.size();
          for (std::size_t q = 0; equal && q < entityPoints.size(); ++q)
            equal = (it->second[q] - entityPoints[q]).two_norm() <= 1e-12;
          t.check(equal) << shapeName(type) << " codim " << c << " sub-entity " << i << ": points differ";
        }
      }
    }
  }
}

// Elements sharing an edge or face have the same interpolation points on it, in the same order,
// for all vertex numberings and between element shapes, also with anisotropic face orders.
void testPointCorrespondence (TestSuite& testSuite)
{
  TestSuite t("interpolation points of neighbors");
  using Tri = LobattoSimplexLocalFiniteElement<double,double,2>;
  using Quad = LobattoCubeLocalFiniteElement<double,double,2>;
  using Tet = LobattoSimplexLocalFiniteElement<double,double,3>;
  using Hex = LobattoCubeLocalFiniteElement<double,double,3>;
  using Prism = LobattoPrismLocalFiniteElement<double,double>;
  for (unsigned int p = 2; p <= 5; ++p) {
    PointReference reference2d, reference3d;
    std::size_t comparisons = 0;
    collectPoints<Tri>(t, LobattoHomogeneousOrders<2>(p), 1, reference2d, comparisons);
    collectPoints<Quad>(t, LobattoHomogeneousOrders<2>(p), 1, reference2d, comparisons);
    collectPoints<Tet>(t, LobattoHomogeneousOrders<3>(p), 1, reference3d, comparisons);
    collectPoints<Prism>(t, LobattoHomogeneousOrders<3>(p), 1, reference3d, comparisons);
    collectPoints<Hex>(t, LobattoHomogeneousOrders<3>(p), 37, reference3d, comparisons);
    t.check(comparisons > 0, "Nothing compared");
  }
  for (auto [q0,q1] : {std::pair{2u,4u}, std::pair{5u,3u}}) {
    PointReference reference;
    std::size_t comparisons = 0;
    LobattoOrders<3> orders(4u);
    for (int i = 0; i < 6; ++i) {
      orders.set(i, 1, 0, q0);
      orders.set(i, 1, 1, q1);
    }
    collectPoints<Hex>(t, orders, 37, reference, comparisons);
    collectPoints<Prism>(t, orders, 1, reference, comparisons);
    t.check(comparisons > 0, "Nothing compared");
  }
  testSuite.subTest(t);
}


// The sampling interpolant matches the function at all interpolation points
template<class LFE>
void testSamplingInterpolation (TestSuite& testSuite, unsigned int maxOrder, int stride, const std::string& name)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t("sampling interpolation " + name);

  auto check = [&](const LFE& fe, const std::string& context) {
    std::vector<double> coeffs;
    std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
    fe.localInterpolation().interpolate(&smoothFunction<dim>, coeffs);
    for (const auto& x : fe.interpolationPoints()) {
      fe.localBasis().evaluateFunction(x, values);
      double fh = 0;
      for (std::size_t j = 0; j < fe.size(); ++j)
        fh += coeffs[j] * values[j][0];
      t.check(std::abs(fh - smoothFunction<dim>(x)) <= 1e-10)
        << context << ": interpolant " << fh << " != " << smoothFunction<dim>(x) << " at " << x;
    }
  };

  for (unsigned int p = 1; p <= maxOrder; ++p)
    for (const auto& ids : permutations(nVertices, stride))
      check(LFE(p, orientationsFromIds<dim>(type, ids)), "p=" + std::to_string(p));

  if constexpr(dim > 1) {
    for (unsigned int p = 2; p <= std::min(maxOrder,5u); ++p) {
      LobattoOrders<dim> orders(p);
      for (int c = 1; c < dim; ++c)
        for (int i = 0; i < re.size(c); ++i)
          orders.set(i, c, 1 + (i + c + p) % (p + 1));
      if (!type.isSimplex())
        for (int k = 0; k < dim; ++k)
          orders.setInterior(k, 1 + (k + p) % (p + 2));
      for (const auto& ids : permutations(nVertices, 3*stride))
        check(LFE(orders, orientationsFromIds<dim>(type, ids)), "variable orders p=" + std::to_string(p));
    }
  }
  testSuite.subTest(t);
}


// Condition numbers (maximum norm) of the collocation matrices of the interior shape functions at
// their sample points, for the standalone element of each shape
template<class LFE>
void testSamplingConditioning (TestSuite& testSuite, unsigned int maxOrder, double bound)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  TestSuite t("sampling conditioning " + shapeName(type));
  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  for (unsigned int p = 1; p <= maxOrder; ++p) {
    LFE fe(p);
    const auto points = fe.interpolationPoints();
    std::vector<std::size_t> interior;
    for (std::size_t j = 0; j < fe.size(); ++j)
      if (fe.localCoefficients().localKey(j).codim() == 0)
        interior.push_back(j);
    const std::size_t n = interior.size();
    if (n == 0)
      continue;
    DynamicMatrix<double> V(n, n);
    for (std::size_t q = 0; q < n; ++q) {
      fe.localBasis().evaluateFunction(points[interior[q]], values);
      for (std::size_t l = 0; l < n; ++l)
        V[q][l] = values[interior[l]][0];
    }
    const double norm = V.infinity_norm();
    V.invert();
    const double condition = norm * V.infinity_norm();
    t.check(condition <= bound) << "p=" << p << ": condition number " << condition;
    if (std::getenv("LOBATTO_VERBOSE"))
      std::cout << "sampling conditioning " << shapeName(type) << " p=" << p << " (" << n << " functions): " << condition << "\n";
  }
  testSuite.subTest(t);
}


template<class LFE>
void testAll (TestSuite& testSuite, unsigned int maxOrderFE, int stride)
{
  testBoundaryVanishing<LFE>(testSuite, maxOrderFE+1, stride);
  testLocalFE<LFE>(testSuite, maxOrderFE, stride);
  for (unsigned int p = 1; p <= maxOrderFE+1; ++p)
    testTraceConsistency<LFE>(testSuite, p, 1);
  testPolynomialReproduction<LFE>(testSuite, maxOrderFE);
  testHierarchy<LFE>(testSuite, maxOrderFE+1);
}


int main (int argc, char** argv)
{
  TestSuite testSuite;

  testProjectionCache(testSuite);
  testShapeDataCache(testSuite);
  testCacheKeys<LobattoCubeLocalFiniteElement<double,double,1>>(testSuite, 5, 1);
  testCacheKeys<LobattoCubeLocalFiniteElement<double,double,2>>(testSuite, 5, 1);
  testCacheKeys<LobattoSimplexLocalFiniteElement<double,double,2>>(testSuite, 6, 1);
  testCacheKeys<LobattoSimplexLocalFiniteElement<double,double,3>>(testSuite, 5, 1);
  testCacheKeys<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4, 997);
  testCacheKeys<LobattoPrismLocalFiniteElement<double,double>>(testSuite, 4, 23);
  testOrderValidation(testSuite);
  testModeOrdering(testSuite);

  testJacobi<float>(testSuite);
  testJacobi<double>(testSuite);
  testJacobi<long double>(testSuite);
  testLobatto1d<float>(testSuite);
  testLobatto1d<double>(testSuite);
  testLobatto1d<long double>(testSuite);
  testLobatto1dValues(testSuite);
  testScaledJacobiPartials<float>(testSuite);
  testScaledJacobiPartials<double>(testSuite);
  testScaledJacobiPartials<long double>(testSuite);
  testSimplexFactors<float>(testSuite);
  testSimplexFactors<double>(testSuite);
  testSimplexFactors<long double>(testSuite);

  testAll<LobattoCubeLocalFiniteElement<double,double,1>>(testSuite, 10, 1);
  testAll<LobattoSimplexLocalFiniteElement<double,double,1>>(testSuite, 10, 1);
  testAll<LobattoCubeLocalFiniteElement<double,double,2>>(testSuite, 6, 5);
  testAll<LobattoSimplexLocalFiniteElement<double,double,2>>(testSuite, 6, 1);
  testAll<LobattoSimplexLocalFiniteElement<double,double,3>>(testSuite, 5, 5);

  testTetrahedronFaceRestriction(testSuite, 8);

  // prism: all 720 vertex numberings for the traces, every 7th for the other tests
  using Prism = LobattoPrismLocalFiniteElement<double,double>;
  testAll<Prism>(testSuite, 4, 7);
  testEntityVertexOrder<LobattoSimplexLocalFiniteElement<double,double,3>>(testSuite, 1);
  testEntityVertexOrder<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 37);
  testEntityVertexOrder<Prism>(testSuite, 1);
  for (unsigned int p = 1; p <= 4; ++p)
    testTracesBetweenShapes(testSuite, p);

  // anisotropic orders with the face orders in the oriented frame (step 3b)
  testAnisotropicFaceTraces(testSuite);
  using Hex3 = LobattoCubeLocalFiniteElement<double,double,3>;
  testAnisotropicReproduction<Hex3>(testSuite, {2,3,4}, 997);
  testAnisotropicReproduction<Hex3>(testSuite, {5,1,3}, 1999);
  testAnisotropicReproduction<Prism>(testSuite, {2,2,5}, 23);
  testAnisotropicReproduction<Prism>(testSuite, {5,5,2}, 23);
  testAnisotropicReproduction<Prism>(testSuite, {4,4,1}, 41);

  // For hexahedra, only test a subset of the 8! vertex permutations
  testBoundaryVanishing<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4, 401);
  testLocalFE<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 3, 4001);
  for (unsigned int p = 1; p <= 4; ++p)
    testTraceConsistency<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, p, 37);
  testPolynomialReproduction<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4);
  testHierarchy<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4);

  // interpolation (step 3)
  using H1 = LobattoH1SeminormInterpolation;
  using Line = LobattoCubeLocalFiniteElement<double,double,1>;
  using LineH1 = LobattoCubeLocalFiniteElement<double,double,1,H1>;
  using Quad = LobattoCubeLocalFiniteElement<double,double,2>;
  using QuadH1 = LobattoCubeLocalFiniteElement<double,double,2,H1>;
  using Hex = LobattoCubeLocalFiniteElement<double,double,3>;
  using HexH1 = LobattoCubeLocalFiniteElement<double,double,3,H1>;
  using Tri = LobattoSimplexLocalFiniteElement<double,double,2>;
  using TriH1 = LobattoSimplexLocalFiniteElement<double,double,2,H1>;
  using Tet = LobattoSimplexLocalFiniteElement<double,double,3>;
  using TetH1 = LobattoSimplexLocalFiniteElement<double,double,3,H1>;
  using PrismH1 = LobattoPrismLocalFiniteElement<double,double,H1>;

  testInterpolationOfModes<Line>(testSuite, 10, 1, "line L2");
  testInterpolationOfModes<LineH1>(testSuite, 10, 1, "line H1");
  testInterpolationOfModes<Quad>(testSuite, 5, 5, "quadrilateral L2");
  testInterpolationOfModes<QuadH1>(testSuite, 5, 5, "quadrilateral H1");
  testInterpolationOfModes<Tri>(testSuite, 6, 1, "triangle L2");
  testInterpolationOfModes<TriH1>(testSuite, 6, 1, "triangle H1");
  testInterpolationOfModes<Tet>(testSuite, 5, 5, "tetrahedron L2");
  testInterpolationOfModes<TetH1>(testSuite, 5, 5, "tetrahedron H1");
  testInterpolationOfModes<Hex>(testSuite, 3, 4001, "hexahedron L2");
  testInterpolationOfModes<HexH1>(testSuite, 3, 4001, "hexahedron H1");
  testInterpolationOfModes<Prism>(testSuite, 4, 29, "prism L2");
  testInterpolationOfModes<PrismH1>(testSuite, 4, 29, "prism H1");

  testSharedCoefficients<Line>(testSuite, 8, 1, "line L2");
  testSharedCoefficients<LineH1>(testSuite, 8, 1, "line H1");
  testSharedCoefficients<Quad>(testSuite, 6, 1, "quadrilateral L2");
  testSharedCoefficients<QuadH1>(testSuite, 6, 1, "quadrilateral H1");
  testSharedCoefficients<Tri>(testSuite, 6, 1, "triangle L2");
  testSharedCoefficients<TriH1>(testSuite, 6, 1, "triangle H1");
  testSharedCoefficients<Tet>(testSuite, 5, 1, "tetrahedron L2");
  testSharedCoefficients<TetH1>(testSuite, 5, 1, "tetrahedron H1");
  testSharedCoefficients<Hex>(testSuite, 4, 1, "hexahedron L2");
  testSharedCoefficients<HexH1>(testSuite, 4, 1, "hexahedron H1");
  testSharedCoefficients<Prism>(testSuite, 5, 1, "prism L2");
  testSharedCoefficients<PrismH1>(testSuite, 5, 1, "prism H1");
  testVariableOrderSharedCoefficients<QuadH1>(testSuite, 5, "quadrilateral H1");
  testVariableOrderSharedCoefficients<Tri>(testSuite, 5, "triangle L2");
  testVariableOrderSharedCoefficients<TetH1>(testSuite, 4, "tetrahedron H1");
  testVariableOrderSharedCoefficients<Hex>(testSuite, 3, "hexahedron L2");
  testVariableOrderSharedCoefficients<Prism>(testSuite, 4, "prism L2");

  testInterpolationCopies<Quad>(testSuite, 3, "quadrilateral L2");
  testInterpolationCopies<TetH1>(testSuite, 4, "tetrahedron H1");
  testInterpolationCopies<Hex>(testSuite, 2, "hexahedron L2");
  testInterpolationCopies<PrismH1>(testSuite, 3, "prism H1");

  testH1Interpolation<LineH1>(testSuite, 10, "line");
  testH1Interpolation<QuadH1>(testSuite, 6, "quadrilateral");
  testH1Interpolation<TriH1>(testSuite, 6, "triangle");
  testH1Interpolation<TetH1>(testSuite, 5, "tetrahedron");
  testH1Interpolation<HexH1>(testSuite, 4, "hexahedron");
  testH1Interpolation<PrismH1>(testSuite, 5, "prism");

  // point sets and sampling interpolation (step 4)
  testGaussLobattoPoints<float>(testSuite);
  testGaussLobattoPoints<double>(testSuite);
  testGaussLobattoPoints<long double>(testSuite);
  testInterpolationPoints<Line>(testSuite, 10, 1);
  testInterpolationPoints<Quad>(testSuite, 6, 5);
  testInterpolationPoints<Tri>(testSuite, 6, 1);
  testInterpolationPoints<Tet>(testSuite, 5, 5);
  testInterpolationPoints<Hex>(testSuite, 4, 4001);
  testInterpolationPoints<Prism>(testSuite, 5, 29);
  testPointCorrespondence(testSuite);

  using S = LobattoSamplingInterpolation;
  using LineS = LobattoCubeLocalFiniteElement<double,double,1,S>;
  using QuadS = LobattoCubeLocalFiniteElement<double,double,2,S>;
  using HexS = LobattoCubeLocalFiniteElement<double,double,3,S>;
  using TriS = LobattoSimplexLocalFiniteElement<double,double,2,S>;
  using TetS = LobattoSimplexLocalFiniteElement<double,double,3,S>;
  using PrismS = LobattoPrismLocalFiniteElement<double,double,S>;
  testSamplingInterpolation<LineS>(testSuite, 10, 1, "line");
  testSamplingInterpolation<QuadS>(testSuite, 6, 5, "quadrilateral");
  testSamplingInterpolation<TriS>(testSuite, 6, 1, "triangle");
  testSamplingInterpolation<TetS>(testSuite, 5, 5, "tetrahedron");
  testSamplingInterpolation<HexS>(testSuite, 4, 4001, "hexahedron");
  testSamplingInterpolation<PrismS>(testSuite, 5, 29, "prism");
  testInterpolationOfModes<LineS>(testSuite, 10, 1, "line sampling");
  testInterpolationOfModes<QuadS>(testSuite, 5, 5, "quadrilateral sampling");
  testInterpolationOfModes<TriS>(testSuite, 6, 1, "triangle sampling");
  testInterpolationOfModes<TetS>(testSuite, 5, 5, "tetrahedron sampling");
  testInterpolationOfModes<HexS>(testSuite, 3, 4001, "hexahedron sampling");
  testInterpolationOfModes<PrismS>(testSuite, 4, 29, "prism sampling");
  testSharedCoefficients<QuadS>(testSuite, 6, 1, "quadrilateral sampling");
  testSharedCoefficients<TriS>(testSuite, 6, 1, "triangle sampling");
  testSharedCoefficients<TetS>(testSuite, 5, 1, "tetrahedron sampling");
  testSharedCoefficients<HexS>(testSuite, 4, 1, "hexahedron sampling");
  testSharedCoefficients<PrismS>(testSuite, 5, 1, "prism sampling");
  testVariableOrderSharedCoefficients<TetS>(testSuite, 4, "tetrahedron sampling");
  testInterpolationCopies<TriS>(testSuite, 4, "triangle sampling");
  testInterpolationCopies<HexS>(testSuite, 2, "hexahedron sampling");
  testPolynomialReproduction<QuadS>(testSuite, 6);
  testPolynomialReproduction<TriS>(testSuite, 6);
  testPolynomialReproduction<TetS>(testSuite, 5);
  testPolynomialReproduction<HexS>(testSuite, 4);
  testPolynomialReproduction<PrismS>(testSuite, 4);
  testAnisotropicReproduction<HexS>(testSuite, {2,3,4}, 997);
  testAnisotropicReproduction<PrismS>(testSuite, {5,5,2}, 23);
  // bounds about 2-3 times the observed values; the interior lattice points of
  // simplices give an exponential growth (about 2 per order)
  testSamplingConditioning<Line>(testSuite, 19, 150);
  testSamplingConditioning<Quad>(testSuite, 19, 1e4);
  testSamplingConditioning<Hex>(testSuite, 10, 3e4);
  testSamplingConditioning<Tri>(testSuite, 19, 1e6);
  testSamplingConditioning<Tet>(testSuite, 12, 2e4);
  testSamplingConditioning<Prism>(testSuite, 10, 5e4);

  testPolynomialReproduction<QuadH1>(testSuite, 6);
  testPolynomialReproduction<TriH1>(testSuite, 6);
  testPolynomialReproduction<TetH1>(testSuite, 5);
  testPolynomialReproduction<HexH1>(testSuite, 4);
  testPolynomialReproduction<PrismH1>(testSuite, 5);

  return testSuite.exit();
}
