// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#include <config.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include <dune/common/classname.hh>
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
  TestSuite t(std::string("testFE ") + (type.isCube() ? "cube" : "simplex") + std::to_string(dim) + "d");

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
      if (type.isCube())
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


// Check that the shape functions associated to a sub-entity coincide on this
// sub-entity when viewed from elements with different local vertex orders. This
// is the property that is needed for a conforming global basis.
template<class LFE>
void testTraceConsistency (TestSuite& testSuite, unsigned int p, int stride)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const auto& re = referenceElement<double,dim>(type);
  const int nVertices = re.size(dim);
  TestSuite t(std::string("trace consistency ") + (type.isCube() ? "cube" : "simplex") + std::to_string(dim) + "d");

  // weights for test points on the sub-entities, attached to the sorted vertex ids
  const std::vector<std::array<double,4>> weights = {
    {0.6, 0.3, 0.1, 0.0}, {0.2, 0.5, 0.3, 0.0}, {0.1, 0.2, 0.3, 0.4}, {0.4, 0.1, 0.25, 0.25}
  };

  // reference values: (sorted ids of sub-entity, dof index, point index) -> value
  std::map<std::tuple<std::vector<int>,unsigned int,std::size_t>, double> reference;
  std::size_t comparisons = 0;

  std::vector<typename LFE::Traits::LocalBasisType::Traits::RangeType> values;
  for (const auto& ids : permutations(nVertices, stride)) {
    LFE fe(p, orientationsFromIds<dim>(type, ids));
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
                << " ids " << ids[0] << ids[1] << "...: " << it->second << " != " << values[j][0];
            }
          }
        }
      }
    }
  }
  t.check(dim == 1 || p < 2 || comparisons > 0, "Nothing compared");

  testSuite.subTest(t);
}


// Check that polynomials are reproduced by the interpolation
template<class LFE>
void testPolynomialReproduction (TestSuite& testSuite, unsigned int maxOrder)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  const int nVertices = referenceElement<double,dim>(type).size(dim);
  TestSuite t(std::string("polynomial reproduction ") + (type.isCube() ? "cube" : "simplex") + std::to_string(dim) + "d");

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
      if ((type.isCube() && maxE <= p) || (!type.isCube() && total <= p))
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


// The shape functions of order p are also shape functions of order p+1 with the same local key
template<class LFE>
void testHierarchy (TestSuite& testSuite, unsigned int maxOrder)
{
  constexpr int dim = LFE::Traits::LocalBasisType::Traits::dimDomain;
  const GeometryType type = LFE::type();
  TestSuite t(std::string("hierarchy ") + (type.isCube() ? "cube" : "simplex") + std::to_string(dim) + "d");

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


template<class LFE>
void testAll (TestSuite& testSuite, unsigned int maxOrderFE, int stride)
{
  testLocalFE<LFE>(testSuite, maxOrderFE, stride);
  for (unsigned int p = 1; p <= maxOrderFE+1; ++p)
    testTraceConsistency<LFE>(testSuite, p, 1);
  testPolynomialReproduction<LFE>(testSuite, maxOrderFE);
  testHierarchy<LFE>(testSuite, maxOrderFE+1);
}


int main (int argc, char** argv)
{
  TestSuite testSuite;

  testJacobi<float>(testSuite);
  testJacobi<double>(testSuite);
  testJacobi<long double>(testSuite);
  testLobatto1d<float>(testSuite);
  testLobatto1d<double>(testSuite);
  testLobatto1d<long double>(testSuite);
  testLobatto1dValues(testSuite);

  testAll<LobattoCubeLocalFiniteElement<double,double,1>>(testSuite, 10, 1);
  testAll<LobattoSimplexLocalFiniteElement<double,double,1>>(testSuite, 10, 1);
  testAll<LobattoCubeLocalFiniteElement<double,double,2>>(testSuite, 6, 5);
  testAll<LobattoSimplexLocalFiniteElement<double,double,2>>(testSuite, 6, 1);
  testAll<LobattoSimplexLocalFiniteElement<double,double,3>>(testSuite, 5, 5);

  // For hexahedra, only test a subset of the 8! vertex permutations
  testLocalFE<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 3, 4001);
  for (unsigned int p = 1; p <= 4; ++p)
    testTraceConsistency<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, p, 37);
  testPolynomialReproduction<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4);
  testHierarchy<LobattoCubeLocalFiniteElement<double,double,3>>(testSuite, 4);

  return testSuite.exit();
}
