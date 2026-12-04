// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_LOBATTO1D_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_LOBATTO1D_HH

#include <array>
#include <cassert>
#include <cmath>

namespace Dune {
namespace Impl {

  /**
   * \brief One-dimensional Lobatto shape functions and their kernel functions
   *
   * The definitions follow
   *
   *   P. Šolín, K. Segeth, I. Doležel: "Higher-Order Finite Element Methods",
   *   Chapman & Hall/CRC, 2004, Section 1.2.3.
   *
   * In contrast to the book, the Lobatto functions `l_k` are defined on the
   * interval [0,1]. With `s = 2y-1` and the Jacobi polynomials `P_n^{(a,b)}` on [-1,1]
   * (weight `(1-s)^a (1+s)^b`, `P_n = P_n^{(0,0)}` the Legendre polynomials):
   *
   * - `l_0(y) = 1-y`, `l_1(y) = y`,
   * - `l_k(y) = y (1-y) phi_{k-2}(s)` for `k >= 2`, with the kernel functions
   * - `phi_r(s) = -sqrt(2(2r+3))/(r+1) P_r^{(1,1)}(s)`.
   *
   * Equivalently, `l_k = (P_k(s) - P_{k-2}(s)) / sqrt(2(2k-1))` for `k >= 2`, and the
   * derivatives with respect to `y` are
   *
   * - `l_k'(y) = sqrt(2(2k-1)) P_{k-1}(s)`,
   * - `l_k''(y) = 2 sqrt(2(2k-1)) P_{k-1}'(s)`.
   *
   * All functions are evaluated by three-term recurrences of the Jacobi polynomials,
   * for all indices up to a given maximum at once. The values of `l_k` use the factored
   * form, which preserves the zeros at the end points. The derivatives use the Legendre
   * identities above, so no product rule is involved.
   *
   * The output containers `out` are random access ranges of `std::array<R,d+1>`-like
   * entries, where `out[k][j]` receives the `j`th derivative of the `k`th function. They
   * must provide at least `nMax+1` entries for the maximal index `nMax` of the call.
   *
   * \tparam R  Number type of the arithmetic and of the returned values. It must be
   *            constructible from integers and provide `sqrt` (found by ADL or in
   *            namespace `std`) for the normalization constants.
   */
  template<class R>
  struct LobattoPolynomials
  {
    //! Maximal index of a Lobatto function `l_k` supported by the local bases
    static constexpr unsigned int maxOrder = 19;

    //! Maximal index of a kernel function `phi_r` supported by the local bases
    static constexpr unsigned int maxKernelOrder = maxOrder-2;

    //! Coefficients of the recurrence `P_n = (a s + b) P_{n-1} - c P_{n-2}`
    struct JacobiCoefficients
    {
      R a, b, c;
    };

    /**
     * \brief Recurrence coefficients of the Jacobi polynomials `P_n^{(alpha,beta)}`
     *
     * For `n = 1` the coefficient `c` is zero, i.e., `P_1 = a s + b`.
     *
     * \param n      Degree of the polynomial to compute, `n >= 1`
     * \param alpha  Integer Jacobi parameter `alpha >= 0`
     * \param beta   Integer Jacobi parameter `beta >= 0`
     */
    static JacobiCoefficients jacobiCoefficients (unsigned int n, int alpha, int beta)
    {
      assert(n >= 1 && alpha >= 0 && beta >= 0);
      const long long ab = alpha + beta;
      if (n == 1)
        return { R(ab+2) / R(2), R(alpha-beta) / R(2), R(0) };

      // 2n(n+a+b)(2n+a+b-2) P_n = (2n+a+b-1) [(2n+a+b)(2n+a+b-2) s + a^2-b^2] P_{n-1}
      //                          - 2(n+a-1)(n+b-1)(2n+a+b) P_{n-2}
      const long long nn = n, m = 2*nn + ab;
      const long long den = 2*nn*(nn+ab);
      return { R((m-1)*m) / R(den),
               R((m-1)*(ab)*(alpha-beta)) / R(den*(m-2)),
               R(2*(nn+alpha-1)*(nn+beta-1)*m) / R(den*(m-2)) };
    }

    /**
     * \brief Evaluate `P_n^{(alpha,beta)}(s)` and its first `d` derivatives w.r.t. `s`
     *
     * The derivatives are computed by differentiating the three-term recurrence.
     *
     * \param nMax  Maximal degree, `out[n][j]` is set for `n = 0,...,nMax` and `j = 0,...,d`
     */
    template<int d, class Out>
    static void evaluateJacobi (unsigned int nMax, int alpha, int beta, R s, Out&& out)
    {
      jacobiSweep<d>(nMax, s, [&](unsigned int n) { return jacobiCoefficients(n, alpha, beta); },
                     [&](unsigned int n, int j) -> R& { return out[n][j]; });
    }

    /**
     * \brief Evaluate the scaled Jacobi polynomials `J_n(s,t) = t^n P_n^{(alpha,beta)}(s/t)`
     *
     * The functions are evaluated as polynomials in `(s,t)` by the homogenized recurrence,
     * so `t = 0` is admissible. The argument type `T` may be any type with the operations
     * `T+T`, `T*T`, and `R*T` that is constructible from `R`.
     *
     * \param nMax  Maximal degree, `out[n]` is set for `n = 0,...,nMax`
     */
    template<class T, class Out>
    static void evaluateScaledJacobi (unsigned int nMax, int alpha, int beta,
                                      const T& s, const T& t, Out&& out)
    {
      out[0] = T(R(1));
      if (nMax == 0)
        return;
      const auto c1 = jacobiCoefficients(1, alpha, beta);
      out[1] = c1.a*s + c1.b*t;
      const T t2 = t*t;
      for (unsigned int n = 2; n <= nMax; ++n) {
        const auto c = jacobiCoefficients(n, alpha, beta);
        out[n] = (c.a*s + c.b*t) * out[n-1] + (-c.c) * (t2 * out[n-2]);
      }
    }

    /**
     * \brief Evaluate the kernel functions `phi_r(s)` and their first `d` derivatives w.r.t. `s`
     *
     * \param rMax  Maximal index, `out[r][j]` is set for `r = 0,...,rMax` and `j = 0,...,d`
     */
    template<int d, class Out>
    static void evaluateKernel (unsigned int rMax, R s, Out&& out)
    {
      jacobiSweep<d>(rMax, s, tabulatedCoefficients<1>(rMax),
                     [&](unsigned int n, int j) -> R& { return out[n][j]; });
      for (unsigned int r = 0; r <= rMax; ++r) {
        const R factor = -normalization(r+2) / R(r+1);
        for (int j = 0; j <= d; ++j)
          out[r][j] *= factor;
      }
    }

    /**
     * \brief Evaluate the Lobatto functions `l_k(y)` and their first `d` derivatives w.r.t. `y`
     *
     * \param p  Maximal index, `out[k][j]` is set for `k = 0,...,p` and `j = 0,...,d`
     */
    template<int d, class Out>
    static void evaluate (unsigned int p, R y, Out&& out)
    {
      static_assert(d >= 0 && d <= 2, "Only derivatives up to order 2 are implemented");
      const R s = 2*y - 1;
      if (p >= 2) {
        // values: l_k = y (1-y) phi_{k-2}(s)
        jacobiSweep<0>(p-2, s, tabulatedCoefficients<1>(p-2),
                       [&](unsigned int n, int) -> R& { return out[n+2][0]; });
        const R w = y * (1 - y);
        for (unsigned int k = 2; k <= p; ++k)
          out[k][0] *= -normalization(k) / R(k-1) * w;

        // derivatives: l_k^{(j)} = 2^{j-1} sqrt(2(2k-1)) P_{k-1}^{(j-1)}(s)
        if constexpr(d >= 1) {
          jacobiSweep<d-1>(p-1, s, tabulatedCoefficients<0>(p-1),
                           [&](unsigned int n, int j) -> R& { return out[n+1][j+1]; });
          for (unsigned int k = 2; k <= p; ++k) {
            const R c = normalization(k);
            out[k][1] *= c;
            if constexpr(d >= 2)
              out[k][2] *= 2*c;
          }
        }
      }

      out[0][0] = 1 - y;
      if constexpr(d >= 1) out[0][1] = R(-1);
      if constexpr(d >= 2) out[0][2] = R(0);
      if (p >= 1) {
        out[1][0] = y;
        if constexpr(d >= 1) out[1][1] = R(1);
        if constexpr(d >= 2) out[1][2] = R(0);
      }
    }

    //! The normalization constant `sqrt(2(2k-1))` of `l_k` for `k >= 1`
    static R normalization (unsigned int k)
    {
      using std::sqrt;
      static const auto table = []{
        std::array<R,tableSize> t;
        t[0] = R(0);
        for (unsigned int i = 1; i < tableSize; ++i)
          t[i] = sqrt(R(2*(2*i-1)));
        return t;
      }();
      assert(k >= 1);
      return k < tableSize ? table[k] : R(sqrt(R(2*(2*k-1))));
    }

  private:
    static constexpr unsigned int tableSize = maxOrder+2;

    // Recurrence coefficients of P_n^{(a,a)}, tabulated for small n
    template<int a>
    static auto tabulatedCoefficients (unsigned int nMax)
    {
      static const auto table = []{
        std::array<JacobiCoefficients,tableSize> t;
        t[0] = {R(0), R(0), R(0)};
        for (unsigned int n = 1; n < tableSize; ++n)
          t[n] = jacobiCoefficients(n, a, a);
        return t;
      }();
      const bool tabulated = nMax < tableSize;
      return [&t = table, tabulated](unsigned int n) {
        return tabulated ? t[n] : jacobiCoefficients(n, a, a);
      };
    }

    // Three-term recurrence of the Jacobi polynomials and its first d derivatives, with
    // the coefficients given by coeff(n), storing the jth derivative of P_n in at(n,j)
    template<int d, class Coeff, class At>
    static void jacobiSweep (unsigned int nMax, R s, Coeff&& coeff, At&& at)
    {
      std::array<R,d+1> pm2, pm1, pn;
      for (int j = 0; j <= d; ++j) {
        pm2[j] = R(0);
        pm1[j] = R(j == 0 ? 1 : 0);
        at(0,j) = pm1[j];
      }

      for (unsigned int n = 1; n <= nMax; ++n) {
        const JacobiCoefficients c = coeff(n);
        const R lin = c.a*s + c.b;
        pn[0] = lin*pm1[0] - c.c*pm2[0];
        if constexpr(d >= 1)
          pn[1] = c.a*pm1[0] + lin*pm1[1] - c.c*pm2[1];
        if constexpr(d >= 2)
          pn[2] = 2*c.a*pm1[1] + lin*pm1[2] - c.c*pm2[2];
        for (int j = 0; j <= d; ++j) {
          at(n,j) = pn[j];
          pm2[j] = pm1[j];
          pm1[j] = pn[j];
        }
      }
    }
  };

} // end namespace Impl
} // end namespace Dune

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_LOBATTO1D_HH
