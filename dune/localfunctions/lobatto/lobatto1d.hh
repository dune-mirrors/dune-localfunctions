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

    //! Number of partial derivatives of order `<= d` of a function of two variables `(u,w)`
    static constexpr int numPartials (int d)
    {
      return (d+1)*(d+2)/2;
    }

    //! Partial derivatives of order `<= d` of a function of two variables `(u,w)`
    /**
     * The entries are ordered as `f, f_u, f_w, f_uu, f_uw, f_ww`.
     **/
    template<int d>
    using Partials = std::array<R,numPartials(d)>;

    /**
     * \brief Evaluate `J_n(s,t) = t^n P_n^{(alpha,beta)}(s/t)` and its partial derivatives
     *
     * The partial derivatives of order `<= d` w.r.t. `(s,t)` are computed by differentiating
     * the homogenized three-term recurrence. The argument `t = 0` is admissible.
     *
     * \param nMax  Maximal degree, `out[n]` is set to the \ref Partials of `J_n` for `n = 0,...,nMax`
     */
    template<int d, class Out>
    static void evaluateScaledJacobiPartials (unsigned int nMax, int alpha, int beta, R s, R t, Out&& out)
    {
      scaledJacobiSweep<d>(nMax, s, t, [&](unsigned int n) { return jacobiCoefficients(n, alpha, beta); },
                           [&](unsigned int n) -> auto& { return out[n]; });
    }

    /**
     * \brief Evaluate the homogenized Lobatto functions `E_i(a,b)` and their partial derivatives
     *
     * `E_i(a,b) = -sqrt(2(2i-1))/(i-1) a b J_{i-2}^{(1,1)}(b-a, a+b)` for `i >= 2` is the
     * homogeneous polynomial of degree `i` with `E_i(1-y,y) = l_i(y)`. On a simplex with
     * barycentric coordinates `a,b` of two vertices it extends the Lobatto function `l_i`
     * of the edge between these vertices.
     *
     * \param iMax  Maximal index, `out[i]` is set to the \ref Partials of `E_i` w.r.t. `(a,b)`
     *              for `i = 2,...,iMax`
     */
    template<int d, class Out>
    static void evaluateScaledLobatto (unsigned int iMax, R a, R b, Out&& out)
    {
      if (iMax < 2)
        return;

      // G_r = J_r^{(1,1)}(b-a, a+b), stored in out[r+2]
      scaledJacobiSweep<d>(iMax-2, b-a, a+b, tabulatedCoefficients<1>(iMax-2),
                           [&](unsigned int r) -> auto& { return out[r+2]; });

      for (unsigned int i = 2; i <= iMax; ++i) {
        auto& o = out[i];
        const R C = -normalization(i) / R(i-1);
        const R G = o[0];
        if constexpr(d == 0)
          o[0] = C*a*b*G;
        else {
          // partial derivatives of G w.r.t. (a,b), with s = b-a and t = a+b
          const R Ga = o[2] - o[1], Gb = o[2] + o[1];
          o[0] = C*a*b*G;
          o[1] = C*b*(G + a*Ga);
          o[2] = C*a*(G + b*Gb);
          if constexpr(d >= 2) {
            const R Gaa = o[3] - 2*o[4] + o[5];
            const R Gab = o[5] - o[3];
            const R Gbb = o[3] + 2*o[4] + o[5];
            o[3] = C*b*(2*Ga + a*Gaa);
            o[4] = C*(G + a*Ga + b*Gb + a*b*Gab);
            o[5] = C*a*(2*Gb + b*Gbb);
          }
        }
      }
    }

    /**
     * \brief Evaluate the scaled integrated Jacobi polynomials `I_j^alpha(x,t)` and their partial derivatives
     *
     * For `j >= 1` and `alpha >= 1` the polynomial
     *
     *   `I_j^alpha(x,t) = x/j J_{j-1}^{(alpha-1,1)}(2x-t, t)`
     *
     * is homogeneous of degree `j` and equals `int_0^x t^{j-1} P_{j-1}^{(alpha,0)}(2u/t-1) du`
     * for `t > 0`. In particular `d/dx I_j^alpha(x,t) = t^{j-1} P_{j-1}^{(alpha,0)}(2x/t-1)`.
     *
     * \param jMax  Maximal index, `out[j]` is set to the \ref Partials of `I_j^alpha` w.r.t. `(x,t)`
     *              for `j = 1,...,jMax`
     */
    template<int d, class Out>
    static void evaluateIntegratedJacobi (unsigned int jMax, int alpha, R x, R t, Out&& out)
    {
      assert(alpha >= 1);
      if (jMax < 1)
        return;

      // G_r = J_r^{(alpha-1,1)}(2x-t, t), stored in out[r+1]
      scaledJacobiSweep<d>(jMax-1, 2*x-t, t, integratedJacobiCoefficients(alpha-1, jMax-1),
                           [&](unsigned int r) -> auto& { return out[r+1]; });

      for (unsigned int j = 1; j <= jMax; ++j) {
        auto& o = out[j];
        const R G = o[0];
        const R invj = R(1) / R(j);
        const R xj = x * invj;
        if constexpr(d == 0)
          o[0] = xj*G;
        else {
          // partial derivatives of G w.r.t. (x,t), with s = 2x-t
          const R Gx = 2*o[1], Gt = o[2] - o[1];
          o[0] = xj*G;
          o[1] = (G + x*Gx) * invj;
          o[2] = xj*Gt;
          if constexpr(d >= 2) {
            const R Gxx = 4*o[3];
            const R Gxt = 2*(o[4] - o[3]);
            const R Gtt = o[3] - 2*o[4] + o[5];
            o[3] = (2*Gx + x*Gxx) * invj;
            o[4] = (Gt + x*Gxt) * invj;
            o[5] = xj*Gtt;
          }
        }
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

    // Recurrence coefficients of P_n^{(a,1)}, tabulated for a <= 2 maxOrder and small n
    static auto integratedJacobiCoefficients (int a, unsigned int nMax)
    {
      static constexpr int maxAlpha = 2*maxOrder;
      static const auto table = []{
        std::array<std::array<JacobiCoefficients,tableSize>,maxAlpha+1> t;
        for (int alpha = 0; alpha <= maxAlpha; ++alpha) {
          t[alpha][0] = {R(0), R(0), R(0)};
          for (unsigned int n = 1; n < tableSize; ++n)
            t[alpha][n] = jacobiCoefficients(n, alpha, 1);
        }
        return t;
      }();
      const bool tabulated = a <= maxAlpha && nMax < tableSize;
      return [&t = table, a, tabulated](unsigned int n) {
        return tabulated ? t[a][n] : jacobiCoefficients(n, a, 1);
      };
    }

    // Homogenized three-term recurrence of the scaled Jacobi polynomials J_n(s,t) and its
    // partial derivatives of order <= d w.r.t. (s,t), with the coefficients given by
    // coeff(n), storing the Partials of J_n in at(n)
    template<int d, class Coeff, class At>
    static void scaledJacobiSweep (unsigned int nMax, R s, R t, Coeff&& coeff, At&& at)
    {
      static_assert(d >= 0 && d <= 2, "Only derivatives up to order 2 are implemented");
      constexpr int np = numPartials(d);
      Partials<d> pm2, pm1, pn;
      for (int j = 0; j < np; ++j) {
        pm2[j] = R(0);
        pm1[j] = R(j == 0 ? 1 : 0);
      }
      {
        auto&& o = at(0u);
        for (int j = 0; j < np; ++j)
          o[j] = pm1[j];
      }

      const R t2 = t*t;
      for (unsigned int n = 1; n <= nMax; ++n) {
        const JacobiCoefficients c = coeff(n);
        // J_n = L J_{n-1} - Q J_{n-2}, with L = a s + b t and Q = c t^2
        const R L = c.a*s + c.b*t;
        const R Q = c.c*t2;
        pn[0] = L*pm1[0] - Q*pm2[0];
        if constexpr(d >= 1) {
          const R Qt = 2*c.c*t;
          pn[1] = c.a*pm1[0] + L*pm1[1] - Q*pm2[1];
          pn[2] = c.b*pm1[0] + L*pm1[2] - Qt*pm2[0] - Q*pm2[2];
          if constexpr(d >= 2) {
            pn[3] = 2*c.a*pm1[1] + L*pm1[3] - Q*pm2[3];
            pn[4] = c.a*pm1[2] + c.b*pm1[1] + L*pm1[4] - Qt*pm2[1] - Q*pm2[4];
            pn[5] = 2*c.b*pm1[2] + L*pm1[5] - 2*c.c*pm2[0] - 2*Qt*pm2[2] - Q*pm2[5];
          }
        }
        auto&& o = at(n);
        for (int j = 0; j < np; ++j) {
          o[j] = pn[j];
          pm2[j] = pm1[j];
          pm1[j] = pn[j];
        }
      }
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
