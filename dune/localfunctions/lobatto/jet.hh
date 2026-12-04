// -*- tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 2 -*-
// vi: set et ts=4 sw=2 sts=2:
// SPDX-FileCopyrightInfo: Copyright © DUNE Project contributors, see file LICENSE.md in module root
// SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception
#ifndef DUNE_LOCALFUNCTIONS_LOBATTO_JET_HH
#define DUNE_LOCALFUNCTIONS_LOBATTO_JET_HH

#include <array>
#include <type_traits>

#include <dune/common/fvector.hh>

namespace Dune {
namespace Impl {

  // --------------------------------------------------------------------------
  // Values with derivatives (jets)
  // --------------------------------------------------------------------------

  struct LobattoEmpty {};

  // Value of a function together with its gradient (if d >= 1) and Hessian (if d >= 2)
  //
  // The jet is trivially default constructible and a default constructed jet is
  // uninitialized, so that large tables of jets are cheap to declare.
  template<class R, int dim, int d>
  struct LobattoJet
  {
    R v;
    [[no_unique_address]] std::conditional_t<(d >= 1), std::array<R,dim>, LobattoEmpty> g;
    [[no_unique_address]] std::conditional_t<(d >= 2), std::array<std::array<R,dim>,dim>, LobattoEmpty> h;

    static LobattoJet one ()
    {
      LobattoJet j;
      j.v = R(1);
      if constexpr(d >= 1) j.g.fill(R(0));
      if constexpr(d >= 2)
        for (auto& row : j.h)
          row.fill(R(0));
      return j;
    }
  };

  // Product rule
  template<class R, int dim, int d>
  LobattoJet<R,dim,d> operator* (const LobattoJet<R,dim,d>& a, const LobattoJet<R,dim,d>& b)
  {
    LobattoJet<R,dim,d> r;
    r.v = a.v * b.v;
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = a.v * b.g[i] + b.v * a.g[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = a.v * b.h[i][j] + b.v * a.h[i][j] + a.g[i] * b.g[j] + a.g[j] * b.g[i];
    }
    return r;
  }

  // Negation
  template<class R, int dim, int d>
  LobattoJet<R,dim,d> operator- (const LobattoJet<R,dim,d>& a)
  {
    LobattoJet<R,dim,d> r;
    r.v = -a.v;
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = -a.g[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = -a.h[i][j];
    }
    return r;
  }

  // Jet of `f(u(x),w(x))` for affine functions `u` and `w` with gradients `gu` and `gw`.
  // The values `f` are the partial derivatives of `f` at `(u(x),w(x))`, ordered as
  // `f, f_u, f_w, f_uu, f_uw, f_ww`, see `LobattoPolynomials::Partials`. If `constW`,
  // the function `w` is constant and `gw` is ignored.
  template<int d, bool constW = false, class R, int dim, class Partials>
  LobattoJet<R,dim,d> lobattoJetFromPartials (const Partials& f, const FieldVector<R,dim>& gu,
                                              const FieldVector<R,dim>& gw)
  {
    LobattoJet<R,dim,d> r;
    r.v = f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = constW ? f[1] * gu[i] : f[1] * gu[i] + f[2] * gw[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = constW ? f[3] * gu[i] * gu[j]
                             : f[3] * gu[i] * gu[j] + f[4] * (gu[i] * gw[j] + gw[i] * gu[j]) + f[5] * gw[i] * gw[j];
    }
    return r;
  }

  // Product of the jet `J` with `f(s(x))` for an affine function `s` with gradient `a`.
  // The values `f[k]` are the derivatives of `f` at `s(x)`.
  template<int d, class R, int dim>
  LobattoJet<R,dim,d> lobattoMultiply (const LobattoJet<R,dim,d>& J, const std::array<R,d+1>& f,
                                       const FieldVector<R,dim>& a)
  {
    LobattoJet<R,dim,d> r;
    r.v = J.v * f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = f[0] * J.g[i] + J.v * f[1] * a[i];
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = f[0] * J.h[i][j] + J.v * f[2] * a[i] * a[j]
                    + f[1] * (J.g[i] * a[j] + a[i] * J.g[j]);
    }
    return r;
  }

  // Product of the jet `J` with `f(x_k)`. The values `f[l]` are the derivatives of `f` at `x_k`.
  // (The axis is selected arithmetically, without indexed writes, so the jets can stay in registers.)
  template<int d, class R, int dim>
  LobattoJet<R,dim,d> lobattoMultiplyAxis (const LobattoJet<R,dim,d>& J, const std::array<R,d+1>& f, int k)
  {
    LobattoJet<R,dim,d> r;
    r.v = J.v * f[0];
    if constexpr(d >= 1) {
      for (int i = 0; i < dim; ++i)
        r.g[i] = f[0] * J.g[i] + (i == k ? J.v * f[1] : R(0));
    }
    if constexpr(d >= 2) {
      for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
          r.h[i][j] = f[0] * J.h[i][j]
                    + (j == k ? f[1] * J.g[i] : R(0))
                    + (i == k ? f[1] * J.g[j] : R(0))
                    + (i == k && j == k ? J.v * f[2] : R(0));
    }
    return r;
  }

}} // end namespace Dune::Impl

#endif // DUNE_LOCALFUNCTIONS_LOBATTO_JET_HH
