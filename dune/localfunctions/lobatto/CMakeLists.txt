# SPDX-FileCopyrightText: Copyright © DUNE Project contributors, see file LICENSE.md in module root
# SPDX-License-Identifier: LicenseRef-GPL-2.0-only-with-DUNE-exception

install(FILES
  cache.hh
  cachekeys.hh
  cubekernel.hh
  jet.hh
  localbasis.hh
  localfiniteelement.hh
  localinterpolation.hh
  lobatto1d.hh
  orders.hh
  orientation.hh
  points.hh
  prismkernel.hh
  shapedata.hh
  simplexkernel.hh
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/dune/localfunctions/lobatto)
