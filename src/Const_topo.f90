!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Const_topo
  !-- Compile-time constants: topology of the unit cell, upper limits of arrays, codes of the material classes.
  use Kinds
  implicit none

  integer, parameter :: NEPU = 7    ! EDGE_LINES_PER_UNIT
  integer, parameter :: NNPU = 8    ! NODES_PER_UNIT
  integer, parameter :: NCPU = 6
  integer, parameter :: NVPC = 4    ! VERTICES_PER_CELL
  integer, parameter :: NRPC = 6    ! RIDGES_PER_CELL
  integer, parameter :: NQPC = 12   ! Q_POINTS_PER_CELL

  integer, parameter :: LNVAC = 0     ! VACANT_LN
  integer, parameter :: MAXLN = 4096
  integer, parameter :: LMNAM = 32
  integer, parameter :: LMASK = 128

  real(DP), parameter :: ALEPS_CAP = 5.0_DP

  real(DP), parameter :: FLD_INTERVAL = 1.0e30_DP
  real(DP), parameter :: FLD_TAIL     =  5.0_DP

  integer, parameter :: CHKTIME_DEF = 10

  integer, parameter :: TPOSI = 1   ! posi
  integer, parameter :: TNEGA = 2   ! nega

  integer, parameter :: PVAC  = 1   ! vacant
  integer, parameter :: PRES  = 2   ! resist
  integer, parameter :: PSEMI = 3   ! semiconductor
  integer, parameter :: PDIEL = 4   ! dielectric
  integer, parameter :: PCOND = 5   ! conductor
  integer, parameter :: PLINR = 6

  integer, parameter :: KSUBST = 1
  integer, parameter :: KDEPO  = 2
  integer, parameter :: KETCH  = 3
  integer, parameter :: KREMOV = 4
  integer, parameter :: KCOAT  = 5
  integer, parameter :: KEXPOS = 6
  integer, parameter :: KDEVEL = 7
  integer, parameter :: KPATRN = 8   ! Pattern
  integer, parameter :: KCMP   = 11
  integer, parameter :: KOUTPUT = 10
  integer, parameter :: KDSRAT = 9

end module Const_topo
