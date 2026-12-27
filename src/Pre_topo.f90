!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Pre_topo
  !-- Topology of the unit cell: 7 cell edges (L = 1..7), 6 tetrahedral cells (NC = 1..6),
  !   6 ridge lines of a cell (NSR = 0..5) and 12 points Q (0..11).  Tables set once by INIT_TOPO.
  use Const_topo, only: NEPU, NNPU, NCPU, NVPC, NRPC, NQPC
  implicit none
  private

  public :: IN_RANGE3
  public :: INIT_TOPO, EDGE_ENDPTS, EDGE_REAL, CELL_VERT, RIDGE_NODES, &
            RIDGE_EDGE, OPP_NSR, EDGE_CELLS, Q_NSR, Q_ROLE

  logical, save :: LINIT = .false.
  integer, save :: IND(3,2,7)
  integer, save :: ITP(3,4,6)
  integer, save :: NSRND(2,0:5)
  integer, save :: N2E(0:5,6)
  integer, save :: N2O(3,0:5,6)      ! NSR_TO_OFFSET: unit offset
  logical, save :: SKIPX(7), SKIPY(7), SKIPZ(7)
  integer, save :: NEC(7)
  integer, save :: E2CNC(6,7)        ! NC
  integer, save :: E2COF(3,6,7)      ! offset
  integer, save :: E2CNS(6,7)        ! NSR
  integer, save :: E2CSG(6,7)        ! sign

contains

  !-- True if the three indexes are in the range.
  pure logical function IN_RANGE3(i, j, k, NXP, NYP, NZP) result(t)
    integer, intent(in) :: i, j, k, NXP, NYP, NZP
    t = (i>=1 .and. i<=NXP .and. j>=1 .and. j<=NYP .and. k>=1 .and. k<=NZP)
  end function IN_RANGE3

  subroutine INIT_TOPO()
    if (LINIT) return

    IND(:,1,1) = (/0,0,0/);  IND(:,2,1) = (/1,0,0/)
    IND(:,1,2) = (/0,0,0/);  IND(:,2,2) = (/0,1,0/)
    IND(:,1,3) = (/0,0,0/);  IND(:,2,3) = (/0,0,1/)
    IND(:,1,4) = (/0,1,0/);  IND(:,2,4) = (/1,0,0/)
    IND(:,1,5) = (/0,1,0/);  IND(:,2,5) = (/0,0,1/)
    IND(:,1,6) = (/0,0,1/);  IND(:,2,6) = (/1,0,0/)
    IND(:,1,7) = (/0,1,0/);  IND(:,2,7) = (/1,0,1/)

    ITP(:,1,1)=(/0,0,0/); ITP(:,2,1)=(/0,1,0/); ITP(:,3,1)=(/0,0,1/); ITP(:,4,1)=(/1,0,0/)
    ITP(:,1,2)=(/1,0,1/); ITP(:,2,2)=(/0,0,1/); ITP(:,3,2)=(/0,1,0/); ITP(:,4,2)=(/1,0,0/)
    ITP(:,1,3)=(/0,1,1/); ITP(:,2,3)=(/0,1,0/); ITP(:,3,3)=(/1,0,1/); ITP(:,4,3)=(/0,0,1/)
    ITP(:,1,4)=(/1,0,0/); ITP(:,2,4)=(/0,1,0/); ITP(:,3,4)=(/1,0,1/); ITP(:,4,4)=(/1,1,0/)
    ITP(:,1,5)=(/0,1,0/); ITP(:,2,5)=(/0,1,1/); ITP(:,3,5)=(/1,0,1/); ITP(:,4,5)=(/1,1,0/)
    ITP(:,1,6)=(/1,1,1/); ITP(:,2,6)=(/1,0,1/); ITP(:,3,6)=(/0,1,1/); ITP(:,4,6)=(/1,1,0/)

    NSRND(:,0)=(/0,1/); NSRND(:,1)=(/0,2/); NSRND(:,2)=(/0,3/)
    NSRND(:,3)=(/2,3/); NSRND(:,4)=(/3,1/); NSRND(:,5)=(/1,2/)

    N2E(0:5,1) = (/  2,  3,  1,  6, -4,  5 /)
    N2E(0:5,2) = (/ -1, -7, -3,  4, -6, -5 /)
    N2E(0:5,3) = (/ -3,  4, -2, -1, -5,  7 /)
    N2E(0:5,4) = (/ -4,  3,  2, -5, -1,  7 /)
    N2E(0:5,5) = (/  3,  7,  1, -5, -6,  4 /)
    N2E(0:5,6) = (/ -2, -1, -3,  6,  5, -4 /)

    !-- NSR_TO_OFFSET ----------------------------------------------------
    N2O = 0
    N2O(:,0,2)=(/0,0,1/); N2O(:,2,2)=(/1,0,0/)
    N2O(:,0,3)=(/0,1,0/); N2O(:,1,3)=(/0,0,1/); N2O(:,2,3)=(/0,0,1/); N2O(:,3,3)=(/0,0,1/)
    N2O(:,1,4)=(/1,0,0/); N2O(:,2,4)=(/1,0,0/); N2O(:,3,4)=(/1,0,0/); N2O(:,4,4)=(/0,1,0/)
    N2O(:,0,5)=(/0,1,0/); N2O(:,2,5)=(/0,1,0/); N2O(:,3,5)=(/1,0,0/); N2O(:,4,5)=(/0,1,0/); N2O(:,5,5)=(/0,0,1/)
    N2O(:,0,6)=(/1,0,1/); N2O(:,1,6)=(/0,1,1/); N2O(:,2,6)=(/1,1,0/); N2O(:,3,6)=(/0,1,0/)
    N2O(:,4,6)=(/1,0,0/); N2O(:,5,6)=(/0,0,1/)

    SKIPX = .false.; SKIPY = .false.; SKIPZ = .false.
    SKIPX((/1,4,6,7/)) = .true.
    SKIPY((/2,4,5,7/)) = .true.
    SKIPZ((/3,5,6,7/)) = .true.

    NEC = 0
    call ADDEC(1, 1,  0, 0, 0,  2,  1)
    call ADDEC(1, 2,  0, 0,-1,  0, -1)
    call ADDEC(1, 3,  0, 0,-1,  3, -1)
    call ADDEC(1, 4,  0,-1, 0,  4, -1)
    call ADDEC(1, 5,  0,-1, 0,  2,  1)
    call ADDEC(1, 6,  0,-1,-1,  1, -1)

    call ADDEC(2, 1,  0, 0, 0,  0,  1)
    call ADDEC(2, 3,  0, 0,-1,  2, -1)
    call ADDEC(2, 4, -1, 0, 0,  2,  1)
    call ADDEC(2, 6, -1, 0,-1,  0, -1)

    call ADDEC(3, 1,  0, 0, 0,  1,  1)
    call ADDEC(3, 2, -1, 0, 0,  2, -1)
    call ADDEC(3, 3,  0,-1, 0,  0, -1)
    call ADDEC(3, 4, -1, 0, 0,  1,  1)
    call ADDEC(3, 5,  0,-1, 0,  0,  1)
    call ADDEC(3, 6, -1,-1, 0,  2, -1)

    call ADDEC(4, 1,  0, 0, 0,  4, -1)
    call ADDEC(4, 2,  0, 0, 0,  3,  1)
    call ADDEC(4, 3,  0, 0,-1,  1,  1)
    call ADDEC(4, 4,  0, 0, 0,  0, -1)
    call ADDEC(4, 5,  0, 0,-1,  5,  1)
    call ADDEC(4, 6,  0, 0,-1,  5, -1)

    call ADDEC(5, 1,  0, 0, 0,  5,  1)
    call ADDEC(5, 2,  0, 0, 0,  5, -1)
    call ADDEC(5, 3,  0, 0, 0,  4, -1)
    call ADDEC(5, 4, -1, 0, 0,  3, -1)
    call ADDEC(5, 5, -1, 0, 0,  3, -1)
    call ADDEC(5, 6, -1, 0, 0,  4,  1)

    call ADDEC(6, 1,  0, 0, 0,  3,  1)
    call ADDEC(6, 2,  0, 0, 0,  4, -1)
    call ADDEC(6, 5,  0,-1, 0,  4, -1)
    call ADDEC(6, 6,  0,-1, 0,  3,  1)

    call ADDEC(7, 2,  0, 0, 0,  1, -1)
    call ADDEC(7, 3,  0, 0, 0,  5,  1)
    call ADDEC(7, 4,  0, 0, 0,  5,  1)
    call ADDEC(7, 5,  0, 0, 0,  1,  1)

    LINIT = .true.
  end subroutine INIT_TOPO

  subroutine ADDEC(L, NC, OX, OY, OZ, NSR, ISGN)
    integer, intent(in) :: L, NC, OX, OY, OZ, NSR, ISGN
    integer :: M
    NEC(L) = NEC(L) + 1
    M = NEC(L)
    E2CNC(M,L)   = NC
    E2COF(:,M,L) = (/OX, OY, OZ/)
    E2CNS(M,L)   = NSR
    E2CSG(M,L)   = ISGN
  end subroutine ADDEC

  !-- Node offsets of the two ends of the cell edge L.
  subroutine EDGE_ENDPTS(L, O1, O2)
    integer, intent(in)  :: L
    integer, intent(out) :: O1(3), O2(3)
    if (.not. LINIT) call INIT_TOPO()
    O1 = IND(:,1,L)
    O2 = IND(:,2,L)
  end subroutine EDGE_ENDPTS

  !-- False for a cell edge that is a dummy at the boundary of the region.
  logical function EDGE_REAL(L, IX, IY, IZ, NX, NY, NZ)
    integer, intent(in) :: L, IX, IY, IZ, NX, NY, NZ
    if (.not. LINIT) call INIT_TOPO()
    EDGE_REAL = .true.
    if (IX == NX+1 .and. SKIPX(L)) EDGE_REAL = .false.
    if (IY == NY+1 .and. SKIPY(L)) EDGE_REAL = .false.
    if (IZ == NZ+1 .and. SKIPZ(L)) EDGE_REAL = .false.
  end function EDGE_REAL

  !-- Node offsets of the four vertices of the cell NC.
  subroutine CELL_VERT(NC, V)
    integer, intent(in)  :: NC
    integer, intent(out) :: V(3,4)
    if (.not. LINIT) call INIT_TOPO()
    V = ITP(:,:,NC)
  end subroutine CELL_VERT

  !-- Pair of vertices (0..3) of the ridge line NSR.
  subroutine RIDGE_NODES(NSR, IPM, IPN)
    integer, intent(in)  :: NSR
    integer, intent(out) :: IPM, IPN
    if (.not. LINIT) call INIT_TOPO()
    IPM = NSRND(1,NSR)
    IPN = NSRND(2,NSR)
  end subroutine RIDGE_NODES

  !-- (NC, NSR) -> signed cell edge and offset of the unit.
  subroutine RIDGE_EDGE(NC, NSR, LS, OFF)
    integer, intent(in)  :: NC, NSR
    integer, intent(out) :: LS, OFF(3)
    if (.not. LINIT) call INIT_TOPO()
    LS  = N2E(NSR, NC)
    OFF = N2O(:, NSR, NC)
  end subroutine RIDGE_EDGE

  integer function OPP_NSR(NSR)
    integer, intent(in) :: NSR
    OPP_NSR = mod(NSR + 3, 6)
  end function OPP_NSR

  subroutine EDGE_CELLS(L, N, NCS, OFFS, NSRS, SGNS)
    integer, intent(in)  :: L
    integer, intent(out) :: N
    integer, intent(out) :: NCS(:), NSRS(:), SGNS(:), OFFS(:,:)
    integer :: M
    if (.not. LINIT) call INIT_TOPO()
    N = NEC(L)
    do M = 1, N
      NCS(M)    = E2CNC(M,L)
      OFFS(:,M) = E2COF(:,M,L)
      NSRS(M)   = E2CNS(M,L)
      SGNS(M)   = E2CSG(M,L)
    end do
  end subroutine EDGE_CELLS

  integer function Q_NSR(IQ)
    integer, intent(in) :: IQ
    Q_NSR = IQ / 2
  end function Q_NSR

  integer function Q_ROLE(IQ)
    integer, intent(in) :: IQ
    Q_ROLE = mod(IQ, 2) + 1
  end function Q_ROLE

end module Pre_topo
