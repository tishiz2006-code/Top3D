!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_segclean
  !-- Removal of isolated Segs: Segs that are not used as an edge of a tetrahedron in any cell.
  use Kinds
  use Pre_types,  only: Simstat, Meshgeo
  use Pre_topo,   only: RIDGE_EDGE, IN_RANGE3
  use Td5_cell,   only: Celldata, CONVERT_EDGE_TO_RIDGE
  use Td5_bridge, only: BUILD_CELL_DATA_FOR_TETRA
  use Td5_tiles,  only: TETRA_DIVISION
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, MAXIV, SEGMENT_FROM_INTERVALS
  implicit none
  private
  public :: CLEAN_ISOLATED_SEGS

  integer, parameter :: MAXSEG = 4

contains

  !-- Turns the Segs that no tetrahedron uses into vacant.
  subroutine CLEAN_ISOLATED_SEGS(ST, MGEO, NCLEAN, NEDGE, IST, MSG, NZERO)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(out)   :: NCLEAN, NEDGE, IST
    integer, intent(out), optional  :: NZERO
    character(len=*), intent(out)   :: MSG
    logical, allocatable :: USED(:,:)
    logical, allocatable :: USEDF(:,:)
    logical, allocatable :: HASIV(:)
    logical  :: USEDR(0:5, MAXSEG), USEDRF(0:5, MAXSEG)
    real(DP), parameter :: VEPS0 = 1.0e-9_DP
    integer  :: NZV
    type(Celldata) :: CL
    type(Ivl) :: IV, NEW
    real(DP) :: TETV(3,4,1)
    integer  :: TETL(1), NTET
    integer  :: NXP, NYP, NZP, NEDG
    integer  :: I, J, K, L, NC, nsr, LS, OFF(3), e, m, mm, n
    integer  :: ii, jj, kk, LNV
    logical  :: any_iso, FLOATG(MAXIV)
    integer  :: m1, m2

    IST = 0; MSG = ' '; NCLEAN = 0; NEDGE = 0; NZV = 0
    NXP = MGEO%NX + 1; NYP = MGEO%NY + 1; NZP = MGEO%NZ + 1
    NEDG = NXP*NYP*NZP*7
    allocate(USED(NEDG, MAXSEG));  USED  = .false.
    allocate(USEDF(NEDG, MAXSEG)); USEDF = .false.
    allocate(HASIV(NEDG));         HASIV = .false.

    do K = 1, MGEO%NZ
      do J = 1, MGEO%NY
        do I = 1, MGEO%NX
          do NC = 1, 6
            call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, I, J, K, NC, CL, IST, MSG)
            if (IST /= 0) then
              IST = 0; cycle
            end if
            call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG)
            if (IST /= 0) then
              IST = 0; cycle
            end if
            USEDR = .false.
            call TETRA_DIVISION(CL, TETV, TETL, NTET, 1, IST, MSG, USEDR=USEDR)
            if (IST /= 0) then; IST = 0; cycle; end if
            USEDRF = .false.
            call TETRA_DIVISION(CL, TETV, TETL, NTET, 1, IST, MSG, USEDR=USEDRF, VEPS=VEPS0)
            if (IST /= 0) then; IST = 0; cycle; end if
            do nsr = 0, 5
              call RIDGE_EDGE(NC, nsr, LS, OFF)
              L = abs(LS)
              ii = I + OFF(1); jj = J + OFF(2); kk = K + OFF(3)
              if (.not. IN_RANGE3(ii,jj,kk, NXP,NYP,NZP)) cycle
              e = EIDX(ii, jj, kk, L, NXP, NYP, NZP)
              n = CL%RN(nsr)
              if (n > 1) HASIV(e) = .true.
              do m = 1, min(n, MAXSEG)
                if (LS < 0) then; mm = n + 1 - m; else; mm = m; end if
                if (mm < 1 .or. mm > MAXSEG) cycle
                if (USEDR (nsr, m)) USED (e, mm) = .true.
                if (USEDRF(nsr, m)) USEDF(e, mm) = .true.
              end do
            end do
          end do
        end do
      end do
    end do

    LNV = 0
    do L = 1, 7
      do K = 1, NZP
        do J = 1, NYP
          do I = 1, NXP
            e = EIDX(I, J, K, L, NXP, NYP, NZP)
            if (.not. HASIV(e)) cycle
            call INTERVALS_OF_EDGE(ST, (/I,J,K,L/), IV, IST, MSG)
            if (IST /= 0) return
            if (IV%N <= 1) cycle
            do m = 1, IV%N
              FLOATG(m) = .false.
              if (IV%LN(m) == LNV) cycle
              m1 = m; do while (m1 > 1);     if (IV%LN(m1-1) == LNV) exit; m1 = m1 - 1; end do
              m2 = m; do while (m2 < IV%N); if (IV%LN(m2+1) == LNV) exit; m2 = m2 + 1; end do
              FLOATG(m) = (m1 > 1 .and. m2 < IV%N)
            end do
            any_iso = .false.
            do m = 1, IV%N
              if (IV%LN(m) == LNV) cycle
              if (m > MAXSEG) cycle
              if (.not. USED(e, m) .and. m > 1 .and. m < IV%N) any_iso = .true.
              if (USED(e, m) .and. .not. USEDF(e, m) .and. m > 1 .and. m < IV%N .and. FLOATG(m)) any_iso = .true.
            end do
            if (.not. any_iso) cycle
            NEW%N = 0
            do m = 1, IV%N
              n = IV%LN(m)
              if (n /= LNV .and. m <= MAXSEG) then
                if (.not. USED(e, m) .and. m > 1 .and. m < IV%N) then
                  n = LNV; NCLEAN = NCLEAN + 1
                else if (USED(e, m) .and. .not. USEDF(e, m) .and. m > 1 .and. m < IV%N .and. FLOATG(m)) then
                  n = LNV; NZV = NZV + 1
                end if
              end if
              if (NEW%N > 0) then
                if (NEW%LN(NEW%N) == n) then
                  NEW%TB(NEW%N) = IV%TB(m); cycle
                end if
              end if
              NEW%N = NEW%N + 1
              NEW%TA(NEW%N) = IV%TA(m); NEW%TB(NEW%N) = IV%TB(m); NEW%LN(NEW%N) = n
            end do
            call SEGMENT_FROM_INTERVALS(ST, (/I,J,K,L/), NEW, IST, MSG)
            if (IST /= 0) return
            NEDGE = NEDGE + 1
          end do
        end do
      end do
    end do
    deallocate(USED, USEDF, HASIV)
    if (present(NZERO)) NZERO = NZV
  end subroutine CLEAN_ISOLATED_SEGS

  pure integer function EIDX(I, J, K, L, NXP, NYP, NZP) result(E)
    integer, intent(in) :: I, J, K, L, NXP, NYP, NZP
    E = I + (J-1)*NXP + (K-1)*NXP*NYP + (L-1)*NXP*NYP*NZP
  end function EIDX

end module Sim_segclean
