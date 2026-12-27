!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_dseg
  !-- Degenerate Segs (D-seg) at the end of a process: a zero-length Seg records that a layer
  !   reached that point.
  use Kinds
  use Const_topo,       only: LNVAC
  use Pre_types,        only: Simstat, Meshgeo, Epsset
  use Pre_topo,         only: RIDGE_EDGE, RIDGE_NODES
  use Sim_common,       only: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, SWEEP_FLOATING_SEG
  use Sim_moving_point, only: EDGE_LEN
  use Sim_degenerate,   only: REMOVE_DEGENERATE_SEGMENTS
  implicit none
  private
  public :: DSEG_POSTPROCESS, DSEG_SNAPSHOT, Dsegstat, DSEG_CMP_RULE
  logical, save :: DSEG_CMP_RULE = .false.

  type Dsegstat
    integer  :: NPLACED   = 0
    integer  :: NREPL     = 0
    integer  :: NPROG     = 0
    integer  :: NFILLED   = 0
    integer  :: NFLOAT    = 0
    integer  :: NCAP      = 0
    integer  :: ANODE     = 0
    integer  :: ABOTH     = 0
    integer  :: NSWEEP    = 0
    integer  :: NU01 = 0, NU2X = 0, NU3X = 0
    integer  :: NCSEG     = 0
    integer  :: NCSKIP    = 0
    real(DP) :: WMAX = 0.0_DP, WSUM = 0.0_DP
  end type Dsegstat

contains

  !-- Copies the Segs and the node layers at the start of a process.
  subroutine DSEG_SNAPSHOT(ST, ST0)
    type(Simstat), intent(in)    :: ST
    type(Simstat), intent(inout) :: ST0
    if (allocated(ST0%SEG))   deallocate(ST0%SEG)
    if (allocated(ST0%NDLAY)) deallocate(ST0%NDLAY)
    ST0%SEG   = ST%SEG
    ST0%NDLAY = ST%NDLAY
  end subroutine DSEG_SNAPSHOT

  !-- Treatment of the degenerate Segs at the end of a process.
  subroutine DSEG_POSTPROCESS(ST, ST0, MGEO, EPS, REMLN, STAT, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Simstat),    intent(in)    :: ST0
    type(Meshgeo),    intent(in)    :: MGEO
    type(Epsset),     intent(in)    :: EPS
    integer,          intent(in)    :: REMLN
    type(Dsegstat),   intent(out)   :: STAT
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    IST = 0; MSG = ' '
    if (.not. allocated(ST0%SEG)) then; IST = 1; MSG = 'DSEG_POSTPROCESS: no snapshot'; return; end if
    call DSEG_PLACE_TERMINALS(ST, ST0, MGEO, EPS, REMLN, STAT, IST, MSG); if (IST /= 0) return
    call SWEEP_FLOATING_SEG(ST, MGEO, STAT%NSWEEP)
    call COLLAPSE_DEGENERATE_LAYER(ST, MGEO, EPS, STAT, IST, MSG);        if (IST /= 0) return
    call REMOVE_DEGENERATE_SEGMENTS(ST, MGEO, EPS, IST, MSG)
  end subroutine DSEG_POSTPROCESS

  subroutine DSEG_PLACE_TERMINALS(ST, ST0, MGEO, EPS, REMLN, STAT, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Simstat),    intent(in)    :: ST0
    type(Meshgeo),    intent(in)    :: MGEO
    type(Epsset),     intent(in)    :: EPS
    integer,          intent(in)    :: REMLN
    type(Dsegstat),   intent(inout) :: STAT
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer   :: i, j, k, L, m0, m, mm, L0, nplaced_edge, side, IS2
    character(len=160) :: M2
    real(DP)  :: TEPS, TOL, x
    type(Ivl) :: IV0, IV1
    logical   :: changed, zero0
    IST = 0; MSG = ' '
    TEPS = EPS%TEPS; TOL = max(TEPS, 1.0d-9)
    do L = 1, 7; do k = 1, MGEO%NZ+1; do j = 1, MGEO%NY+1; do i = 1, MGEO%NX+1
      if (ST0%SEG(i,j,k,L)%T0 < 0.0_DP) cycle
      call INTERVALS_OF_EDGE(ST0, (/i,j,k,L/), IV0, IST, MSG); if (IST /= 0) return
      call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV1, IS2, M2)
      if (IS2 /= 0) cycle
      if (IV1%N == 1) then
        if (IV1%LN(1) /= LNVAC) then
          do m0 = 1, IV0%N
            if (IV0%LN(m0) /= LNVAC .and. IV0%LN(m0) /= REMLN .and. IV0%LN(m0) /= IV1%LN(1) .and. &
                IV0%TB(m0) - IV0%TA(m0) > TEPS) STAT%ANODE = STAT%ANODE + 1
          end do
        end if
        cycle
      end if
      changed = .false.
      do m0 = 1, IV0%N
        L0 = IV0%LN(m0)
        if (L0 == LNVAC .or. L0 == REMLN) cycle
        if (LAYER_IN(IV1, L0)) cycle
        nplaced_edge = 0
        zero0 = (IV0%TB(m0) - IV0%TA(m0) <= TEPS)
        do side = 1, 2
          if (zero0 .and. side == 2) cycle
          if (side == 1) then; x = IV0%TA(m0); else; x = IV0%TB(m0); end if
          if (x <= 0.0_DP .or. x >= 1.0_DP) cycle
          m = 0
          do mm = 1, IV1%N-1
            if (abs(IV1%TB(mm) - x) <= TOL) then; m = mm; exit; end if
          end do
          if (m == 0) then; STAT%NPROG = STAT%NPROG + 1; cycle; end if
          if (zero0) then
            if ((IV1%LN(m) == LNVAC) .eqv. (IV1%LN(m+1) == LNVAC)) then
              if (IV1%LN(m) == LNVAC) then; STAT%NFLOAT = STAT%NFLOAT + 1; else; STAT%NFILLED = STAT%NFILLED + 1; end if
              cycle
            end if
          else if (side == 2) then
            if (IV1%LN(m) /= LNVAC) then; STAT%NFILLED = STAT%NFILLED + 1; cycle; end if
            if (IV1%LN(m+1) == LNVAC) then; STAT%NFLOAT = STAT%NFLOAT + 1; cycle; end if
          else
            if (IV1%LN(m+1) /= LNVAC) then; STAT%NFILLED = STAT%NFILLED + 1; cycle; end if
            if (IV1%LN(m) == LNVAC) then; STAT%NFLOAT = STAT%NFLOAT + 1; cycle; end if
          end if
          if (IV1%N >= 3) then; STAT%NCAP = STAT%NCAP + 1; cycle; end if
          call INSERT_ZERO(IV1, m, L0)
          changed = .true.
          nplaced_edge = nplaced_edge + 1
          STAT%NPLACED = STAT%NPLACED + 1
          if (zero0) STAT%NREPL = STAT%NREPL + 1
        end do
        if (nplaced_edge == 2) STAT%ABOTH = STAT%ABOTH + 1
      end do
      if (changed) then
        call MERGE_ADJ(IV1)
        call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV1, IST, MSG); if (IST /= 0) return
      end if
    end do; end do; end do; end do
  contains
    logical function LAYER_IN(IV, LN) result(R)
      type(Ivl), intent(in) :: IV
      integer,   intent(in) :: LN
      R = any(IV%LN(1:IV%N) == LN)
    end function LAYER_IN
  end subroutine DSEG_PLACE_TERMINALS

  subroutine INSERT_ZERO(IV, m, L)
    type(Ivl), intent(inout) :: IV
    integer,   intent(in)    :: m, L
    integer  :: p
    real(DP) :: t
    t = IV%TB(m)
    do p = IV%N, m+1, -1
      IV%TA(p+1) = IV%TA(p); IV%TB(p+1) = IV%TB(p); IV%LN(p+1) = IV%LN(p)
    end do
    IV%TA(m+1) = t; IV%TB(m+1) = t; IV%LN(m+1) = L
    IV%N = IV%N + 1
  end subroutine INSERT_ZERO

  subroutine COLLAPSE_DEGENERATE_LAYER(ST, MGEO, EPS, STAT, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    type(Epsset),     intent(in)    :: EPS
    type(Dsegstat),   intent(inout) :: STAT
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer   :: ci, cj, ck, NC, NSR, r, m, LS, OFF(3), ei, ej, ek, NR, kmax, IS2
    integer   :: EKR(4,6), LNS(32), NL, li, LN, nI, rI(8), mI(8), q, typ
    type(Ivl) :: IV(6), W
    logical   :: hasnode, ok, lv, rv
    real(DP)  :: TEPS, wreal
    character(len=160) :: M2
    integer, allocatable :: PROT(:,:,:,:,:)
    integer   :: nprot, ndec, nskip2
    integer, allocatable  :: DEC_E(:,:), DEC_LN(:)
    real(DP), allocatable :: DEC_TA(:)
    IST = 0; MSG = ' '
    TEPS = EPS%TEPS
    kmax = min(int(ST%IZV), MGEO%NZ)
    nprot = 0
    ndec = 0; allocate(DEC_E(4,4096), DEC_LN(4096), DEC_TA(4096))
    if (DSEG_CMP_RULE) then
      allocate(PROT(MGEO%NX+1, MGEO%NY+1, MGEO%NZ+1, 7, 2)); PROT = -1
      do ck = 1, kmax; do cj = 1, MGEO%NY; do ci = 1, MGEO%NX; do NC = 1, 6
        NR = 0
        do NSR = 0, 5
          call RIDGE_EDGE(NC, NSR, LS, OFF)
          ei = ci+OFF(1); ej = cj+OFF(2); ek = ck+OFF(3)
          if (ei<1 .or. ej<1 .or. ek<1 .or. ei>MGEO%NX+1 .or. ej>MGEO%NY+1 .or. ek>MGEO%NZ+1) then; NR = -99; exit; end if
          NR = NR + 1; EKR(:,NR) = (/ei,ej,ek,abs(LS)/)
          call INTERVALS_OF_EDGE(ST, EKR(:,NR), IV(NR), IS2, M2); if (IS2 /= 0) then; NR = -99; exit; end if
        end do
        if (NR /= 6) cycle
        do r = 1, 6; do m = 2, IV(r)%N-1
          LN = IV(r)%LN(m)
          if (LN == LNVAC) cycle
          if (IV(r)%TB(m) - IV(r)%TA(m) <= TEPS) cycle
          hasnode = .false.
          do q = 1, 6
            if (IV(q)%LN(1) == LN .or. IV(q)%LN(IV(q)%N) == LN) hasnode = .true.
          end do
          if (.not. hasnode) cycle
          associate (PP => PROT(EKR(1,r), EKR(2,r), EKR(3,r), EKR(4,r), :))
            if (PP(1) == LN .or. PP(2) == LN) cycle
            if (PP(1) < 0) then; PP(1) = LN; else if (PP(2) < 0) then; PP(2) = LN; end if
          end associate
        end do; end do
      end do; end do; end do; end do
    end if
    do ck = 1, kmax; do cj = 1, MGEO%NY; do ci = 1, MGEO%NX; do NC = 1, 6
      NR = 0
      do NSR = 0, 5
        call RIDGE_EDGE(NC, NSR, LS, OFF)
        ei = ci+OFF(1); ej = cj+OFF(2); ek = ck+OFF(3)
        if (ei<1 .or. ej<1 .or. ek<1 .or. ei>MGEO%NX+1 .or. ej>MGEO%NY+1 .or. ek>MGEO%NZ+1) then; NR = -99; exit; end if
        NR = NR + 1; EKR(:,NR) = (/ei,ej,ek,abs(LS)/)
        call INTERVALS_OF_EDGE(ST, EKR(:,NR), IV(NR), IS2, M2); if (IS2 /= 0) then; NR = -99; exit; end if
      end do
      if (NR /= 6) cycle
      NL = 0
      do r = 1, 6; do m = 1, IV(r)%N
        LN = IV(r)%LN(m)
        if (LN == LNVAC) cycle
        if (.not. any(LNS(1:NL) == LN)) then; if (NL < 32) then; NL = NL + 1; LNS(NL) = LN; end if; end if
      end do; end do
      do li = 1, NL
        LN = LNS(li)
        hasnode = .false.; nI = 0
        do r = 1, 6
          if (IV(r)%LN(1) == LN .or. IV(r)%LN(IV(r)%N) == LN) hasnode = .true.
          do m = 2, IV(r)%N-1
            if (IV(r)%LN(m) /= LN) cycle
            if (IV(r)%TB(m) - IV(r)%TA(m) <= TEPS) cycle
            if (nI < 8) then; nI = nI + 1; rI(nI) = r; mI(nI) = m; end if
          end do
        end do
        if (hasnode .or. nI == 0) cycle
        typ = DEGEN_TYPE(nI, rI)
        if (typ == 0) cycle
        ok = .true.
        do q = 1, nI
          r = rI(q); m = mI(q)
          lv = (IV(r)%LN(m-1) == LNVAC); rv = (IV(r)%LN(m+1) == LNVAC)
          if (lv .eqv. rv) then; ok = .false.; exit; end if
        end do
        if (.not. ok) then; STAT%NCSKIP = STAT%NCSKIP + 1; cycle; end if
        if (DSEG_CMP_RULE) then
          do q = 1, nI
            r = rI(q)
            if (any(PROT(EKR(1,r), EKR(2,r), EKR(3,r), EKR(4,r), :) == LN)) ok = .false.
          end do
          if (.not. ok) then; nprot = nprot + 1; cycle; end if
        end if
        do q = 1, nI
          r = rI(q); m = mI(q)
          if (ndec >= size(DEC_LN)) then
            block
              integer, allocatable :: t4(:,:), t1(:); real(DP), allocatable :: tr(:)
              allocate(t4(4,2*ndec), t1(2*ndec), tr(2*ndec))
              t4(:,1:ndec) = DEC_E(:,1:ndec); t1(1:ndec) = DEC_LN(1:ndec); tr(1:ndec) = DEC_TA(1:ndec)
              call move_alloc(t4, DEC_E); call move_alloc(t1, DEC_LN); call move_alloc(tr, DEC_TA)
            end block
          end if
          ndec = ndec + 1; DEC_E(:,ndec) = EKR(:,r); DEC_LN(ndec) = LN; DEC_TA(ndec) = IV(r)%TA(m)
        end do
        select case (typ)
        case (1); STAT%NU01 = STAT%NU01 + 1
        case (2); STAT%NU2X = STAT%NU2X + 1
        case (3); STAT%NU3X = STAT%NU3X + 1
        end select
      end do
    end do; end do; end do; end do
    nskip2 = 0
    do q = 1, ndec
      call INTERVALS_OF_EDGE(ST, DEC_E(:,q), W, IST, MSG); if (IST /= 0) return
      m = 0
      do r = 2, W%N-1
        if (W%LN(r) == DEC_LN(q) .and. W%TB(r) - W%TA(r) > TEPS .and. abs(W%TA(r) - DEC_TA(q)) <= TEPS) m = r
      end do
      if (m == 0) cycle
      lv = (W%LN(m-1) == LNVAC); rv = (W%LN(m+1) == LNVAC)
      if (lv .eqv. rv) then; nskip2 = nskip2 + 1; cycle; end if
      wreal = (W%TB(m) - W%TA(m)) * EDGE_LEN(MGEO, DEC_E(1:3,q), DEC_E(4,q))
      if (lv) then; W%TA(m) = W%TB(m); W%TB(m-1) = W%TB(m)
      else;         W%TB(m) = W%TA(m); W%TA(m+1) = W%TA(m); end if
      call MERGE_ADJ(W)
      call SEGMENT_FROM_INTERVALS(ST, DEC_E(:,q), W, IST, MSG); if (IST /= 0) return
      STAT%NCSEG = STAT%NCSEG + 1
      STAT%WMAX = max(STAT%WMAX, wreal); STAT%WSUM = STAT%WSUM + wreal
    end do
  end subroutine COLLAPSE_DEGENERATE_LAYER

  integer function DEGEN_TYPE(nI, rI) result(T)
    integer, intent(in) :: nI, rI(:)
    integer :: a1, b1, a2, b2, a3, b3, nodes(6), nn, i
    T = 0
    if (nI == 1) then; T = 1; return; end if
    if (nI == 2) then
      if (rI(1) == rI(2)) return
      call RIDGE_NODES(rI(1)-1, a1, b1); call RIDGE_NODES(rI(2)-1, a2, b2)
      if (a1==a2 .or. a1==b2 .or. b1==a2 .or. b1==b2) T = 2
      return
    end if
    if (nI == 3) then
      if (rI(1)==rI(2) .or. rI(2)==rI(3) .or. rI(1)==rI(3)) return
      call RIDGE_NODES(rI(1)-1, a1, b1); call RIDGE_NODES(rI(2)-1, a2, b2); call RIDGE_NODES(rI(3)-1, a3, b3)
      nodes = (/a1,b1,a2,b2,a3,b3/); nn = 0
      do i = 1, 6
        if (.not. any(nodes(1:i-1) == nodes(i))) nn = nn + 1
      end do
      if (nn == 3) T = 3
    end if
  end function DEGEN_TYPE

end module Sim_dseg
