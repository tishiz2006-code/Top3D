!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_depo
  !-- [Depo] and [Epi]: direct method (new surface from the arrival-time field in one step) and
  !   MP method (moving points advanced with time steps); deposition with a mask file; keyword same.
  use Kinds
  use Const_topo, only: LNVAC, PRES, FLD_TAIL
  use Pre_types,  only: Simstat, Meshgeo, Mattab, Epsset, Prectx, Procrec
  use Inp_mattab, only: PROPOF
  use Pre_topo,   only: EDGE_ENDPTS, EDGE_REAL, IN_RANGE3
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, &
                        GET_EPS_QR, ADD_LAYER, COMPUTE_IZV, RESOLVE_QEPS_ND, SETUP_QEPS, CLAMP_DT, EDGE_COUNT, FLUSH_FLOAT, &
                        COLUMN_TOP_Z, FILL_FLAT_UPDATE_ONE_EDGE, MESH_MIN_WIDTH, SET_SFI_THICK
  use Sim_moving_point, only: RATEQ_CORR, ARRIVAL_T, POS_AT_T, EDGE_LEN, EDGE_ENDP, EDGES_AT_NODE, NODE_AT_START
  use Depo_field,       only: DEPO_FIELD_PHI, DEPO_FIELD_GROWTH
  use Sim_degenerate,   only: REMOVE_DEGENERATE_SEGMENTS
  use Fluct_field,      only: FLUCT_FACTOR
  use Top_listing,      only: LIS_STEPLINE, FMT_E5, FMT_G, LIS_WARN, LIS_COND, LIS_MPDT, &
                              LIS_STEP_WANT, LIS_STEP_HOLD, LIS_STEP_LASTNEED, LIS_STEP_LASTMP
  use Inp_mask,         only: Maskin, LOAD_MASK, IS_INSIDE, MASK_EDGE_CUT
  use Etch_field,       only: Efield, EFIELD_BUILD_DEPO, EFIELD_SOLVE, EFIELD_FREE, EFIELD_NDIDX, BIGD_EF, MAXQ_EF, EFIELD_T_AT, &
                              EFIELD_CP_DEPO, EFIELD_GEO_DEPO, GEO_NW, GEO_GN, GEO_GQ, GEO_MN, GEO_MQ, GEO_EXC, GEO_SHORT, GEO_LOWN, GEO_LOWQ, GEO_BLK, &
                              GEO_MINN, GEO_MINQ, GEO_MAXN, GEO_MAXQ, CP_NTRI, CP_NSW, CP_NUNREACH, CP_NORPH, CP_NCONF, CP_CONFSKIP, EF_ST_LASTF, EF_ST_LASTSKIP
  implicit none
  private
  !-- distance-field depo (isotropic-dominant): static phi drives premv,
  !   removing per-step/per-moving-point CELL_SURFACE normal calls. --
  real(DP), allocatable, save :: G_PHI(:)
  real(DP), save :: G_GRW(3) = 1.0_DP
  logical,  save :: G_ANISO  = .false.
  integer,  save :: G_GSHP   = 0
  real(DP), parameter :: GRW_MIN = 1.0e-3_DP
  integer,  save :: G_LASTDEPO_LN = -1
  integer,  save :: G_NXP=0, G_NYP=0, G_NZP=0
  logical,  save :: G_FIELD=.false.
  type(Efield), save :: G_EFD
  logical,      save :: G_EFD_OK = .false.
  real(DP),     save :: G_DCUM = 0.0_DP
  real(DP), parameter :: DT_INST_D = 1.0d-3
  integer,      save :: G_EFD_NPAST = 0
  integer,      save :: G_EFD_NNEG = 0, G_EFD_NZERO = 0, G_EFD_NTINY = 0
  integer,      save :: G_EFD_NOV = 0
  logical,  save :: G_SELECTIVE=.false.
  logical,  allocatable, save :: G_INMASK(:)
  type(Maskin), save :: G_MASK
  logical,  save :: G_HASMASK=.false.
  integer,  save, public :: G_D4NDMAT = 0
  integer,  save, public :: G_DOVSKIP = 0
  integer,  save, public :: G_DNCWIDE = 0
  integer,  save :: G_NCWHOLE_N = 4
  integer,  save :: G_DUM4(4,1) = 0
  real(DP), save :: G_DUMR(1) = 0.0_DP
  public :: DEPO_OVERLAP, COLLECT_DEPO_MP, DEPO_MP_MOVES, LN_IS_RESIST
  public :: COLLAPSE_VACANT_ANY_DEPO, EXECUTE_DEPO, COMPUTE_DEPO_MP_INFO, Dpinfo, DEPO_STEP_LOOP, DEPO_UPDATE_ONE_MP
  public :: MASK_BOX_RELABEL_EDGE
  public :: LAST_DEPO_LN
  public :: FIELD_MP_VELOCITY, ETCH_SET_FIELD, ETCH_CLR_FIELD, FIELD_T_AT_NODE

  type Dpinfo
    integer  :: EI,EJ,EK,EL,QI, DIR
    real(DP) :: TPA, PBT, LEDGE, LPAPB, V, S
  end type Dpinfo

  integer,  allocatable, save :: G_EMAP(:), G_EMAP2(:)

contains

  subroutine EPI_SEED_INTERFACE(ST, MGEO, DEPO_LN, SEEDMAT, NSEED, COUNT, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: DEPO_LN, NSEED, SEEDMAT(:)
    integer,          intent(out)   :: COUNT, IST
    character(len=*), intent(out)   :: MSG
    integer :: ci,cj,ck, e, i,j,k,L, p, s, NXP,NYP
    integer :: EO(4,16), na,nb, nseedq
    logical :: seedA, seedB
    type(Ivl) :: IV, NEWV
    IST=0; MSG=' '; COUNT=0; NXP=MGEO%NX+1; NYP=MGEO%NY+1
    EO = reshape((/ 0,0,0,1, 0,1,0,1, 0,0,1,1, 0,1,1,1,  &
                    0,0,0,2, 1,0,0,2, 0,0,1,2, 1,0,1,2,  &
                    0,0,0,3, 1,0,0,3, 0,1,0,3, 1,1,0,3,  &
                    0,0,0,4, 0,0,0,5, 0,0,0,6, 0,0,0,7 /), (/4,16/))
    do ck=1,MGEO%NZ; do cj=1,MGEO%NY; do ci=1,MGEO%NX
      do e=1,16
        i=ci+EO(1,e); j=cj+EO(2,e); k=ck+EO(3,e); L=EO(4,e)
        if (.not. IN_RANGE3(i,j,k, NXP,NYP,MGEO%NZ+1)) cycle
        call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
        nseedq=0
        do p=1,IV%N-1
          na=IV%LN(p); nb=IV%LN(p+1)
          seedA=.false.; seedB=.false.
          do s=1,NSEED
            if (na>0) then; if (ST%LSTK(2,na+1)==SEEDMAT(s)) seedA=.true.; end if
            if (nb>0) then; if (ST%LSTK(2,nb+1)==SEEDMAT(s)) seedB=.true.; end if
          end do
          if ((seedA .and. nb==0) .or. (na==0 .and. seedB)) nseedq=nseedq+1
        end do
        if (nseedq==0) cycle
        if (IV%N + nseedq > 4) cycle
        NEWV%N=0
        do p=1,IV%N
          call APP(NEWV, IV%TA(p), IV%TB(p), IV%LN(p))
          if (p<IV%N) then
            na=IV%LN(p); nb=IV%LN(p+1)
            seedA=.false.; seedB=.false.
            do s=1,NSEED
              if (na>0) then; if (ST%LSTK(2,na+1)==SEEDMAT(s)) seedA=.true.; end if
              if (nb>0) then; if (ST%LSTK(2,nb+1)==SEEDMAT(s)) seedB=.true.; end if
            end do
            if ((seedA .and. nb==0) .or. (na==0 .and. seedB)) then
              call APP(NEWV, IV%TB(p), IV%TB(p), DEPO_LN)
              COUNT=COUNT+1
            end if
          end if
        end do
        call MERGE_ADJ(NEWV)
        call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), NEWV, IST, MSG); if (IST/=0) return
      end do
    end do; end do; end do
  end subroutine EPI_SEED_INTERFACE

  subroutine DEPO_OVERLAP(ST, MGEO, DEPO_LN, COUNT, IST, MSG, ZTOP)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: DEPO_LN
    integer,          intent(out)   :: COUNT, IST
    character(len=*), intent(out)   :: MSG
    real(DP), optional, intent(in)  :: ZTOP
    integer :: I, J, K, L, O1(3), O2(3)
    real(DP) :: zlo
    IST = 0; MSG = ' '; COUNT = 0
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          do L = 1, 7
            if (ST%SEG(I,J,K,L)%T0 < 0.0_DP) cycle
            if (present(ZTOP)) then
              if (ZTOP >= 0.0_DP) then
                call EDGE_ENDPTS(L, O1, O2)
                zlo = min(MGEO%Z(K+O1(3)), MGEO%Z(K+O2(3)))
                if (zlo >= ZTOP) cycle
              end if
            end if
            call OVERLAP_ONE_EDGE(ST, (/I,J,K,L/), DEPO_LN, IST, MSG)
            if (IST /= 0) return
            COUNT = COUNT + 1
          end do
        end do
      end do
    end do
  end subroutine DEPO_OVERLAP

  !-- Layer number used by the preceding [Depo] or [Epi] (-1 if none).
  integer function LAST_DEPO_LN()
    LAST_DEPO_LN = G_LASTDEPO_LN
  end function LAST_DEPO_LN

  subroutine OVERLAP_ONE_EDGE(ST, EK, DEPO_LN, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    integer,          intent(in)    :: EK(4), DEPO_LN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Ivl) :: IV, NEWV
    integer   :: N, IDX, VAC
    real(DP)  :: TA, TB, BND
    logical   :: ATS, ATE
    IST = 0; MSG = ' '; VAC = int(LNVAC)
    call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG); if (IST/=0) return
    if (IV%N <= 1) return
    N = IV%N; NEWV%N = 0
    do IDX = 1, N
      TA = IV%TA(IDX); TB = IV%TB(IDX)
      if (IV%LN(IDX) /= VAC) then
        call APP(NEWV, TA, TB, IV%LN(IDX)); cycle
      end if
      ATS = (IDX == 1); ATE = (IDX == N)
      if (ATS .and. ATE) then
        call APP(NEWV, TA, TB, VAC); cycle
      end if
      if (.not.(ATS .or. ATE)) then
        call APP(NEWV, TA, TB, DEPO_LN); cycle
      end if
      if (ATS) then                                 ! [vacant|material...]
        BND = TB
        call APP(NEWV, TA, BND, VAC)
        call APP(NEWV, BND, BND, DEPO_LN)
      else                                          ! [material...|vacant]
        BND = TA
        call APP(NEWV, BND, BND, DEPO_LN)
        call APP(NEWV, BND, TB, VAC)
      end if
    end do
    call MERGE_ADJ(NEWV)
    if (NEWV%N > 4) then
      block
        integer :: q, w
        do q = NEWV%N, 1, -1
          if (NEWV%N <= 4) exit
          if (NEWV%LN(q) /= DEPO_LN) cycle
          if (NEWV%TB(q) - NEWV%TA(q) > 1.0d-12) cycle
          do w = q, NEWV%N-1
            NEWV%TA(w)=NEWV%TA(w+1); NEWV%TB(w)=NEWV%TB(w+1); NEWV%LN(w)=NEWV%LN(w+1)
          end do
          NEWV%N = NEWV%N - 1
          G_DOVSKIP = G_DOVSKIP + 1
        end do
      end block
    end if
    call SEGMENT_FROM_INTERVALS(ST, EK, NEWV, IST, MSG)
  end subroutine OVERLAP_ONE_EDGE

  subroutine APP(IV, TA, TB, LN)
    type(Ivl), intent(inout) :: IV
    real(DP),  intent(in)    :: TA, TB
    integer,   intent(in)    :: LN
    IV%N = IV%N + 1
    IV%TA(IV%N)=TA; IV%TB(IV%N)=TB; IV%LN(IV%N)=LN
  end subroutine APP

  subroutine COLLECT_DEPO_MP(ST, MGEO, DEPO_LN, MPEK, MPQI, NMP, MAXMP, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(in)  :: DEPO_LN, MAXMP
    integer,          intent(out) :: MPEK(4,MAXMP), MPQI(MAXMP), NMP, IST
    character(len=*), intent(out) :: MSG
    type(Ivl) :: IV
    integer   :: I, J, K, L, IDX, LL, LR, VAC
    IST = 0; MSG = ' '; NMP = 0; VAC = int(LNVAC)
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          do L = 1, 7
            if (ST%SEG(I,J,K,L)%T0 < -0.5_DP .and. ST%SEG(I,J,K,L)%NQ == 0_1) cycle
            call INTERVALS_OF_EDGE(ST, (/I,J,K,L/), IV, IST, MSG); if (IST/=0) return
            if (IV%N <= 1) cycle
            do IDX = 1, IV%N-1
              LL = IV%LN(IDX); LR = IV%LN(IDX+1)
              if ((LL==DEPO_LN .and. LR==VAC) .or. (LL==VAC .and. LR==DEPO_LN)) then
                NMP = NMP + 1
                if (NMP > MAXMP) then; IST=300; MSG='COLLECT_DEPO_MP: MAXMP exceeded'; return; end if
                MPEK(:,NMP) = (/I,J,K,L/); MPQI(NMP) = IDX-1
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine COLLECT_DEPO_MP

  logical function DEPO_MP_MOVES(ST, MT, EK, QI, DEPO_LN, SEEDMAT, NSEED) result(MV)
    type(Simstat), intent(in) :: ST
    type(Mattab),  intent(in) :: MT
    integer,       intent(in) :: EK(4), QI, DEPO_LN
    integer,       intent(in), optional :: SEEDMAT(:), NSEED
    type(Ivl) :: IV
    integer   :: N, IA, IB, DEPO_IDX, VAC_SIDE, DOWN_IDX, DOWN_LN, IST
    real(DP)  :: DLEN

    character(len=128) :: MSG
    MV = .true.
    call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG)
    N = IV%N
    IA = QI+1; IB = QI+2
    if (IV%LN(IA) == DEPO_LN) then
      DEPO_IDX = IA; VAC_SIDE = IB
    else
      DEPO_IDX = IB; VAC_SIDE = IA
    end if
    if (VAC_SIDE > DEPO_IDX) then; DOWN_IDX = DEPO_IDX-1; else; DOWN_IDX = DEPO_IDX+1; end if
    if (DOWN_IDX < 1 .or. DOWN_IDX > N) return
    DOWN_LN = IV%LN(DOWN_IDX)
    if (DOWN_LN == int(LNVAC)) return
    if (.not. LN_IS_RESIST(ST, MT, DOWN_LN, SEEDMAT, NSEED)) return
    DLEN = IV%TB(DOWN_IDX) - IV%TA(DOWN_IDX)
    if (DLEN < 1.0d-12) return
    MV = .false.
  end function DEPO_MP_MOVES

  logical function LN_IS_RESIST(ST, MT, LN, SEEDMAT, NSEED) result(R)
    type(Simstat), intent(in) :: ST
    type(Mattab),  intent(in) :: MT
    integer,       intent(in) :: LN
    integer,       intent(in), optional :: SEEDMAT(:), NSEED
    integer :: MID, s
    logical :: hit
    R = .false.
    if (LN < 0 .or. LN >= ST%NLN) return
    MID = int(ST%LSTK(2, LN+1))
    R = (PROPOF(MT, MID) == PRES)
    if (R) return
    if (present(NSEED) .and. present(SEEDMAT)) then
      if (NSEED > 0) then
        hit = .false.
        do s = 1, NSEED
          if (MID == SEEDMAT(s)) hit = .true.
        end do
        R = .not. hit
      end if
    end if
  end function LN_IS_RESIST

  subroutine COLLAPSE_VACANT_ANY_DEPO(IV)
    type(Ivl), intent(inout) :: IV
    logical :: CHANGED
    integer :: IDX, LLN, RLN
    type(Ivl) :: R
    CHANGED = .true.
    do while (CHANGED)
      CHANGED = .false.
      do IDX = 2, IV%N-1
        if (IV%LN(IDX) /= int(LNVAC)) cycle
        LLN = IV%LN(IDX-1); RLN = IV%LN(IDX+1)
        if (LLN == RLN .and. LLN > 0) then
          R%N = 0
          call COPYRANGE(R, IV, 1, IDX-2)
          call APP(R, IV%TA(IDX-1), IV%TB(IDX+1), LLN)
          call COPYRANGE(R, IV, IDX+2, IV%N)
          IV = R; CHANGED = .true.; exit
        end if
      end do
    end do
  end subroutine COLLAPSE_VACANT_ANY_DEPO

  subroutine COPYRANGE(DST, SRC, A, B)
    type(Ivl), intent(inout) :: DST
    type(Ivl), intent(in)    :: SRC
    integer,   intent(in)    :: A, B
    integer :: K
    do K = A, B
      DST%N = DST%N + 1
      DST%TA(DST%N)=SRC%TA(K); DST%TB(DST%N)=SRC%TB(K); DST%LN(DST%N)=SRC%LN(K)
    end do
  end subroutine COPYRANGE

  subroutine DEPO_EF_VALUES(EF, I, J, K, L, S3, E3, TPA, PBT, TA, TB, OK)
    type(Efield), intent(in)  :: EF
    integer,      intent(in)  :: I, J, K, L, S3(3), E3(3)
    real(DP),     intent(in)  :: TPA, PBT
    real(DP),     intent(out) :: TA, TB
    logical,      intent(out) :: OK
    real(DP) :: TP(0:MAXQ_EF+1), VP(0:MAXQ_EF+1), tm, w
    integer  :: n, q, a
    TA = BIGD_EF; TB = BIGD_EF; OK = .false.
    n = 0
    TP(0) = 0.0_DP; VP(0) = EF%PHIN(EFIELD_NDIDX(EF, S3(1),S3(2),S3(3)))
    do q = 1, MAXQ_EF
      if (EF%TPQ(I,J,K,L,q) < 0.0_DP) cycle
      n = n + 1; TP(n) = EF%TPQ(I,J,K,L,q); VP(n) = EF%PHIQ(I,J,K,L,q)
    end do
    TP(n+1) = 1.0_DP; VP(n+1) = EF%PHIN(EFIELD_NDIDX(EF, E3(1),E3(2),E3(3)))
    tm = 0.5_DP * (TPA + PBT)
    do a = 0, n
      if (TP(a+1) - TP(a) <= 0.0_DP) cycle
      if (tm < TP(a) .or. tm > TP(a+1)) cycle
      if (VP(a) >= BIGD_EF .or. VP(a+1) >= BIGD_EF) return
      w = (TPA - TP(a)) / (TP(a+1) - TP(a)); w = max(0.0_DP, min(1.0_DP, w)); TA = VP(a) + w * (VP(a+1) - VP(a))
      w = (PBT - TP(a)) / (TP(a+1) - TP(a)); w = max(0.0_DP, min(1.0_DP, w)); TB = VP(a) + w * (VP(a+1) - VP(a))
      OK = .true.; return
    end do
  end subroutine DEPO_EF_VALUES

  subroutine COMPUTE_DEPO_MP_INFO(ST, MGEO, EPS, EI,EJ,EK,EL, QI, DEPO_LN, PR, INFO, OK, IST, MSG)
    type(Simstat),  intent(in)  :: ST
    type(Meshgeo),  intent(in)  :: MGEO
    type(Epsset),   intent(in)  :: EPS
    integer,        intent(in)  :: EI,EJ,EK,EL, QI, DEPO_LN
    type(Procrec),  intent(in)  :: PR
    type(Dpinfo),   intent(out) :: INFO
    logical,        intent(out) :: OK
    integer,        intent(out) :: IST
    character(len=*),intent(out):: MSG
    type(Ivl) :: IV
    integer   :: DI, VI, DIR, S3(3), E3(3)
    real(DP)  :: TPA, PBT, LE, LPP, DVEC(3), XS(3), XE(3), V
    OK=.false.; IST=0; MSG=' '
    call INTERVALS_OF_EDGE(ST, (/EI,EJ,EK,EL/), IV, IST, MSG); if (IST/=0) return
    if (IV%LN(QI+1) == DEPO_LN) then; DI=QI; VI=QI+1; else; DI=QI+1; VI=QI; end if
    if (DI < VI) then; TPA = IV%TB(DI+1); else; TPA = IV%TB(VI+1); end if
    if (VI > DI) then; DIR=+1; else; DIR=-1; end if
    if (DIR > 0) then; PBT = IV%TB(VI+1); else; PBT = IV%TA(VI+1); end if
    LE = EDGE_LEN(MGEO, (/EI,EJ,EK/), EL)
    LPP = abs(PBT - TPA) * LE
    if (LPP <= 0.0_DP) return
    call EDGE_ENDP((/EI,EJ,EK/), EL, S3, E3)
    XS = (/ MGEO%X(S3(1)), MGEO%Y(S3(2)), MGEO%Z(S3(3)) /)
    XE = (/ MGEO%X(E3(1)), MGEO%Y(E3(2)), MGEO%Z(E3(3)) /)
    DVEC = (XE - XS) * real(DIR, DP)
    if (.not.(G_FIELD .and. allocated(G_PHI))) return
    if (G_EFD_OK) then
      block
        real(DP) :: TA_, TB_, SS
        logical  :: OKA, OKB
        call DEPO_EF_VALUES(G_EFD, EI,EJ,EK,EL, S3, E3, TPA, PBT, TA_, TB_, OKA); OKB = OKA
        if (.not.(OKA .and. OKB)) then
          G_EFD_NOV = G_EFD_NOV + 1
          return
        end if
        SS = TB_ - TA_
        if (SS < 0.0_DP) G_EFD_NNEG = G_EFD_NNEG + 1
        if (SS == 0.0_DP) G_EFD_NZERO = G_EFD_NZERO + 1
        if (SS > 0.0_DP .and. SS < 1.0E-9_DP) G_EFD_NTINY = G_EFD_NTINY + 1
        block
          real(DP) :: RR, TARR
          RR = PR%RATE*FLUCT_FACTOR(0, XS(1), XS(2))
          if (RR <= 0.0_DP) return
          TARR = TB_ / RR
          if (TARR > G_DCUM) then
            V = LPP / (TARR - G_DCUM)
          else
            V = LPP / DT_INST_D; G_EFD_NPAST = G_EFD_NPAST + 1
          end if
        end block
      end block
    else
    block
      logical :: BLOCKED
      call FIELD_MP_VELOCITY(MGEO, S3, E3, DVEC, LE, TPA, PR%RATE*FLUCT_FACTOR(0, XS(1), XS(2)), 0.0_DP, +1, PR%DIR, EPS%ALEPS, V, BLOCKED)
      if (BLOCKED) then; V=0.0_DP; OK=.false.; return; end if
    end block
    end if
    if (PR%ZTOP >= 0.0_DP) then
      if ((1.0_DP-TPA)*XS(3) + TPA*XE(3) >= PR%ZTOP) V = 0.0_DP
    end if
    if (G_HASMASK .and. V > 0.0_DP) then
      block
        integer  :: iSn, iEn
        real(DP) :: tc
        logical  :: ma, mb, inside
        iSn = S3(1)+(S3(2)-1)*G_NXP+(S3(3)-1)*G_NXP*G_NYP
        iEn = E3(1)+(E3(2)-1)*G_NXP+(E3(3)-1)*G_NXP*G_NYP
        if (iSn>=1.and.iSn<=size(G_INMASK).and.iEn>=1.and.iEn<=size(G_INMASK)) then
          ma = G_INMASK(iSn); mb = G_INMASK(iEn)
          if (ma .neqv. mb) then                  ! CROSS
            tc = MASK_EDGE_CUT(XS(1),XS(2), XE(1),XE(2), G_MASK)
            if (tc >= 0.0_DP) then
              if (ma) then; inside = (TPA <= tc); else; inside = (TPA >= tc); end if
              if (.not.inside) V = 0.0_DP
            end if
          end if
        end if
      end block
    end if
    if (V <= 0.0_DP) return
    INFO%EI=EI; INFO%EJ=EJ; INFO%EK=EK; INFO%EL=EL; INFO%QI=QI; INFO%DIR=DIR
    INFO%TPA=TPA; INFO%PBT=PBT; INFO%LEDGE=LE; INFO%LPAPB=LPP; INFO%V=V
    INFO%S = ARRIVAL_T(V, V, LPP)
    OK=.true.
  end subroutine COMPUTE_DEPO_MP_INFO

  pure real(DP) function PHINODE(ix,iy,iz) result(v)
    integer,intent(in)::ix,iy,iz; integer::nd
    if (.not. IN_RANGE3(ix,iy,iz, G_NXP,G_NYP,G_NZP)) then; v=1.0d30; return; end if
    nd=ix+(iy-1)*G_NXP+(iz-1)*G_NXP*G_NYP
    if (nd<1.or.nd>size(G_PHI)) then; v=1.0d30; return; end if
    v=G_PHI(nd)
  end function

  !-- Value of the arrival-time field at a node.
  real(DP) function FIELD_T_AT_NODE(ix,iy,iz, DEFINED) result(v)
    integer, intent(in)  :: ix,iy,iz
    logical, intent(out) :: DEFINED
    v=1.0d30; DEFINED=.false.
    if (.not.allocated(G_PHI)) return
    v=PHINODE(ix,iy,iz)
    DEFINED = (v < 1.0d29)
  end function

  !-- Sets the field of the module for etching.
  subroutine ETCH_SET_FIELD(MGEO, PHI, INMASK)
    type(Meshgeo), intent(in) :: MGEO
    real(DP),      intent(in) :: PHI(:)
    logical,       intent(in) :: INMASK(:)
    G_NXP=MGEO%NX+1; G_NYP=MGEO%NY+1; G_NZP=MGEO%NZ+1
    if (allocated(G_PHI)) deallocate(G_PHI); allocate(G_PHI(size(PHI))); G_PHI=PHI
    if (allocated(G_INMASK)) deallocate(G_INMASK); allocate(G_INMASK(size(INMASK))); G_INMASK=INMASK
    G_FIELD=.true.; G_SELECTIVE=.true.
  end subroutine ETCH_SET_FIELD

  !-- Clears the field set by ETCH_SET_FIELD.
  subroutine ETCH_CLR_FIELD()
    G_FIELD=.false.; G_SELECTIVE=.false.
    if (allocated(G_PHI))    deallocate(G_PHI)
    if (allocated(G_INMASK)) deallocate(G_INMASK)
  end subroutine ETCH_CLR_FIELD

  subroutine FIELD_MP_VELOCITY(MGEO, S3, E3, DVEC, LE, TPA, RATE, ETA, DELTA, DIRA, ALEPS, V, BLOCKED, FACOUT, PREMVOUT, CTOUT)
    type(Meshgeo), intent(in) :: MGEO
    integer,  intent(in) :: S3(3), E3(3), DELTA
    real(DP), intent(in) :: DVEC(3), LE, TPA, RATE, ETA, DIRA(3), ALEPS
    real(DP), intent(out):: V
    logical,  intent(out):: BLOCKED
    real(DP), intent(out), optional :: FACOUT, PREMVOUT, CTOUT
    real(DP) :: dphi, premv, fac, ct, gn(3), qn, ehat(3), dl, cosf, capA, graw(3)
    integer  :: iS, iE
    logical  :: defS, defE
    V=0.0_DP; BLOCKED=.false.; fac=1.0_DP; premv=0.0_DP; ct=0.0_DP
    capA = ALEPS; if (G_ANISO) capA = ALEPS * maxval(G_GRW)
    iS = S3(1)+(S3(2)-1)*G_NXP+(S3(3)-1)*G_NXP*G_NYP
    iE = E3(1)+(E3(2)-1)*G_NXP+(E3(3)-1)*G_NXP*G_NYP
    defS = (iS>=1 .and. iS<=size(G_PHI)); if (defS) defS = (G_PHI(iS)<1.0d29)
    defE = (iE>=1 .and. iE<=size(G_PHI)); if (defE) defE = (G_PHI(iE)<1.0d29)
    if (allocated(G_INMASK)) then
      if (iS>=1.and.iS<=size(G_INMASK).and.iE>=1.and.iE<=size(G_INMASK)) then
        if (.not.G_INMASK(iS) .and. .not.G_INMASK(iE)) then; BLOCKED=.true.; return; end if
      end if
    end if
    if (defS .or. defE) then
      if (defE .and. (.not.defS .or. TPA>=0.5_DP)) then
        call PHI_GRAD(MGEO, E3, gn, graw)
      else
        call PHI_GRAD(MGEO, S3, gn, graw)
      end if
      if (defS .and. defE) then
        dphi  = abs(G_PHI(iE)-G_PHI(iS))
        if (dphi <= 0.0_DP) then; premv = capA
        else; premv = min(LE/dphi, capA); end if
      else
        dl    = sqrt(sum(DVEC**2)); ehat = DVEC/max(dl,1.0d-30)
        cosf  = abs(dot_product(ehat, gn))
        if (G_ANISO) cosf = abs(dot_product(ehat, graw))
        if (cosf <= 0.0_DP) then; premv = capA
        else; premv = min(1.0_DP/cosf, capA); end if
      end if
      fac = 1.0_DP
      if (ETA > 0.0_DP) then
        qn = sqrt(sum(DIRA**2))
        if (qn > 1.0d-12) then
          ct = -real(DELTA,DP) * dot_product(DIRA/qn, gn)
          fac = (1.0_DP - ETA)
          if (ct > 0.0_DP) fac = fac + ETA * ct
        end if
      end if
      V = RATE * fac * premv
    else
      if (G_SELECTIVE) then; V = 0.0_DP
      else; V = RATE; end if                       ! conformal fallback
    end if
    if (present(FACOUT))   FACOUT=fac
    if (present(PREMVOUT)) PREMVOUT=premv
    if (present(CTOUT))    CTOUT=ct
  end subroutine FIELD_MP_VELOCITY

  subroutine PHI_GRAD(MGEO, nd3, gn, GRAW)
    type(Meshgeo),intent(in)::MGEO; integer,intent(in)::nd3(3); real(DP),intent(out)::gn(3)
    real(DP),intent(out),optional::GRAW(3)
    integer::ix,iy,iz; real(DP)::g(3),gm
    ix=nd3(1);iy=nd3(2);iz=nd3(3)
    g(1)=axg(PHINODE(ix-1,iy,iz),PHINODE(ix,iy,iz),PHINODE(ix+1,iy,iz),MGEO%X,ix,MGEO%NX)
    g(2)=axg(PHINODE(ix,iy-1,iz),PHINODE(ix,iy,iz),PHINODE(ix,iy+1,iz),MGEO%Y,iy,MGEO%NY)
    g(3)=axg(PHINODE(ix,iy,iz-1),PHINODE(ix,iy,iz),PHINODE(ix,iy,iz+1),MGEO%Z,iz,MGEO%NZ)
    gm=sqrt(sum(g**2))
    if (gm>1.0d-12) then; gn=g/gm; else; gn=0.0_DP; end if
    if (present(GRAW)) GRAW=g
  end subroutine PHI_GRAD

  pure real(DP) function axg(fm,fc,fp,C,i,N) result(d)
    real(DP),intent(in)::fm,fc,fp,C(:); integer,intent(in)::i,N
    logical::vm,vp
    vm=(fm<1.0d29); vp=(fp<1.0d29)
    if (vm.and.vp.and.i>1.and.i<N+1) then; d=(fp-fm)/(C(i+1)-C(i-1))
    else if (vp.and.i<N+1) then; d=(fp-fc)/(C(i+1)-C(i))
    else if (vm.and.i>1) then;   d=(fc-fm)/(C(i)-C(i-1))
    else; d=0.0_DP; end if
  end function

  subroutine DEPO_UPDATE_ONE_MP(ST, INFO, DT, DEPO_LN, RNEWT, RPBT, ROK, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Dpinfo),  intent(in)    :: INFO
    real(DP),      intent(in)    :: DT
    integer,       intent(in)    :: DEPO_LN
    real(DP),      intent(out)   :: RNEWT, RPBT
    logical,       intent(out)   :: ROK
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    type(Ivl) :: IV
    real(DP)  :: dx, dtt, NEW_T
    integer   :: idx, DI, VI, bidx, lnl, lnr
    ROK=.false.; IST=0; MSG=' '
    dx = POS_AT_T(INFO%V, INFO%V, INFO%LPAPB, DT)
    if (dx >= INFO%LPAPB) dx = INFO%LPAPB
    dtt = dx / INFO%LEDGE
    NEW_T = INFO%TPA + real(INFO%DIR,DP)*dtt
    NEW_T = min(1.0_DP, max(0.0_DP, NEW_T))
    call INTERVALS_OF_EDGE(ST, (/INFO%EI,INFO%EJ,INFO%EK,INFO%EL/), IV, IST, MSG); if (IST/=0) return
    DI=-1; VI=-1
    do idx=0, IV%N-2
      if (abs(IV%TB(idx+1) - INFO%TPA) > 1.0d-9) cycle
      lnl = IV%LN(idx+1); lnr = IV%LN(idx+2)
      if (.not. ((lnl==DEPO_LN .and. lnr==LNVAC) .or. (lnl==LNVAC .and. lnr==DEPO_LN))) cycle
      if (lnl==DEPO_LN) then; DI=idx; VI=idx+1; else; DI=idx+1; VI=idx; end if
      exit
    end do
    if (DI < 0) return
    bidx = min(DI, VI)
    IV%TB(bidx+1) = NEW_T; IV%TA(bidx+2) = NEW_T
    block
      integer :: q2
      if (VI+1 > 1 .and. VI+1 < IV%N .and. &
          abs(IV%TB(VI+1) - IV%TA(VI+1)) < 1.0d-12) then
        do q2 = VI+1, IV%N-1
          IV%TA(q2) = IV%TA(q2+1); IV%TB(q2) = IV%TB(q2+1); IV%LN(q2) = IV%LN(q2+1)
        end do
        IV%N = IV%N - 1
      end if
    end block
    call SEGMENT_FROM_INTERVALS(ST, (/INFO%EI,INFO%EJ,INFO%EK,INFO%EL/), IV, IST, MSG); if (IST/=0) return
    RNEWT = NEW_T; RPBT = INFO%PBT; ROK=.true.
  end subroutine DEPO_UPDATE_ONE_MP

  subroutine DEPO_SNAP_PHASE(ST, MGEO, DEPO_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: i,j,k,L, kk, m
    real(DP) :: qeps_t, vlen
    type(Ivl):: IV, NV
    logical  :: changed
    IST=0; MSG=' '
    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (ST%SEG(i,j,k,L)%T0 < 0.0_DP) cycle
      qeps_t = GET_EPS_QR(ST, 0)
      changed=.true.
      do while (changed)
        changed=.false.
        call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
        do kk=1, IV%N-2
          if (IV%LN(kk+1) /= LNVAC) cycle
          if (IV%LN(kk) /= DEPO_LN) cycle
          if (IV%LN(kk+2) /= DEPO_LN) cycle
          vlen = IV%TB(kk+1) - IV%TA(kk+1)
          if (vlen > qeps_t) cycle
          NV%N=0
          do m=1, kk-1; NV%N=NV%N+1; NV%TA(NV%N)=IV%TA(m); NV%TB(NV%N)=IV%TB(m); NV%LN(NV%N)=IV%LN(m); end do
          NV%N=NV%N+1; NV%TA(NV%N)=IV%TA(kk); NV%TB(NV%N)=IV%TB(kk+2); NV%LN(NV%N)=DEPO_LN
          do m=kk+3, IV%N; NV%N=NV%N+1; NV%TA(NV%N)=IV%TA(m); NV%TB(NV%N)=IV%TB(m); NV%LN(NV%N)=IV%LN(m); end do
          call MERGE_ADJ(NV)
          call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), NV, IST, MSG); if (IST/=0) return
          changed=.true.; exit
        end do
      end do
    end do; end do; end do; end do
  end subroutine DEPO_SNAP_PHASE

  subroutine DEPO_FORCE_ARRIVAL(ST, MGEO, DEPO_LN, MPRE, MPRT, NMPR, NRCH, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN, NMPR, MPRE(4,NMPR)
    real(DP),      intent(in)    :: MPRT(NMPR)
    integer,       intent(out)   :: NRCH, IST
    character(len=*),intent(out) :: MSG
    integer  :: r, S3(3),E3(3), np, npd, PCAP
    integer, allocatable :: pend(:,:)
    real(DP) :: qeps_t
    integer  :: N(3)
    IST=0; MSG=' '; npd=0; NRCH=0
    PCAP = max(2*NMPR+8, 16); allocate(pend(3,PCAP))
    do r=1,NMPR
      qeps_t = GET_EPS_QR(ST, 0)
      call EDGE_ENDP(MPRE(1:3,r), MPRE(4,r), S3, E3)
      if (MPRT(r) <= qeps_t) then
        if (int(ST%NDLAY(S3(1),S3(2),S3(3)))==LNVAC) call ADDND(pend,npd,PCAP,S3)
      else if (MPRT(r) >= 1.0_DP - qeps_t) then
        if (int(ST%NDLAY(E3(1),E3(2),E3(3)))==LNVAC) call ADDND(pend,npd,PCAP,E3)
      end if
    end do
    np=0
    do while (np < npd)
      np=np+1; N = pend(:,np)
      if (int(ST%NDLAY(N(1),N(2),N(3))) /= LNVAC) cycle
      call DEPO_NODE_COMMIT(ST, MGEO, DEPO_LN, N, NMPR, MPRE, MPRT, IST, MSG); if (IST/=0) return
      NRCH=NRCH+1
    end do
    if (allocated(pend)) deallocate(pend)
  end subroutine DEPO_FORCE_ARRIVAL

  subroutine DEPO_NODE_COMMIT(ST, MGEO, DEPO_LN, N, NMPR, MPRE, MPRT, IST, MSG, R4EK)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN, N(3), NMPR
    integer,       intent(in)    :: MPRE(4,*)
    real(DP),      intent(in)    :: MPRT(*)
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer, optional, intent(in) :: R4EK(4)
    integer  :: EK(4,14), NE, e, ei,ej,ek_,el, nsi, r
    real(DP) :: qeps_t, reps_t, ta,tb
    integer  :: ln
    logical  :: isst, arrived(14), arr
    type(Ivl):: TIV(14)
    logical  :: tist(14)
    IST=0; MSG=' '
    call EDGES_AT_NODE(N, MGEO%NX, MGEO%NY, MGEO%NZ, EK, NE)
    do e=1,NE
      ei=EK(1,e); ej=EK(2,e); ek_=EK(3,e); el=EK(4,e)
      tist(e) = NODE_AT_START(N, (/ei,ej,ek_/), el)
      call INTERVALS_OF_EDGE(ST, (/ei,ej,ek_,el/), TIV(e), IST, MSG); if (IST/=0) return
    end do
    ST%NDLAY(N(1),N(2),N(3)) = int(DEPO_LN, 2)
    arrived(1:NE) = .false.
    do e=1,NE
      ei=EK(1,e); ej=EK(2,e); ek_=EK(3,e); el=EK(4,e)
      qeps_t = GET_EPS_QR(ST, 0)
      do r=1,NMPR
        if (MPRE(1,r)/=ei .or. MPRE(2,r)/=ej .or. MPRE(3,r)/=ek_ .or. MPRE(4,r)/=el) cycle
        arr=.false.
        if (tist(e) .and. MPRT(r) <= qeps_t) arr=.true.
        if ((.not.tist(e)) .and. MPRT(r) >= 1.0_DP - qeps_t) arr=.true.
        if (arr) then
          arrived(e)=.true.
        end if
      end do
      if (present(R4EK)) then
        if (ei==R4EK(1) .and. ej==R4EK(2) .and. ek_==R4EK(3) .and. el==R4EK(4)) arrived(e)=.true.
      end if
    end do
    do e=1,NE
      ei=EK(1,e); ej=EK(2,e); ek_=EK(3,e); el=EK(4,e)
      isst=tist(e)
      qeps_t = GET_EPS_QR(ST, 0)
      reps_t = GET_EPS_QR(ST, 1)
      if (isst) then; nsi=1; else; nsi=TIV(e)%N; end if
      ta=TIV(e)%TA(nsi); tb=TIV(e)%TB(nsi); ln=TIV(e)%LN(nsi)
      if (ln /= LNVAC) cycle
      if (arrived(e) .or. (tb-ta) <= qeps_t) then
        TIV(e)%LN(nsi) = DEPO_LN
      else if (TIV(e)%N >= G_NCWHOLE_N) then
        if ((tb-ta) > qeps_t) G_DNCWIDE = G_DNCWIDE + 1
        TIV(e)%LN(nsi) = DEPO_LN
      else
        if (isst) then
          call INSERT_FRONT(TIV(e), ta, ta+reps_t, DEPO_LN, ta+reps_t, tb, LNVAC)
        else
          call INSERT_BACK(TIV(e), ta, tb-reps_t, LNVAC, tb-reps_t, tb, DEPO_LN)
        end if
      end if
      call MERGE_ADJ(TIV(e))
      if (TIV(e)%N >= 5) then
        call COLLAPSE_VACANT_ANY_DEPO(TIV(e)); call MERGE_ADJ(TIV(e))
      end if
    end do
    do e=1,NE
      call SEGMENT_FROM_INTERVALS(ST, (/EK(1,e),EK(2,e),EK(3,e),EK(4,e)/), TIV(e), IST, MSG); if (IST/=0) return
    end do
  end subroutine DEPO_NODE_COMMIT

  subroutine ADDND(P, NP, MX, N)
    integer, intent(inout) :: P(3,MX), NP; integer, intent(in) :: MX, N(3)
    integer :: m
    do m=1,NP; if (all(P(:,m)==N)) return; end do
    if (NP >= MX) return
    NP=NP+1; P(:,NP)=N
  end subroutine ADDND

  subroutine INSERT_FRONT(IV, A1,B1,L1, A2,B2,L2)
    type(Ivl), intent(inout) :: IV; real(DP), intent(in) :: A1,B1,A2,B2; integer, intent(in) :: L1,L2
    type(Ivl):: R; integer :: m
    R%N=0
    R%N=1; R%TA(1)=A1; R%TB(1)=B1; R%LN(1)=L1
    R%N=2; R%TA(2)=A2; R%TB(2)=B2; R%LN(2)=L2
    do m=2, IV%N; R%N=R%N+1; R%TA(R%N)=IV%TA(m); R%TB(R%N)=IV%TB(m); R%LN(R%N)=IV%LN(m); end do
    IV=R
  end subroutine INSERT_FRONT

  subroutine INSERT_BACK(IV, A1,B1,L1, A2,B2,L2)
    type(Ivl), intent(inout) :: IV; real(DP), intent(in) :: A1,B1,A2,B2; integer, intent(in) :: L1,L2
    type(Ivl):: R; integer :: m
    R%N=0
    do m=1, IV%N-1; R%N=R%N+1; R%TA(R%N)=IV%TA(m); R%TB(R%N)=IV%TB(m); R%LN(R%N)=IV%LN(m); end do
    R%N=R%N+1; R%TA(R%N)=A1; R%TB(R%N)=B1; R%LN(R%N)=L1
    R%N=R%N+1; R%TA(R%N)=A2; R%TB(R%N)=B2; R%LN(R%N)=L2
    IV=R
  end subroutine INSERT_BACK

  subroutine DEPO_STEP_LOOP(ST, MGEO, EPS, MT, PR, DEPO_LN, LISUN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Epsset),  intent(in)    :: EPS
    type(Mattab),  intent(in)    :: MT
    type(Procrec), intent(in)    :: PR
    integer,       intent(in)    :: DEPO_LN, LISUN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: NMP, m, NI, a, b, kk, stepc, NREM, CAP
    integer,      allocatable :: MPEK(:,:), MPQI(:), MPRE(:,:)
    type(Dpinfo), allocatable :: INFOS(:)
    logical,      allocatable :: proc_done(:)
    type(Dpinfo) :: INFO
    logical  :: OK
    real(DP) :: SMIN, DT, CUM, TARGET, DTCAP, vw, vsum, smeet, rnt, rpt
    integer  :: NMPR, NRCHD
    real(DP), allocatable :: MPRT(:), MPRP(:)
    integer  :: NX1, NY1, NZ1
    type(Ivl):: IV
    real(DP) :: CUMLAST
    IST=0; MSG=' '
    CAP = EDGE_COUNT(MGEO)
    allocate(MPEK(4,CAP), MPQI(CAP), INFOS(CAP), proc_done(CAP), MPRE(4,CAP), MPRT(CAP), MPRP(CAP))
    NX1=MGEO%NX+1; NY1=MGEO%NY+1; NZ1=MGEO%NZ+1
    if (allocated(G_EMAP)) then
      if (size(G_EMAP) /= CAP) deallocate(G_EMAP, G_EMAP2)
    end if
    if (.not. allocated(G_EMAP)) allocate(G_EMAP(CAP), G_EMAP2(CAP))
    G_EMAP=0; G_EMAP2=0
    TARGET=PR%TIME
    DTCAP=PR%DT
    if (PR%RATE > 0.0_DP) DTCAP = min(DTCAP, EPS%TSEPS * ST%EPSLM / (PR%RATE * max(1.0_DP, maxval(G_GRW))))
    CUM=0.0_DP; stepc=0; CUMLAST=0.0_DP
    do while (CUM < TARGET)
      G_DCUM = CUM
      do                                   ! grow-retry collect
        call COLLECT_DEPO_MP(ST, MGEO, DEPO_LN, MPEK, MPQI, NMP, CAP, IST, MSG)
        if (IST==300) then; CAP=CAP*2; call GROWALL(); IST=0; cycle; end if
        if (IST/=0) return
        exit
      end do
      if (NMP==0) exit
      NI=0
      do m=1,NMP
        if (.not. DEPO_MP_MOVES(ST, MT, MPEK(1:4,m), MPQI(m), DEPO_LN, &
                                PR%SEEDMAT, PR%NSEED)) cycle
        call COMPUTE_DEPO_MP_INFO(ST, MGEO, EPS, MPEK(1,m),MPEK(2,m),MPEK(3,m),MPEK(4,m), MPQI(m), DEPO_LN, PR, INFO, OK, IST, MSG)
        if (IST/=0) return
        if (.not. OK) cycle
        NI=NI+1; INFOS(NI)=INFO
      end do
      if (NI==0) exit
      block
        integer :: eid
        do m=1,NI
          eid = (((INFOS(m)%EK-1)*NY1 + (INFOS(m)%EJ-1))*NX1 + (INFOS(m)%EI-1))*7 + INFOS(m)%EL
          G_EMAP2(eid) = G_EMAP(eid); G_EMAP(eid) = m
        end do
        do m=1,NI
          eid = (((INFOS(m)%EK-1)*NY1 + (INFOS(m)%EJ-1))*NX1 + (INFOS(m)%EI-1))*7 + INFOS(m)%EL
          if (m == G_EMAP(eid)) then
            if (G_EMAP2(eid) > 0) then
              a = G_EMAP2(eid); b = m
              call INTERVALS_OF_EDGE(ST, (/INFOS(a)%EI,INFOS(a)%EJ,INFOS(a)%EK,INFOS(a)%EL/), IV, IST, MSG); if (IST/=0) return
              do kk=1, IV%N-2
                if (IV%LN(kk+1)==LNVAC .and. IV%LN(kk)==DEPO_LN .and. IV%LN(kk+2)==DEPO_LN) then
                  vw = (IV%TB(kk+1)-IV%TA(kk+1)) * INFOS(a)%LEDGE
                  vsum = INFOS(a)%V + INFOS(b)%V
                  if (vsum > 0.0_DP) then
                    smeet = 0.999_DP * vw / vsum
                    INFOS(a)%S = smeet; INFOS(b)%S = smeet
                  end if
                  exit
                end if
              end do
            end if
            G_EMAP(eid) = 0; G_EMAP2(eid) = 0
          end if
        end do
      end block
      SMIN=huge(1.0_DP)
      do m=1,NI; if (INFOS(m)%S < SMIN) SMIN=INFOS(m)%S; end do
      DT = CLAMP_DT(SMIN, DTCAP, TARGET, CUM)
      NMPR=0
      do m=1,NI
        call DEPO_UPDATE_ONE_MP(ST, INFOS(m), DT, DEPO_LN, rnt, rpt, OK, IST, MSG); if (IST/=0) return
        if (OK) then; NMPR=NMPR+1; MPRE(:,NMPR)=(/INFOS(m)%EI,INFOS(m)%EJ,INFOS(m)%EK,INFOS(m)%EL/); MPRT(NMPR)=rnt; MPRP(NMPR)=rpt; end if
      end do
      call DEPO_SNAP_PHASE(ST, MGEO, DEPO_LN, IST, MSG); if (IST/=0) return
      call DEPO_FORCE_ARRIVAL(ST, MGEO, DEPO_LN, MPRE, MPRT, NMPR, NRCHD, IST, MSG); if (IST/=0) return
      CUM = CUM + DT; stepc=stepc+1
      if (G_FIELD) then
        if (CUM - CUMLAST >= PR%FLDINT .and. PR%TIME - CUM >= FLD_TAIL) then
          call DEPO_BUILD_FIELD(ST, MGEO, MT, PR, DEPO_LN, IST, MSG); if (IST/=0) return
          CUMLAST = CUM
        end if
      end if
      if (LISUN >= 0) then
        if (LIS_STEP_WANT(CUM)) then
          call COUNT_REM(); if (IST/=0) return
          call LIS_STEPLINE(LISUN, stepc, CUM, DT, NREM, '')
        else
          call LIS_STEP_HOLD(stepc, CUM, DT)
        end if
      end if
      if (stepc > 100000) then; IST=3; MSG='Depo: step overflow'; return; end if
    end do
    if (LISUN >= 0) then
      if (LIS_STEP_LASTNEED()) then
        call COUNT_REM(); if (IST/=0) return
        call LIS_STEP_LASTMP(NREM, '')
      end if
    end if
    deallocate(MPEK, MPQI, INFOS, proc_done, MPRE, MPRT, MPRP)
    if (allocated(G_EMAP)) deallocate(G_EMAP, G_EMAP2)
  contains

    subroutine COUNT_REM()
      do                                 ! grow-retry collect
        call COLLECT_DEPO_MP(ST, MGEO, DEPO_LN, MPEK, MPQI, NREM, CAP, IST, MSG)
        if (IST==300) then; CAP=CAP*2; call GROWALL(); IST=0; cycle; end if
        exit
      end do
    end subroutine COUNT_REM

    subroutine GROWALL()
      if (allocated(MPEK)) deallocate(MPEK, MPQI, INFOS, proc_done, MPRE, MPRT, MPRP)
      allocate(MPEK(4,CAP), MPQI(CAP), INFOS(CAP), proc_done(CAP), MPRE(4,CAP), MPRT(CAP), MPRP(CAP))
    end subroutine GROWALL
  end subroutine DEPO_STEP_LOOP

  subroutine DEPO_DIRECT(ST, MGEO, DEPO_LN, TH, NEDG, NNOD, NFAIL, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN
    real(DP),      intent(in)    :: TH
    integer,       intent(out)   :: NEDG, NNOD, NFAIL, IST
    character(len=*), intent(out):: MSG
    real(DP), parameter :: TEPS = 1.0e-6_DP, BIG = 1.0e29_DP
    integer   :: I, J, K, L, m, VAC, S3(3), E3(3), KL, KR
    real(DP)  :: vS, vE, LE, ta, tb, xa, xb, vL, vR, sL, sR, gn(3), graw(3), ehat(3), XS(3), XE(3), dl
    type(Ivl) :: IV, R
    logical   :: anyvac, chg
    integer   :: NUND, NUU, NGAP2
    IST = 0; MSG = ' '; NEDG = 0; NNOD = 0; NFAIL = 0; VAC = int(LNVAC); NUND = 0; NUU = 0; NGAP2 = 0
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          do L = 1, 7
            if (.not. EDGE_REAL(L, I, J, K, MGEO%NX, MGEO%NY, MGEO%NZ)) cycle
            call INTERVALS_OF_EDGE(ST, (/I,J,K,L/), IV, IST, MSG); if (IST/=0) return
            anyvac = .false.
            do m = 1, IV%N; if (IV%LN(m) == VAC) anyvac = .true.; end do
            if (.not. anyvac) cycle
            call EDGE_ENDP((/I,J,K/), L, S3, E3)
            vS = PHINODE(S3(1),S3(2),S3(3)); vE = PHINODE(E3(1),E3(2),E3(3))
            LE = EDGE_LEN(MGEO, (/I,J,K/), L)
            XS = (/ MGEO%X(S3(1)), MGEO%Y(S3(2)), MGEO%Z(S3(3)) /)
            XE = (/ MGEO%X(E3(1)), MGEO%Y(E3(2)), MGEO%Z(E3(3)) /)
            dl = sqrt(sum((XE-XS)**2)); ehat = (XE-XS)/max(dl,1.0d-30)
            R%N = 0; chg = .false.
            do m = 1, IV%N
              if (IV%LN(m) /= VAC) then
                call APP(R, IV%TA(m), IV%TB(m), IV%LN(m)); cycle
              end if
              ta = IV%TA(m); tb = IV%TB(m)
              if (m == 1) then; KL = 1
              else if (IV%LN(m-1) == DEPO_LN) then; KL = 2
              else; KL = 3; end if
              if (m == IV%N) then; KR = 1
              else if (IV%LN(m+1) == DEPO_LN) then; KR = 2
              else; KR = 3; end if
              vL = BIG; vR = BIG
              if (KL == 1) vL = vS
              if (KL == 2) vL = 0.0_DP
              if (KR == 1) vR = vE
              if (KR == 2) vR = 0.0_DP
              if (KL == 3 .and. KR == 1 .and. vE < BIG) then
                call PHI_GRAD(MGEO, E3, gn, graw)
                vL = max(vE - (tb-ta)*LE*dot_product(ehat, graw), 0.0_DP)
                if (.not.(sum(graw**2) > 0.0_DP)) vL = BIG
              end if
              if (KR == 3 .and. KL == 1 .and. vS < BIG) then
                call PHI_GRAD(MGEO, S3, gn, graw)
                vR = max(vS + (tb-ta)*LE*dot_product(ehat, graw), 0.0_DP)
                if (.not.(sum(graw**2) > 0.0_DP)) vR = BIG
              end if
              xa = ta; xb = tb
              if (KL == 2 .and. KR == 2) then
                sL = SLOPE_AT(vS, ta, LE, ehat, S3)
                sR = SLOPE_AT(vE, 1.0_DP - tb, LE, ehat, E3)
                xa = ta + TH/sL; xb = tb - TH/sR
                if (xa >= xb) then; xa = tb; xb = tb; else; NGAP2 = NGAP2 + 1; end if
              else if (KL == 2 .and. KR == 3) then
                sL = SLOPE_AT(vS, ta, LE, ehat, S3)
                xa = min(ta + TH/sL, tb)
              else if (KL == 3 .and. KR == 2) then
                sR = SLOPE_AT(vE, 1.0_DP - tb, LE, ehat, E3)
                xb = max(tb - TH/sR, ta)
              else if (vL < BIG .and. vR < BIG) then
                if (vL <= TH .and. vR <= TH) then
                  xa = tb; xb = tb
                else if (vL <= TH) then
                  xa = ta + (tb-ta)*(TH - vL)/(vR - vL)
                else if (vR <= TH) then
                  xb = tb - (tb-ta)*(TH - vR)/(vL - vR)
                end if
              else if (vL < BIG .and. KL == 1 .and. vL <= TH) then
                call PHI_GRAD(MGEO, S3, gn, graw)
                sL = max(LE*abs(dot_product(ehat, graw)), LE*1.0e-3_DP)
                xa = min(ta + (TH - vL)/sL, tb)
              else if (vR < BIG .and. KR == 1 .and. vR <= TH) then
                call PHI_GRAD(MGEO, E3, gn, graw)
                sR = max(LE*abs(dot_product(ehat, graw)), LE*1.0e-3_DP)
                xb = max(tb - (TH - vR)/sR, ta)
              end if
              if (KL == 3 .and. KR == 3) NUU = NUU + 1
              if (KR == 1 .and. .not.(vE <= TH) .and. xa > tb - TEPS) xa = tb - TEPS
              if (KL == 1 .and. .not.(vS <= TH) .and. xb < ta + TEPS) xb = ta + TEPS
              if (KL == 1 .and. vS <= TH .and. xa < ta + TEPS) xa = min(ta + TEPS, tb)
              if (KR == 1 .and. vE <= TH .and. xb > tb - TEPS) xb = max(tb - TEPS, ta)
              if (xa > ta) then; call APP(R, ta, min(xa,tb), DEPO_LN); chg = .true.; end if
              if (xa < tb .and. xb > xa) call APP(R, max(xa,ta), min(xb,tb), VAC)
              if (xb < tb .and. xb >= xa) then; call APP(R, max(xb,xa), tb, DEPO_LN); chg = .true.; end if
            end do
            if (.not. chg) cycle
            call MERGE_ADJ(R)
            if (R%N > 4) then; NFAIL = NFAIL + 1; cycle; end if
            call SEGMENT_FROM_INTERVALS(ST, (/I,J,K,L/), R, IST, MSG); if (IST/=0) return
            NEDG = NEDG + 1
          end do
        end do
      end do
    end do
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          if (int(ST%NDLAY(I,J,K)) /= VAC) cycle
          if (PHINODE(I,J,K) >= BIG) NUND = NUND + 1
          if (PHINODE(I,J,K) <= TH) then
            ST%NDLAY(I,J,K) = int(DEPO_LN, 2); NNOD = NNOD + 1
          end if
        end do
      end do
    end do
  contains
    real(DP) function SLOPE_AT(v, dq, LEN, EH, N3) result(sl)
      real(DP), intent(in) :: v, dq, LEN, EH(3)
      integer,  intent(in) :: N3(3)
      real(DP) :: g1(3), g2(3)
      sl = -1.0_DP
      if (v < 0.0_DP .and. v > -BIG .and. dq > TEPS) sl = abs(v)/dq
      if (sl <= 0.0_DP) then
        call PHI_GRAD(MGEO, N3, g1, g2)
        sl = LEN*abs(dot_product(EH, g2))
      end if
      if (sl < LEN*1.0e-3_DP) sl = LEN
    end function SLOPE_AT
  end subroutine DEPO_DIRECT

  subroutine DEPO_DIRECT_EF(ST, MGEO, EF, DEPO_LN, TH, NEDG, NNOD, NFAIL, NNOV, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Efield),  intent(in)    :: EF
    integer,       intent(in)    :: DEPO_LN
    real(DP),      intent(in)    :: TH
    integer,       intent(out)   :: NEDG, NNOD, NFAIL, NNOV, IST
    character(len=*), intent(out):: MSG
    real(DP), parameter :: TEPS = 1.0e-6_DP
    integer   :: I, J, K, L, m, q, nq, VAC, S3(3), E3(3)
    real(DP)  :: vS, vE, LE, ta, tb, xa, xb, vL, vR, sL, sR, ehat(3), XS(3), XE(3), dl
    type(Ivl) :: IV, R
    logical   :: anyvac, chg, same, sdL, sdR, ndL, ndR
    IST = 0; MSG = ' '; NEDG = 0; NNOD = 0; NFAIL = 0; NNOV = 0; VAC = int(LNVAC)
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          do L = 1, 7
            if (.not. EDGE_REAL(L, I, J, K, MGEO%NX, MGEO%NY, MGEO%NZ)) cycle
            call INTERVALS_OF_EDGE(ST, (/I,J,K,L/), IV, IST, MSG); if (IST/=0) return
            anyvac = .false.
            do m = 1, IV%N; if (IV%LN(m) == VAC) anyvac = .true.; end do
            if (.not. anyvac) cycle
            nq = 0
            do q = 1, MAXQ_EF; if (EF%TPQ(I,J,K,L,q) >= 0.0_DP) nq = q; end do
            same = (nq == IV%N - 1)
            if (same) then
              do q = 1, nq
                if (abs(EF%TPQ(I,J,K,L,q) - IV%TB(q)) > 1.0e-9_DP) same = .false.
              end do
            end if
            if (.not. same) then; NNOV = NNOV + 1; cycle; end if
            call EDGE_ENDP((/I,J,K/), L, S3, E3)
            vS = EF%PHIN(EFIELD_NDIDX(EF, S3(1),S3(2),S3(3)))
            vE = EF%PHIN(EFIELD_NDIDX(EF, E3(1),E3(2),E3(3)))
            LE = EDGE_LEN(MGEO, (/I,J,K/), L)
            XS = (/ MGEO%X(S3(1)), MGEO%Y(S3(2)), MGEO%Z(S3(3)) /)
            XE = (/ MGEO%X(E3(1)), MGEO%Y(E3(2)), MGEO%Z(E3(3)) /)
            dl = sqrt(sum((XE-XS)**2)); ehat = (XE-XS)/max(dl,1.0d-30)
            R%N = 0; chg = .false.
            do m = 1, IV%N
              if (IV%LN(m) /= VAC) then
                call APP(R, IV%TA(m), IV%TB(m), IV%LN(m)); cycle
              end if
              ta = IV%TA(m); tb = IV%TB(m)
              ndL = (m == 1); ndR = (m == IV%N)
              sdL = .false.; sdR = .false.
              if (ndL) then; vL = vS; else; vL = EF%PHIQ(I,J,K,L,m-1); sdL = EF%SEEDQ(I,J,K,L,m-1); end if
              if (ndR) then; vR = vE; else; vR = EF%PHIQ(I,J,K,L,m);   sdR = EF%SEEDQ(I,J,K,L,m);   end if
              xa = ta; xb = tb
              if (sdL .and. sdR) then
                sL = SLOPE_AT2(PHINODE(S3(1),S3(2),S3(3)), ta, LE, ehat, S3)
                sR = SLOPE_AT2(PHINODE(E3(1),E3(2),E3(3)), 1.0_DP - tb, LE, ehat, E3)
                xa = ta + TH/sL; xb = tb - TH/sR
                if (xa >= xb) then; xa = tb; xb = tb; end if
              else if (vL < BIGD_EF .and. vR < BIGD_EF) then
                if (vL <= TH .and. vR <= TH) then
                  xa = tb; xb = tb
                else if (vL <= TH) then
                  xa = ta + (tb-ta)*(TH - vL)/(vR - vL)
                else if (vR <= TH) then
                  xb = tb - (tb-ta)*(TH - vR)/(vL - vR)
                end if
              else if (vL < BIGD_EF .and. vL <= TH) then
                xa = min(ta + (TH - vL)/max(LE,1.0d-30), tb)
              else if (vR < BIGD_EF .and. vR <= TH) then
                xb = max(tb - (TH - vR)/max(LE,1.0d-30), ta)
              end if
              if (ndR .and. .not.(vE <= TH) .and. xa > tb - TEPS) xa = tb - TEPS
              if (ndL .and. .not.(vS <= TH) .and. xb < ta + TEPS) xb = ta + TEPS
              if (ndL .and. vS <= TH .and. xa < ta + TEPS) xa = min(ta + TEPS, tb)
              if (ndR .and. vE <= TH .and. xb > tb - TEPS) xb = max(tb - TEPS, ta)
              if (xa > ta) then; call APP(R, ta, min(xa,tb), DEPO_LN); chg = .true.; end if
              if (xa < tb .and. xb > xa) call APP(R, max(xa,ta), min(xb,tb), VAC)
              if (xb < tb .and. xb >= xa) then; call APP(R, max(xb,xa), tb, DEPO_LN); chg = .true.; end if
            end do
            if (.not. chg) cycle
            call MERGE_ADJ(R)
            if (R%N > 4) then; NFAIL = NFAIL + 1; cycle; end if
            call SEGMENT_FROM_INTERVALS(ST, (/I,J,K,L/), R, IST, MSG); if (IST/=0) return
            NEDG = NEDG + 1
          end do
        end do
      end do
    end do
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          if (int(ST%NDLAY(I,J,K)) /= VAC) cycle
          if (EF%PHIN(EFIELD_NDIDX(EF, I,J,K)) <= TH) then
            ST%NDLAY(I,J,K) = int(DEPO_LN, 2); NNOD = NNOD + 1
          end if
        end do
      end do
    end do
  contains
    real(DP) function SLOPE_AT2(v, dq, LEN, EH, N3) result(sl)
      real(DP), intent(in) :: v, dq, LEN, EH(3)
      integer,  intent(in) :: N3(3)
      real(DP) :: g1(3), g2(3)
      sl = -1.0_DP
      if (v < 0.0_DP .and. v > -1.0e29_DP .and. dq > TEPS) sl = abs(v)/dq
      if (sl <= 0.0_DP) then
        call PHI_GRAD(MGEO, N3, g1, g2)
        sl = LEN*abs(dot_product(EH, g2))
      end if
      if (sl < LEN*1.0e-3_DP) sl = LEN
    end function SLOPE_AT2
  end subroutine DEPO_DIRECT_EF

  subroutine DEPO_RESOLVE_4SEG(ST, MGEO, DEPO_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: i,j,k,L, idx, ndln, S3(3), E3(3), N3(3)
    real(DP) :: qeps_t
    type(Ivl):: IV
    logical  :: ld, rd, chg, atnode
    IST=0; MSG=' '
    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (ST%SEG(i,j,k,L)%T2 < 0.0_DP) cycle
      call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
      qeps_t = GET_EPS_QR(ST, 0)
      call EDGE_ENDP((/i,j,k/), L, S3, E3)
      chg=.false.
      do idx=1, IV%N
        if (IV%LN(idx) /= LNVAC) cycle
        ld = (idx>1)      .and. (IV%LN(max(idx-1,1))==DEPO_LN) &
             .and. (IV%TB(max(idx-1,1))-IV%TA(max(idx-1,1)) > qeps_t)
        rd = (idx<IV%N)   .and. (IV%LN(min(idx+1,IV%N))==DEPO_LN) &
             .and. (IV%TB(min(idx+1,IV%N))-IV%TA(min(idx+1,IV%N)) > qeps_t)
        if (.not.(ld .or. rd)) cycle
        atnode = (idx==1 .or. idx==IV%N)
        if (.not. atnode) then
          IV%LN(idx)=DEPO_LN; chg=.true.
        else
          if (idx==1) then; N3=S3; else; N3=E3; end if
          ndln = int(ST%NDLAY(N3(1),N3(2),N3(3)))
          if (ndln == DEPO_LN) then
            IV%LN(idx)=DEPO_LN; chg=.true.
          else if (ndln == int(LNVAC)) then
            if (chg) then
              call MERGE_ADJ(IV)
              call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
            end if
            call DEPO_NODE_COMMIT(ST, MGEO, DEPO_LN, N3, 0, G_DUM4, G_DUMR, &
                                  IST, MSG, R4EK=(/i,j,k,L/)); if (IST/=0) return
            chg=.false.
            call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
            if (IV%N <= 1) exit
          else
            G_D4NDMAT = G_D4NDMAT + 1
          end if
        end if
      end do
      if (chg) then
        call MERGE_ADJ(IV)
        call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
      end if
    end do; end do; end do; end do
  end subroutine DEPO_RESOLVE_4SEG

  subroutine DEPO_FILL_DVD_POCKETS(ST, MGEO, DEPO_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: DEPO_LN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: i,j,k,L
    type(Ivl):: IV, NV
    IST=0; MSG=' '
    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (ST%SEG(i,j,k,L)%T0 < 0.0_DP) cycle
      call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
      if (IV%N /= 3) cycle
      if (IV%LN(1)==DEPO_LN .and. IV%LN(2)==LNVAC .and. IV%LN(3)==DEPO_LN) then
        NV%N=1; NV%TA(1)=IV%TA(1); NV%TB(1)=IV%TB(3); NV%LN(1)=DEPO_LN
        call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), NV, IST, MSG); if (IST/=0) return
      end if
    end do; end do; end do; end do
  end subroutine DEPO_FILL_DVD_POCKETS

  subroutine DEPO_EF_BUILD_SOLVE(CTX, PR, DEPO_LN, EFD, NSW, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR, DEPO_LN
    type(Efield),     intent(inout) :: EFD
    integer,          intent(out)   :: NSW, IST
    character(len=*), intent(out)   :: MSG
    integer  :: NOSC, NUPDH(16), LNX, NLNX
    real(DP) :: DMAXH(16)
    logical  :: CONV
    logical, allocatable :: GROW(:)
    NSW = 0; IST = 0; MSG = ' '
    NLNX = CTX%ST%NLN
    allocate(GROW(0:max(NLNX,DEPO_LN)+1)); GROW = .false.
    do LNX = 1, ubound(GROW,1)
      if (LNX == DEPO_LN) then; GROW(LNX) = .true.; cycle; end if
      if (LNX >= NLNX) cycle
      GROW(LNX) = .not. LN_IS_RESIST(CTX%ST, CTX%MTAB, LNX, CTX%PIN%PROC(PR)%SEEDMAT, CTX%PIN%PROC(PR)%NSEED)
    end do
    call EFIELD_BUILD_DEPO(EFD, CTX%ST, CTX%MGEO, GROW, IST, MSG)
    deallocate(GROW)
    if (IST /= 0) then; call EFIELD_FREE(EFD); return; end if
    call EFIELD_GEO_DEPO(EFD, CTX%ST, CTX%MGEO, NSW, IST, MSG)
    if (IST /= 0) then; call EFIELD_FREE(EFD); return; end if
    MSG = ' '
  end subroutine DEPO_EF_BUILD_SOLVE

  !-- Executes one [Depo] or [Epi] process.
  subroutine EXECUTE_DEPO(CTX, PR, MASKDIR, IST, MSG)
    type(Prectx),  intent(inout) :: CTX
    integer,       intent(in)    :: PR
    character(len=*),intent(in)  :: MASKDIR
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: DEPO_LN, NOV
    real(DP) :: QND, QPHYS, MMIN, RATE0
    IST=0; MSG=' '
    G_D4NDMAT = 0; G_DOVSKIP = 0; G_DNCWIDE = 0
    if (len_trim(CTX%PIN%PROC(PR)%MASK) > 0) then
      if (CTX%LISUN >= 0) call LIS_COND(CTX%LISUN, 'method: geometric operation (mask)')     ! [v10]
      call DEPO_MASK_FILL(CTX, PR, MASKDIR, IST, MSG); return
    end if
    block
      associate (P => CTX%PIN%PROC(PR))
        P%DIR = (/ 0.0_DP, 0.0_DP, 1.0_DP /)
        P%ETA = 0.0_DP
        if (.not.(P%DT > 0.0_DP)) then; IST=103; MSG='[Depo] dt missing or must be > 0'; return; end if
        if (P%DT > P%TIME)        then; IST=104; MSG='[Depo] dt must be <= time'; return; end if
      end associate
    end block
    G_GRW   = max(CTX%PIN%PROC(PR)%GRW, GRW_MIN)
    G_GSHP  = CTX%PIN%PROC(PR)%GSHP
    G_ANISO = any(abs(CTX%PIN%PROC(PR)%GRW - 1.0_DP) > 1.0e-12_DP) .or. (G_GSHP /= 0)
    if (.not. G_ANISO) G_GRW = 1.0_DP
    if (CTX%PIN%PROC(PR)%DFIELD) then
      G_NXP=CTX%MGEO%NX+1; G_NYP=CTX%MGEO%NY+1; G_NZP=CTX%MGEO%NZ+1
      if (allocated(G_PHI)) deallocate(G_PHI)
      allocate(G_PHI(G_NXP*G_NYP*G_NZP))
      G_SELECTIVE = (CTX%PIN%PROC(PR)%NSEED > 0)
      if (allocated(G_INMASK)) deallocate(G_INMASK)
      allocate(G_INMASK(G_NXP*G_NYP*G_NZP)); G_INMASK=.true.
      block
        type(Maskin) :: MK
        integer :: iix,iiy,iiz,ndp
        real(DP),parameter :: MEPS=1.0e-8_DP
        G_HASMASK=.false.
        if (len_trim(CTX%PIN%PROC(PR)%MASK) > 0) then
          call LOAD_MASK(trim(MASKDIR)//trim(CTX%PIN%PROC(PR)%MASK), MK, IST, MSG); if (IST/=0) return
          do iiz=1,G_NZP; do iiy=1,G_NYP; do iix=1,G_NXP
            ndp=iix+(iiy-1)*G_NXP+(iiz-1)*G_NXP*G_NYP
            G_INMASK(ndp)=IS_INSIDE(CTX%MGEO%X(iix), CTX%MGEO%Y(iiy), MK, MEPS)
          end do; end do; end do
          G_MASK=MK; G_HASMASK=.true.
        end if
        call DEPO_FIELD_GROWTH(G_GRW, G_GSHP)
        call DEPO_FIELD_PHI(CTX%ST, CTX%MGEO, CTX%MTAB, &
             CTX%PIN%PROC(PR)%SEEDMAT, CTX%PIN%PROC(PR)%NSEED, G_INMASK, G_PHI, IST, MSG)
        call DEPO_FIELD_GROWTH((/1.0_DP, 1.0_DP, 1.0_DP/))
      end block
      if (IST/=0) return
      G_FIELD=.true.
    end if
    if (CTX%PIN%PROC(PR)%SAME) then
      if (G_LASTDEPO_LN < 1) then
        IST=173; MSG='[Depo] same: no preceding depo layer'; return
      end if
      DEPO_LN = G_LASTDEPO_LN
    else
      DEPO_LN = ADD_LAYER(CTX%ST, CTX%PIN%PROC(PR)%IPORD, CTX%PIN%PROC(PR)%MATID)
    end if
    G_LASTDEPO_LN = DEPO_LN
    call SET_SFI_THICK(CTX%PIN%PROC(PR)%RATE * CTX%PIN%PROC(PR)%TIME * max(1.0_DP, maxval(CTX%PIN%PROC(PR)%GRW)))
    QND = RESOLVE_QEPS_ND(CTX%EPS, CTX%PIN%PROC(PR)%QEPSD)
    call SETUP_QEPS(CTX%ST, CTX%EPS, CTX%MGEO, QND, QPHYS, MMIN, IST, MSG); if (IST/=0) return
    RATE0 = CTX%PIN%PROC(PR)%RATE
    CTX%PIN%PROC(PR)%RATE = RATEQ_CORR(CTX%PIN%PROC(PR)%RATE, QND)   ! effective rate
    if (CTX%PIN%PROC(PR)%NSEED == 0) then
      call DEPO_OVERLAP(CTX%ST, CTX%MGEO, DEPO_LN, NOV, IST, MSG, ZTOP=CTX%PIN%PROC(PR)%ZTOP); if (IST/=0) return
    end if
    NOV = 0
    if (CTX%PIN%PROC(PR)%NSEED > 0) then
      call EPI_SEED_INTERFACE(CTX%ST, CTX%MGEO, DEPO_LN, CTX%PIN%PROC(PR)%SEEDMAT, &
           CTX%PIN%PROC(PR)%NSEED, NOV, IST, MSG); if (IST/=0) return
    end if
    if (CTX%LISUN >= 0) then
      if (.not. (G_FIELD .and. .not. G_HASMASK .and. CTX%PIN%PROC(PR)%ZTOP < 0.0_DP)) then
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping; no direct method for this process)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      else if (CTX%PIN%PROC(PR)%MPMETH) then
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      else
        call LIS_COND(CTX%LISUN, 'method: direct')
      end if
    end if
    if ((.not. CTX%PIN%PROC(PR)%MPMETH) .and. G_FIELD .and. .not. G_HASMASK .and. CTX%PIN%PROC(PR)%ZTOP < 0.0_DP) then
      block
        integer :: NEDG, NNOD, NFAIL, NNOV, NSW, NUPDH(16), NLNX
        real(DP) :: DMAXH(16)
        logical  :: CONV
        logical, allocatable :: GROW(:)
        type(Efield) :: EFD
        character(len=160) :: l
        if (G_ANISO) then
          call DEPO_DIRECT(CTX%ST, CTX%MGEO, DEPO_LN, RATE0*CTX%PIN%PROC(PR)%TIME, NEDG, NNOD, NFAIL, IST, MSG)
          if (IST /= 0) return
        else
          call DEPO_EF_BUILD_SOLVE(CTX, PR, DEPO_LN, EFD, NSW, IST, MSG)
          if (IST /= 0) return
          NLNX = CTX%ST%NLN
          call DEPO_DIRECT_EF(CTX%ST, CTX%MGEO, EFD, DEPO_LN, RATE0*CTX%PIN%PROC(PR)%TIME, NEDG, NNOD, NFAIL, NNOV, IST, MSG)
          call EFIELD_FREE(EFD)
          if (IST /= 0) return
        end if
        if (CTX%LISUN >= 0) then
          if (NFAIL > 0) then
            write(l,'(A,I0,A)') 'WARNING direct: ',NFAIL,' ridge line(s) not rewritten (over 4 intervals)'
            call LIS_WARN(CTX%LISUN, trim(l))
          end if
        end if
      end block
    else
      G_EFD_OK = .false.; G_EFD_NOV = 0; G_EFD_NNEG = 0; G_EFD_NZERO = 0; G_EFD_NTINY = 0; G_EFD_NPAST = 0
      if (G_FIELD .and. .not. G_HASMASK .and. .not. G_ANISO) then
        block
          integer :: NSW2
          call DEPO_EF_BUILD_SOLVE(CTX, PR, DEPO_LN, G_EFD, NSW2, IST, MSG)
          if (IST /= 0) return
          G_EFD_OK = .true.
        end block
      end if
      call DEPO_STEP_LOOP(CTX%ST, CTX%MGEO, CTX%EPS, CTX%MTAB, CTX%PIN%PROC(PR), DEPO_LN, CTX%LISUN, IST, MSG)
      if (G_EFD_OK) then
        call EFIELD_FREE(G_EFD); G_EFD_OK = .false.
      end if
    end if
    G_FIELD=.false.; G_SELECTIVE=.false.; if (allocated(G_PHI)) deallocate(G_PHI)
    G_GRW = 1.0_DP; G_ANISO = .false.; G_GSHP = 0
    if (allocated(G_INMASK)) deallocate(G_INMASK)
    if (IST/=0) return
    call FLUSH_FLOAT(CTX%ST)
    call REMOVE_DEGENERATE_SEGMENTS(CTX%ST, CTX%MGEO, CTX%EPS, IST, MSG); if (IST/=0) return
    call DEPO_RESOLVE_4SEG(CTX%ST, CTX%MGEO, DEPO_LN, IST, MSG); if (IST/=0) return
    call DEPO_FILL_DVD_POCKETS(CTX%ST, CTX%MGEO, DEPO_LN, IST, MSG); if (IST/=0) return
    CTX%ST%IZV = COMPUTE_IZV(CTX%ST, CTX%MGEO)
    call SET_SFI_THICK(-1.0_DP)
  end subroutine EXECUTE_DEPO

  subroutine DEPO_FILL_UNDERLAYER_VOID(ST, MGEO, LND, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: LND
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer   :: i, j, k, L, m, EK(4)
    logical   :: hasLND, changed
    type(Ivl) :: IV
    IST=0; MSG=' '
    do L=1,7
      do k=1,MGEO%NZ+1; do j=1,MGEO%NY+1; do i=1,MGEO%NX+1
        if (.not. EDGE_REAL(L,i,j,k,MGEO%NX,MGEO%NY,MGEO%NZ)) cycle
        EK=(/i,j,k,L/)
        call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG); if (IST/=0) return
        if (IV%N < 3) cycle
        hasLND=.false.
        do m=1,IV%N; if (IV%LN(m)==LND) hasLND=.true.; end do
        if (.not. hasLND) cycle
        changed=.false.
        do m=2,IV%N-1
          if (IV%LN(m)/=int(LNVAC)) cycle
          if ( (IV%LN(m-1)==LND .and. IV%LN(m+1)>0) .or. &
               (IV%LN(m+1)==LND .and. IV%LN(m-1)>0) ) then
            IV%LN(m)=LND; changed=.true.
          end if
        end do
        if (.not. changed) cycle
        call MERGE_ADJ(IV)
        if (IV%N >= 4) then
          IST=322
          write(MSG,'(A,4(I0,1X),A,I0)') &
            'DEPO_FILL_UNDERLAYER_VOID: >3 segments at edge ', i,j,k,L,' N=',IV%N
          return
        end if
        call SEGMENT_FROM_INTERVALS(ST, EK, IV, IST, MSG); if (IST/=0) return
      end do; end do; end do
    end do
  end subroutine DEPO_FILL_UNDERLAYER_VOID

  subroutine DEPO_MASK_FILL(CTX, PR, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Maskin) :: MASK
    integer  :: NX, NY, NZ, ix, iy, k, cix, ciy, NEWLN, MID, IPORD, ncol, i, j, L
    real(DP) :: z0, z1, thick, LEPS, REPS, LMIN
    real(DP), parameter :: MEPS = 1.0e-8_DP
    logical  :: found
    IST=0; MSG=' '
    NX=CTX%MGEO%NX; NY=CTX%MGEO%NY; NZ=CTX%MGEO%NZ
    LEPS=CTX%EPS%EPSL; REPS=CTX%EPS%REPS
    MID=CTX%PIN%PROC(PR)%MATID; IPORD=CTX%PIN%PROC(PR)%IPORD
    call LOAD_MASK(trim(MASKDIR)//trim(CTX%PIN%PROC(PR)%MASK), MASK, IST, MSG); if (IST/=0) return
    found=.false.; cix=0; ciy=0
    outer: do ix=1,NX+1
      do iy=1,NY+1
        if (IS_INSIDE(CTX%MGEO%X(ix), CTX%MGEO%Y(iy), MASK, MEPS)) then
          cix=ix; ciy=iy; found=.true.; exit outer
        end if
      end do
    end do outer
    if (.not. found) then; IST=320; MSG='[Depo] mask: no node inside mask'; return; end if
    z0    = COLUMN_TOP_Z(CTX%ST, CTX%MGEO, cix, ciy)
    thick = CTX%PIN%PROC(PR)%RATE * CTX%PIN%PROC(PR)%TIME
    if (.not. (thick > 0.0_DP)) then; IST=321; MSG='[Depo] mask: rate*time <= 0'; return; end if
    z1 = z0 + thick
    if (CTX%PIN%PROC(PR)%ZTOP >= 0.0_DP) z1 = CTX%PIN%PROC(PR)%ZTOP
    do k=1,NZ+1
      if (abs(z1 - CTX%MGEO%Z(k)) < LEPS) then; z1 = CTX%MGEO%Z(k) + REPS; exit; end if
    end do
    NEWLN = ADD_LAYER(CTX%ST, IPORD, MID)
    LMIN  = MESH_MIN_WIDTH(CTX%MGEO)
    do L=1,7
      do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1
        if (.not. EDGE_REAL(L,i,j,k,NX,NY,NZ)) cycle
        call MASK_BOX_RELABEL_EDGE(CTX%ST, CTX%MGEO, MASK, (/i,j,k,L/), z1, .true., LNVAC, NEWLN, REPS, LMIN, IST, MSG)
        if (IST/=0) return
      end do; end do; end do
    end do
    ncol = 0
    do iy=1,NY+1; do ix=1,NX+1
      if (.not. IS_INSIDE(CTX%MGEO%X(ix), CTX%MGEO%Y(iy), MASK, MEPS)) cycle
      ncol = ncol + 1
      do k=1,NZ+1
        if (CTX%MGEO%Z(k) > z1) exit
        if (CTX%ST%NDLAY(ix,iy,k)==int(LNVAC,2)) CTX%ST%NDLAY(ix,iy,k)=int(NEWLN,2)
      end do
    end do; end do
    call DEPO_FILL_UNDERLAYER_VOID(CTX%ST, CTX%MGEO, NEWLN, IST, MSG); if (IST/=0) return
    CTX%ST%IZV = COMPUTE_IZV(CTX%ST, CTX%MGEO)
    CTX%ST%DT = 0.0_DP
  end subroutine DEPO_MASK_FILL

  !-- On one cell edge, changes the layer FROMLN to TOLN inside the box of the mask.
  subroutine MASK_BOX_RELABEL_EDGE(ST, MGEO, MASK, EK, ZTHR, ZBELOW, FROMLN, TOLN, REPS, LMIN, IST, MSG, FROMLNS)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    type(Maskin),     intent(in)    :: MASK
    integer,          intent(in)    :: EK(4), FROMLN, TOLN
    real(DP),         intent(in)    :: ZTHR, REPS, LMIN
    logical,          intent(in)    :: ZBELOW
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer, optional, intent(in)   :: FROMLNS(:)
    real(DP), parameter :: MEPS = 1.0e-8_DP
    integer  :: O1(3), O2(3), s1(3), e1(3), it, p, NN, qln
    real(DP) :: xs, ys, xe, ye, zs, ze, lo, hi, tmid, mlo, mhi, zlo, zhi, boxlo, boxhi, epst, tzc, mid
    real(DP) :: cuts(24)
    logical  :: ins, ine, inm, changed
    type(Ivl) :: IV, OUT
    IST=0; MSG=' '
    call EDGE_ENDPTS(EK(4), O1, O2)
    s1=(/EK(1),EK(2),EK(3)/)+O1; e1=(/EK(1),EK(2),EK(3)/)+O2
    xs=MGEO%X(s1(1)); ys=MGEO%Y(s1(2)); zs=MGEO%Z(s1(3))
    xe=MGEO%X(e1(1)); ye=MGEO%Y(e1(2)); ze=MGEO%Z(e1(3))
    if (ZBELOW) then
      if (min(zs,ze) > ZTHR) return
    else
      if (max(zs,ze) < ZTHR) return
    end if
    ins = IS_INSIDE(xs,ys,MASK,MEPS); ine = IS_INSIDE(xe,ye,MASK,MEPS)
    if (.not.ins .and. .not.ine) return
    epst = REPS * LMIN / EDGE_LEN(MGEO, (/EK(1),EK(2),EK(3)/), EK(4))
    if (.not.(epst > 0.0_DP) .or. epst >= 0.5_DP) epst = REPS
    !-- mask t-interval [mlo,mhi]
    if (ins .and. ine) then
      mlo=0.0_DP; mhi=1.0_DP
    else
      lo=0.0_DP; hi=1.0_DP
      do it=1,60
        tmid=0.5_DP*(lo+hi)
        inm = IS_INSIDE(xs+tmid*(xe-xs), ys+tmid*(ye-ys), MASK, MEPS)
        if (inm .eqv. ins) then; lo=tmid; else; hi=tmid; end if
      end do
      tmid=0.5_DP*(lo+hi)
      if (ins) then; mlo=0.0_DP; mhi=max(tmid, epst)
      else;          mhi=1.0_DP; mlo=min(tmid, 1.0_DP-epst); end if
    end if
    if (abs(ze-zs) < 1.0e-30_DP) then
      zlo=0.0_DP; zhi=1.0_DP
    else
      tzc=(ZTHR-zs)/(ze-zs)
      tzc=min(1.0_DP, max(0.0_DP, tzc))
      if (ZBELOW) then
        if (ze > zs) then; zlo=0.0_DP; zhi=tzc
        else;              zhi=1.0_DP; zlo=tzc; end if
      else
        if (ze > zs) then; zhi=1.0_DP; zlo=tzc
        else;              zlo=0.0_DP; zhi=tzc; end if
      end if
    end if
    boxlo=max(mlo,zlo); boxhi=min(mhi,zhi)
    if (boxlo >= boxhi) return
    call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG); if (IST/=0) return
    NN=0
    do p=1,IV%N; call ADDCUT(cuts, NN, IV%TA(p)); end do
    call ADDCUT(cuts, NN, 1.0_DP)
    call ADDCUT(cuts, NN, boxlo); call ADDCUT(cuts, NN, boxhi)
    OUT%N=0; changed=.false.
    do p=1,NN-1
      if (cuts(p+1)-cuts(p) < 1.0e-9_DP) cycle
      mid=0.5_DP*(cuts(p)+cuts(p+1))
      qln = PRELN_AT(IV, mid)
      if (mid > boxlo .and. mid < boxhi) then
        if (present(FROMLNS)) then
          if (any(qln == FROMLNS)) then; qln = TOLN; changed=.true.; end if
        else if (qln == FROMLN) then
          qln = TOLN; changed=.true.
        end if
      end if
      if (OUT%N >= 1) then
        if (OUT%LN(OUT%N) == qln) then
          OUT%TB(OUT%N)=cuts(p+1); cycle
        end if
      end if
      OUT%N=OUT%N+1; OUT%TA(OUT%N)=cuts(p); OUT%TB(OUT%N)=cuts(p+1); OUT%LN(OUT%N)=qln
    end do
    if (.not. changed) return
    if (OUT%N > 4) then; IST=323; MSG='mask box relabel: > 4 segments on edge'; return; end if
    call SEGMENT_FROM_INTERVALS(ST, EK, OUT, IST, MSG)
  contains
    subroutine ADDCUT(c, n, val)
      real(DP), intent(inout) :: c(:)
      integer,  intent(inout) :: n
      real(DP), intent(in)    :: val
      integer  :: a, b
      real(DP) :: v
      v = min(1.0_DP, max(0.0_DP, val)); a = 1
      do while (a <= n)
        if (abs(c(a)-v) < 1.0e-12_DP) return
        if (c(a) > v) exit
        a = a + 1
      end do
      do b = n, a, -1; c(b+1)=c(b); end do
      c(a)=v; n=n+1
    end subroutine ADDCUT
    integer function PRELN_AT(iv0, t) result(r)
      type(Ivl), intent(in) :: iv0
      real(DP),  intent(in) :: t
      integer :: kk
      r = iv0%LN(iv0%N)
      do kk=1,iv0%N
        if (t >= iv0%TA(kk) .and. t < iv0%TB(kk)) then; r=iv0%LN(kk); return; end if
      end do
    end function PRELN_AT
  end subroutine MASK_BOX_RELABEL_EDGE

  subroutine DEPO_BUILD_FIELD(ST, MGEO, MT, PR, ADDLN, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    type(Mattab),     intent(in)    :: MT
    type(Procrec),    intent(in)    :: PR
    integer,          intent(in)    :: ADDLN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: SEEDX(size(PR%SEEDMAT)+1), NS, mid, q
    logical :: dup
    IST = 0; MSG = ' '
    if (.not. allocated(G_INMASK)) return
    NS = PR%NSEED
    if (NS > 0) SEEDX(1:NS) = PR%SEEDMAT(1:NS)
    if (NS > 0 .and. ADDLN > 0 .and. ADDLN < ST%NLN) then
      mid = int(ST%LSTK(2, ADDLN+1))
      dup = .false.
      do q = 1, NS
        if (SEEDX(q) == mid) dup = .true.
      end do
      if (.not. dup .and. NS < size(SEEDX)) then
        NS = NS + 1; SEEDX(NS) = mid
      end if
    end if
    call DEPO_FIELD_GROWTH(G_GRW, G_GSHP)
    call DEPO_FIELD_PHI(ST, MGEO, MT, SEEDX, NS, G_INMASK, G_PHI, IST, MSG)
    call DEPO_FIELD_GROWTH((/1.0_DP, 1.0_DP, 1.0_DP/))
    if (IST /= 0) return
    G_FIELD = .true.
  end subroutine DEPO_BUILD_FIELD

end module Sim_depo
