!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_etch_core
  !-- Common routines of etching: collection of the moving points, advance of one moving point,
  !   snap to a node, direct method (ETCH_DIRECT_M).
  use Kinds
  use Const_topo, only: LNVAC
  use Pre_types,  only: Simstat, Meshgeo
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, &
                        PERFORATION_SNAP, GET_EPS_QR
  use Sim_moving_point, only: POS_AT_T, EDGE_ENDP, EDGES_AT_NODE, NODE_AT_START
  use Sim_depo,   only: Dpinfo
  use Etch_field, only: IN_TGT
  use Etch_field, only: Efield, EFIELD_T_AT, EFIELD_NDIDX, BIGD_EF
  use Pre_topo,   only: EDGE_REAL, CELL_VERT, RIDGE_EDGE, RIDGE_NODES, EDGE_ENDPTS
  implicit none
  private
  real(DP), save, public :: G_VLAMDA = 0.1_DP
  integer,  save, public :: G_SNPDEFER = 0
  integer,  save, public :: G_SNPFC_CNT = 0
  integer,  save, public :: G_DEFND(3,2048) = 0, G_NDEF = 0
  integer,  save, public :: G_SNPUNRES = 0, G_SNPND1(3) = 0
  integer,  save, public :: G_LISUN = -1
  integer,  save, public :: G_STEPC = 0
  real(DP), save, public :: G_TIME = 0.0_DP
  integer,  save, public :: G_DEFEK(4) = 0
  integer,  save, public :: G_PLTG(64) = 0, G_PLNT = 0
  integer,  save, public :: G_R4WIDE = 0
  integer,  save, public :: G_R4ZERO = 0
  integer,  save, public :: G_SNP_CAP = 4

  public :: Etinfo_M
  public :: MERGE_SAME_LN, COLLECT_MULTI_MP, ETCH_INSERT_EPS_VAC_M, ETCH_EDGE_LEN
  public :: ETCH_SNP_PLAN, ETCH_SNP_FEASIBLE, ETCH_NODE_SNP, ETCH_SNP_SET_TG, ETCH_DEFER_REC
  public :: LN_RATE, IN_TGT
  public :: MULTI_UPDATE_ONE_MP, ETCH_FORCE_ARRIVAL_M
  public :: ETCH_SPECIAL_SEG_M, ETCH_RESOLVE_4SEG_M
  public :: ETCH_DIRECT_M

  type Etinfo_M
    type(Dpinfo) :: D            ! EI..EL,QI,DIR,TPA,PBT,LEDGE,LPAPB,V,S
    integer      :: PBKIND       ! 0=node, 1=qpt
    integer      :: PBND(3)
    integer      :: PBLN
  end type Etinfo_M

contains

  !-- Collects the moving points of the target layers.
  subroutine COLLECT_MULTI_MP(ST, MGEO, TGTS, NTGT, MPEK, MPQI, NMP, MAXMP, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(in)  :: NTGT, TGTS(NTGT), MAXMP
    integer,          intent(out) :: MPEK(4,MAXMP), MPQI(MAXMP), NMP, IST
    character(len=*), intent(out) :: MSG
    type(Ivl) :: IV
    integer   :: I, J, K, L, IDX, LL, LR, VAC, g
    logical   :: LLt, LRt, LLv, LRv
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
              LLt=.false.; LRt=.false.
              do g=1,NTGT
                if (LL==TGTS(g)) LLt=.true.
                if (LR==TGTS(g)) LRt=.true.
              end do
              LLv=(LL==VAC); LRv=(LR==VAC)
              if ((LLt .and. LRv) .or. (LLv .and. LRt)) then
                NMP = NMP + 1
                if (NMP > MAXMP) then; IST=300; MSG='COLLECT_MULTI_MP: MAXMP exceeded'; return; end if
                MPEK(:,NMP) = (/I,J,K,L/); MPQI(NMP) = IDX-1
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine COLLECT_MULTI_MP

  subroutine MERGE_SAME_LN(IV)
    type(Ivl), intent(inout) :: IV
    type(Ivl) :: R; integer :: k
    if (IV%N == 0) return
    R%N=1; R%TA(1)=IV%TA(1); R%TB(1)=IV%TB(1); R%LN(1)=IV%LN(1)
    do k=2, IV%N
      if (R%LN(R%N)==IV%LN(k)) then; R%TB(R%N)=IV%TB(k)
      else; R%N=R%N+1; R%TA(R%N)=IV%TA(k); R%TB(R%N)=IV%TB(k); R%LN(R%N)=IV%LN(k); end if
    end do
    IV = R
  end subroutine MERGE_SAME_LN

  subroutine ETCH_INSERT_EPS_VAC_M(ST, EK, ISSTART, TARGET_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: EK(4), TARGET_LN
    logical,       intent(in)    :: ISSTART
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    real(DP) :: REPS_t, a, b, cut
    type(Ivl):: IV, NV
    integer  :: m
    IST=0; MSG=' '
    REPS_t = GET_EPS_QR(ST, 1)
    if (ST%SEG(EK(1),EK(2),EK(3),EK(4))%T0 < 0.0_DP) then
      associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
        S%T1=-1.0_DP; S%T2=-1.0_DP; S%LNC=-1; S%LND=-1; S%NQ=1_1
        if (ISSTART) then
          S%T0=REPS_t;        S%LNA=int(LNVAC,2);     S%LNB=int(TARGET_LN,2)
        else
          S%T0=1.0_DP-REPS_t; S%LNA=int(TARGET_LN,2); S%LNB=int(LNVAC,2)
        end if
      end associate
      return
    end if
    call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG); if (IST/=0) return
    NV%N = 0
    if (ISSTART) then
      a=IV%TA(1); b=IV%TB(1); cut=a+REPS_t
      if (cut >= b) then
        call APP(NV, a, b, LNVAC)
      else
        call APP(NV, a, cut, LNVAC); call APP(NV, cut, b, TARGET_LN)
      end if
      do m=2, IV%N; call APP(NV, IV%TA(m), IV%TB(m), IV%LN(m)); end do
    else
      do m=1, IV%N-1; call APP(NV, IV%TA(m), IV%TB(m), IV%LN(m)); end do
      a=IV%TA(IV%N); b=IV%TB(IV%N); cut=b-REPS_t
      if (cut <= a) then
        call APP(NV, a, b, LNVAC)
      else
        call APP(NV, a, cut, TARGET_LN); call APP(NV, cut, b, LNVAC)
      end if
    end if
    call MERGE_SAME_LN(NV)
    call SEGMENT_FROM_INTERVALS(ST, EK, NV, IST, MSG)
  contains
    subroutine APP(V, TA, TB, LN)
      type(Ivl), intent(inout) :: V; real(DP), intent(in) :: TA, TB; integer, intent(in) :: LN
      V%N=V%N+1; V%TA(V%N)=TA; V%TB(V%N)=TB; V%LN(V%N)=LN
    end subroutine APP
  end subroutine ETCH_INSERT_EPS_VAC_M

  real(DP) function ETCH_EDGE_LEN(MGEO, EK4) result(LE)
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: EK4(4)
    integer :: S3(3), E3(3)
    call EDGE_ENDP(EK4(1:3), EK4(4), S3, E3)
    LE = sqrt( (MGEO%X(E3(1))-MGEO%X(S3(1)))**2 &
             + (MGEO%Y(E3(2))-MGEO%Y(S3(2)))**2 &
             + (MGEO%Z(E3(3))-MGEO%Z(S3(3)))**2 )
  end function ETCH_EDGE_LEN

  logical function ETCH_SNP_PLAN(ST, MGEO, EK4, ISST, PLANK, PLANM) result(OK)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: EK4(4)
    logical,       intent(in)    :: ISST
    integer,       intent(out)   :: PLANK, PLANM
    type(Ivl):: IV
    integer  :: IST0, m, mn
    real(DP) :: LE, w, wmin
    character(len=192) :: M0
    OK=.false.; PLANK=-1; PLANM=0
    call INTERVALS_OF_EDGE(ST, EK4, IV, IST0, M0); if (IST0/=0) return
    if (ST%SEG(EK4(1),EK4(2),EK4(3),EK4(4))%T0 < 0.0_DP .or. IV%N <= G_SNP_CAP-1) then
      PLANK=0; OK=.true.; return
    end if
    if (G_SNP_CAP <= 3) then; PLANK=3; OK=.true.; return; end if
    LE = ETCH_EDGE_LEN(MGEO, EK4)
    if (ISST) then; mn = 1; else; mn = IV%N; end if
    w = (IV%TB(mn)-IV%TA(mn)) * LE
    if (w < G_VLAMDA) then; PLANK=1; OK=.true.; return; end if
    wmin = huge(1.0_DP)
    do m=2, IV%N-1
      if (m == mn) cycle
      if (.not. IN_TGT(int(IV%LN(m)), G_PLTG(1:G_PLNT), G_PLNT)) cycle
      if (IV%LN(m-1)/=int(LNVAC) .and. IV%LN(m+1)/=int(LNVAC)) cycle
      w = (IV%TB(m)-IV%TA(m)) * LE
      if (w < G_VLAMDA .and. w < wmin) then; wmin=w; PLANM=m; end if
    end do
    if (PLANM > 0) then; PLANK=2; OK=.true.; return; end if
    PLANK=3; OK=.true.
  end function ETCH_SNP_PLAN

  !-- True if the snap to the node N is possible on all cell edges at the node.
  logical function ETCH_SNP_FEASIBLE(ST, MGEO, N, TGTS, NTGT) result(OK)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: N(3), NTGT, TGTS(NTGT)
    integer  :: EK(4,14), NE, e, NSLN, PK, PM, IST0
    type(Ivl):: IV
    logical  :: ISST
    character(len=192) :: M0
    OK=.true.
    call ETCH_SNP_SET_TG(TGTS, NTGT)
    call EDGES_AT_NODE(N, MGEO%NX, MGEO%NY, MGEO%NZ, EK, NE)
    do e=1,NE
      ISST = NODE_AT_START(N, EK(1:3,e), EK(4,e))
      call INTERVALS_OF_EDGE(ST, EK(1:4,e), IV, IST0, M0); if (IST0/=0) then; OK=.false.; return; end if
      if (ISST) then; NSLN = IV%LN(1); else; NSLN = IV%LN(IV%N); end if
      if (.not. IN_TGT(NSLN, TGTS, NTGT)) cycle
      if (.not. ETCH_SNP_PLAN(ST, MGEO, EK(1:4,e), ISST, PK, PM)) then
        G_DEFEK = EK(1:4,e); OK=.false.; return
      end if
    end do
  end function ETCH_SNP_FEASIBLE

  !-- Snap to a node: the node becomes vacant and the cell edges at the node are updated.
  subroutine ETCH_NODE_SNP(ST, MGEO, N, TGTS, NTGT, OKS, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: N(3), NTGT, TGTS(NTGT)
    logical,       intent(out)   :: OKS
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: EK(4,14), NE, e, NSLN, m, mn
    type(Ivl):: IV
    logical  :: ISST, TODO_ST(14)
    integer  :: TODO_EK(4,14), TODO_LN(14), TODO_PK(14), TODO_PM(14), NTODO
    IST=0; MSG=' '; NTODO=0; OKS=.true.
    call ETCH_SNP_SET_TG(TGTS, NTGT)
    call EDGES_AT_NODE(N, MGEO%NX, MGEO%NY, MGEO%NZ, EK, NE)
    do e=1,NE
      ISST = NODE_AT_START(N, EK(1:3,e), EK(4,e))
      call INTERVALS_OF_EDGE(ST, EK(1:4,e), IV, IST, MSG); if (IST/=0) return
      if (ISST) then; NSLN = IV%LN(1); else; NSLN = IV%LN(IV%N); end if
      if (.not. IN_TGT(NSLN, TGTS, NTGT)) cycle
      NTODO=NTODO+1; TODO_EK(:,NTODO)=EK(1:4,e); TODO_ST(NTODO)=ISST; TODO_LN(NTODO)=NSLN
      if (.not. ETCH_SNP_PLAN(ST, MGEO, EK(1:4,e), ISST, TODO_PK(NTODO), TODO_PM(NTODO))) then
        OKS=.false.; return
      end if
    end do
    ST%NDLAY(N(1),N(2),N(3)) = int(LNVAC, 2)
    do e=1,NTODO
      select case (TODO_PK(e))
      case (0)
        call ETCH_INSERT_EPS_VAC_M(ST, TODO_EK(:,e), TODO_ST(e), TODO_LN(e), IST, MSG); if (IST/=0) return
      case (1)
        call INTERVALS_OF_EDGE(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
        if (TODO_ST(e)) then; mn=1; else; mn=IV%N; end if
        IV%LN(mn) = int(LNVAC)
        call MERGE_ADJ(IV)
        call SEGMENT_FROM_INTERVALS(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
      case (3)
        call INTERVALS_OF_EDGE(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
        if (TODO_ST(e)) then; mn=1; else; mn=IV%N; end if
        IV%LN(mn) = int(LNVAC)
        call MERGE_ADJ(IV)
        call SEGMENT_FROM_INTERVALS(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
        G_SNPFC_CNT = G_SNPFC_CNT + 1
      case (2)
        call INTERVALS_OF_EDGE(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
        m = TODO_PM(e)
        IV%LN(m) = int(LNVAC)
        call MERGE_ADJ(IV)
        call SEGMENT_FROM_INTERVALS(ST, TODO_EK(:,e), IV, IST, MSG); if (IST/=0) return
        call ETCH_INSERT_EPS_VAC_M(ST, TODO_EK(:,e), TODO_ST(e), TODO_LN(e), IST, MSG); if (IST/=0) return
      end select
    end do
  end subroutine ETCH_NODE_SNP

  subroutine ETCH_SNP_SET_TG(TGTS, NTGT)
    integer, intent(in) :: NTGT, TGTS(NTGT)
    G_PLNT = min(NTGT, size(G_PLTG))
    G_PLTG(1:G_PLNT) = TGTS(1:G_PLNT)
  end subroutine ETCH_SNP_SET_TG

  subroutine ETCH_DEFER_REC(ST, N3)
    type(Simstat), intent(inout) :: ST
    integer, intent(in) :: N3(3)
    integer :: q
    do q=1, G_NDEF
      if (all(G_DEFND(:,q)==N3)) return
    end do
    if (G_NDEF >= size(G_DEFND,2)) return
    G_NDEF = G_NDEF + 1; G_DEFND(:,G_NDEF) = N3
  end subroutine ETCH_DEFER_REC

  !-- Rate of the layer LN.
  real(DP) function LN_RATE(LN, TGTS, LRT, NTGT)
    integer,  intent(in) :: LN, NTGT, TGTS(NTGT)
    real(DP), intent(in) :: LRT(NTGT)
    integer :: g
    LN_RATE = 0.0_DP
    do g=1,NTGT; if (LN==TGTS(g)) then; LN_RATE = LRT(g); return; end if; end do
  end function LN_RATE

  subroutine MULTI_UPDATE_ONE_MP(ST, INFO, DT, TGTS, NTGT, ARRIV, ROK, IST, MSG)
    type(Simstat),  intent(inout) :: ST
    type(Etinfo_M), intent(in)    :: INFO
    real(DP),       intent(in)    :: DT
    integer,        intent(in)    :: NTGT, TGTS(NTGT)
    logical,        intent(in)    :: ARRIV
    logical,        intent(out)   :: ROK
    integer,        intent(out)   :: IST
    character(len=*),intent(out)  :: MSG
    type(Ivl) :: IV, NV
    real(DP)  :: dx, NEW_T, TPA, tol
    integer   :: idx, m, VI0, lnl, lnr
    logical   :: NDTGT
    ROK=.false.; IST=0; MSG=' '; tol=1.0d-9
    NDTGT = .false.
    if (ARRIV .and. INFO%PBKIND == 0) &
      NDTGT = IN_TGT(int(ST%NDLAY(INFO%PBND(1),INFO%PBND(2),INFO%PBND(3))), TGTS, NTGT)
    TPA = INFO%D%TPA
    dx = POS_AT_T(INFO%D%V, INFO%D%V, INFO%D%LPAPB, DT)
    if (dx >= INFO%D%LPAPB) dx = INFO%D%LPAPB
    NEW_T = TPA + real(INFO%D%DIR,DP)*(dx/INFO%D%LEDGE)
    NEW_T = min(1.0_DP, max(0.0_DP, NEW_T))
    if (ARRIV) NEW_T = INFO%D%PBT
    block
      real(DP) :: TSNAP; logical :: SNPD; integer :: IS2; character(len=160) :: MS2
      call PERFORATION_SNAP(ST, (/INFO%D%EI,INFO%D%EJ,INFO%D%EK,INFO%D%EL/), &
                            TGTS, NTGT, INFO%D%LEDGE, 1.0d-9, G_VLAMDA, &
                            TPA, NEW_T, INFO%D%DIR, TSNAP, SNPD, IS2, MS2)
      if (IS2 == 0 .and. SNPD) NEW_T = TSNAP
    end block
    call INTERVALS_OF_EDGE(ST, (/INFO%D%EI,INFO%D%EJ,INFO%D%EK,INFO%D%EL/), IV, IST, MSG); if (IST/=0) return
    VI0=-1
    do idx=0, IV%N-2
      if (abs(IV%TB(idx+1)-TPA) > tol) cycle
      lnl=IV%LN(idx+1); lnr=IV%LN(idx+2)
      if (lnl==int(LNVAC) .and. IN_TGT(lnr,TGTS,NTGT)) then; VI0=idx;   exit; end if
      if (IN_TGT(lnl,TGTS,NTGT) .and. lnr==int(LNVAC)) then; VI0=idx+1; exit; end if
    end do
    if (VI0 < 0) return
    NV%N = 0
    if (INFO%D%DIR > 0) then
      do m=1, VI0
        call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
      end do
      call APP2(NV, IV%TA(VI0+1), NEW_T, int(LNVAC))
      do m=VI0+2, IV%N
        if (.not. IN_TGT(int(IV%LN(m)),TGTS,NTGT)) then
          call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
        else if (IV%TB(m) <= NEW_T+tol) then
          if (ARRIV .and. abs(IV%TB(m)-NEW_T)<=tol &
              .and. IN_TGT(int(IV%LN(m)),TGTS,NTGT) &
              .and. (NDTGT .or. (INFO%PBKIND/=0 .and. .not.IN_TGT(INFO%PBLN,TGTS,NTGT)))) &
            call APP2(NV, NEW_T, NEW_T, int(IV%LN(m)))
        else if (IV%TA(m) < NEW_T-tol) then
          call APP2(NV, NEW_T, IV%TB(m), int(IV%LN(m)))
        else
          call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
        end if
      end do
    else
      do m=1, VI0
        if (.not. IN_TGT(int(IV%LN(m)),TGTS,NTGT)) then
          call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
        else if (IV%TA(m) >= NEW_T-tol) then
          if (ARRIV .and. abs(IV%TA(m)-NEW_T)<=tol &
              .and. IN_TGT(int(IV%LN(m)),TGTS,NTGT) &
              .and. (NDTGT .or. (INFO%PBKIND/=0 .and. .not.IN_TGT(INFO%PBLN,TGTS,NTGT)))) &
            call APP2(NV, NEW_T, NEW_T, int(IV%LN(m)))
        else if (IV%TB(m) > NEW_T+tol) then
          call APP2(NV, IV%TA(m), NEW_T, int(IV%LN(m)))
        else
          call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
        end if
      end do
      call APP2(NV, NEW_T, IV%TB(VI0+1), int(LNVAC))
      do m=VI0+2, IV%N
        call APP2(NV, IV%TA(m), IV%TB(m), int(IV%LN(m)))
      end do
    end if
    call MERGE_SAME_LN(NV)
    call SEGMENT_FROM_INTERVALS(ST, (/INFO%D%EI,INFO%D%EJ,INFO%D%EK,INFO%D%EL/), NV, IST, MSG); if (IST/=0) return
    ROK=.true.
  contains
    subroutine APP2(V, TA, TB, LN)
      type(Ivl), intent(inout) :: V
      real(DP), intent(in) :: TA, TB
      integer, intent(in) :: LN
      V%N=V%N+1; V%TA(V%N)=TA; V%TB(V%N)=TB; V%LN(V%N)=LN
    end subroutine APP2
  end subroutine MULTI_UPDATE_ONE_MP

  subroutine ETCH_FORCE_ARRIVAL_M(ST, MGEO, TGTS, NTGT, INFOS, NI, DT, QEPS, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: NTGT, TGTS(NTGT), NI
    type(Etinfo_M),  intent(in)    :: INFOS(NI)
    real(DP),      intent(in)    :: DT, QEPS
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: m
    real(DP) :: dx, rem, QTHR
    logical  :: ROK
    IST=0; MSG=' '
    do m=1,NI
      dx = POS_AT_T(INFOS(m)%D%V, INFOS(m)%D%V, INFOS(m)%D%LPAPB, DT)
      if (dx > INFOS(m)%D%LPAPB) dx = INFOS(m)%D%LPAPB
      rem = INFOS(m)%D%LPAPB - dx
      QTHR = ST%EPSND(0) * INFOS(m)%D%LEDGE
      if (rem <= QTHR) then
        if (INFOS(m)%PBKIND == 0) then
          block
            integer :: nd3(3)
            nd3 = INFOS(m)%PBND
            if (IN_TGT(int(ST%NDLAY(nd3(1),nd3(2),nd3(3))), TGTS, NTGT)) then
              if (.not. ETCH_SNP_FEASIBLE(ST, MGEO, nd3, TGTS, NTGT)) then
                G_SNPDEFER = G_SNPDEFER + 1
                call ETCH_DEFER_REC(ST, nd3)
                cycle
              end if
            end if
          end block
        end if
        call MULTI_UPDATE_ONE_MP(ST, INFOS(m), INFOS(m)%D%S, TGTS, NTGT, .true., ROK, IST, MSG); if (IST/=0) return
        if (ROK .and. INFOS(m)%PBKIND == 0) then
          block
            integer :: nd3(3)
            logical :: OKS
            nd3 = INFOS(m)%PBND
            if (IN_TGT(int(ST%NDLAY(nd3(1),nd3(2),nd3(3))), TGTS, NTGT)) then
              call ETCH_NODE_SNP(ST, MGEO, nd3, TGTS, NTGT, OKS, IST, MSG); if (IST/=0) return
              if (.not. OKS) then
                IST = 5
                write(MSG,'(A,3(1x,I0),A)') 'ETCH_NODE_SNP infeasible after arrival at node', &
                     nd3(1), nd3(2), nd3(3), ' (4seg edge cannot accept eps-vacant): finer mesh required'
                return
              end if
            end if
          end block
        end if
      else
        call MULTI_UPDATE_ONE_MP(ST, INFOS(m), DT, TGTS, NTGT, .false., ROK, IST, MSG); if (IST/=0) return
      end if
    end do
  end subroutine ETCH_FORCE_ARRIVAL_M

  subroutine ETCH_SPECIAL_SEG_M(ST, MGEO, TGTS, NTGT)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: NTGT, TGTS(NTGT)
    integer :: i,j,k,L
    do L=1,7; do k=1,MGEO%NZ+1; do j=1,MGEO%NY+1; do i=1,MGEO%NX+1
      associate (S => ST%SEG(i,j,k,L))
        if (S%T1 < 0.0_DP) cycle
        if (S%T2 >= 0.0_DP) cycle
        if (int(S%LNA)==LNVAC .and. int(S%LNC)==LNVAC .and. IN_TGT(int(S%LNB),TGTS,NTGT)) then
          S%T0=-1.0_DP; S%T1=-1.0_DP; S%T2=-1.0_DP
          S%LNA=int(LNVAC,2); S%LNB=-1; S%LNC=-1; S%LND=-1; S%NQ=0_1
          ST%QTRACK(i,j,k,L,1)=.false.; ST%RQPT(i,j,k,L,1)=0.0_DP
          ST%QTRACK(i,j,k,L,2)=.false.; ST%RQPT(i,j,k,L,2)=0.0_DP
        end if
      end associate
    end do; end do; end do; end do
  end subroutine ETCH_SPECIAL_SEG_M

  !-- Direct method: makes the shape at the end of the etching from the arrival-time field in one step.
  subroutine ETCH_DIRECT_M(ST, MGEO, EF, TGTS, NTGT, TIME, NEDG, NNOD, NSKIP, NNOV, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Efield),  intent(in)    :: EF
    integer,       intent(in)    :: NTGT, TGTS(NTGT)
    real(DP),      intent(in)    :: TIME
    integer,       intent(out)   :: NEDG, NNOD, NSKIP, NNOV, IST
    character(len=*), intent(out):: MSG
    real(DP), parameter :: TEPS = 1.0e-6_DP
    integer   :: I, J, K, L, m, VAC
    real(DP)  :: ta, tb, Ta_, Tb_, x
    logical   :: OKA, OKB, anyt, chg, zchg
    integer, save :: NZT = 0
    type(Ivl) :: IV, R
    integer   :: S3(3), E3(3)
    IST = 0; MSG = ' '; NEDG = 0; NNOD = 0; NSKIP = 0; NNOV = 0; VAC = int(LNVAC)
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          do L = 1, 7
            if (.not. EDGE_REAL(L, I, J, K, MGEO%NX, MGEO%NY, MGEO%NZ)) cycle
            call INTERVALS_OF_EDGE(ST, (/I,J,K,L/), IV, IST, MSG); if (IST/=0) return
            anyt = .false.
            do m = 1, IV%N; if (IN_TGT(IV%LN(m), TGTS, NTGT)) anyt = .true.; end do
            if (.not. anyt) cycle
            R%N = 0; chg = .false.
            do m = 1, IV%N
              ta = IV%TA(m); tb = IV%TB(m)
              if (.not. IN_TGT(IV%LN(m), TGTS, NTGT) .or. tb - ta <= 0.0_DP) then
                call APPI(R, ta, tb, IV%LN(m)); cycle
              end if
              call END_VALUES(m, Ta_, OKA, Tb_, OKB)
              if (.not.(OKA .and. OKB)) then
                NNOV = NNOV + 1
                call APPI(R, ta, tb, IV%LN(m)); cycle
              end if
              if (Ta_ <= TIME .and. Tb_ <= TIME) then
                call APPI(R, ta, tb, VAC); chg = .true.
              else if (Ta_ <= TIME) then
                x = ta + (tb-ta)*(TIME - Ta_)/(Tb_ - Ta_)
                x = min(max(x, ta + TEPS), tb - TEPS)
                call APPI(R, ta, x, VAC); call APPI(R, x, tb, IV%LN(m)); chg = .true.
              else if (Tb_ <= TIME) then
                x = tb - (tb-ta)*(TIME - Tb_)/(Ta_ - Tb_)
                x = min(max(x, ta + TEPS), tb - TEPS)
                call APPI(R, ta, x, IV%LN(m)); call APPI(R, x, tb, VAC); chg = .true.
              else
                call APPI(R, ta, tb, IV%LN(m))
              end if
            end do
            do
              zchg = .false.
              do m = 1, R%N
                if (R%LN(m) == VAC) cycle
                if (.not. IN_TGT(R%LN(m), TGTS, NTGT)) cycle
                if (R%TB(m) - R%TA(m) > 0.0_DP) cycle
                if ((m > 1 .and. R%LN(max(m-1,1)) == VAC) .or. &
                    (m < R%N .and. R%LN(min(m+1,R%N)) == VAC)) then
                  R%LN(m) = VAC; zchg = .true.; chg = .true.; NZT = NZT + 1
                end if
              end do
              if (.not. zchg) exit
            end do
            if (.not. chg) cycle
            call MERGE_ADJ(R)
            if (R%N > 4) then; NSKIP = NSKIP + 1; cycle; end if
            call SEGMENT_FROM_INTERVALS(ST, (/I,J,K,L/), R, IST, MSG); if (IST/=0) return
            NEDG = NEDG + 1
          end do
        end do
      end do
    end do
    do K = 1, MGEO%NZ+1
      do J = 1, MGEO%NY+1
        do I = 1, MGEO%NX+1
          if (.not. IN_TGT(int(ST%NDLAY(I,J,K)), TGTS, NTGT)) cycle
          if (EF%PHIN(EFIELD_NDIDX(EF, I,J,K)) <= TIME) then
            ST%NDLAY(I,J,K) = int(LNVAC, kind(ST%NDLAY)); NNOD = NNOD + 1
          end if
        end do
      end do
    end do
  contains
    subroutine END_VALUES(m, VA, OA, VB, OB)
      integer,  intent(in)  :: m
      real(DP), intent(out) :: VA, VB
      logical,  intent(out) :: OA, OB
      integer :: q, nq
      logical :: same
      call EDGE_ENDP((/I,J,K/), L, S3, E3)
      nq = 0; same = .true.
      do q = 1, 3
        if (EF%TPQ(I,J,K,L,q) >= 0.0_DP) nq = q
      end do
      if (nq /= IV%N - 1) same = .false.
      if (same) then
        do q = 1, nq
          if (abs(EF%TPQ(I,J,K,L,q) - IV%TB(q)) > 1.0e-9_DP) same = .false.
        end do
      end if
      if (.not. same) then
        call EFIELD_T_AT(EF, I,J,K,L, IV%TA(m), VA, OA)
        call EFIELD_T_AT(EF, I,J,K,L, IV%TB(m), VB, OB)
        return
      end if
      if (m == 1) then
        VA = EF%PHIN(EFIELD_NDIDX(EF, S3(1),S3(2),S3(3)))
      else
        VA = EF%PHIQ(I,J,K,L,m-1)
        q = m - 1
        do while (q >= 2)
          if (.not.(IN_TGT(IV%LN(q), TGTS, NTGT) .and. IV%TB(q) - IV%TA(q) <= 0.0_DP)) exit
          VA = min(VA, EF%PHIQ(I,J,K,L,q-1)); q = q - 1
        end do
      end if
      if (m == IV%N) then
        VB = EF%PHIN(EFIELD_NDIDX(EF, E3(1),E3(2),E3(3)))
      else
        VB = EF%PHIQ(I,J,K,L,m)
        q = m + 1
        do while (q <= IV%N - 1)
          if (.not.(IN_TGT(IV%LN(q), TGTS, NTGT) .and. IV%TB(q) - IV%TA(q) <= 0.0_DP)) exit
          VB = min(VB, EF%PHIQ(I,J,K,L,q)); q = q + 1
        end do
      end if
      OA = (VA < BIGD_EF); OB = (VB < BIGD_EF)
    end subroutine END_VALUES
    subroutine APPI(V, A, B, LN)
      type(Ivl), intent(inout) :: V
      real(DP),  intent(in)    :: A, B
      integer,   intent(in)    :: LN
      V%N = V%N + 1; V%TA(V%N) = A; V%TB(V%N) = B; V%LN(V%N) = LN
    end subroutine APPI
  end subroutine ETCH_DIRECT_M

  subroutine ETCH_RESOLVE_4SEG_M(ST, MGEO, TGTS, NTGT, IST, MSG, MGOK)
    type(Simstat),   intent(inout) :: ST
    type(Meshgeo),   intent(in)    :: MGEO
    integer,         intent(in)    :: NTGT, TGTS(NTGT)
    integer,         intent(out)   :: IST
    character(len=*),intent(out)   :: MSG
    logical,         intent(in), optional :: MGOK
    integer  :: i,j,k,L, idx, mbest, N3(3), itry, ipass, mz
    logical  :: anysnp
    type(Ivl):: IV
    logical  :: lv, rv, ndok, OKS, TOL
    real(DP) :: LE, w, wbest
    integer  :: ndln
    IST=0; MSG=' '
    TOL = .false.; if (present(MGOK)) TOL = MGOK
    do ipass = 1, 4
    anysnp = .false.
    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      do itry = 1, 4
        if (ST%SEG(i,j,k,L)%T2 < 0.0_DP) exit
        call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
        LE = ETCH_EDGE_LEN(MGEO, (/i,j,k,L/))
        mz = 0
        do idx = 2, IV%N - 1
          if (IV%TB(idx) - IV%TA(idx) <= 0.0_DP) then; mz = idx; exit; end if
        end do
        if (mz > 0) then
          do idx = mz, IV%N - 1
            IV%TA(idx) = IV%TA(idx+1); IV%TB(idx) = IV%TB(idx+1); IV%LN(idx) = IV%LN(idx+1)
          end do
          IV%N = IV%N - 1
          call MERGE_ADJ(IV)
          call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
          G_R4ZERO = G_R4ZERO + 1
          cycle
        end if
        mbest = 0; wbest = huge(1.0_DP)
        do idx=1, IV%N
          if (int(IV%LN(idx)) == int(LNVAC)) cycle
          lv = (idx>1)    .and. (IV%LN(idx-1)==int(LNVAC))
          rv = (idx<IV%N) .and. (IV%LN(idx+1)==int(LNVAC))
          if (.not.(lv .or. rv)) cycle
          w = (IV%TB(idx)-IV%TA(idx)) * LE
          if (w >= G_VLAMDA .and. .not. IN_TGT(int(IV%LN(idx)), TGTS, NTGT)) cycle
          ndok = .true.
          if (idx==1 .or. idx==IV%N) then
            if (idx==1) then
              call EDGE_STARTP((/i,j,k/), L, N3)
            else
              call EDGE_LASTP((/i,j,k/), L, N3)
            end if
            ndln = int(ST%NDLAY(N3(1),N3(2),N3(3)))
            if (ndln == int(IV%LN(idx))) then
              if (.not. IN_TGT(int(IV%LN(idx)), TGTS, NTGT)) then
                ndok = .false.
              else
                call ETCH_NODE_SNP(ST, MGEO, N3, TGTS, NTGT, OKS, IST, MSG); if (IST/=0) return
                if (OKS) then
                  mbest = -1; anysnp = .true.
                  exit
                else
                  ndok = .false.
                end if
              end if
            else if (ndln /= int(LNVAC)) then
              ndok = .false.
            end if
          end if
          if (ndok) then
            if (w < G_VLAMDA .and. wbest >= G_VLAMDA) then
              wbest=w; mbest=idx
            else if ((w < G_VLAMDA) .eqv. (wbest < G_VLAMDA)) then
              if (w < wbest) then; wbest=w; mbest=idx; end if
            end if
          end if
        end do
        if (mbest > 0) then
          if (wbest >= G_VLAMDA) G_R4WIDE = G_R4WIDE + 1
          IV%LN(mbest) = int(LNVAC)
          call MERGE_ADJ(IV)
          call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
        else if (mbest == 0) then
          if (.not. TOL) then
            IST = 5
            write(MSG,'(A,4(1x,I0),A)') 'etch resolve-4seg: edge', i,j,k,L, &
                 ' cannot be reduced (no vacant-adjacent candidate): finer mesh required'
            return
          end if
          exit
        end if
      end do
    end do; end do; end do; end do
    if (.not. anysnp) exit
    end do
  end subroutine ETCH_RESOLVE_4SEG_M

  subroutine EDGE_STARTP(E3, L, N3)
    integer, intent(in)  :: E3(3), L
    integer, intent(out) :: N3(3)
    integer :: S3(3), P3(3)
    call EDGE_ENDP(E3, L, S3, P3); N3 = S3
  end subroutine EDGE_STARTP

  subroutine EDGE_LASTP(E3, L, N3)
    integer, intent(in)  :: E3(3), L
    integer, intent(out) :: N3(3)
    integer :: S3(3), P3(3)
    call EDGE_ENDP(E3, L, S3, P3); N3 = P3
  end subroutine EDGE_LASTP

end module Sim_etch_core
