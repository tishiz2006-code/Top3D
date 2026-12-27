!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_develop
  !-- [Develop]: dissolution of the resist by the MP method with the rate given by [Expose].
  use Kinds
  use Const_topo,       only: LNVAC
  use Pre_types,        only: Simstat, Meshgeo
  use Pre_topo,         only: EDGE_ENDPTS
  use Sim_moving_point, only: RATE_AT_T, EDGE_LEN, EDGE_ENDP, POS_AT_T, EDGES_AT_NODE, NODE_AT_START
  use Sim_common,       only: GET_EPS_QR, Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, REG_FLOAT, ACT_PUSH, ACTREG, ACTN, ACTIN
  use Sim_etch_core,    only: ETCH_NODE_SNP, G_VLAMDA, G_SNP_CAP, G_SNPFC_CNT
  use Depo_field,       only: DEVELOP_FIELD_T
  use Sim_depo,         only: ETCH_SET_FIELD, ETCH_CLR_FIELD, FIELD_T_AT_NODE
  use Top_listing,      only: LIS_WARN, LIS_COND, LIS_MPDT, LIS_STEPLINE, FMT_E5, FMT_G, &
                              LIS_STEP_WANT, LIS_STEP_HOLD, LIS_STEP_LASTNEED, LIS_STEP_LASTMP
  implicit none
  private
  integer,  save, public :: G_DEVSNPF = 0
  real(DP), save :: G_ALEPS = 1.0_DP
  integer,  save :: G_NXP2 = 0, G_NYP2 = 0
  real(DP), allocatable, save :: G_RATEF(:)
  public :: Mpinfo, COLLECT_MOVING_POINTS, COMPUTE_MP_STEP_INFO, PHASE1_UPDATE_POSITIONS, SPECIAL_NODE_PROCESS, EXECUTE_DEVELOP

  type Mpinfo
    integer  :: EI,EJ,EK,EL,QI
    integer  :: DIR                  ! +1 / -1
    integer  :: ALN, BLN
    real(DP) :: TPA, PBT, LEDGE, LPAPB, VA, VB, S
    logical  :: FLD=.false.
    integer  :: PBKIND               ! 0=node, 1=qpt
    integer  :: PBN(3)
    integer  :: PBQ
  end type Mpinfo

contains

  subroutine COLLECT_MOVING_POINTS(ST, TARGET_LN, MPK, NMP, MAXMP)
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: TARGET_LN, MAXMP
    integer,       intent(out) :: MPK(5,MAXMP), NMP
    integer :: m,i,j,k,L,q,a,b
    NMP = 0; m = 1
    do while (m <= ACTN)
      i=ACTREG(1,m);j=ACTREG(2,m);k=ACTREG(3,m);L=ACTREG(4,m);q=ACTREG(5,m)
      if (IS_ACTIVE_MP(ST, i,j,k,L,q, TARGET_LN, a, b)) then
        NMP = NMP + 1
        if (NMP > MAXMP) then; NMP = NMP - 1; return; end if
        MPK(:,NMP) = (/i,j,k,L,q/)
        m = m + 1
      else if (.not. STILL_TRACKED(ST, i,j,k,L,q)) then
        ACTIN(i,j,k,L,q+1) = .false.
        ACTREG(:,m) = ACTREG(:,ACTN); ACTN = ACTN - 1
      else
        m = m + 1
      end if
    end do
  end subroutine COLLECT_MOVING_POINTS

  logical function STILL_TRACKED(ST, i,j,k,L,q) result(t)
    type(Simstat), intent(in) :: ST
    integer, intent(in) :: i,j,k,L,q
    t = ST%QTRACK(i,j,k,L,q+1) .and. ST%SEG(i,j,k,L)%T0>=0.0_DP
    if (q==1) t = t .and. ST%SEG(i,j,k,L)%T1>=0.0_DP
  end function STILL_TRACKED

  logical function IS_ACTIVE_MP(ST, i,j,k,L,q, TARGET_LN, a, b) result(r)
    type(Simstat), intent(in) :: ST
    integer, intent(in) :: i,j,k,L,q, TARGET_LN
    integer, intent(out) :: a,b
    r = .false.; a=-1; b=-1
    if (ST%SEG(i,j,k,L)%T0 < 0.0_DP) return
    if (.not. ST%QTRACK(i,j,k,L,q+1)) return
    if (q==0) then
      a=int(ST%SEG(i,j,k,L)%LNA); b=int(ST%SEG(i,j,k,L)%LNB)
    else
      if (ST%SEG(i,j,k,L)%T1 < 0.0_DP) return
      a=int(ST%SEG(i,j,k,L)%LNB); b=int(ST%SEG(i,j,k,L)%LNC)
    end if
    r = (a==TARGET_LN .and. b==int(LNVAC)) .or. (a==int(LNVAC) .and. b==TARGET_LN)
  end function IS_ACTIVE_MP

  subroutine DEVELOP_INIT_MOVE(ST, MGEO, TARGET_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: TARGET_LN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer :: ix, iy, iz, ktop, N(3)
    IST=0; MSG=' '
    do iy=1,MGEO%NY+1; do ix=1,MGEO%NX+1
      ktop=-1
      do iz=MGEO%NZ+1,1,-1
        if (int(ST%NDLAY(ix,iy,iz)) == TARGET_LN) then
          if (iz+1 > MGEO%NZ+1) then; ktop=iz; exit; end if
          if (int(ST%NDLAY(ix,iy,iz+1)) == int(LNVAC)) then; ktop=iz; exit; end if
        end if
      end do
      if (ktop < 0) cycle
      N = (/ix,iy,ktop/)
      call DEV_NODE_SNP(ST, MGEO, N, TARGET_LN, IST, MSG); if (IST/=0) return
    end do; end do
    call DEV_RESET_QTRACK(ST, MGEO, TARGET_LN)
  end subroutine DEVELOP_INIT_MOVE

  subroutine DEV_RESET_QTRACK(ST, MGEO, TARGET_LN)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: TARGET_LN
    integer :: i,j,k,L, S3(3), E3(3)
    real(DP):: t0,t1, va,vb
    logical :: fa,fb
    do L=1,7; do k=1,MGEO%NZ+1; do j=1,MGEO%NY+1; do i=1,MGEO%NX+1
      if (ST%SEG(i,j,k,L)%T0 < 0.0_DP) cycle
      call EDGE_ENDP((/i,j,k/), L, S3, E3)
      call RESOLVE_NODE_RATE(ST, MGEO, S3, TARGET_LN, va, fa)
      call RESOLVE_NODE_RATE(ST, MGEO, E3, TARGET_LN, vb, fb)
      if (.not.fa .and. .not.fb) cycle
      if (.not.fa) va=vb; if (.not.fb) vb=va
      !-- Q0
      if (int(ST%SEG(i,j,k,L)%LNA)==TARGET_LN .or. int(ST%SEG(i,j,k,L)%LNB)==TARGET_LN) then
        t0=ST%SEG(i,j,k,L)%T0
        ST%QTRACK(i,j,k,L,1)=.true.; ST%RQPT(i,j,k,L,1)=RATE_AT_T(va,vb,t0)
      end if
      !-- Q1
      t1=ST%SEG(i,j,k,L)%T1
      if (t1 >= 0.0_DP) then
        if (int(ST%SEG(i,j,k,L)%LNB)==TARGET_LN .or. int(ST%SEG(i,j,k,L)%LNC)==TARGET_LN) then
          ST%QTRACK(i,j,k,L,2)=.true.; ST%RQPT(i,j,k,L,2)=RATE_AT_T(va,vb,t1)
        end if
      end if
    end do; end do; end do; end do
  end subroutine DEV_RESET_QTRACK

  subroutine DEV_NODE_SNP(ST, MGEO, N, TARGET_LN, IST, MSG)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: N(3), TARGET_LN
    integer,       intent(out)   :: IST
    character(len=*),intent(out) :: MSG
    integer  :: EK(4,14), NE, e, NSLN
    type(Ivl):: IV
    logical  :: ISST, TODO_ST(14); integer :: TODO_EK(4,14), NTODO
    IST=0; MSG=' '; NTODO=0
    call EDGES_AT_NODE(N, MGEO%NX, MGEO%NY, MGEO%NZ, EK, NE)
    do e=1,NE
      ISST = NODE_AT_START(N, EK(1:3,e), EK(4,e))
      call INTERVALS_OF_EDGE(ST, EK(1:4,e), IV, IST, MSG); if (IST/=0) return
      if (ISST) then; NSLN = IV%LN(1); else; NSLN = IV%LN(IV%N); end if
      if (NSLN == TARGET_LN) then
        NTODO=NTODO+1; TODO_EK(:,NTODO)=EK(1:4,e); TODO_ST(NTODO)=ISST
      end if
    end do
    ST%NDLAY(N(1),N(2),N(3)) = int(LNVAC, 2)
    do e=1,NTODO
      call DEV_INSERT_EPS_VAC(ST, TODO_EK(:,e), TODO_ST(e), TARGET_LN, IST, MSG); if (IST/=0) return
    end do
  end subroutine DEV_NODE_SNP

  subroutine DEV_INSERT_EPS_VAC(ST, EK, ISSTART, TARGET_LN, IST, MSG)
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
      if (cut >= b) then; call DAPP(NV, a, b, int(LNVAC))
      else; call DAPP(NV, a, cut, int(LNVAC)); call DAPP(NV, cut, b, TARGET_LN); end if
      do m=2, IV%N; call DAPP(NV, IV%TA(m), IV%TB(m), IV%LN(m)); end do
    else
      do m=1, IV%N-1; call DAPP(NV, IV%TA(m), IV%TB(m), IV%LN(m)); end do
      a=IV%TA(IV%N); b=IV%TB(IV%N); cut=b-REPS_t
      if (cut <= a) then; call DAPP(NV, a, b, int(LNVAC))
      else; call DAPP(NV, a, cut, TARGET_LN); call DAPP(NV, cut, b, int(LNVAC)); end if
    end if
    call DMERGE_SAME_LN(NV)
    call SEGMENT_FROM_INTERVALS(ST, EK, NV, IST, MSG)
  end subroutine DEV_INSERT_EPS_VAC

  subroutine DAPP(V, TA, TB, LN)
    type(Ivl), intent(inout) :: V; real(DP), intent(in) :: TA, TB; integer, intent(in) :: LN
    V%N=V%N+1; V%TA(V%N)=TA; V%TB(V%N)=TB; V%LN(V%N)=LN
  end subroutine DAPP

  subroutine DMERGE_SAME_LN(IV)
    type(Ivl), intent(inout) :: IV
    type(Ivl) :: R; integer :: k
    if (IV%N == 0) return
    R%N=1; R%TA(1)=IV%TA(1); R%TB(1)=IV%TB(1); R%LN(1)=IV%LN(1)
    do k=2, IV%N
      if (R%LN(R%N)==IV%LN(k)) then; R%TB(R%N)=IV%TB(k)
      else; R%N=R%N+1; R%TA(R%N)=IV%TA(k); R%TB(R%N)=IV%TB(k); R%LN(R%N)=IV%LN(k); end if
    end do
    IV = R
  end subroutine DMERGE_SAME_LN

  subroutine BUILD_DEVELOP_BC(ST, MGEO, TARGET_LN, KBOT, KTOP, RATEFLD, PSI, SEEDED, BARRIER)
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: TARGET_LN, KBOT, KTOP
    real(DP),      intent(out) :: RATEFLD(:), PSI(:)
    logical,       intent(out) :: SEEDED(:), BARRIER(:)
    integer :: NXP, NYP, ix, iy, iz, nd
    real(DP) :: rr
    logical  :: fnd
    NXP=MGEO%NX+1; NYP=MGEO%NY+1
    PSI=0.0_DP; SEEDED=.false.; BARRIER=.false.; RATEFLD=0.0_DP
    do iy=1,NYP; do ix=1,NXP
      do iz=1,MGEO%NZ+1
        nd=ix+(iy-1)*NXP+(iz-1)*NXP*NYP
        if (iz>=KBOT .and. iz<=KTOP) then
          call RESOLVE_NODE_RATE(ST, MGEO, (/ix,iy,iz/), TARGET_LN, rr, fnd)
          if (fnd) RATEFLD(nd)=rr
          if (iz==KTOP) then; PSI(nd)=0.0_DP; SEEDED(nd)=.true.; end if
        else
          BARRIER(nd)=.true.
        end if
      end do
    end do; end do
  end subroutine BUILD_DEVELOP_BC
  subroutine COMPUTE_MP_STEP_INFO(ST, MGEO, EI,EJ,EK,EL, QI, TARGET_LN, QEPSND, INFO, OK, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(in)  :: EI,EJ,EK,EL, QI, TARGET_LN
    real(DP),         intent(in)  :: QEPSND
    type(Mpinfo),     intent(out) :: INFO
    logical,          intent(out) :: OK
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    real(DP) :: TPA, PBT, LE, LPP, VPA, VPB, S
    integer  :: ALN, BLN, DIR, PBKIND, PBN(3), PBQ
    integer  :: S3f(3), E3f(3)
    real(DP) :: TS, TE
    logical  :: defS, defE
    OK = .false.; IST = 0; MSG = ' '
    if (ST%SEG(EI,EJ,EK,EL)%T0 < 0.0_DP) return
    if (QI==0) then
      TPA = ST%SEG(EI,EJ,EK,EL)%T0; ALN = int(ST%SEG(EI,EJ,EK,EL)%LNA); BLN = int(ST%SEG(EI,EJ,EK,EL)%LNB)
    else
      TPA = ST%SEG(EI,EJ,EK,EL)%T1; ALN = int(ST%SEG(EI,EJ,EK,EL)%LNB); BLN = int(ST%SEG(EI,EJ,EK,EL)%LNC)
    end if
    if (ALN==TARGET_LN .and. BLN==LNVAC) then; DIR = -1
    else if (ALN==LNVAC .and. BLN==TARGET_LN) then; DIR = +1
    else; return; end if

    call FIND_NEXT_BOUNDARY(ST, EI,EJ,EK,EL, QI, DIR, PBT, PBKIND, PBN, PBQ)
    LE = EDGE_LEN(MGEO, (/EI,EJ,EK/), EL)
    LPP = abs(PBT - TPA) * LE
    if (LPP <= 0.0_DP) return

    call EDGE_ENDP((/EI,EJ,EK/), EL, S3f, E3f)
    TS = FIELD_T_AT_NODE(S3f(1),S3f(2),S3f(3), defS)
    TE = FIELD_T_AT_NODE(E3f(1),E3f(2),E3f(3), defE)
    if (.not.(defS .and. defE)) return
    block
      integer  :: ndS2, ndE2
      real(DP) :: dT, R1x, R2x, RMPx, RPx, vraw, mm, dd, qf
      ndS2 = S3f(1) + (S3f(2)-1)*G_NXP2 + (S3f(3)-1)*G_NXP2*G_NYP2
      ndE2 = E3f(1) + (E3f(2)-1)*G_NXP2 + (E3f(3)-1)*G_NXP2*G_NYP2
      R1x = G_RATEF(ndS2); R2x = G_RATEF(ndE2)
      RMPx = R1x + (R2x - R1x)*TPA
      if (PBT < 0.5_DP) then; RPx = R1x; else; RPx = R2x; end if
      if (RMPx <= 0.0_DP .or. RPx <= 0.0_DP) return
      qf = 1.0_DP - QEPSND
      dT = abs(TE - TS)
      if (dT <= 0.0_DP) then
        VPA = RMPx*G_ALEPS*qf; VPB = RPx*G_ALEPS*qf
      else
        vraw = LE / dT
        if (vraw >= G_ALEPS*RMPx) then
          VPA = RMPx*G_ALEPS*qf; VPB = RPx*G_ALEPS*qf
        else if (vraw <= RMPx) then
          VPA = RMPx*qf; VPB = RPx*qf
        else
          VPA = vraw*qf; VPB = vraw*qf*(RPx/RMPx)
        end if
      end if
      if (VPA <= 0.0_DP) return
      mm = 0.5_DP*(VPA+VPB); dd = VPB-VPA
      if (mm <= 0.0_DP) return
      S = 12.0_DP*mm*LPP / (12.0_DP*mm*mm - dd*dd)
    end block
    INFO%VA=VPA; INFO%VB=VPB; INFO%FLD=.false.
    INFO%EI=EI; INFO%EJ=EJ; INFO%EK=EK; INFO%EL=EL; INFO%QI=QI
    INFO%DIR=DIR; INFO%ALN=ALN; INFO%BLN=BLN
    INFO%TPA=TPA; INFO%PBT=PBT; INFO%LEDGE=LE; INFO%LPAPB=LPP
    INFO%S=S
    INFO%PBKIND=PBKIND; INFO%PBN=PBN; INFO%PBQ=PBQ
    OK = .true.
  contains
  end subroutine COMPUTE_MP_STEP_INFO

  subroutine FIND_NEXT_BOUNDARY(ST, EI,EJ,EK,EL, QI, DIR, PBT, PBKIND, PBN, PBQ)
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: EI,EJ,EK,EL, QI, DIR
    real(DP),      intent(out) :: PBT
    integer,       intent(out) :: PBKIND, PBN(3), PBQ
    integer :: O1(3), O2(3)
    call EDGE_ENDPTS(EL, O1, O2)
    PBQ = -1; PBN = 0
    if (QI==0) then
      if (DIR==-1) then
        PBT = 0.0_DP; PBKIND = 0; PBN = (/EI,EJ,EK/) + O1
      else
        if (ST%SEG(EI,EJ,EK,EL)%T1 >= 0.0_DP) then
          PBT = ST%SEG(EI,EJ,EK,EL)%T1; PBKIND = 1; PBQ = 1
        else
          PBT = 1.0_DP; PBKIND = 0; PBN = (/EI,EJ,EK/) + O2
        end if
      end if
    else
      if (DIR==-1) then
        PBT = ST%SEG(EI,EJ,EK,EL)%T0; PBKIND = 1; PBQ = 0
      else
        PBT = 1.0_DP; PBKIND = 0; PBN = (/EI,EJ,EK/) + O2
      end if
    end if
  end subroutine FIND_NEXT_BOUNDARY

  real(DP) function INTERP_ENDPOINT_RATE(ST, MGEO, EI,EJ,EK,EL, T, TARGET_LN, IST, MSG) result(R)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(in)  :: EI,EJ,EK,EL, TARGET_LN
    real(DP),         intent(in)  :: T
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer  :: S3(3), E3(3)
    real(DP) :: VA, VB
    logical  :: FA, FB
    IST = 0; MSG = ' '; R = 0.0_DP
    call EDGE_ENDP((/EI,EJ,EK/), EL, S3, E3)
    call RESOLVE_NODE_RATE(ST, MGEO, S3, TARGET_LN, VA, FA)
    call RESOLVE_NODE_RATE(ST, MGEO, E3, TARGET_LN, VB, FB)
    if (.not.FA .and. .not.FB) then
      IST = 1; MSG = 'INTERP_ENDPOINT_RATE: both endpoints unresolved'; return
    end if
    if (.not. FA) VA = VB
    if (.not. FB) VB = VA
    R = RATE_AT_T(VA, VB, T)
  end function INTERP_ENDPOINT_RATE

  subroutine PHASE1_UPDATE_POSITIONS(ST, NMP, INFOS, DT, NVN, NV, MAXNV, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    integer,          intent(in)    :: NMP, MAXNV
    type(Mpinfo),     intent(in)    :: INFOS(NMP)
    real(DP),         intent(in)    :: DT
    integer,          intent(out)   :: NVN(3,MAXNV), NV, IST
    character(len=*), intent(out)   :: MSG
    integer  :: n, EI,EJ,EK,EL,QI, DIR
    real(DP) :: dx, dt_t, new_t, qeps_t, TPA, PBT, LE, LPP
    logical  :: snapped
    IST=0; MSG=' '; NV=0
    do n=1,NMP
      EI=INFOS(n)%EI; EJ=INFOS(n)%EJ; EK=INFOS(n)%EK; EL=INFOS(n)%EL; QI=INFOS(n)%QI
      DIR=INFOS(n)%DIR; TPA=INFOS(n)%TPA; PBT=INFOS(n)%PBT; LE=INFOS(n)%LEDGE; LPP=INFOS(n)%LPAPB
      dx = POS_AT_T(INFOS(n)%VA, INFOS(n)%VB, LPP, DT)
      if (dx >= LPP) dx = LPP
      dt_t = dx / LE
      new_t = TPA + real(DIR,DP) * dt_t
      qeps_t = GET_EPS_QR(ST, 0)
      snapped = (abs(new_t - PBT) < qeps_t) .or. &
                (DIR==+1 .and. new_t >= PBT - qeps_t) .or. &
                (DIR==-1 .and. new_t <= PBT + qeps_t)
      if (snapped) then
        if (INFOS(n)%PBKIND == 0) then
          call REMOVE_RESIST_FROM_EDGE(ST, EI,EJ,EK,EL, QI)
          call ADD_VACANT(NVN, NV, MAXNV, INFOS(n)%PBN)
          ST%QTRACK(EI,EJ,EK,EL,QI+1) = .false.; ST%RQPT(EI,EJ,EK,EL,QI+1) = 0.0_DP
        else
          call DEGENERATE_AT_OTHER_LAYER(ST, EI,EJ,EK,EL, QI)
        end if
      else
        new_t = min(1.0_DP, max(0.0_DP, new_t))
        if (QI==0) then; ST%SEG(EI,EJ,EK,EL)%T0 = new_t
        else;            ST%SEG(EI,EJ,EK,EL)%T1 = new_t; end if
      end if
    end do
  end subroutine PHASE1_UPDATE_POSITIONS

  subroutine ADD_VACANT(NVN, NV, MAXNV, NODE)
    integer, intent(inout) :: NVN(3,MAXNV), NV; integer, intent(in) :: MAXNV, NODE(3)
    integer :: m
    do m=1,NV; if (all(NVN(:,m)==NODE)) return; end do
    if (NV >= MAXNV) return
    NV = NV+1; NVN(:,NV) = NODE
  end subroutine ADD_VACANT

  subroutine REMOVE_RESIST_FROM_EDGE(ST, EI,EJ,EK,EL, QI)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: EI,EJ,EK,EL, QI
    real(DP) :: t1, oq1r; logical :: oq1p; integer :: lnc
    t1 = ST%SEG(EI,EJ,EK,EL)%T1
    if (t1 < 0.0_DP) then
      associate (SG => ST%SEG(EI,EJ,EK,EL))
        if (int(SG%LNA) /= int(LNVAC)) then
          SG%T0 = 0.0_DP                 ! [resist(0len)@start | vacant]
        else
          SG%T0 = 1.0_DP                 ! [vacant | resist(0len)@end]
        end if
      end associate
      ST%QTRACK(EI,EJ,EK,EL,1) = .false.; ST%RQPT(EI,EJ,EK,EL,1) = 0.0_DP
      return
    end if
    if (QI==0) then
      lnc = int(ST%SEG(EI,EJ,EK,EL)%LNC)
      oq1p = ST%QTRACK(EI,EJ,EK,EL,2); oq1r = ST%RQPT(EI,EJ,EK,EL,2)
      call SET_Q1SEG(ST%SEG(EI,EJ,EK,EL), t1, int(LNVAC,2), int(lnc,2))
      ST%QTRACK(EI,EJ,EK,EL,1) = .false.; ST%RQPT(EI,EJ,EK,EL,1) = 0.0_DP
      ST%QTRACK(EI,EJ,EK,EL,2) = .false.; ST%RQPT(EI,EJ,EK,EL,2) = 0.0_DP
      if (oq1p) then; ST%QTRACK(EI,EJ,EK,EL,1) = .true.; ST%RQPT(EI,EJ,EK,EL,1) = oq1r; call ACT_PUSH(EI,EJ,EK,EL,0); end if
    else
      call SET_Q1SEG(ST%SEG(EI,EJ,EK,EL), ST%SEG(EI,EJ,EK,EL)%T0, ST%SEG(EI,EJ,EK,EL)%LNA, int(LNVAC,2))
      ST%QTRACK(EI,EJ,EK,EL,2) = .false.; ST%RQPT(EI,EJ,EK,EL,2) = 0.0_DP
    end if
  end subroutine REMOVE_RESIST_FROM_EDGE

  subroutine DEGENERATE_AT_OTHER_LAYER(ST, EI,EJ,EK,EL, QI)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: EI,EJ,EK,EL, QI
    if (ST%SEG(EI,EJ,EK,EL)%T1 < 0.0_DP) return
    if (QI==1) then
      ST%SEG(EI,EJ,EK,EL)%T1 = ST%SEG(EI,EJ,EK,EL)%T0
    else
      ST%SEG(EI,EJ,EK,EL)%T0 = ST%SEG(EI,EJ,EK,EL)%T1
    end if
    ST%QTRACK(EI,EJ,EK,EL,QI+1) = .false.; ST%RQPT(EI,EJ,EK,EL,QI+1) = 0.0_DP
  end subroutine DEGENERATE_AT_OTHER_LAYER

  subroutine SET_Q1SEG(SG, T0, LNA, LNB)
    use Pre_types, only: Lineseg
    type(Lineseg), intent(inout) :: SG
    real(DP),      intent(in)    :: T0
    integer(2),    intent(in)    :: LNA, LNB
    SG%T0=T0; SG%T1=-1.0_DP; SG%T2=-1.0_DP
    SG%LNA=LNA; SG%LNB=LNB; SG%LNC=-1; SG%LND=-1; SG%NQ=1
  end subroutine SET_Q1SEG

  subroutine SPECIAL_NODE_PROCESS(ST, MGEO, N, TARGET_LN, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: N(3), TARGET_LN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: TG1(1)
    logical :: OKS
    IST=0; MSG=' '
    TG1(1) = TARGET_LN
    call ETCH_NODE_SNP(ST, MGEO, N, TG1, 1, OKS, IST, MSG); if (IST/=0) return
    if (.not. OKS) then
      G_DEVSNPF = G_DEVSNPF + 1
      return
    end if
    block
      integer  :: EK14(4,14), NE, e, EI,EJ,EK_,EL, q, nb
      type(Ivl):: IV
      real(DP) :: RT, TQ
      logical  :: pair
      call EDGES_AT_NODE(N, MGEO%NX, MGEO%NY, MGEO%NZ, EK14, NE)
      do e=1,NE
        EI=EK14(1,e); EJ=EK14(2,e); EK_=EK14(3,e); EL=EK14(4,e)
        ST%QTRACK(EI,EJ,EK_,EL,1)=.false.; ST%RQPT(EI,EJ,EK_,EL,1)=0.0_DP
        ST%QTRACK(EI,EJ,EK_,EL,2)=.false.; ST%RQPT(EI,EJ,EK_,EL,2)=0.0_DP
        if (ST%SEG(EI,EJ,EK_,EL)%T0 < 0.0_DP) cycle
        call INTERVALS_OF_EDGE(ST, (/EI,EJ,EK_,EL/), IV, IST, MSG); if (IST/=0) return
        nb = 0
        do q=1, IV%N-1
          if (nb >= 2) exit
          pair = (IV%LN(q)==int(LNVAC) .and. IV%LN(q+1)==TARGET_LN) .or. &
                 (IV%LN(q)==TARGET_LN  .and. IV%LN(q+1)==int(LNVAC))
          nb = nb + 1
          if (.not. pair) cycle
          TQ = IV%TB(q)
          RT = INTERP_ENDPOINT_RATE(ST, MGEO, EI,EJ,EK_,EL, TQ, TARGET_LN, IST, MSG); if (IST/=0) return
          ST%RQPT(EI,EJ,EK_,EL,nb) = RT
          ST%QTRACK(EI,EJ,EK_,EL,nb) = .true.
          call ACT_PUSH(EI,EJ,EK_,EL,nb-1)
        end do
      end do
    end block
  end subroutine SPECIAL_NODE_PROCESS

  !-- Executes one [Develop] process.
  subroutine EXECUTE_DEVELOP(CTX, PR, IST, MSG)
    use Pre_types, only: Prectx
    use Sim_common, only: RESOLVE_QEPS_ND, RESOLVE_ALEPS, SETUP_QEPS, CLAMP_DT, EDGE_COUNT, FLUSH_FLOAT, ACT_SEED
    use Sim_degenerate, only: REMOVE_DEGENERATE_SEGMENTS
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: TGT, NMP, m, NOK, NV, STEPC, CAP, NMAX
    integer,      allocatable :: MPK(:,:), NVN(:,:)
    type(Mpinfo), allocatable :: INFOS(:)
    real(DP) :: QND, SMIN, DT, QPHYS, MMIN, CUM, TARGET, DTCAP
    type(Mpinfo) :: INFO
    logical  :: OK
    integer  :: NREMS
    character(len=24) :: ZSS
    IST=0; MSG=' '
    if (CTX%ST%NLN < 2) then; IST=1; MSG='Develop: NLN<2'; return; end if
    G_DEVSNPF = 0
    G_VLAMDA  = CTX%EPS%VLAMDA
    G_SNP_CAP = 3
    G_SNPFC_CNT = 0
    TGT = CTX%ST%NLN - 1
    QND = RESOLVE_QEPS_ND(CTX%EPS, CTX%PIN%PROC(PR)%QEPSD)
    if (CTX%PIN%PROC(PR)%QEPSD < 0.0_DP) QND = 0.05_DP
    call SETUP_QEPS(CTX%ST, CTX%EPS, CTX%MGEO, QND, QPHYS, MMIN, IST, MSG); if (IST/=0) return
    if (CTX%LISUN >= 0) then
      call LIS_COND(CTX%LISUN, 'method: MP (time stepping; no direct method for this process)')
      call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
    end if
    if (CTX%LISUN >= 0 .and. CTX%PIN%PROC(PR)%ALEPSD >= 0.0_DP .and. .not. CTX%PIN%PROC(PR)%DFIELD) &
      call LIS_WARN(CTX%LISUN, 'WARNING: [Develop] aleps ignored in step mode (field-only parameter)')
    call DEVELOP_INIT_MOVE(CTX%ST, CTX%MGEO, TGT, IST, MSG); if (IST/=0) return
    call FLUSH_FLOAT(CTX%ST)
    TARGET = CTX%PIN%PROC(PR)%TIME; DTCAP = CTX%PIN%PROC(PR)%DT
    CUM = 0.0_DP; STEPC = 0
    CAP = EDGE_COUNT(CTX%MGEO)
    allocate(MPK(5,CAP), INFOS(CAP), NVN(3,CAP))
    if (CTX%PIN%PROC(PR)%DFIELD) then
      block
        real(DP), allocatable :: TPHI(:), RATEFLD(:), PSI(:)
        logical, allocatable :: SEEDED(:), BARRIER(:)
        integer :: NNP, NXP, NYP
        real(DP) :: RMAXv, RMIN
        NXP=CTX%MGEO%NX+1; NYP=CTX%MGEO%NY+1
        NNP=NXP*NYP*(CTX%MGEO%NZ+1)
        allocate(TPHI(NNP), RATEFLD(NNP), PSI(NNP), SEEDED(NNP), BARRIER(NNP))
        block
          integer :: KBOT, KTOP, KRESBOT, pi, pj, pk
          KTOP = -1; KRESBOT = huge(1)
          do pk=1,CTX%MGEO%NZ+1; do pj=1,CTX%MGEO%NY+1; do pi=1,CTX%MGEO%NX+1
            if (CTX%ST%NTRACK(pi,pj,pk)) then
              if (pk>KTOP) KTOP=pk
            end if
            if (int(CTX%ST%NDLAY(pi,pj,pk))==TGT) then
              if (pk<KRESBOT) KRESBOT=pk
            end if
          end do; end do; end do
          if (KTOP < 0) then
            IST=1; MSG='develop field: no rate nodes (rate field empty)'
            deallocate(TPHI,RATEFLD,PSI,SEEDED,BARRIER); return
          end if
          if (KRESBOT > CTX%MGEO%NZ+1) then
            IST=1; MSG='develop field: no resist nodes (NDLAY has no target material)'
            deallocate(TPHI,RATEFLD,PSI,SEEDED,BARRIER); return
          end if
          KBOT = max(1, KRESBOT - 1)
          call BUILD_DEVELOP_BC(CTX%ST, CTX%MGEO, TGT, KBOT, KTOP, RATEFLD, PSI, SEEDED, BARRIER)
          if (allocated(G_RATEF)) deallocate(G_RATEF)
          allocate(G_RATEF(size(RATEFLD))); G_RATEF = RATEFLD
          G_NXP2 = CTX%MGEO%NX+1; G_NYP2 = CTX%MGEO%NY+1
        end block
        RMAXv=maxval(RATEFLD); RMIN=RMAXv*CTX%EPS%DVEPS
        G_ALEPS = RESOLVE_ALEPS(CTX%EPS, CTX%PIN%PROC(PR)%ALEPSD)
        call DEVELOP_FIELD_T(CTX%MGEO, RATEFLD, PSI, SEEDED, BARRIER, RMIN, TPHI, IST, MSG)
        if (IST/=0) then; deallocate(TPHI,RATEFLD,PSI,SEEDED,BARRIER); return; end if
        call ETCH_SET_FIELD(CTX%MGEO, TPHI, SEEDED)
        deallocate(TPHI, RATEFLD, PSI, SEEDED, BARRIER)
      end block
    end if
    call ACT_SEED(CTX%ST, CTX%MGEO%NX, CTX%MGEO%NY, CTX%MGEO%NZ)
    do while (CUM < TARGET)
      NMAX = COUNT_MOVING_POINTS(CTX%ST, TGT)
      if (NMAX == 0) exit
      if (NMAX > CAP) then
        CAP = NMAX*2
        deallocate(MPK, INFOS, NVN); allocate(MPK(5,CAP), INFOS(CAP), NVN(3,CAP))
      end if
      call COLLECT_MOVING_POINTS(CTX%ST, TGT, MPK, NMP, CAP)
      if (NMP == 0) exit
      NOK=0; SMIN=huge(1.0_DP)
      do m=1,NMP
        call COMPUTE_MP_STEP_INFO(CTX%ST, CTX%MGEO, MPK(1,m),MPK(2,m),MPK(3,m),MPK(4,m), MPK(5,m), &
                                  TGT, QND, INFO, OK, IST, MSG)
        if (IST/=0) return
        if (.not.OK) cycle
        NOK=NOK+1; INFOS(NOK)=INFO; if (INFO%S < SMIN) SMIN=INFO%S
      end do
      if (NOK == 0) exit
      DT = CLAMP_DT(SMIN, DTCAP, TARGET, CUM)
      call PHASE1_UPDATE_POSITIONS(CTX%ST, NOK, INFOS(1:NOK), DT, NVN, NV, CAP, IST, MSG); if (IST/=0) return
      do m=1,NV
        call SPECIAL_NODE_PROCESS(CTX%ST, CTX%MGEO, NVN(:,m), TGT, IST, MSG); if (IST/=0) return
      end do
      call FLUSH_FLOAT(CTX%ST)
      CUM = CUM + DT; STEPC = STEPC + 1
      CTX%ST%TCUM = CTX%ST%TCUM + DT; CTX%ST%DT = DT
      if (CTX%LISUN >= 0) then
        if (LIS_STEP_WANT(CUM)) then
          call STEP_MPZ()
          call LIS_STEPLINE(CTX%LISUN, STEPC, CUM, DT, NREMS, trim(ZSS))
        else
          call LIS_STEP_HOLD(STEPC, CUM, DT)
        end if
      end if
      if (STEPC > 100000) then; IST=2; MSG='Develop: step overflow'; return; end if
    end do
    if (CTX%LISUN >= 0) then
      if (LIS_STEP_LASTNEED()) then
        call STEP_MPZ()
        call LIS_STEP_LASTMP(NREMS, trim(ZSS))
      end if
    end if
    if (allocated(MPK)) deallocate(MPK, INFOS, NVN)
    if (CTX%PIN%PROC(PR)%DFIELD) call ETCH_CLR_FIELD()
    call REMOVE_DEGENERATE_SEGMENTS(CTX%ST, CTX%MGEO, CTX%EPS, IST, MSG)
  contains
    subroutine STEP_MPZ()
      integer, allocatable :: MPK2(:,:); real(DP) :: ZMIN; logical :: ZOK
      integer :: CAP2
      CAP2 = max(COUNT_MOVING_POINTS(CTX%ST, TGT), 1)
      allocate(MPK2(5,CAP2))
      call COLLECT_MOVING_POINTS(CTX%ST, TGT, MPK2, NREMS, CAP2)
      call RESIST_BOTTOM_Z(CTX%ST, CTX%MGEO, MPK2, NREMS, ZMIN, ZOK)
      if (ZOK) then; write(ZSS,'(A,F8.5)') '  Zmin=', ZMIN; else; ZSS='  Zmin=     N/A'; end if
      deallocate(MPK2)
    end subroutine STEP_MPZ
  end subroutine EXECUTE_DEVELOP

  integer function COUNT_MOVING_POINTS(ST, TARGET_LN) result(N)
    type(Simstat), intent(in) :: ST
    integer,       intent(in) :: TARGET_LN
    integer :: m,i,j,k,L,q,a,b
    N = 0
    do m=1,ACTN
      i=ACTREG(1,m);j=ACTREG(2,m);k=ACTREG(3,m);L=ACTREG(4,m);q=ACTREG(5,m)
      if (IS_ACTIVE_MP(ST, i,j,k,L,q, TARGET_LN, a, b)) N = N + 1
    end do
  end function COUNT_MOVING_POINTS

  subroutine RESOLVE_NODE_RATE(ST, MGEO, NODE, TARGET_LN, RATE, FOUND)
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: NODE(3), TARGET_LN
    real(DP),      intent(out) :: RATE
    logical,       intent(out) :: FOUND
    integer :: i, j, k, kk, bestdk, dk
    FOUND = .false.; RATE = 0.0_DP
    i = NODE(1); j = NODE(2); k = NODE(3)
    if (ST%NTRACK(i,j,k)) then
      RATE = ST%RNODE(i,j,k); FOUND = .true.; return
    end if
    bestdk = -1
    do kk = 1, MGEO%NZ+1
      if (int(ST%NDLAY(i,j,kk)) == TARGET_LN .and. ST%NTRACK(i,j,kk)) then
        dk = abs(kk - k)
        if (bestdk < 0 .or. dk < bestdk) then; bestdk = dk; RATE = ST%RNODE(i,j,kk); FOUND = .true.; end if
      end if
    end do
  end subroutine RESOLVE_NODE_RATE

  subroutine RESIST_BOTTOM_Z(ST, MGEO, MPK, NMP, ZMIN, ZOK)
    use Pre_types, only: Simstat, Meshgeo
    use Sim_moving_point, only: EDGE_ENDP
    type(Simstat), intent(in) :: ST; type(Meshgeo), intent(in) :: MGEO
    integer, intent(in) :: NMP, MPK(5,*); real(DP), intent(out) :: ZMIN; logical, intent(out) :: ZOK
    integer :: m, qi, S3(3), E3(3); real(DP) :: t, zs, ze, qz
    ZOK=.false.; ZMIN=0.0_DP
    do m=1,NMP
      associate (Sg => ST%SEG(MPK(1,m),MPK(2,m),MPK(3,m),MPK(4,m)))
        if (Sg%T0 < 0.0_DP) cycle
        qi = MPK(5,m)
        if (qi==0) then; t=Sg%T0; else; t=Sg%T1; end if
        if (t < 0.0_DP) cycle
        call EDGE_ENDP((/MPK(1,m),MPK(2,m),MPK(3,m)/), MPK(4,m), S3, E3)
        zs = MGEO%Z(S3(3)); ze = MGEO%Z(E3(3)); qz = zs + t*(ze-zs)
        if (.not.ZOK .or. qz < ZMIN) then; ZMIN=qz; ZOK=.true.; end if
      end associate
    end do
  end subroutine RESIST_BOTTOM_Z

end module Sim_develop
