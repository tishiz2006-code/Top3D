!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_common
  !-- Common routines of the processes: tolerances (QEPS, REPS) and time step, list of the intervals
  !   of a cell edge (Ivl) <-> Segs, addition of a layer, flat filling, top height of the surface.
  use Kinds
  use Pre_types,        only: Simstat, Meshgeo, Epsset, DSData, DSLayout
  use Const_topo,       only: LNVAC
  use Pre_topo,         only: EDGE_ENDPTS, EDGE_REAL
  use Sim_moving_point, only: EDGE_LEN
  implicit none
  integer, allocatable, save :: RFREG(:,:)
  integer, save :: RFREG_N = 0
  integer, allocatable, save :: ACTREG(:,:)
  integer, save :: ACTN = 0
  logical, allocatable, save :: ACTIN(:,:,:,:,:)
  public :: REG_FLOAT, FLUSH_FLOAT
  public :: ACT_SEED, ACT_PUSH, ACTN, ACTREG, ACTIN
  private
  public :: MESH_MIN_WIDTH, SET_EPS_QR, GET_EPS_QR, APPLY_DS_RATE_FIELD, EDGE_COUNT
  public :: RESOLVE_QEPS_ND, RESOLVE_ALEPS, SETUP_QEPS, CLAMP_DT
  public :: ADD_LAYER, COLUMN_TOP_Z, COMPUTE_IZV, SURFACE_TOP_Z
  public :: SWEEP_FLOATING_SEG
  public :: PERFORATION_SNAP
  public :: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, MAXIV
  public :: FILL_FLAT_LAYER, FILL_FLAT_UPDATE_ONE_EDGE
  public :: SET_SFI_MESH, SET_SFI_THICK

  type(Meshgeo), pointer, save :: SFI_MESH => null()
  real(DP),          save :: SFI_THICK = -1.0_DP

  real(DP), parameter :: DEFQEPS = 0.01_DP   ! inp_global_epsilons.DEFAULT_QEPS
  integer,  parameter :: MAXIV   = 16

  type Ivl
    integer  :: N = 0
    real(DP) :: TA(MAXIV) = 0.0_DP
    real(DP) :: TB(MAXIV) = 0.0_DP
    integer  :: LN(MAXIV) = 0
  end type Ivl

contains

  !-- Removes floating Segs (a layer between two vacant intervals that touches nothing).
  subroutine SWEEP_FLOATING_SEG(ST, MGEO, NREM)
    type(Simstat), intent(inout) :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(out)   :: NREM
    integer :: i, j, k, L
    NREM = 0
    do L=1,7; do k=1,MGEO%NZ+1; do j=1,MGEO%NY+1; do i=1,MGEO%NX+1
      associate (S => ST%SEG(i,j,k,L))
        if (S%T1 < 0.0_DP) cycle
        if (S%T2 >= 0.0_DP) cycle
        if (int(S%LNA)==LNVAC .and. int(S%LNC)==LNVAC .and. &
            int(S%LNB)/=LNVAC) then
          S%T0=-1.0_DP; S%T1=-1.0_DP; S%T2=-1.0_DP
          S%LNA=int(LNVAC,2); S%LNB=-1; S%LNC=-1; S%LND=-1; S%NQ=0_1
          ST%QTRACK(i,j,k,L,1)=.false.; ST%RQPT(i,j,k,L,1)=0.0_DP
          ST%QTRACK(i,j,k,L,2)=.false.; ST%RQPT(i,j,k,L,2)=0.0_DP
          NREM = NREM + 1
        end if
      end associate
    end do; end do; end do; end do
  end subroutine SWEEP_FLOATING_SEG

  subroutine ACT_PUSH(i,j,k,L,q)
    integer, intent(in) :: i,j,k,L,q
    integer, allocatable :: tmp(:,:); integer :: cap
    if (.not.allocated(ACTIN)) return
    if (ACTIN(i,j,k,L,q+1)) return
    ACTIN(i,j,k,L,q+1)=.true.
    if (.not.allocated(ACTREG)) allocate(ACTREG(5,65536))
    cap=size(ACTREG,2)
    if (ACTN>=cap) then; allocate(tmp(5,cap*2)); tmp(:,1:cap)=ACTREG; call move_alloc(tmp,ACTREG); end if
    ACTN=ACTN+1; ACTREG(:,ACTN)=(/i,j,k,L,q/)
  end subroutine ACT_PUSH

  subroutine ACT_SEED(ST, NX, NY, NZ)
    type(Simstat), intent(in) :: ST
    integer, intent(in) :: NX,NY,NZ
    integer :: i,j,k,L,q
    if (allocated(ACTIN)) deallocate(ACTIN)
    allocate(ACTIN(NX+1,NY+1,NZ+1,7,2)); ACTIN=.false.
    ACTN=0
    do i=1,NX+1; do j=1,NY+1; do k=1,NZ+1; do L=1,7; do q=0,1
      if (ST%QTRACK(i,j,k,L,q+1)) call ACT_PUSH(i,j,k,L,q)
    end do; end do; end do; end do; end do
  end subroutine ACT_SEED

  subroutine REG_FLOAT(EK)
    integer, intent(in) :: EK(4)
    integer, allocatable :: tmp(:,:); integer :: cap
    if (.not.allocated(RFREG)) allocate(RFREG(4,4096))
    cap=size(RFREG,2)
    if (RFREG_N>=cap) then
      allocate(tmp(4,cap*2)); tmp(:,1:cap)=RFREG; call move_alloc(tmp,RFREG)
    end if
    RFREG_N=RFREG_N+1; RFREG(:,RFREG_N)=EK
  end subroutine REG_FLOAT

  subroutine FLUSH_FLOAT(ST)
    type(Simstat), intent(inout) :: ST
    integer :: m,I,J,K,L
    do m=1,RFREG_N
      I=RFREG(1,m);J=RFREG(2,m);K=RFREG(3,m);L=RFREG(4,m)
      associate (S => ST%SEG(I,J,K,L))
        if (S%T0>=0.0_DP .and. S%T1>=0.0_DP .and. &
            S%LNA==int(LNVAC,2) .and. S%LNC==int(LNVAC,2)) then
          S%T0=-1.0_DP;S%T1=-1.0_DP;S%T2=-1.0_DP
          S%LNA=-1;S%LNB=-1;S%LNC=-1;S%LND=-1;S%NQ=0_1
          ST%RQPT(I,J,K,L,1)=0.0_DP; ST%RQPT(I,J,K,L,2)=0.0_DP
          ST%QTRACK(I,J,K,L,1)=.false.; ST%QTRACK(I,J,K,L,2)=.false.
        end if
      end associate
    end do
    RFREG_N=0
  end subroutine FLUSH_FLOAT

  subroutine SET_SFI_MESH(M)
    type(Meshgeo), intent(in), target :: M
    SFI_MESH => M
  end subroutine SET_SFI_MESH

  subroutine SET_SFI_THICK(T)
    real(DP), intent(in) :: T
    SFI_THICK = T
  end subroutine SET_SFI_THICK

  !-- Number of cell edges (first size of the buffers of the moving points).
  integer function EDGE_COUNT(MGEO) result(N)
    type(Meshgeo), intent(in) :: MGEO
    N = (MGEO%NX+1) * (MGEO%NY+1) * (MGEO%NZ+1) * 7
    if (N < 1) N = 1
  end function EDGE_COUNT

  !-- Gives the development rate of a *.ds file to the nodes of the resist.
  subroutine APPLY_DS_RATE_FIELD(ST, DS, LAY, MGEO, IST, MSG)
    type(Simstat),  intent(inout) :: ST
    type(DSData),   intent(in)    :: DS
    type(DSLayout), intent(in)    :: LAY
    type(Meshgeo),  intent(in)    :: MGEO
    integer,        intent(out)   :: IST
    character(len=*),intent(out)  :: MSG
    integer :: TGT, nk, ki, K, i, j, k2, L, NX1, NY1
    IST=0; MSG=' '
    TGT = ST%NLN - 1
    ST%RNODE=0.0_DP; ST%RQPT=0.0_DP; ST%NTRACK=.false.; ST%QTRACK=.false.
    nk = size(LAY%RESK)
    if (nk /= size(DS%RATE,3)) then
      IST=901; MSG='apply_ds: the number of resist node layers differs from that of the .ds file'; return
    end if
    NX1=DS%NX+1; NY1=DS%NY+1
    do ki=1,nk
      K = LAY%RESK(ki)
      do j=1,NY1; do i=1,NX1
        ST%RNODE(i,j,K) = DS%RATE(i,j,ki); ST%NTRACK(i,j,K)=.true.
      end do; end do
    end do
    do L=1,7; do k2=1,MGEO%NZ+1; do j=1,MGEO%NY+1; do i=1,MGEO%NX+1
      associate (S => ST%SEG(i,j,k2,L))
        if (S%T0 < 0.0_DP) cycle
        if (int(S%LNA)==TGT .or. int(S%LNB)==TGT) then
          ST%QTRACK(i,j,k2,L,1)=.true.; ST%RQPT(i,j,k2,L,1)=0.0_DP
        end if
        if (S%T1 >= 0.0_DP .and. (int(S%LNB)==TGT .or. int(S%LNC)==TGT)) then
          ST%QTRACK(i,j,k2,L,2)=.true.; ST%RQPT(i,j,k2,L,2)=0.0_DP
        end if
      end associate
    end do; end do; end do; end do
  end subroutine APPLY_DS_RATE_FIELD

  !-- Smallest mesh spacing of the three axes.
  real(DP) function MESH_MIN_WIDTH(MGEO) result(LMIN)
    type(Meshgeo), intent(in) :: MGEO
    LMIN = min(AXIS_MIN(MGEO%X, MGEO%NX), &
               AXIS_MIN(MGEO%Y, MGEO%NY), &
               AXIS_MIN(MGEO%Z, MGEO%NZ))
  end function MESH_MIN_WIDTH

  real(DP) function AXIS_MIN(C, NREAL) result(W)
    real(DP), intent(in) :: C(:)
    integer,  intent(in) :: NREAL
    integer :: K
    W = huge(1.0_DP)
    do K = 1, NREAL
      W = min(W, C(K+1) - C(K))
    end do
  end function AXIS_MIN

  !-- Sets the tolerance (REPS or QEPS) of the state.
  subroutine SET_EPS_QR(ST, EPS, MGEO, KIND, VAL, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Epsset),     intent(in)    :: EPS
    type(Meshgeo),    intent(in)    :: MGEO
    character(len=*), intent(in)    :: KIND
    real(DP),         intent(in)    :: VAL
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: M
    real(DP) :: V
    IST = 0; MSG = ' '
    select case (KIND)
    case ('REPS')
      M = 1; V = merge(EPS%REPS, VAL, VAL < 0.0_DP)
    case ('QEPS')
      M = 0; V = merge(EPS%QEPS, VAL, VAL < 0.0_DP)
    case default
      IST = 1; MSG = "set_eps_qr: kind must be 'REPS' or 'QEPS'"; return
    end select
    ST%EPSND(M) = V
    ST%EPSLM    = MESH_MIN_WIDTH(MGEO)
  end subroutine SET_EPS_QR

  !-- Returns the tolerance (relative to the length of the cell edge).
  real(DP) function GET_EPS_QR(ST, M) result(E)
    type(Simstat), intent(in) :: ST
    integer,       intent(in) :: M
    E = ST%EPSND(M)
  end function GET_EPS_QR

  !-- qeps of a process: the value of the block, or QEPS of the tolerance file.
  real(DP) function RESOLVE_QEPS_ND(EPS, QEPSD) result(Q)
    type(Epsset), intent(in) :: EPS
    real(DP),     intent(in) :: QEPSD
    real(DP) :: REPS
    REPS = EPS%REPS
    if (QEPSD < 0.0_DP) then
      Q = EPS%QEPS
    else
      Q = QEPSD
    end if
    if (Q < REPS .or. Q > 0.1_DP) Q = DEFQEPS
  end function RESOLVE_QEPS_ND

  !-- ALEPS of a process: the value of the block, or ALEPS of the tolerance file.
  real(DP) function RESOLVE_ALEPS(EPS, ALEPSD) result(A)
    type(Epsset), intent(in) :: EPS
    real(DP),     intent(in) :: ALEPSD
    if (ALEPSD < 0.0_DP) then
      A = EPS%ALEPS
    else
      A = ALEPSD
    end if
    if (A <= 0.0_DP .or. A > 10.0_DP) A = EPS%ALEPS
  end function RESOLVE_ALEPS

  !-- Sets QEPS at the start of a process.
  subroutine SETUP_QEPS(ST, EPS, MGEO, QEPS_ND, QEPS_PHYS, MESH_MIN, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Epsset),     intent(in)    :: EPS
    type(Meshgeo),    intent(in)    :: MGEO
    real(DP),         intent(in)    :: QEPS_ND
    real(DP),         intent(out)   :: QEPS_PHYS, MESH_MIN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    call SET_EPS_QR(ST, EPS, MGEO, 'QEPS', QEPS_ND, IST, MSG); if (IST /= 0) return
    MESH_MIN  = MESH_MIN_WIDTH(MGEO)
    QEPS_PHYS = QEPS_ND * MESH_MIN
  end subroutine SETUP_QEPS

  !-- Time step limited by the upper limit and by the remaining time.
  real(DP) function CLAMP_DT(S_MIN, DT_CAP, TARGET, CUMUL) result(DT)
    real(DP), intent(in) :: S_MIN, DT_CAP, TARGET, CUMUL
    real(DP) :: REM
    DT = min(S_MIN, DT_CAP)
    REM = TARGET - CUMUL
    if (DT > REM) DT = REM
  end function CLAMP_DT

  !-- Adds a layer to the stack and returns its layer number.
  integer function ADD_LAYER(ST, IPORD, MATID) result(NEWLN)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: IPORD, MATID
    NEWLN = ST%NLN
    ST%LSTK(1, ST%NLN + 1) = IPORD
    ST%LSTK(2, ST%NLN + 1) = MATID
    ST%NLN = ST%NLN + 1
  end function ADD_LAYER

  !-- Top height of the column (i, j).
  real(DP) function COLUMN_TOP_Z(ST, MGEO, I, J) result(ZT)
    type(Simstat), intent(in) :: ST
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: I, J
    integer  :: K, TOPK
    real(DP) :: ZL, ZU, T0

    TOPK = 0
    do K = 1, MGEO%NZ + 1
      if (ST%NDLAY(I,J,K) /= int(LNVAC,2)) TOPK = K
    end do
    if (TOPK == 0) then; ZT = MGEO%Z(1); return; end if
    if (TOPK >= MGEO%NZ + 1) then; ZT = MGEO%Z(TOPK); return; end if

    T0 = ST%SEG(I,J,TOPK,3)%T0
    if (T0 < 0.0_DP) then
      ZT = MGEO%Z(TOPK); return
    end if
    ZL = MGEO%Z(TOPK)
    ZU = MGEO%Z(TOPK + 1)
    ZT = ZL + T0 * (ZU - ZL)
  end function COLUMN_TOP_Z

  !-- Highest z of the interfaces between a material and vacant.
  real(DP) function SURFACE_TOP_Z(ST, MGEO, IST, MSG) result(ZH)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer   :: NX, NY, NZ, I, J, K, L, M
    integer   :: EK(4), O1(3), O2(3), SK(3), EKN(3)
    integer   :: LNS, LNE, LA, LB
    real(DP)  :: ZS, ZE, ZQ
    type(Ivl) :: CUR
    IST = 0; MSG = ' '
    NX = MGEO%NX; NY = MGEO%NY; NZ = MGEO%NZ
    ZH = MGEO%Z(1)
    do K = 1, NZ+1
      do J = 1, NY+1
        do I = 1, NX+1
          do L = 1, 7
            if (.not. EDGE_REAL(L, I, J, K, NX, NY, NZ)) cycle
            EK = (/I, J, K, L/)
            call EDGE_ENDPTS(L, O1, O2)
            SK  = (/I+O1(1), J+O1(2), K+O1(3)/)
            EKN = (/I+O2(1), J+O2(2), K+O2(3)/)
            LNS = int(ST%NDLAY(SK(1),  SK(2),  SK(3)))
            LNE = int(ST%NDLAY(EKN(1), EKN(2), EKN(3)))
            call EXISTING_INTERVALS(ST, EK, LNS, LNE, CUR, IST, MSG)
            if (IST /= 0) return
            if (CUR%N < 2) cycle
            ZS = MGEO%Z(SK(3)); ZE = MGEO%Z(EKN(3))
            do M = 1, CUR%N - 1
              LA = CUR%LN(M); LB = CUR%LN(M+1)
              if ((LA == int(LNVAC)) .eqv. (LB == int(LNVAC))) cycle
              ZQ = ZS + CUR%TB(M) * (ZE - ZS)
              if (ZQ > ZH) ZH = ZQ
            end do
          end do
        end do
      end do
    end do
  end function SURFACE_TOP_Z

  !-- Treatment of perforations, called just after a moving point is advanced.
  subroutine PERFORATION_SNAP(ST, EK, TGTS, NTGT, LE, TEPS, VLAM, &
                              TPA, TNOW, DIR, TNEW, SNAPPED, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    integer,          intent(in)  :: EK(4), NTGT, TGTS(NTGT), DIR
    real(DP),         intent(in)  :: LE, TEPS, VLAM, TPA, TNOW
    real(DP),         intent(out) :: TNEW
    logical,          intent(out) :: SNAPPED
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    type(Ivl) :: IV
    integer   :: p, pv, pn, g
    real(DP)  :: TQ1, DST
    logical   :: istg0, istg1
    TNEW = TNOW; SNAPPED = .false.; IST = 0; MSG = ' '
    if (.not. (LE > 0.0_DP)) return
    if (VLAM > LE) return
    call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG)
    if (IST /= 0 .or. IV%N < 2) return
    pv = 0
    do p = 1, IV%N - 1
      if (abs(IV%TB(p) - TPA) <= TEPS) then
        if (DIR > 0) then; pv = p + 1; else; pv = p; end if
        exit
      end if
    end do
    if (pv < 1 .or. pv > IV%N) return
    istg0 = .false.
    do g = 1, NTGT
      if (IV%LN(pv) == TGTS(g)) istg0 = .true.
    end do
    if (.not. istg0) return
    if (DIR > 0) then; pn = pv + 1; else; pn = pv - 1; end if
    if (pn < 1 .or. pn > IV%N) return
    if (IV%LN(pn) == int(LNVAC)) return
    istg1 = .false.
    do g = 1, NTGT
      if (IV%LN(pn) == TGTS(g)) istg1 = .true.
    end do
    if (istg1) return
    if (DIR > 0) then; TQ1 = IV%TB(pv); else; TQ1 = IV%TA(pv); end if
    if (TQ1 <= TEPS .or. TQ1 >= 1.0_DP - TEPS) return
    DST = abs(TQ1 - TNOW) * LE
    if (DST > VLAM) return
    TNEW = TQ1; SNAPPED = .true.
  end subroutine PERFORATION_SNAP

  !-- Recomputes IZV (index of the vacant region in each column).
  integer function COMPUTE_IZV(ST, MGEO) result(IZV)
    type(Simstat), intent(in) :: ST
    type(Meshgeo), intent(in) :: MGEO
    integer :: K, I, J, DI, DJ, DK
    logical :: HASMAT
    do K = MGEO%NZ, 1, -1
      HASMAT = .false.
      oloop: do J = 1, MGEO%NY
        do I = 1, MGEO%NX
          do DI = 0, 1
            do DJ = 0, 1
              do DK = 0, 1
                if (ST%NDLAY(I+DI, J+DJ, K+DK) /= int(LNVAC,2)) then
                  HASMAT = .true.; exit oloop
                end if
              end do
            end do
          end do
        end do
      end do oloop
      if (HASMAT) then; IZV = K; return; end if
    end do
    IZV = 0
  end function COMPUTE_IZV

  subroutine SEG_CLEAR(ST, EK)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: EK(4)
    associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
      S%T0=-1.0_DP; S%T1=-1.0_DP; S%T2=-1.0_DP
      S%LNA=-1; S%LNB=-1; S%LNC=-1; S%LND=-1; S%NQ=0_1
    end associate
  end subroutine SEG_CLEAR

  !-- Segs of a cell edge -> list of intervals.
  subroutine INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    integer,          intent(in)  :: EK(4)
    type(Ivl),        intent(out) :: IV
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer  :: O1(3), O2(3), SK(3), EKN(3), LNS, LNE
    real(DP) :: TS(5)
    integer  :: LNL(4), NT, K
    IST = 0; MSG = ' '
    associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
      if (S%T0 < -0.5_DP .or. S%NQ == 0_1) then
        call EDGE_ENDPTS(EK(4), O1, O2)
        SK  = (/EK(1)+O1(1), EK(2)+O1(2), EK(3)+O1(3)/)
        EKN = (/EK(1)+O2(1), EK(2)+O2(2), EK(3)+O2(3)/)
        LNS = int(ST%NDLAY(SK(1),SK(2),SK(3)))
        LNE = int(ST%NDLAY(EKN(1),EKN(2),EKN(3)))
        if (LNS /= LNE) then
          IST = 1
          write(MSG,'(A,4(1x,I0),A,I0,A,I0)') &
               'intervals_of_edge: filled edge endpoint LN differ: edge', &
               EK(1), EK(2), EK(3), EK(4), '  LNs=', LNS, ' LNe=', LNE
          return
        end if
        IV%N = 1; IV%TA(1)=0.0_DP; IV%TB(1)=1.0_DP; IV%LN(1)=LNS
        return
      end if
      NT = 1; TS(1) = 0.0_DP; LNL(1) = int(S%LNA)
      if (S%T0 > -0.5_DP) then; TS(NT+1)=min(1.0_DP,max(0.0_DP,S%T0)); LNL(NT+1)=int(S%LNB); NT=NT+1; end if
      if (S%T1 > -0.5_DP) then; TS(NT+1)=min(1.0_DP,max(0.0_DP,S%T1)); LNL(NT+1)=int(S%LNC); NT=NT+1; end if
      if (S%T2 > -0.5_DP) then; TS(NT+1)=min(1.0_DP,max(0.0_DP,S%T2)); LNL(NT+1)=int(S%LND); NT=NT+1; end if
      TS(NT+1) = 1.0_DP
      IV%N = NT
      do K = 1, NT
        IV%TA(K)=TS(K); IV%TB(K)=TS(K+1); IV%LN(K)=LNL(K)
      end do
    end associate
  end subroutine INTERVALS_OF_EDGE

  subroutine EXISTING_INTERVALS(ST, EK, LNS, LNE, IV, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    integer,          intent(in)  :: EK(4), LNS, LNE
    type(Ivl),        intent(out) :: IV
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    IST = 0; MSG = ' '
    associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
      if (S%T0 < 0.0_DP) then
        IV%N = 1; IV%TA(1)=0.0_DP; IV%TB(1)=1.0_DP
        if (LNS == LNE) then; IV%LN(1)=LNS; else; IV%LN(1)=int(LNVAC); end if
        return
      end if
      if (S%T1 < 0.0_DP) then
        IV%N=2
        IV%TA(1)=0.0_DP; IV%TB(1)=S%T0;  IV%LN(1)=int(S%LNA)
        IV%TA(2)=S%T0;   IV%TB(2)=1.0_DP; IV%LN(2)=int(S%LNB)
      else if (S%T2 < 0.0_DP) then
        IV%N=3
        IV%TA(1)=0.0_DP; IV%TB(1)=S%T0;  IV%LN(1)=int(S%LNA)
        IV%TA(2)=S%T0;   IV%TB(2)=S%T1;  IV%LN(2)=int(S%LNB)
        IV%TA(3)=S%T1;   IV%TB(3)=1.0_DP; IV%LN(3)=int(S%LNC)
      else
        IV%N=4
        IV%TA(1)=0.0_DP; IV%TB(1)=S%T0;  IV%LN(1)=int(S%LNA)
        IV%TA(2)=S%T0;   IV%TB(2)=S%T1;  IV%LN(2)=int(S%LNB)
        IV%TA(3)=S%T1;   IV%TB(3)=S%T2;  IV%LN(3)=int(S%LNC)
        IV%TA(4)=S%T2;   IV%TB(4)=1.0_DP; IV%LN(4)=int(S%LND)
      end if
    end associate
  end subroutine EXISTING_INTERVALS

  !-- Merges neighbouring intervals of the same layer.
  subroutine MERGE_ADJ(IV)
    type(Ivl), intent(inout) :: IV
    type(Ivl) :: R
    integer   :: K
    if (IV%N == 0) return
    R%N = 1; R%TA(1)=IV%TA(1); R%TB(1)=IV%TB(1); R%LN(1)=IV%LN(1)
    do K = 2, IV%N
      if (R%LN(R%N)==IV%LN(K) .and. abs(R%TB(R%N)-IV%TA(K)) < 1.0d-12) then
        R%TB(R%N) = IV%TB(K)
      else
        R%N = R%N + 1
        R%TA(R%N)=IV%TA(K); R%TB(R%N)=IV%TB(K); R%LN(R%N)=IV%LN(K)
      end if
    end do
    IV = R
  end subroutine MERGE_ADJ

  subroutine STORE_AS_SEG(ST, EK, IV, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    integer,          intent(in)    :: EK(4)
    type(Ivl),        intent(in)    :: IV
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    IST = 0; MSG = ' '
    if (IV%N <= 1) then; call SEG_CLEAR(ST, EK); return; end if
    associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
      if (IV%N == 2) then
        S%T0=IV%TB(1); S%T1=-1.0_DP; S%T2=-1.0_DP
        S%LNA=int(IV%LN(1),2); S%LNB=int(IV%LN(2),2); S%LNC=-1; S%LND=-1; S%NQ=1_1
      else if (IV%N == 3) then
        S%T0=IV%TB(1); S%T1=IV%TB(2); S%T2=-1.0_DP
        S%LNA=int(IV%LN(1),2); S%LNB=int(IV%LN(2),2); S%LNC=int(IV%LN(3),2); S%LND=-1; S%NQ=2_1
        if(S%LNA==int(LNVAC,2).and.S%LNC==int(LNVAC,2)) call REG_FLOAT(EK)
      else if (IV%N == 4) then
        S%T0=IV%TB(1); S%T1=IV%TB(2); S%T2=IV%TB(3)
        S%LNA=int(IV%LN(1),2); S%LNB=int(IV%LN(2),2)
        S%LNC=int(IV%LN(3),2); S%LND=int(IV%LN(4),2); S%NQ=3_1
      else
        IST = 3; MSG = 'store_as_seg: > 4 intervals (Q<=3 only)'
      end if
    end associate
  end subroutine STORE_AS_SEG

  !-- List of intervals -> Segs of a cell edge.
  subroutine SEGMENT_FROM_INTERVALS(ST, EK, IV, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    integer,          intent(in)    :: EK(4)
    type(Ivl),        intent(in)    :: IV
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: IQ, O1(3), O2(3), MXLN
    real(DP) :: PA(3), PB(3), WMX
    type(Ivl) :: W
    IST = 0; MSG = ' '
    if (IV%N <= 1) then; call SEG_CLEAR(ST, EK); return; end if
    W = IV
    if (W%N > 4) call SNP_TINY_ENDS(ST, W, EK)
    if (W%N <= 1) then; call SEG_CLEAR(ST, EK); return; end if
    associate (S => ST%SEG(EK(1),EK(2),EK(3),EK(4)))
      if (W%N == 2) then
        S%T0=W%TB(1); S%T1=-1.0_DP; S%T2=-1.0_DP
        S%LNA=int(W%LN(1),2); S%LNB=int(W%LN(2),2); S%LNC=-1; S%LND=-1; S%NQ=1_1
      else if (W%N == 3) then
        S%T0=W%TB(1); S%T1=W%TB(2); S%T2=-1.0_DP
        S%LNA=int(W%LN(1),2); S%LNB=int(W%LN(2),2); S%LNC=int(W%LN(3),2); S%LND=-1; S%NQ=2_1
        if(S%LNA==int(LNVAC,2).and.S%LNC==int(LNVAC,2)) call REG_FLOAT(EK)
      else if (W%N == 4) then
        S%T0=W%TB(1); S%T1=W%TB(2); S%T2=W%TB(3)
        S%LNA=int(W%LN(1),2); S%LNB=int(W%LN(2),2); S%LNC=int(W%LN(3),2); S%LND=int(W%LN(4),2); S%NQ=3_1
      else
        IST = 4; MSG = 'segment_from_intervals: > 4 intervals (Q<=3 only)'
        WMX = 0.0_DP; MXLN = 0
        do IQ = 1, W%N
          if (W%LN(IQ) > 0 .and. (W%TB(IQ)-W%TA(IQ)) > WMX) then
            WMX = W%TB(IQ)-W%TA(IQ); MXLN = W%LN(IQ)
          end if
        end do
        write(*,'(A,3(1x,I0),A,I0,A,I0)') 'MAXRI_FAIL cell(i,j,k)=', &
          EK(1), EK(2), EK(3), '  edge L=', EK(4), '  n_intervals=', W%N
        if (associated(SFI_MESH)) then
          call EDGE_ENDPTS(EK(4), O1, O2)
          PA = (/ SFI_MESH%X(EK(1)+O1(1)), SFI_MESH%Y(EK(2)+O1(2)), &
                  SFI_MESH%Z(EK(3)+O1(3)) /)
          PB = (/ SFI_MESH%X(EK(1)+O2(1)), SFI_MESH%Y(EK(2)+O2(2)), &
                  SFI_MESH%Z(EK(3)+O2(3)) /)
          write(*,'(A,3(1x,F0.3),A,3(1x,F0.3))') &
            '  Pi=', PA(1), PA(2), PA(3), '   Pj=', PB(1), PB(2), PB(3)
        end if
        write(*,'(A,I0,A,F0.3,A)') '  target layer (between two layers) LN=', MXLN, &
          '   deposited thickness=', SFI_THICK, '  -> the vacant at the end exceeds the thickness: a finer mesh is needed'
        write(*,'(A)') '  ridge Pi-Pj  seg (t: Pi=0 -> Pj=1):'
        do IQ = 1, W%N
          write(*,'(A,I0,A,I0,A,F0.4,A,F0.4,A)') '    seg', IQ, &
            '  LN=', W%LN(IQ), '  t=', W%TA(IQ), '..', W%TB(IQ)
        end do
      end if
    end associate
  end subroutine SEGMENT_FROM_INTERVALS

  subroutine SNP_TINY_ENDS(ST, W, EK)
    type(Simstat), intent(in)    :: ST
    type(Ivl),     intent(inout) :: W
    integer,       intent(in)    :: EK(4)
    integer  :: i, O1(3), O2(3)
    real(DP) :: PA(3), PB(3), LEDGE, THR
    call EDGE_ENDPTS(EK(4), O1, O2)
    LEDGE = 1.0_DP
    if (associated(SFI_MESH)) then
      PA = (/ SFI_MESH%X(EK(1)+O1(1)), SFI_MESH%Y(EK(2)+O1(2)), SFI_MESH%Z(EK(3)+O1(3)) /)
      PB = (/ SFI_MESH%X(EK(1)+O2(1)), SFI_MESH%Y(EK(2)+O2(2)), SFI_MESH%Z(EK(3)+O2(3)) /)
      LEDGE = sqrt(sum((PB-PA)**2))
    end if
    if (SFI_THICK >= 0.0_DP .and. LEDGE > 0.0_DP) then
      THR = SFI_THICK / LEDGE
    else
      THR = 5.0e-3_DP
    end if
    do while (W%N >= 2)
      if (int(W%LN(1))==int(LNVAC) .and. (W%TB(1)-W%TA(1)) < THR .and. &
          int(W%LN(2)) == int(ST%NDLAY(EK(1)+O1(1),EK(2)+O1(2),EK(3)+O1(3)))) then
        W%TA(2) = W%TA(1)
        do i = 1, W%N-1
          W%TA(i)=W%TA(i+1); W%TB(i)=W%TB(i+1); W%LN(i)=W%LN(i+1)
        end do
        W%N = W%N - 1
      else; exit; end if
    end do
    do while (W%N >= 2)
      if (int(W%LN(W%N))==int(LNVAC) .and. (W%TB(W%N)-W%TA(W%N)) < THR .and. &
          int(W%LN(W%N-1)) == int(ST%NDLAY(EK(1)+O2(1),EK(2)+O2(2),EK(3)+O2(3)))) then
        W%TB(W%N-1) = W%TB(W%N)
        W%N = W%N - 1
      else; exit; end if
    end do
  end subroutine SNP_TINY_ENDS

  !-- Fills a flat layer from BASEH to BASEH + THK and returns its layer number.
  subroutine FILL_FLAT_LAYER(ST, MGEO, EPS, BASEH, THICK, MATID, IPORD, NEWLN, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    type(Epsset),     intent(in)    :: EPS
    real(DP),         intent(in)    :: BASEH, THICK
    integer,          intent(in)    :: MATID, IPORD
    integer,          intent(out)   :: NEWLN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: NX, NY, NZ, K, I, J, L, EK(4)
    real(DP) :: ZTOP, LEPS, REPS, Z
    IST = 0; MSG = ' '
    NX=MGEO%NX; NY=MGEO%NY; NZ=MGEO%NZ
    LEPS=EPS%EPSL; REPS=EPS%REPS

    ZTOP = BASEH + THICK
    do K = 1, NZ+1
      if (abs(ZTOP - MGEO%Z(K)) < LEPS) then
        ZTOP = MGEO%Z(K) + REPS; exit
      end if
    end do
    if (ZTOP <= BASEH) then
      IST = 10; MSG = 'fill_flat_layer: z_top <= base_height'; return
    end if

    !-- 3. add_layer
    NEWLN = ADD_LAYER(ST, IPORD, MATID)

    do K = 1, NZ+2
      Z = MGEO%Z(K)
      if (Z > ZTOP) exit
      if (Z < BASEH) cycle
      do J = 1, NY+2
        do I = 1, NX+2
          if (ST%NDLAY(I,J,K) == int(LNVAC,2)) ST%NDLAY(I,J,K) = int(NEWLN,2)
        end do
      end do
    end do

    do K = 1, NZ+1
      do J = 1, NY+1
        do I = 1, NX+1
          do L = 1, 7
            if (.not. EDGE_REAL(L, I, J, K, NX, NY, NZ)) cycle
            EK = (/I, J, K, L/)
            call FILL_FLAT_UPDATE_ONE_EDGE(ST, EK, NEWLN, BASEH, ZTOP, MGEO, LEPS, IST, MSG)
            if (IST /= 0) return
          end do
        end do
      end do
    end do

    ST%IZV = COMPUTE_IZV(ST, MGEO)
  end subroutine FILL_FLAT_LAYER

  !-- Flat filling on one cell edge.
  subroutine FILL_FLAT_UPDATE_ONE_EDGE(ST, EK, NEWLN, BASEH, ZTOP, MGEO, LEPS, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    integer,          intent(in)    :: EK(4), NEWLN
    real(DP),         intent(in)    :: BASEH, ZTOP, LEPS
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: O1(3), O2(3), SK(3), EKN(3), LNS, LNE, K
    real(DP) :: ZS, ZE, ZC, TLO, THI, TB_, TT, BHI, ILO, IHI, ALO
    type(Ivl) :: CUR, NEWV
    IST = 0; MSG = ' '

    call EDGE_ENDPTS(EK(4), O1, O2)
    SK  = (/EK(1)+O1(1), EK(2)+O1(2), EK(3)+O1(3)/)
    EKN = (/EK(1)+O2(1), EK(2)+O2(2), EK(3)+O2(3)/)
    ZS = MGEO%Z(SK(3)); ZE = MGEO%Z(EKN(3))
    LNS = int(ST%NDLAY(SK(1),SK(2),SK(3)))
    LNE = int(ST%NDLAY(EKN(1),EKN(2),EKN(3)))

    call EXISTING_INTERVALS(ST, EK, LNS, LNE, CUR, IST, MSG); if (IST/=0) return

    if (abs(ZE - ZS) < LEPS) then
      ZC = (ZS + ZE) * 0.5_DP
      if (BASEH <= ZC .and. ZC <= ZTOP) then
        TLO = 0.0_DP; THI = 1.0_DP
      else
        call STORE_AS_SEG(ST, EK, CUR, IST, MSG); return
      end if
    else
      TB_ = (BASEH - ZS) / (ZE - ZS)
      TT  = (ZTOP  - ZS) / (ZE - ZS)
      TLO = max(0.0_DP, min(TB_, TT))
      THI = min(1.0_DP, max(TB_, TT))
      if (THI <= TLO) then
        call STORE_AS_SEG(ST, EK, CUR, IST, MSG); return
      end if
    end if

    NEWV%N = 0
    do K = 1, CUR%N
      if (CUR%LN(K) /= int(LNVAC)) then
        call IV_APPEND(NEWV, CUR%TA(K), CUR%TB(K), CUR%LN(K)); cycle
      end if
      BHI = min(CUR%TB(K), TLO)
      ILO = max(CUR%TA(K), TLO)
      IHI = min(CUR%TB(K), THI)
      ALO = max(CUR%TA(K), THI)
      if (CUR%TA(K) < BHI) call IV_APPEND(NEWV, CUR%TA(K), BHI, int(LNVAC))
      if (ILO < IHI)       call IV_APPEND(NEWV, ILO, IHI, NEWLN)
      if (ALO < CUR%TB(K)) call IV_APPEND(NEWV, ALO, CUR%TB(K), int(LNVAC))
    end do

    call MERGE_ADJ(NEWV)
    call STORE_AS_SEG(ST, EK, NEWV, IST, MSG)
  end subroutine FILL_FLAT_UPDATE_ONE_EDGE

  subroutine IV_APPEND(IV, TA, TB, LN)
    type(Ivl), intent(inout) :: IV
    real(DP),  intent(in)    :: TA, TB
    integer,   intent(in)    :: LN
    IV%N = IV%N + 1
    IV%TA(IV%N)=TA; IV%TB(IV%N)=TB; IV%LN(IV%N)=LN
  end subroutine IV_APPEND

end module Sim_common
