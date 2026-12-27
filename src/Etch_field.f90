!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Etch_field
  !-- Arrival-time field of etching, deposition and epitaxy (Eikonal equation).
  !   The unknowns are the values at the nodes and at the points Q on the cell edges.
  !   Solvers: isotropic (EFIELD_SOLVE), directional (EFIELD_SOLVE_ANI), mixed (EFIELD_SOLVE_MIX),
  !   and the geometric shortest-path method (EFIELD_GEO_DEPO, EFIELD_GEO_ETCH).
  !   Classification of the moving points of directional etching (MPC_*).
  use Kinds
  use Pre_topo, only: IN_RANGE3, CELL_VERT, RIDGE_EDGE, RIDGE_NODES
  use Td5_cell,   only: Celldata, CONVERT_EDGE_TO_RIDGE
  use Td5_bridge, only: BUILD_CELL_DATA_FOR_TETRA
  use Td5_tiles,  only: TETRA_DIVISION
  use Td6_core,   only: G6_KEEPVAC, G6_MODE, G6_REC_IN, G6_FAIL, G6_FIELD_ON, TD6_PUSH, TD6_POP, &
                        G6_ADD_CHK, G6_ADD_OVL, G6_ADD_OK, G6_ADD_NG
  use Const_topo,  only: LNVAC
  use Pre_types,   only: Simstat, Meshgeo
  use Fluct_field, only: FLUCT_FACTOR
  implicit none
  private
  public :: Efield, EFIELD_BUILD, EFIELD_SET_RATE, EFIELD_SOLVE, EFIELD_T_AT, EFIELD_FREE
  public :: EFIELD_SOLVE_ANI, EFIELD_NDIDX
  public :: EFIELD_SOLVE_MIX
  public :: IN_TGT
  public :: MPC_LOOK_UP, MPC_TMAP, MPC_CLASSIFY, MPC_RELEASE_WAIT
  public :: MPC_CLASSIFY_LIST, MPC_DEST
  public :: EFIELD_BUILD_DEPO, EFIELD_CP_DEPO
  logical, save, public :: GEO_ON = .false.
  logical, save, public :: CP_FORCE = .false.
  logical, allocatable, save :: GEO_FIXN(:), GEO_FIXQ(:,:,:,:,:)
  real(DP), allocatable, save :: GWX(:,:,:), GWN(:,:)
  integer, save, public :: GEO_NW = 0, GEO_GN = 0, GEO_GQ = 0, GEO_MN = 0, GEO_MQ = 0, GEO_EXC = 0, GEO_SHORT = 0
  integer, save, public :: GEO_LOWN = 0, GEO_LOWQ = 0, GEO_BLK(3,2) = 0
  integer, save :: GEO_KIND = 1
  real(DP), save, public :: GEO_MINN = 0.0_DP, GEO_MINQ = 0.0_DP, GEO_MAXN = 0.0_DP, GEO_MAXQ = 0.0_DP
  public :: EFIELD_GEO_DEPO, EFIELD_GEO_ETCH
  integer, save, public :: GEO_USED = 0
  real(DP), save :: GEO_FR = 1.0_DP
  integer, save, public :: CP_NCONF = 0, CP_CONFSKIP = 0
  integer, save, public :: CP_NTRI = 0, CP_NSW = 0, CP_NUNREACH = 0, CP_NORPH = 0

  integer, parameter :: NNB = 14, NTRI = 36
  integer, save :: NBR14(3,NNB), EMAP(5,NNB), TRI36(2,NTRI)
  data NBR14 / -1,0,0, -1,0,1, -1,1,-1, -1,1,0, 0,-1,0, 0,-1,1, 0,0,-1, &
               0,0,1, 0,1,-1, 0,1,0, 1,-1,0, 1,-1,1, 1,0,-1, 1,0,0 /
  data EMAP  / -1,0,0,1,1, -1,0,0,6,1, -1,0,-1,7,1, -1,0,0,4,1, 0,-1,0,2,1, &
               0,-1,0,5,0, 0,0,-1,3,1, 0,0,0,3,0, 0,0,-1,5,1, 0,0,0,2,0, &
               0,-1,0,4,0, 0,-1,0,7,0, 0,0,-1,6,0, 0,0,0,1,0 /
  data TRI36 / 1,2, 1,3, 1,4, 1,5, 1,6, 1,7, 2,4, 3,7, 4,8, 5,6, 5,7, &
               5,11, 6,11, 7,9, 7,11, 7,13, 8,10, 8,14, 9,13, 9,14, 10,14, &
               2,6, 2,8, 3,4, 3,9, 4,9, 4,10, 6,8, 6,12, 8,12, &
               9,10, 11,12, 11,13, 11,14, 12,14, 13,14 /

  integer, parameter :: NTET = 24
  integer, save :: TET24(3,NTET) = 0, TETM(3,NTET) = 0, NTETB = -1
  integer, save :: EF_TET_ON = -1
  integer, save :: EF_QTET_ON = -1
  real(DP), parameter :: EF_DTOL = 1.0d-5
  real(DP), save, public :: EF_CEPS = 1.0d-4
  integer, save, public :: EF_ST_NPRT = 0, EF_ST_TOTF = 0, EF_ST_TOTSKIP = 0
  integer, save, public :: EF_ST_LASTC = 0, EF_ST_LASTF = 0, EF_ST_LASTN = 0, EF_ST_LASTSKIP = 0

  integer,  parameter, public :: MAXQ_EF = 3
  real(DP), parameter, public :: BIGD_EF = 1.0d30

  logical, save :: EF_DEPO_MODE = .false.
  integer,  parameter :: CP_MAXNB = 8
  real(DP), allocatable, save :: CPX(:,:,:)
  integer,  allocatable, save :: CPNB(:,:), CPNN(:), CPN(:), CPQ(:,:,:,:,:)
  integer,  allocatable, save :: CP_TG(:,:)

  type Efield
    integer :: NXP = 0, NYP = 0, NZP = 0
    integer :: NNODE = 0
    real(DP), allocatable :: PHIN(:)
    logical,  allocatable :: DEFN(:)
    logical,  allocatable :: SEEDN(:)
    real(DP), allocatable :: PHIQ(:,:,:,:,:)
    logical,  allocatable :: DEFQ(:,:,:,:,:)
    logical,  allocatable :: SEEDQ(:,:,:,:,:)
    real(DP), allocatable :: TPQ (:,:,:,:,:)
    integer(1), allocatable :: MPSQ(:,:,:,:,:)
    real(DP), allocatable :: RLN(:)           ! (1:NLN)
    integer :: NUNK_N = 0, NUNK_Q = 0
    integer :: NSEED_N = 0, NSEED_Q = 0       ! BC
    integer :: NQPT = 0
    integer :: NQMAX_EDGE = 0
    integer :: NMP_MOVE = 0, NMP_FROZ = 0, NMP_WAIT = 0
    integer :: NMPL(7,0:2) = 0
    integer :: NTG = 0
    integer,  allocatable :: TGL(:)
    integer :: NST = 0, NQG = 0
    integer,  allocatable :: STV(:,:), STL(:), QGI(:,:), QGMAP(:,:,:,:,:)
    real(DP), allocatable :: STX(:,:,:)
    logical,  allocatable :: QTET(:,:,:,:,:)
    integer :: NSTC = 0, NSTF = 0, NSTSKIP = 0
    logical :: STREADY = .false.
  end type Efield

contains

  !-- One-dimensional index of a node.
  pure integer function EFIELD_NDIDX(EF, i, j, k) result(nd)
    type(Efield), intent(in) :: EF
    integer,      intent(in) :: i, j, k
    nd = i + (j-1)*EF%NXP + (k-1)*EF%NXP*EF%NYP
  end function EFIELD_NDIDX

  !-- Builds the domain of the field for the target layers TGTS(1:NTGT).
  subroutine EFIELD_BUILD(EF, ST, MGEO, TGTS, NTGT, IST, MSG, VLAM)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: NTGT, TGTS(NTGT)
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    real(DP), intent(in), optional  :: VLAM
    integer  :: i, j, k, L, q, nd, nq
    integer  :: LNI(MAXQ_EF+1)
    real(DP) :: TQV(MAXQ_EF)
    logical  :: hasT, isV
    real(DP) :: VL, LE, ta, tb
    logical  :: thinv
    IST = 0; MSG = ' '
    VL = 0.0_DP; if (present(VLAM)) VL = VLAM

    call EFIELD_FREE(EF)
    EF%NTG = NTGT; allocate(EF%TGL(max(NTGT,1))); EF%TGL = 0; EF%TGL(1:NTGT) = TGTS(1:NTGT)
    EF%NXP = MGEO%NX + 1
    EF%NYP = MGEO%NY + 1
    EF%NZP = MGEO%NZ + 1
    EF%NNODE = EF%NXP * EF%NYP * EF%NZP

    allocate(EF%PHIN (EF%NNODE))
    allocate(EF%DEFN (EF%NNODE))
    allocate(EF%SEEDN(EF%NNODE))
    allocate(EF%PHIQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%DEFQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%SEEDQ(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%TPQ  (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%MPSQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))

    EF%PHIN = BIGD_EF; EF%DEFN = .false.; EF%SEEDN = .false.
    EF%PHIQ = BIGD_EF; EF%DEFQ = .false.; EF%SEEDQ = .false.
    EF%TPQ  = -1.0_DP
    EF%MPSQ = 0_1
    EF%NUNK_N=0; EF%NUNK_Q=0; EF%NSEED_N=0; EF%NSEED_Q=0
    EF%NQPT=0;   EF%NQMAX_EDGE=0

    do k = 1, EF%NZP
      do j = 1, EF%NYP
        do i = 1, EF%NXP
          nd = EFIELD_NDIDX(EF, i, j, k)
          if (IN_TGT(int(ST%NDLAY(i,j,k)), TGTS, NTGT)) then
            EF%DEFN(nd) = .true.; EF%NUNK_N = EF%NUNK_N + 1
          end if
        end do
      end do
    end do

    do L = 1, 7
      do k = 1, EF%NZP
        do j = 1, EF%NYP
          do i = 1, EF%NXP
            call EF_EXPAND_EDGE(ST, i,j,k,L, nq, TQV, LNI)
            if (nq == 0) cycle
            EF%NQPT = EF%NQPT + nq
            if (nq > EF%NQMAX_EDGE) EF%NQMAX_EDGE = nq
            LE = EF_EDGE_LEN(MGEO, i, j, k, L)
            do q = 1, nq
              EF%TPQ(i,j,k,L,q) = TQV(q)
              hasT = IN_TGT(LNI(q), TGTS, NTGT) .or. IN_TGT(LNI(q+1), TGTS, NTGT)
              isV  = (LNI(q) == int(LNVAC)) .or. (LNI(q+1) == int(LNVAC))
              thinv = .false.
              if (isV .and. VL > 0.0_DP .and. LE > 0.0_DP) then
                block
                  integer :: ai,aj,ak, bi,bj,bk
                  logical :: closed
                  call EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
                  if (LNI(q) == int(LNVAC)) then
                    if (q > 1) then
                      ta = TQV(q-1); closed = .true.
                    else
                      ta = 0.0_DP
                      closed = (ai>=1 .and. ai<=EF%NXP .and. aj>=1 .and. aj<=EF%NYP &
                                .and. ak>=1 .and. ak<=EF%NZP)
                      if (closed) closed = (int(ST%NDLAY(ai,aj,ak)) /= int(LNVAC))
                    end if
                    tb = TQV(q)
                    if (closed .and. (tb - ta)*LE < VL) thinv = .true.
                  end if
                  if (LNI(q+1) == int(LNVAC)) then
                    ta = TQV(q)
                    if (q < nq) then
                      tb = TQV(q+1); closed = .true.
                    else
                      tb = 1.0_DP
                      closed = (bi>=1 .and. bi<=EF%NXP .and. bj>=1 .and. bj<=EF%NYP &
                                .and. bk>=1 .and. bk<=EF%NZP)
                      if (closed) closed = (int(ST%NDLAY(bi,bj,bk)) /= int(LNVAC))
                    end if
                    if (closed .and. (tb - ta)*LE < VL) thinv = .true.
                  end if
                end block
              end if
              if (hasT) then
                EF%DEFQ(i,j,k,L,q) = .true.; EF%NUNK_Q = EF%NUNK_Q + 1
                if (isV) then
                  EF%SEEDQ(i,j,k,L,q) = .true.        ! target <-> vacant = etch front
                  EF%NSEED_Q = EF%NSEED_Q + 1
                end if
              end if
            end do
          end do
        end do
      end do
    end do

  end subroutine EFIELD_BUILD

  !-----------------------------------------------------------------------
  !-- True if the layer LN is one of the target layers.
  pure logical function IN_TGT(LN, TGTS, NTGT) result(t)
    integer, intent(in) :: LN, NTGT, TGTS(NTGT)
    integer :: g
    t = .false.
    do g = 1, NTGT
      if (LN == TGTS(g)) then; t = .true.; return; end if
    end do
  end function IN_TGT

  !-- Field of directional etching.
  subroutine EFIELD_SOLVE_ANI(EF, ST, MGEO, IST, MSG, TGTS, NTGT, CHKT)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer, optional, intent(in)   :: NTGT, TGTS(*), CHKT
    integer  :: i, j, k, kk, L, q, nd, nq, k0
    integer  :: LNI(MAXQ_EF+1)
    real(DP) :: TQV(MAXQ_EF), zQ, tQ, zP
    real(DP) :: TA_, TB_, zA, zB, tacc, rr
    integer  :: ai,aj,ak, bi,bj,bk, lnn
    logical  :: found, blocked
    real(DP), allocatable :: TW(:)
    logical,  allocatable :: HASQ(:,:)
    IST = 0; MSG = ' '

    EF%PHIN = BIGD_EF

    allocate(HASQ(EF%NXP, EF%NYP)); HASQ = .false.
    do j = 1, EF%NYP
      do i = 1, EF%NXP
        do k = EF%NZP-1, 1, -1
          call EF_EXPAND_EDGE(ST, i, j, k, 3, nq, TQV, LNI)
          if (nq == 0) cycle
          found = .false.; zQ = 0.0_DP
          do q = nq, 1, -1
            if (EF%SEEDQ(i,j,k,3,q)) then
              tQ = TQV(q)
              zQ = MGEO%Z(k) + tQ*(MGEO%Z(k+1) - MGEO%Z(k))
              found = .true.; exit
            end if
          end do
          if (.not. found) cycle
          HASQ(i,j) = .true.
          k0 = k
          tacc = EF_EDGE_TIME(EF, ST, MGEO, i, j, k0, 0.0_DP, tQ)
          do kk = k0, 1, -1
            nd = EFIELD_NDIDX(EF, i, j, kk)
            if (.not. EF%DEFN(nd)) exit
            if (EF%PHIN(nd) < BIGD_EF) exit
            EF%PHIN(nd) = tacc
            if (kk > 1) tacc = tacc + EF_EDGE_TIME(EF, ST, MGEO, i, j, kk-1, 0.0_DP, 1.0_DP)
          end do
        end do
      end do
    end do

    allocate(TW(EF%NNODE)); TW = EF%PHIN
    do k = 1, EF%NZP
      do j = 1, EF%NYP
        do i = 2, EF%NXP-1
          if (.not. HASQ(i,j)) cycle
          nd = EFIELD_NDIDX(EF, i, j, k)
          if (EF%PHIN(nd) < BIGD_EF) cycle
          call EF_LATERAL_PICK(EF, EFIELD_NDIDX(EF,i-1,j,k), &
                                   EFIELD_NDIDX(EF,i+1,j,k), TW(nd))
        end do
      end do
    end do
    do k = 1, EF%NZP
      do i = 1, EF%NXP
        do j = 2, EF%NYP-1
          if (.not. HASQ(i,j)) cycle
          nd = EFIELD_NDIDX(EF, i, j, k)
          if (EF%PHIN(nd) < BIGD_EF) cycle
          call EF_LATERAL_PICK(EF, EFIELD_NDIDX(EF,i,j-1,k), &
                                   EFIELD_NDIDX(EF,i,j+1,k), TW(nd))
        end do
      end do
    end do
    EF%PHIN = TW
    deallocate(TW, HASQ)

    do j = 1, EF%NYP
      do i = 1, EF%NXP
        blocked = .false.
        do k = EF%NZP, 1, -1
          nd = EFIELD_NDIDX(EF, i, j, k)
          if (.not. blocked) then
            if (int(ST%NDLAY(i,j,k)) /= int(LNVAC) .and. .not. EF%DEFN(nd)) blocked = .true.
          end if
          if (blocked) EF%PHIN(nd) = BIGD_EF
        end do
      end do
    end do

    EF%PHIQ = BIGD_EF
    do L = 1, 7
      do k = 1, EF%NZP
        do j = 1, EF%NYP
          do i = 1, EF%NXP
            call EF_EXPAND_EDGE(ST, i, j, k, L, nq, TQV, LNI)
            if (nq == 0) cycle
            call EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
            if (.not. IN_RANGE3(ai,aj,ak, EF%NXP,EF%NYP,EF%NZP)) cycle
            if (.not. IN_RANGE3(bi,bj,bk, EF%NXP,EF%NYP,EF%NZP)) cycle
            TA_ = EF%PHIN(EFIELD_NDIDX(EF, ai,aj,ak))
            TB_ = EF%PHIN(EFIELD_NDIDX(EF, bi,bj,bk))
            zA  = MGEO%Z(ak); zB = MGEO%Z(bk)
            do q = 1, nq
              if (EF%SEEDQ(i,j,k,L,q)) then
                EF%PHIQ(i,j,k,L,q) = 0.0_DP          ! BC
                cycle
              end if
              if (.not. EF%DEFQ(i,j,k,L,q)) cycle
              tQ = TQV(q)
              zQ = zA + tQ*(zB - zA)
              EF%PHIQ(i,j,k,L,q) = BIGD_EF
              if (int(ST%NDLAY(ai,aj,ak)) == int(LNVAC)) TA_ = 0.0_DP
              if (int(ST%NDLAY(bi,bj,bk)) == int(LNVAC)) TB_ = 0.0_DP
              if (TA_ < BIGD_EF) then
                lnn = LNI(q);   if (lnn < 0) lnn = int(ST%NDLAY(ai,aj,ak))
                rr  = max(EF_RATE(EF, lnn, MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
                EF%PHIQ(i,j,k,L,q) = max(0.0_DP, TA_ + (zA - zQ) / rr)
              end if
              if (TB_ < BIGD_EF) then
                lnn = LNI(q+1); if (lnn < 0) lnn = int(ST%NDLAY(bi,bj,bk))
                rr  = max(EF_RATE(EF, lnn, MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
                EF%PHIQ(i,j,k,L,q) = min(EF%PHIQ(i,j,k,L,q), max(0.0_DP, TB_ + (zB - zQ) / rr))
              end if
            end do
          end do
        end do
      end do
    end do

    if (present(TGTS) .and. present(NTGT) .and. present(CHKT)) then
      call MPC_CLASSIFY(EF, ST, MGEO, TGTS(1:NTGT), NTGT, CHKT)
    end if
  end subroutine EFIELD_SOLVE_ANI

  subroutine MPC_CLASSIFY(EF, ST, MGEO, TGTS, NTGT, CHKT)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: NTGT, TGTS(NTGT), CHKT
    integer :: i, j, k, L, q, ms
    character(len=256) :: ev
    EF%MPSQ = 0_1
    EF%NMP_MOVE = 0; EF%NMP_FROZ = 0; EF%NMP_WAIT = 0
    EF%NMPL = 0
    do L = 1, 7
      do k = 1, EF%NZP
        do j = 1, EF%NYP
          do i = 1, EF%NXP
            do q = 1, MAXQ_EF
              if (.not. EF%SEEDQ(i,j,k,L,q)) cycle
              ms = MPC_LOOK_UP(ST, MGEO, EF%NXP, EF%NYP, EF%NZP, &
                               i, j, k, L, EF%TPQ(i,j,k,L,q), q, TGTS, NTGT, CHKT)
              EF%MPSQ(i,j,k,L,q) = int(ms,1)
              EF%NMPL(L,ms) = EF%NMPL(L,ms) + 1
              select case (ms)
              case (0); EF%NMP_MOVE = EF%NMP_MOVE + 1
              case (1); EF%NMP_FROZ = EF%NMP_FROZ + 1
              case (2); EF%NMP_WAIT = EF%NMP_WAIT + 1
              end select
            end do
          end do
        end do
      end do
    end do
  end subroutine MPC_CLASSIFY

  subroutine EF_LATERAL_PICK(EF, nd0, nd2, TOUT)
    type(Efield), intent(in)    :: EF
    integer,      intent(in)    :: nd0, nd2
    real(DP),     intent(inout) :: TOUT
    real(DP) :: v0, v2, v
    v0 = EF%PHIN(nd0); v2 = EF%PHIN(nd2)
    v  = BIGD_EF
    if (v0 >= BIGD_EF .and. v2 <  BIGD_EF) v = v2
    if (v2 >= BIGD_EF .and. v0 <  BIGD_EF) v = v0
    if (v >= BIGD_EF) return
    if (v < TOUT) TOUT = v
  end subroutine EF_LATERAL_PICK

  !-- Value of the field at the position t on a cell edge.
  subroutine EFIELD_T_AT(EF, i, j, k, L, t, TV, OK)
    type(Efield), intent(in)  :: EF
    integer,      intent(in)  :: i, j, k, L
    real(DP),     intent(in)  :: t
    real(DP),     intent(out) :: TV
    logical,      intent(out) :: OK
    integer  :: q, O1(3), O2(3), ai,aj,ak, bi,bj,bk
    real(DP) :: tL, tR, TL_, TR_, tq, w
    TV = BIGD_EF; OK = .false.
    call EF_ENDPT_OFF(L, O1, O2)
    ai=i+O1(1); aj=j+O1(2); ak=k+O1(3)
    bi=i+O2(1); bj=j+O2(2); bk=k+O2(3)
    if (.not. IN_RANGE3(ai,aj,ak, EF%NXP,EF%NYP,EF%NZP)) return
    if (.not. IN_RANGE3(bi,bj,bk, EF%NXP,EF%NYP,EF%NZP)) return
    tL = 0.0_DP; TL_ = EF%PHIN(EFIELD_NDIDX(EF, ai,aj,ak))
    tR = 1.0_DP; TR_ = EF%PHIN(EFIELD_NDIDX(EF, bi,bj,bk))
    do q = 1, MAXQ_EF
      tq = EF%TPQ(i,j,k,L,q)
      if (tq < 0.0_DP) cycle
      if (tq <= t .and. tq >= tL) then; tL = tq; TL_ = EF%PHIQ(i,j,k,L,q); end if
      if (tq >= t .and. tq <= tR) then; tR = tq; TR_ = EF%PHIQ(i,j,k,L,q); end if
    end do
    if (TL_ >= BIGD_EF .or. TR_ >= BIGD_EF) return
    if (tR - tL <= 0.0_DP) then
      TV = min(TL_, TR_); OK = .true.; return
    end if
    w = (t - tL)/(tR - tL)
    if (w < 0.0_DP) w = 0.0_DP
    if (w > 1.0_DP) w = 1.0_DP
    TV = TL_ + w*(TR_ - TL_)
    OK = .true.
  end subroutine EFIELD_T_AT

  pure subroutine EF_EXPAND_EDGE(ST, i, j, k, L, NQOUT, TQ, LNI)
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: i, j, k, L
    integer,       intent(out) :: NQOUT, LNI(MAXQ_EF+1)
    real(DP),      intent(out) :: TQ(MAXQ_EF)
    integer :: n
    NQOUT = 0; TQ = -1.0_DP; LNI = -1
    associate (S => ST%SEG(i,j,k,L))
      LNI(1) = int(S%LNA)
      if (S%T0 < -0.5_DP .and. S%T1 < -0.5_DP .and. S%T2 < -0.5_DP) return
      n = 1
      if (S%T0 > -0.5_DP) then
        TQ(n) = min(1.0_DP, max(0.0_DP, S%T0)); LNI(n+1) = int(S%LNB); n = n + 1
      end if
      if (S%T1 > -0.5_DP) then
        TQ(n) = min(1.0_DP, max(0.0_DP, S%T1)); LNI(n+1) = int(S%LNC); n = n + 1
      end if
      if (S%T2 > -0.5_DP) then
        TQ(n) = min(1.0_DP, max(0.0_DP, S%T2)); LNI(n+1) = int(S%LND); n = n + 1
      end if
      NQOUT = n - 1
    end associate
  end subroutine EF_EXPAND_EDGE

  pure real(DP) function EF_EDGE_TIME(EF, ST, MGEO, i, j, k, TLO, THI) result(TT)
    type(Efield),  intent(in) :: EF
    type(Simstat), intent(in) :: ST
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: i, j, k
    real(DP),      intent(in) :: TLO, THI
    integer  :: nq, LNI(MAXQ_EF+1), m, ln
    real(DP) :: TQ(MAXQ_EF), dz, a, b, lo, hi, r
    TT = 0.0_DP
    if (k < 1 .or. k >= MGEO%NZ+1) return
    dz = MGEO%Z(k+1) - MGEO%Z(k)
    call EF_EXPAND_EDGE(ST, i, j, k, 3, nq, TQ, LNI)
    do m = 1, nq+1
      a = 0.0_DP; if (m > 1) a = TQ(m-1)
      b = 1.0_DP; if (m <= nq) b = TQ(m)
      lo = max(a, TLO); hi = min(b, THI)
      if (hi <= lo) cycle
      ln = LNI(m); if (ln < 0) ln = int(ST%NDLAY(i,j,k))
      r = max(EF_RATE(EF, ln, MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
      TT = TT + (hi - lo) * dz / r
    end do
  end function EF_EDGE_TIME

  pure subroutine EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
    integer,      intent(in)  :: i,j,k,L
    integer,      intent(out) :: ai,aj,ak, bi,bj,bk
    integer :: O1(3), O2(3)
    call EF_ENDPT_OFF(L, O1, O2)
    ai=i+O1(1); aj=j+O1(2); ak=k+O1(3)
    bi=i+O2(1); bj=j+O2(2); bk=k+O2(3)
  end subroutine EF_EDGE_NODES

  pure subroutine EF_ENDPT_OFF(L, O1, O2)
    integer, intent(in)  :: L
    integer, intent(out) :: O1(3), O2(3)
    select case (L)
    case (1); O1=(/0,0,0/); O2=(/1,0,0/)
    case (2); O1=(/0,0,0/); O2=(/0,1,0/)
    case (3); O1=(/0,0,0/); O2=(/0,0,1/)
    case (4); O1=(/0,1,0/); O2=(/1,0,0/)
    case (5); O1=(/0,1,0/); O2=(/0,0,1/)
    case (6); O1=(/0,0,1/); O2=(/1,0,0/)
    case default; O1=(/0,1,0/); O2=(/1,0,1/)
    end select
  end subroutine EF_ENDPT_OFF

  pure real(DP) function EF_EDGE_LEN(MGEO, i,j,k,L) result(LE)
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: i,j,k,L
    integer  :: O1(3), O2(3)
    real(DP) :: A(3), B(3)
    call EF_ENDPT_OFF(L, O1, O2)
    A = (/ MGEO%X(i+O1(1)), MGEO%Y(j+O1(2)), MGEO%Z(k+O1(3)) /)
    B = (/ MGEO%X(i+O2(1)), MGEO%Y(j+O2(2)), MGEO%Z(k+O2(3)) /)
    LE = sqrt((B(1)-A(1))**2 + (B(2)-A(2))**2 + (B(3)-A(3))**2)
  end function EF_EDGE_LEN

  pure subroutine EF_AXIS_DIRS(MGEO, i, j, k, O, D, OKD)
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: i, j, k, O(3)
    real(DP),      intent(out) :: D(3,3)
    logical,       intent(out) :: OKD(3)
    real(DP) :: P(3), Qp(3)
    integer  :: ii, jj, kk
    D = 0.0_DP; OKD = .false.
    ii = i + O(1); jj = j + O(2); kk = k + O(3)
    P = (/ MGEO%X(ii), MGEO%Y(jj), MGEO%Z(kk) /)
    if (O(1) == 0) then; Qp = (/ MGEO%X(ii+1), MGEO%Y(jj), MGEO%Z(kk) /)
    else;                Qp = (/ MGEO%X(ii-1), MGEO%Y(jj), MGEO%Z(kk) /); end if
    D(:,1) = Qp - P; OKD(1) = (dot_product(D(:,1),D(:,1)) > 0.0_DP)
    if (O(2) == 0) then; Qp = (/ MGEO%X(ii), MGEO%Y(jj+1), MGEO%Z(kk) /)
    else;                Qp = (/ MGEO%X(ii), MGEO%Y(jj-1), MGEO%Z(kk) /); end if
    D(:,2) = Qp - P; OKD(2) = (dot_product(D(:,2),D(:,2)) > 0.0_DP)
    if (O(3) == 0) then; Qp = (/ MGEO%X(ii), MGEO%Y(jj), MGEO%Z(kk+1) /)
    else;                Qp = (/ MGEO%X(ii), MGEO%Y(jj), MGEO%Z(kk-1) /); end if
    D(:,3) = Qp - P; OKD(3) = (dot_product(D(:,3),D(:,3)) > 0.0_DP)
  end subroutine EF_AXIS_DIRS

  pure subroutine EF_COS_LIST(MGEO, i, j, k, L, ISIDE, NC, CS)
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: i, j, k, L, ISIDE
    integer,       intent(out) :: NC
    real(DP),      intent(out) :: CS(2)
    integer  :: O1(3), O2(3), O(3), AX(2), na, m, a
    real(DP) :: D(3,3), R(3), rn, dn
    logical  :: OKD(3)
    NC = 0; CS = 1.0_DP
    if (L >= 1 .and. L <= 3) then
      NC = 1; CS(1) = 1.0_DP; return
    end if
    call EF_ENDPT_OFF(L, O1, O2)
    if (ISIDE == 1) then; O = O1; else; O = O2; end if
    R = (/ MGEO%X(i+O2(1)) - MGEO%X(i+O1(1)), &
           MGEO%Y(j+O2(2)) - MGEO%Y(j+O1(2)), &
           MGEO%Z(k+O2(3)) - MGEO%Z(k+O1(3)) /)
    rn = sqrt(dot_product(R,R))
    if (rn <= 0.0_DP) then; NC = 1; CS(1) = 1.0_DP; return; end if
    call EF_AXIS_DIRS(MGEO, i, j, k, O, D, OKD)
    select case (L)
    case (4); AX(1)=1; AX(2)=2; na=2
    case (5); AX(1)=2; AX(2)=3; na=2
    case (6); AX(1)=3; AX(2)=1; na=2
    case (7)
      if      (OKD(3)) then; AX(1)=3; na=1
      else if (OKD(2)) then; AX(1)=2; na=1
      else if (OKD(1)) then; AX(1)=1; na=1
      else; NC = 1; CS(1) = 1.0_DP; return
      end if
    case default; NC = 1; CS(1) = 1.0_DP; return
    end select
    do m = 1, na
      a = AX(m)
      if (.not. OKD(a)) cycle
      dn = sqrt(dot_product(D(:,a),D(:,a)))
      if (dn <= 0.0_DP) cycle
      NC = NC + 1
      CS(NC) = abs(dot_product(R, D(:,a))) / (rn*dn)
    end do
    if (NC == 0) then; NC = 1; CS(1) = 1.0_DP; end if
  end subroutine EF_COS_LIST

  subroutine EF_Q_CAND(EF, ST, MGEO, i,j,k,L,q, LE, cand)
    type(Efield),  intent(in)    :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: i,j,k,L,q
    real(DP),      intent(in)    :: LE
    real(DP),      intent(inout) :: cand
    integer  :: ai,aj,ak, bi,bj,bk, nqe, LNI(MAXQ_EF+1), nc, m
    real(DP) :: TQE(MAXQ_EF), tq, tprev, tnext, d, Tn, Fr, CS(2)
    call EF_EXPAND_EDGE(ST, i,j,k,L, nqe, TQE, LNI)
    if (nqe <= 0 .or. q < 1 .or. q > nqe) return
    call EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
    tq = TQE(q)
    if (q == 1) then
      tprev = 0.0_DP
      Tn    = EF%PHIN(EFIELD_NDIDX(EF,ai,aj,ak))
    else
      tprev = TQE(q-1)
      Tn    = EF%PHIQ(i,j,k,L,q-1)
    end if
    d = (tq - tprev)*LE
    if (EF_DEPO_MODE .and. LNI(q) /= int(LNVAC)) d = -1.0_DP
    if (d >= 0.0_DP .and. Tn < BIGD_EF) then
      Fr = 1.0_DP/max(EF_RATE(EF, LNI(q), MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
      call EF_COS_LIST(MGEO, i,j,k,L, 1, nc, CS)
      do m = 1, nc
        if (Tn + d*CS(m)*Fr < cand) cand = Tn + d*CS(m)*Fr
      end do
    end if
    if (q == nqe) then
      tnext = 1.0_DP
      Tn    = EF%PHIN(EFIELD_NDIDX(EF,bi,bj,bk))
    else
      tnext = TQE(q+1)
      Tn    = EF%PHIQ(i,j,k,L,q+1)
    end if
    d = (tnext - tq)*LE
    if (EF_DEPO_MODE .and. LNI(q+1) /= int(LNVAC)) d = -1.0_DP
    if (d >= 0.0_DP .and. Tn < BIGD_EF) then
      Fr = 1.0_DP/max(EF_RATE(EF, LNI(q+1), MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
      call EF_COS_LIST(MGEO, i,j,k,L, 2, nc, CS)
      do m = 1, nc
        if (Tn + d*CS(m)*Fr < cand) cand = Tn + d*CS(m)*Fr
      end do
    end if
  end subroutine EF_Q_CAND

  subroutine EF_NBR_VALUE(EF, ST, MGEO, i,j,k, n, TV, DL, OK)
    type(Efield),  intent(in)  :: EF
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: i,j,k,n
    real(DP),      intent(out) :: TV, DL
    logical,       intent(out) :: OK
    integer  :: ei,ej,ek, eL, sd, QQ, LNSEG, ni,nj,nk
    real(DP) :: TT, LE
    logical  :: ISQ
    OK=.false.; TV=BIGD_EF; DL=0.0_DP
    ei = i + EMAP(1,n); ej = j + EMAP(2,n); ek = k + EMAP(3,n)
    eL = EMAP(4,n);     sd = EMAP(5,n)
    if (.not. IN_RANGE3(ei,ej,ek, EF%NXP,EF%NYP,EF%NZP)) return
    LE = EF_EDGE_LEN(MGEO, ei,ej,ek, eL)
    if (LE <= 0.0_DP) return
    call EF_NEAR_ON_EDGE(EF, ST, ei,ej,ek,eL, sd, ISQ, QQ, TT, LNSEG)
    DL = TT*LE
    if (ISQ) then
      TV = EF%PHIQ(ei,ej,ek,eL,QQ)
    else
      ni = i + NBR14(1,n); nj = j + NBR14(2,n); nk = k + NBR14(3,n)
      if (.not. IN_RANGE3(ni,nj,nk, EF%NXP,EF%NYP,EF%NZP)) return
      TV = EF%PHIN(EFIELD_NDIDX(EF,ni,nj,nk))
    end if
    OK = (DL > 0.0_DP)
  end subroutine EF_NBR_VALUE

  subroutine EF_NBR_NODE_VALUE(EF, ST, MGEO, i,j,k, n, TV, XN, OK)
    type(Efield),  intent(in)  :: EF
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: i,j,k,n
    real(DP),      intent(out) :: TV, XN(3)
    logical,       intent(out) :: OK
    integer  :: ei,ej,ek, eL, sd, QQ, LNSEG, ni,nj,nk, nd
    real(DP) :: TT
    logical  :: ISQ
    OK=.false.; TV=BIGD_EF; XN=0.0_DP
    ni = i + NBR14(1,n); nj = j + NBR14(2,n); nk = k + NBR14(3,n)
    if (.not. IN_RANGE3(ni,nj,nk, EF%NXP,EF%NYP,EF%NZP)) return
    ei = i + EMAP(1,n); ej = j + EMAP(2,n); ek = k + EMAP(3,n)
    eL = EMAP(4,n);     sd = EMAP(5,n)
    if (.not. IN_RANGE3(ei,ej,ek, EF%NXP,EF%NYP,EF%NZP)) return
    call EF_NEAR_ON_EDGE(EF, ST, ei,ej,ek,eL, sd, ISQ, QQ, TT, LNSEG)
    if (ISQ) return
    nd = EFIELD_NDIDX(EF, ni,nj,nk)
    if (.not. EF%DEFN(nd)) return
    TV = EF%PHIN(nd)
    XN = (/ MGEO%X(ni), MGEO%Y(nj), MGEO%Z(nk) /)
    OK = .true.
  end subroutine EF_NBR_NODE_VALUE

  subroutine EF_NEAR_ON_EDGE(EF, ST, i,j,k,L, side, ISQ, QQ, TT, LNSEG)
    type(Efield),  intent(in)  :: EF
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: i,j,k,L, side
    logical,       intent(out) :: ISQ
    integer,       intent(out) :: QQ, LNSEG
    real(DP),      intent(out) :: TT
    integer  :: q, nq, qbest
    real(DP) :: t, tbest
    ISQ=.false.; QQ=0; TT=1.0_DP; LNSEG=-1
    nq=0
    do q=1,MAXQ_EF
      if (EF%TPQ(i,j,k,L,q) >= 0.0_DP) nq=nq+1
    end do
    block
      integer :: nqe, LNI(MAXQ_EF+1)
      real(DP) :: TQE(MAXQ_EF)
      call EF_EXPAND_EDGE(ST, i,j,k,L, nqe, TQE, LNI)
      if (nqe == 0) then
        LNSEG = LNI(1); TT = 1.0_DP; return              ! filled edge
      end if
      qbest=0
      if (side == 0) then
        tbest = 2.0_DP
        do q=1,nq
          t = EF%TPQ(i,j,k,L,q)
          if (t > 0.0_DP .and. t < tbest) then; tbest=t; qbest=q; end if
        end do
        if (qbest > 0) then
          ISQ=.true.; QQ=qbest; TT=tbest; LNSEG=LNI(1)
        else
          TT=1.0_DP; LNSEG=LNI(1)
        end if
      else
        tbest = -1.0_DP
        do q=1,nq
          t = EF%TPQ(i,j,k,L,q)
          if (t < 1.0_DP .and. t > tbest) then; tbest=t; qbest=q; end if
          if (EF_DEPO_MODE .and. t < 1.0_DP .and. t == tbest .and. q > qbest) qbest = q
        end do
        if (qbest > 0) then
          ISQ=.true.; QQ=qbest; TT=1.0_DP-tbest
          LNSEG = LNI(nqe+1)
        else
          TT=1.0_DP; LNSEG = LNI(nqe+1)
        end if
      end if
    end block
  end subroutine EF_NEAR_ON_EDGE

  pure real(DP) function EF_RATE(EF, LN, XQ, YQ) result(R)
    type(Efield), intent(in) :: EF
    integer,      intent(in) :: LN
    real(DP),     intent(in) :: XQ, YQ
    R = 1.0_DP
    if (allocated(EF%RLN)) then
      if (LN >= 1 .and. LN <= size(EF%RLN)) R = EF%RLN(LN)
    end if
    R = R * FLUCT_FACTOR(LN, XQ, YQ)
  end function EF_RATE

  pure real(DP) function EF_MIX_TIME(V, RT, DIRV, ETA) result(TT)
    real(DP), intent(in) :: V(3), RT, DIRV(3), ETA
    TT = sqrt(dot_product(V,V)) / (RT*max(EF_MIX_FAC(V, DIRV, ETA), 1.0e-12_DP))
  end function EF_MIX_TIME

  pure real(DP) function EF_TRI_MIX(X0,X1,X2,T1,T2,RT,DIRV,ETA) result(T0)
    real(DP), intent(in) :: X0(3), X1(3), X2(3), T1, T2, RT, DIRV(3), ETA
    real(DP), parameter :: GR = 0.6180339887498949_DP
    real(DP) :: a, b, c, d, fc, fd
    integer  :: it
    a = 0.0_DP; b = 1.0_DP
    c = b - GR*(b - a); d = a + GR*(b - a)
    fc = FV(c); fd = FV(d)
    do it = 1, 28
      if (fc < fd) then
        b = d; d = c; fd = fc; c = b - GR*(b - a); fc = FV(c)
      else
        a = c; c = d; fc = fd; d = a + GR*(b - a); fd = FV(d)
      end if
    end do
    T0 = min(fc, fd, FV(0.0_DP), FV(1.0_DP))
  contains
    pure real(DP) function FV(lam) result(f)
      real(DP), intent(in) :: lam
      f = T1 + lam*(T2 - T1) + EF_MIX_TIME(X0 - (X1 + lam*(X2 - X1)), RT, DIRV, ETA)
    end function FV
  end function EF_TRI_MIX

  pure real(DP) function EF_TET_MIX(X0,X1,X2,X3,T1,T2,T3,RT,DIRV,ETA) result(T0)
    real(DP), intent(in) :: X0(3), X1(3), X2(3), X3(3), T1, T2, T3, RT, DIRV(3), ETA
    real(DP), parameter :: DD(3,6) = reshape((/ 1.0_DP,-1.0_DP,0.0_DP, -1.0_DP,1.0_DP,0.0_DP, 1.0_DP,0.0_DP,-1.0_DP, &
                                               -1.0_DP,0.0_DP,1.0_DP, 0.0_DP,1.0_DP,-1.0_DP, 0.0_DP,-1.0_DP,1.0_DP /), (/ 3, 6 /))
    real(DP) :: L(3), LN(3), h, f, fn, fb, LB(3)
    integer  :: it, m
    logical  :: MOVED
    L = 1.0_DP/3.0_DP; f = FV(L); h = 1.0_DP/3.0_DP
    do it = 1, 60
      MOVED = .false.; fb = f; LB = L
      do m = 1, 6
        LN = L + h*DD(:,m)
        if (minval(LN) < 0.0_DP) then
          LN = L + min(h, STEPMAX(L, DD(:,m)))*DD(:,m)
          if (maxval(abs(LN - L)) <= 0.0_DP) cycle
        end if
        fn = FV(LN)
        if (fn < fb) then; fb = fn; LB = LN; MOVED = .true.; end if
      end do
      if (MOVED) then
        L = LB; f = fb
      else
        h = 0.5_DP*h
        if (h < 1.0e-5_DP) exit
      end if
    end do
    T0 = f
  contains
    pure real(DP) function FV(LM) result(v)
      real(DP), intent(in) :: LM(3)
      v = LM(1)*T1 + LM(2)*T2 + LM(3)*T3 + EF_MIX_TIME(X0 - (LM(1)*X1 + LM(2)*X2 + LM(3)*X3), RT, DIRV, ETA)
    end function FV
    pure real(DP) function STEPMAX(LM, D) result(sm)
      real(DP), intent(in) :: LM(3), D(3)
      integer :: q
      sm = huge(1.0_DP)
      do q = 1, 3
        if (D(q) < 0.0_DP) sm = min(sm, max(LM(q), 0.0_DP)/(-D(q)))
      end do
    end function STEPMAX
  end function EF_TET_MIX

  subroutine EF_TET_INIT()
    integer :: a, b, c, t, m, d(3), pr(2,3), q
    logical :: CON(NNB,NNB)
    if (NTETB >= 0) return
    EF_TET_ON = 1
    EF_QTET_ON = 1
    CON = .false.
    do t = 1, NTRI; CON(TRI36(1,t), TRI36(2,t)) = .true.; CON(TRI36(2,t), TRI36(1,t)) = .true.; end do
    NTETB = 0
    do a = 1, NNB - 2; do b = a + 1, NNB - 1; do c = b + 1, NNB
      if (.not. (CON(a,b) .and. CON(a,c) .and. CON(b,c))) cycle
      NTETB = NTETB + 1
      if (NTETB > NTET) cycle
      TET24(:,NTETB) = (/ a, b, c /)
      pr = reshape((/ a, b, a, c, b, c /), (/ 2, 3 /))
      do q = 1, 3
        d = NBR14(:,pr(2,q)) - NBR14(:,pr(1,q))
        do m = 1, NNB
          if (all(NBR14(:,m) == d)) TETM(q,NTETB) = m
        end do
      end do
    end do; end do; end do
    if (NTETB /= NTET .or. any(TETM == 0)) then
      write(*,'(A,I0)') ' [Etch field] *** the table of the 24 cells cannot be made: ', NTETB
      EF_TET_ON = 0
    end if
    if (EF_TET_ON /= 1) EF_QTET_ON = 0
  end subroutine EF_TET_INIT

  subroutine EF_ST_BUILD(EF, ST, MGEO)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Celldata) :: CL
    integer  :: i, j, k, NC, NSR, LS, OFF(3), q, t, v, IST, nt, TL(256), f0, ref(4), MSV, RSV, g, m
    integer  :: SCHK(0:1), SOVL(0:1), SOK(0:1), SNG(0:1), V4(3,4), nd
    real(DP) :: TV(3,4,256)
    character(len=256) :: MSG
    logical  :: HASQ, REL, BAD, okv
    logical, allocatable :: QBAD(:,:,:,:)
    EF%NST = 0; EF%NQG = 0; EF%NSTC = 0; EF%NSTF = 0; EF%NSTSKIP = 0; EF%STREADY = .false.
    if (EF_QTET_ON /= 1) return
    if (.not. allocated(EF%QTET)) allocate(EF%QTET(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    if (.not. allocated(EF%QGMAP)) allocate(EF%QGMAP(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    EF%QTET = .false.; EF%QGMAP = 0
    allocate(QBAD(EF%NXP, EF%NYP, EF%NZP, 7)); QBAD = .false.
    if (.not. allocated(EF%STV)) then
      allocate(EF%STV(4, 4096), EF%STL(4096), EF%STX(3, 4, 4096), EF%QGI(6, 4096))
    end if
    call TD6_PUSH()
    MSV = G6_MODE; RSV = G6_REC_IN
    SCHK = G6_ADD_CHK; SOVL = G6_ADD_OVL; SOK = G6_ADD_OK; SNG = G6_ADD_NG
    G6_MODE = 0; G6_REC_IN = 0; G6_FIELD_ON = .true.
    G6_KEEPVAC = (GEO_ON .and. EF_DEPO_MODE)
    do k = 1, EF%NZP - 1; do j = 1, EF%NYP - 1; do i = 1, EF%NXP - 1
      do NC = 1, 6
        HASQ = .false.; REL = .false.
        do NSR = 0, 5
          call RIDGE_EDGE(NC, NSR, LS, OFF)
          do q = 1, MAXQ_EF
            if (EF%TPQ(i+OFF(1), j+OFF(2), k+OFF(3), abs(LS), q) >= 0.0_DP) HASQ = .true.
            if (EF%DEFQ(i+OFF(1), j+OFF(2), k+OFF(3), abs(LS), q)) REL = .true.
          end do
        end do
        if (.not. (HASQ .and. REL)) cycle
        call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i, j, k, NC, CL, IST, MSG)
        if (IST == 0) call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG)
        BAD = (IST /= 0)
        if (.not. BAD) then
          f0 = G6_FAIL
          call TETRA_DIVISION(CL, TV, TL, nt, 256, IST, MSG, CEPS=EF_CEPS, IJKN=(/ i, j, k, NC /))
          BAD = (IST /= 0 .or. G6_FAIL > f0)
        end if
        if (BAD) then
          EF%NSTF = EF%NSTF + 1
          do NSR = 0, 5
            call RIDGE_EDGE(NC, NSR, LS, OFF); QBAD(i+OFF(1), j+OFF(2), k+OFF(3), abs(LS)) = .true.
          end do
          cycle
        end if
        EF%NSTC = EF%NSTC + 1
        do t = 1, nt
          if (.not. IN_TGT(TL(t), EF%TGL, EF%NTG)) cycle
          okv = .true.
          do v = 1, 4
            call EF_ST_REF(EF, CL, i, j, k, NC, TV(:,v,t), ref(v))
            if (ref(v) == 0) okv = .false.
          end do
          if (.not. okv) then; EF%NSTSKIP = EF%NSTSKIP + 1; cycle; end if
          if (EF%NST >= size(EF%STL)) call EF_ST_GROW(EF)
          EF%NST = EF%NST + 1
          EF%STV(:, EF%NST) = ref; EF%STL(EF%NST) = TL(t); EF%STX(:,:,EF%NST) = TV(:,:,t)
          do v = 1, 4
            if (ref(v) < 0) then
              g = -ref(v)
              do m = EF%QGI(5,g), EF%QGI(6,g)
                EF%QTET(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), m) = .true.
              end do
            end if
          end do
        end do
      end do
    end do; end do; end do
    G6_KEEPVAC = .false.
    G6_FIELD_ON = .false.; G6_MODE = MSV; G6_REC_IN = RSV
    G6_ADD_CHK = SCHK; G6_ADD_OVL = SOVL; G6_ADD_OK = SOK; G6_ADD_NG = SNG
    call TD6_POP()
    do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      do m = 1, 7
        if (QBAD(i,j,k,m)) EF%QTET(i,j,k,m,:) = .false.
      end do
    end do; end do; end do
    deallocate(QBAD)
    EF%STREADY = .true.
    EF_ST_LASTC = EF%NSTC; EF_ST_LASTF = EF%NSTF; EF_ST_LASTN = EF%NST; EF_ST_LASTSKIP = EF%NSTSKIP
    nd = 0; V4 = 0
    EF_ST_NPRT = EF_ST_NPRT + 1
    EF_ST_TOTF = EF_ST_TOTF + EF%NSTF; EF_ST_TOTSKIP = EF_ST_TOTSKIP + EF%NSTSKIP
  end subroutine EF_ST_BUILD

  subroutine EF_ST_GROW(EF)
    type(Efield), intent(inout) :: EF
    integer,  allocatable :: A(:,:), B(:)
    real(DP), allocatable :: C(:,:,:)
    integer :: n
    n = size(EF%STL)
    allocate(A(4, 2*n), B(2*n), C(3, 4, 2*n))
    A(:, 1:n) = EF%STV; B(1:n) = EF%STL; C(:, :, 1:n) = EF%STX
    call move_alloc(A, EF%STV); call move_alloc(B, EF%STL); call move_alloc(C, EF%STX)
  end subroutine EF_ST_GROW

  subroutine EF_ST_REF(EF, CL, i, j, k, NC, X, REF)
    type(Efield),   intent(inout) :: EF
    type(Celldata), intent(in)    :: CL
    integer,        intent(in)    :: i, j, k, NC
    real(DP),       intent(in)    :: X(3)
    integer,        intent(out)   :: REF
    integer  :: v, V4(3,4), nd, NSR, a, b, LS, OFF(3), ei, ej, ek, eL
    real(DP) :: D(3), E(3), ee, t, te, sz, tol
    REF = 0
    sz = max(maxval(abs(CL%P(:,1) - CL%P(:,0))), maxval(abs(CL%P(:,2) - CL%P(:,0))), maxval(abs(CL%P(:,3) - CL%P(:,0))))
    tol = 1.0d-7*sz
    call CELL_VERT(NC, V4)
    do v = 0, 3
      D = X - CL%P(:,v)
      if (maxval(abs(D)) > tol) cycle
      nd = EFIELD_NDIDX(EF, i + V4(1,v+1), j + V4(2,v+1), k + V4(3,v+1))
      if (EF%DEFN(nd)) then; REF = nd; return; end if
      do NSR = 0, 5
        call RIDGE_NODES(NSR, a, b)
        if (a /= v .and. b /= v) cycle
        call RIDGE_EDGE(NC, NSR, LS, OFF)
        ei = i + OFF(1); ej = j + OFF(2); ek = k + OFF(3); eL = abs(LS)
        t = 0.0_DP; if (b == v) t = 1.0_DP
        te = t; if (LS < 0) te = 1.0_DP - t
        call EF_ST_QGROUP(EF, ei, ej, ek, eL, te, REF)
        if (REF /= 0) return
      end do
      return
    end do
    do NSR = 0, 5
      call RIDGE_NODES(NSR, a, b)
      E = CL%P(:,b) - CL%P(:,a); ee = dot_product(E, E)
      t = dot_product(X - CL%P(:,a), E) / ee
      if (t <= 0.0_DP .or. t >= 1.0_DP) cycle
      D = X - (CL%P(:,a) + t*E)
      if (maxval(abs(D)) > tol) cycle
      call RIDGE_EDGE(NC, NSR, LS, OFF)
      ei = i + OFF(1); ej = j + OFF(2); ek = k + OFF(3); eL = abs(LS)
      te = t; if (LS < 0) te = 1.0_DP - t
      call EF_ST_QGROUP(EF, ei, ej, ek, eL, te, REF)
      return
    end do
  end subroutine EF_ST_REF

  subroutine EF_ST_QGROUP(EF, ei, ej, ek, eL, te, REF)
    type(Efield), intent(inout) :: EF
    integer,      intent(in)    :: ei, ej, ek, eL
    real(DP),     intent(in)    :: te
    integer,      intent(out)   :: REF
    integer :: q, q0, q1, g
    integer, allocatable :: A(:,:)
    logical :: anyd
    REF = 0; q0 = 0; q1 = 0; anyd = .false.
    do q = 1, MAXQ_EF
      if (EF%TPQ(ei,ej,ek,eL,q) < 0.0_DP) cycle
      if (abs(EF%TPQ(ei,ej,ek,eL,q) - te) > 2.0_DP*EF_CEPS + 1.0d-9) cycle
      if (q0 == 0) q0 = q
      q1 = q
      if (EF%DEFQ(ei,ej,ek,eL,q)) anyd = .true.
    end do
    if (q0 == 0 .or. .not. anyd) return
    g = EF%QGMAP(ei,ej,ek,eL,q0)
    if (g > 0) then
      if (EF%QGI(5,g) == q0 .and. EF%QGI(6,g) == q1) then; REF = -g; return; end if
    end if
    if (EF%NQG >= size(EF%QGI, 2)) then
      allocate(A(6, 2*size(EF%QGI, 2))); A(:, 1:EF%NQG) = EF%QGI(:, 1:EF%NQG); call move_alloc(A, EF%QGI)
    end if
    EF%NQG = EF%NQG + 1; g = EF%NQG
    EF%QGI(:, g) = (/ ei, ej, ek, eL, q0, q1 /)
    EF%QGMAP(ei,ej,ek,eL,q0) = g
    REF = -g
  end subroutine EF_ST_QGROUP

  subroutine EF_ST_GET(EF, REF, TV, FIX)
    type(Efield), intent(in)  :: EF
    integer,      intent(in)  :: REF
    real(DP),     intent(out) :: TV
    logical,      intent(out) :: FIX
    integer :: g, q
    TV = BIGD_EF; FIX = .false.
    if (REF > 0) then
      TV = EF%PHIN(REF)
    else
      g = -REF
      do q = EF%QGI(5,g), EF%QGI(6,g)
        if (.not. EF%DEFQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) cycle
        if (EF%SEEDQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) then; FIX = .true.; TV = 0.0_DP; return; end if
        TV = min(TV, EF%PHIQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q))
      end do
    end if
  end subroutine EF_ST_GET

  subroutine EF_ST_SET(EF, REF, TV)
    type(Efield), intent(inout) :: EF
    integer,      intent(in)    :: REF
    real(DP),     intent(in)    :: TV
    integer :: g, q
    if (REF > 0) then
      if (allocated(GEO_FIXN)) then; if (GEO_FIXN(REF)) return; end if
      EF%PHIN(REF) = TV
    else
      g = -REF
      do q = EF%QGI(5,g), EF%QGI(6,g)
        if (.not. EF%DEFQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) cycle
        if (allocated(GEO_FIXQ)) then; if (GEO_FIXQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) cycle; end if
        if (TV < EF%PHIQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) &
          EF%PHIQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q) = TV
      end do
    end if
  end subroutine EF_ST_SET

  subroutine EF_ST_PASS(EF, MGEO, REV, MIX, ETA, DIRV, nupd, nfirst, dmax)
    type(Efield),  intent(inout) :: EF
    type(Meshgeo), intent(in)    :: MGEO
    logical,       intent(in)    :: REV, MIX
    real(DP),      intent(in)    :: ETA, DIRV(3)
    integer,       intent(inout) :: nupd, nfirst
    real(DP),      intent(inout) :: dmax
    integer  :: s, s0, s1, ds, a, o(3), m, m2
    real(DP) :: TA, T(3), X0(3), XO(3,3), RT, F, cand, dcur, tmin
    logical  :: FIXA, FX
    if (.not. EF%STREADY .or. EF%NST == 0) return
    if (REV) then; s0 = EF%NST; s1 = 1; ds = -1; else; s0 = 1; s1 = EF%NST; ds = 1; end if
    do s = s0, s1, ds
      do a = 1, 4
        call EF_ST_GET(EF, EF%STV(a,s), TA, FIXA)
        if (FIXA) cycle
        if (allocated(GEO_FIXN)) then; if (EF_ST_ISFIX(EF, EF%STV(a,s))) cycle; end if
        if (EF%STV(a,s) > 0) then; if (.not. EF%DEFN(EF%STV(a,s))) cycle; end if
        m = 0
        do m2 = 1, 4
          if (m2 == a) cycle
          m = m + 1; o(m) = m2
          call EF_ST_GET(EF, EF%STV(m2,s), T(m), FX); XO(:,m) = EF%STX(:,m2,s)
        end do
        tmin = min(T(1), T(2), T(3))
        if (tmin >= TA) cycle
        X0 = EF%STX(:,a,s)
        RT = max(EF_RATE(EF, EF%STL(s), X0(1), X0(2)), tiny(1.0_DP)); F = 1.0_DP/RT
        cand = BIGD_EF
        if (.not. MIX) then
          do m = 1, 3
            if (T(m) < BIGD_EF) cand = min(cand, T(m) + sqrt(dot_product(X0 - XO(:,m), X0 - XO(:,m)))*F)
          end do
          do m = 1, 2; do m2 = m + 1, 3
            if (T(m) >= BIGD_EF .or. T(m2) >= BIGD_EF) cycle
            dcur = EF_TRI_SOLVE(X0, XO(:,m), XO(:,m2), T(m), T(m2), F); if (dcur < cand) cand = dcur
          end do; end do
          if (maxval(T) < BIGD_EF) then
            dcur = EF_TET_SOLVE(X0, XO(:,1), XO(:,2), XO(:,3), T(1), T(2), T(3), F); if (dcur < cand) cand = dcur
          end if
        else
          if (maxval(T) < BIGD_EF) then
            cand = EF_TET_MIX(X0, XO(:,1), XO(:,2), XO(:,3), T(1), T(2), T(3), RT, DIRV, ETA)
          else
            do m = 1, 3
              if (T(m) < BIGD_EF) cand = min(cand, T(m) + EF_MIX_TIME(X0 - XO(:,m), RT, DIRV, ETA))
            end do
            do m = 1, 2; do m2 = m + 1, 3
              if (T(m) >= BIGD_EF .or. T(m2) >= BIGD_EF) cycle
              dcur = EF_TRI_MIX(X0, XO(:,m), XO(:,m2), T(m), T(m2), RT, DIRV, ETA); if (dcur < cand) cand = dcur
            end do; end do
          end if
        end if
        if (cand < TA - 1.0d-12*max(1.0_DP, abs(TA))) then
          if (TA < BIGD_EF) then
            if (TA - cand > dmax) dmax = TA - cand
          else
            nfirst = nfirst + 1
          end if
          call EF_ST_SET(EF, EF%STV(a,s), cand); nupd = nupd + 1
        end if
      end do
    end do
  end subroutine EF_ST_PASS

  logical function EF_RIDGE_HASQ(EF, ni, nj, nk, m) result(H)
    type(Efield), intent(in) :: EF
    integer,      intent(in) :: ni, nj, nk, m
    integer :: ei, ej, ek
    H = .true.
    ei = ni + EMAP(1,m); ej = nj + EMAP(2,m); ek = nk + EMAP(3,m)
    if (.not. IN_RANGE3(ei,ej,ek, EF%NXP,EF%NYP,EF%NZP)) return
    H = any(EF%TPQ(ei,ej,ek,EMAP(4,m),:) >= 0.0_DP)
  end function EF_RIDGE_HASQ

  pure real(DP) function EF_TET_SOLVE(X0,X1,X2,X3,T1,T2,T3,F) result(T0)
    real(DP), intent(in) :: X0(3), X1(3), X2(3), X3(3), T1, T2, T3, F
    real(DP) :: e1(3), e2(3), e3(3), c1(3), c2(3), c3(3), det, a(3), b(3), tm, u1, u2, u3, aa, ab, bb, disc, g(3), s, mu(3), sc
    T0 = BIGD_EF
    e1 = X1 - X0; e2 = X2 - X0; e3 = X3 - X0
    c1 = CR3(e2, e3); c2 = CR3(e3, e1); c3 = CR3(e1, e2)
    det = dot_product(e1, c1)
    sc = sqrt(dot_product(e1,e1)*dot_product(e2,e2)*dot_product(e3,e3))
    if (abs(det) <= 1.0d-12*sc) return
    tm = min(T1, T2, T3); u1 = T1 - tm; u2 = T2 - tm; u3 = T3 - tm
    a = (u1*c1 + u2*c2 + u3*c3) / det
    b = (c1 + c2 + c3) / det
    aa = dot_product(a,a); ab = dot_product(a,b); bb = dot_product(b,b)
    if (bb <= 0.0_DP) return
    disc = ab*ab - bb*(aa - F*F)
    if (disc < 0.0_DP) return
    s = (ab + sqrt(disc)) / bb
    g = a - s*b
    mu(1) = -dot_product(c1, g)/det; mu(2) = -dot_product(c2, g)/det; mu(3) = -dot_product(c3, g)/det
    if (minval(mu) <= 0.0_DP) return
    T0 = tm + s
  contains
    pure function CR3(p, q) result(r)
      real(DP), intent(in) :: p(3), q(3)
      real(DP) :: r(3)
      r(1) = p(2)*q(3) - p(3)*q(2); r(2) = p(3)*q(1) - p(1)*q(3); r(3) = p(1)*q(2) - p(2)*q(1)
    end function CR3
  end function EF_TET_SOLVE

  pure real(DP) function EF_TRI_SOLVE(X0,X1,X2,T1,T2,F) result(T0)
    real(DP), intent(in) :: X0(3), X1(3), X2(3), T1, T2, F
    real(DP) :: u(3), v(3), w(3), a, uv, vv, h2, den, p, lam
    T0 = BIGD_EF
    u = X1 - X0; v = X2 - X1
    a = T2 - T1
    uv = dot_product(u,v); vv = dot_product(v,v)
    if (vv <= 0.0_DP) return
    den = F*F*vv - a*a
    if (den <= 0.0_DP) return
    w(1) = u(2)*v(3) - u(3)*v(2); w(2) = u(3)*v(1) - u(1)*v(3); w(3) = u(1)*v(2) - u(2)*v(1)
    h2 = dot_product(w,w)/vv
    p = -a*sqrt(h2*vv/den)
    lam = (p - uv)/vv
    if (lam <= 0.0_DP .or. lam >= 1.0_DP) return
    T0 = T1 + lam*a + F*sqrt(h2 + p*p/vv)
  end function EF_TRI_SOLVE

  !-- Solves the field of isotropic etching (values at the nodes and at the points Q).
  subroutine EFIELD_SOLVE(EF, ST, MGEO, MAXSW, NSW, DMAXH, NUPDH, CONV, NOSC, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: MAXSW
    integer,          intent(out)   :: NSW, NUPDH(:), NOSC
    real(DP),         intent(out)   :: DMAXH(:)
    logical,          intent(out)   :: CONV
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: it, i,j,k,L,q, nd, n, t, i2,j2,k2, ei,ej,ek
    integer  :: nq, nb1, nb2, LNn, nupd, nfirst
    real(DP) :: dprev
    integer  :: sx, sy, sz, i0,i1,istp, j0,j1,jstp, k0,k1,kstp
    real(DP) :: dmax, cand, told, LE, X0(3), X1(3), X2(3), Fn, c1d, ctr
    real(DP) :: TN1, TN2, dcur
    logical  :: ok1, ok2
    integer  :: nb3
    real(DP) :: X3(3), ctt, TNB(NNB), XNB(3,NNB)
    logical  :: ok3, OKNB(NNB)
    IST=0; MSG=' '; CONV=.false.; NSW=0; NOSC=0
    DMAXH = 0.0_DP; NUPDH = 0; dprev = -1.0_DP
    call EF_TET_INIT()
    call EF_ST_BUILD(EF, ST, MGEO)

    do L=1,7
      do k=1,EF%NZP; do j=1,EF%NYP; do i=1,EF%NXP
        do q=1,MAXQ_EF
          if (EF%SEEDQ(i,j,k,L,q)) EF%PHIQ(i,j,k,L,q) = 0.0_DP
        end do
      end do; end do; end do
    end do

    do it = 1, MAXSW
      dmax = 0.0_DP; nupd = 0; nfirst = 0
      do sz = 0,1; do sy = 0,1; do sx = 0,1
        if (sx==0) then; i0=1; i1=EF%NXP; istp=1; else; i0=EF%NXP; i1=1; istp=-1; end if
        if (sy==0) then; j0=1; j1=EF%NYP; jstp=1; else; j0=EF%NYP; j1=1; jstp=-1; end if
        if (sz==0) then; k0=1; k1=EF%NZP; kstp=1; else; k0=EF%NZP; k1=1; kstp=-1; end if
        do k=k0,k1,kstp; do j=j0,j1,jstp; do i=i0,i1,istp

          do L=1,7
            nq=0
            do q=1,MAXQ_EF
              if (EF%TPQ(i,j,k,L,q) >= 0.0_DP) nq=nq+1
            end do
            if (nq == 0) cycle
            call EF_EDGE_NODES(i,j,k,L, ei,ej,ek, i2,j2,k2)
            LE = EF_EDGE_LEN(MGEO, i,j,k,L)
            do q=1,nq
              if (.not. EF%DEFQ(i,j,k,L,q)) cycle
              if (EF%SEEDQ(i,j,k,L,q)) cycle
              if (allocated(GEO_FIXQ)) then; if (GEO_FIXQ(i,j,k,L,q)) cycle; end if
              if (EF%STREADY) then; if (EF%QTET(i,j,k,L,q)) cycle; end if
              told = EF%PHIQ(i,j,k,L,q)
              cand = BIGD_EF
              call EF_Q_CAND(EF, ST, MGEO, i,j,k,L,q, LE, cand)
              if (cand < told) then
                if (told < BIGD_EF) then
                  if (told - cand > dmax) dmax = told - cand
                else
                  nfirst = nfirst + 1
                end if
                EF%PHIQ(i,j,k,L,q) = cand; nupd = nupd + 1
              end if
            end do
          end do

          nd = EFIELD_NDIDX(EF, i,j,k)
          if (.not. EF%DEFN(nd)) cycle
          if (allocated(GEO_FIXN)) then; if (GEO_FIXN(nd)) cycle; end if
          told = EF%PHIN(nd)
          cand = BIGD_EF
          LNn = int(ST%NDLAY(i,j,k))
          Fn  = 1.0_DP / max(EF_RATE(EF, LNn, MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
          X0 = (/ MGEO%X(i), MGEO%Y(j), MGEO%Z(k) /)
          c1d = BIGD_EF
          do n = 1, NNB
            call EF_NBR_VALUE(EF, ST, MGEO, i,j,k, n, TN1, LE, ok1)
            if (.not. ok1) cycle
            if (TN1 >= BIGD_EF) cycle
            if (TN1 + LE*Fn < c1d) c1d = TN1 + LE*Fn
          end do
          ctr = BIGD_EF
          do t = 1, NTRI
            nb1 = TRI36(1,t); nb2 = TRI36(2,t)
            call EF_NBR_NODE_VALUE(EF, ST, MGEO, i,j,k, nb1, TN1, X1, ok1)
            if (.not. ok1) cycle
            call EF_NBR_NODE_VALUE(EF, ST, MGEO, i,j,k, nb2, TN2, X2, ok2)
            if (.not. ok2) cycle
            if (TN1 >= BIGD_EF .or. TN2 >= BIGD_EF) cycle
            dcur = EF_TRI_SOLVE(X0, X1, X2, TN1, TN2, Fn)
            if (dcur < ctr) then
              ctr = dcur
            end if
          end do
          ctt = BIGD_EF
          if (EF_TET_ON == 1) then
            do n = 1, NNB
              call EF_NBR_NODE_VALUE(EF, ST, MGEO, i,j,k, n, TNB(n), XNB(:,n), OKNB(n))
              if (OKNB(n)) then; if (TNB(n) >= BIGD_EF) OKNB(n) = .false.; end if
            end do
            do t = 1, NTET
              nb1 = TET24(1,t); nb2 = TET24(2,t); nb3 = TET24(3,t)
              if (.not. (OKNB(nb1) .and. OKNB(nb2) .and. OKNB(nb3))) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb1), j+NBR14(2,nb1), k+NBR14(3,nb1), TETM(1,t))) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb1), j+NBR14(2,nb1), k+NBR14(3,nb1), TETM(2,t))) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb2), j+NBR14(2,nb2), k+NBR14(3,nb2), TETM(3,t))) cycle
              dcur = EF_TET_SOLVE(X0, XNB(:,nb1), XNB(:,nb2), XNB(:,nb3), TNB(nb1), TNB(nb2), TNB(nb3), Fn)
              if (dcur < ctt) ctt = dcur
            end do
          end if
          cand = min(c1d, ctr, ctt)
          if (cand < told) then
            if (told < BIGD_EF) then
              if (told - cand > dmax) dmax = told - cand
            else
              nfirst = nfirst + 1
            end if
            EF%PHIN(nd) = cand; nupd = nupd + 1
          end if

        end do; end do; end do
        call EF_ST_PASS(EF, MGEO, (sx == 1), .false., 0.0_DP, (/ 0.0_DP, 0.0_DP, -1.0_DP /), nupd, nfirst, dmax)
      end do; end do; end do
      NSW = it
      if (it <= size(DMAXH)) then; DMAXH(it) = dmax; NUPDH(it) = nupd; end if
      if (nupd == 0) then; CONV = .true.; exit; end if
      if (nfirst == 0 .and. dmax <= EF_DTOL) then; CONV = .true.; exit; end if
      if (nfirst == 0 .and. dprev >= 0.0_DP .and. dmax >= dprev) then
        NOSC = NOSC + 1
      end if
      dprev = dmax
    end do
    if (.not. CONV) then
      IST = 0
      write(MSG,'(A,I0,A,ES11.4,A,I0)') &
        '[Etch field] not converged in ', NSW, ' sweeps (dmax=', dmax, ', nupd=', nupd
      MSG = trim(MSG)//')'
    end if
  end subroutine EFIELD_SOLVE

  pure real(DP) function EF_MIX_FAC(U, DIRV, ETA) result(F)
    real(DP), intent(in) :: U(3), DIRV(3), ETA
    real(DP) :: un, c, s, disc
    un = sqrt(dot_product(U,U))
    if (un <= 0.0_DP) then; F = 1.0_DP - ETA; return; end if
    c = dot_product(U, DIRV)/un
    if (c <= 0.0_DP) then; F = 1.0_DP - ETA; return; end if
    if (c > 1.0_DP) c = 1.0_DP
    s = sqrt(max(0.0_DP, 1.0_DP - c*c))
    if (ETA*s >= (1.0_DP-ETA)*c) then
      F = (1.0_DP - ETA)/max(s, 1.0e-12_DP)
    else
      disc = (1.0_DP-ETA)**2 - (ETA*s)**2
      F = ETA*c + sqrt(max(0.0_DP, disc))
    end if
  end function EF_MIX_FAC

  subroutine EF_Q_CAND_MIX(EF, ST, MGEO, i,j,k,L,q, LE, ETA, DIRV, cand)
    type(Efield),  intent(in)    :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: i,j,k,L,q
    real(DP),      intent(in)    :: LE, ETA, DIRV(3)
    real(DP),      intent(inout) :: cand
    integer  :: ai,aj,ak, bi,bj,bk, nqe, LNI(MAXQ_EF+1), nc, m
    real(DP) :: TQE(MAXQ_EF), tq, tprev, tnext, d, Tn, Fr, CS(2), EV(3), fac
    call EF_EXPAND_EDGE(ST, i,j,k,L, nqe, TQE, LNI)
    if (nqe <= 0 .or. q < 1 .or. q > nqe) return
    call EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
    EV = (/ MGEO%X(bi)-MGEO%X(ai), MGEO%Y(bj)-MGEO%Y(aj), MGEO%Z(bk)-MGEO%Z(ak) /)
    fac = EF_MIX_FAC(EV, DIRV, ETA)
    if (fac <= 1.0e-9_DP) return
    tq = TQE(q)
    if (q == 1) then
      tprev = 0.0_DP
      Tn    = EF%PHIN(EFIELD_NDIDX(EF,ai,aj,ak))
    else
      tprev = TQE(q-1)
      Tn    = EF%PHIQ(i,j,k,L,q-1)
    end if
    d = (tq - tprev)*LE
    if (d >= 0.0_DP .and. Tn < BIGD_EF) then
      Fr = 1.0_DP/max(EF_RATE(EF, LNI(q), MGEO%X(i), MGEO%Y(j))*fac, tiny(1.0_DP))
      call EF_COS_LIST(MGEO, i,j,k,L, 1, nc, CS)
      do m = 1, nc
        if (Tn + d*CS(m)*Fr < cand) cand = Tn + d*CS(m)*Fr
      end do
    end if
    if (q == nqe) then
      tnext = 1.0_DP
      Tn    = EF%PHIN(EFIELD_NDIDX(EF,bi,bj,bk))
    else
      tnext = TQE(q+1)
      Tn    = EF%PHIQ(i,j,k,L,q+1)
    end if
    d = (tnext - tq)*LE
    if (d >= 0.0_DP .and. Tn < BIGD_EF) then
      Fr = 1.0_DP/max(EF_RATE(EF, LNI(q+1), MGEO%X(i), MGEO%Y(j))*EF_MIX_FAC(-EV, DIRV, ETA), tiny(1.0_DP))
      call EF_COS_LIST(MGEO, i,j,k,L, 2, nc, CS)
      do m = 1, nc
        if (Tn + d*CS(m)*Fr < cand) cand = Tn + d*CS(m)*Fr
      end do
    end if
  end subroutine EF_Q_CAND_MIX

  !-- Arrival-time field of mixed etching (0 < eta < 1).
  subroutine EFIELD_SOLVE_MIX(EF, ST, MGEO, ETA, DIRV, MAXSW, NSW, DMAXH, NUPDH, CONV, NOSC, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    real(DP),         intent(in)    :: ETA, DIRV(3)
    integer,          intent(in)    :: MAXSW
    integer,          intent(out)   :: NSW, NUPDH(:), NOSC
    real(DP),         intent(out)   :: DMAXH(:)
    logical,          intent(out)   :: CONV
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: it, i,j,k,L,q, nd, n
    integer  :: nq, LNn, nupd, nfirst
    real(DP) :: dprev
    integer  :: sx, sy, sz, i0,i1,istp, j0,j1,jstp, k0,k1,kstp
    real(DP) :: dmax, cand, told, LE, X0(3), UV(3), fac, Fdir
    real(DP) :: TN1, DL
    logical  :: ok1
    integer  :: t, nb1, nb2, nb3
    real(DP) :: TNB(NNB), XNB(3,NNB), RT, dcur, tlim
    logical  :: OKNB(NNB)
    IST=0; MSG=' '; CONV=.false.; NSW=0; NOSC=0
    DMAXH = 0.0_DP; NUPDH = 0; dprev = -1.0_DP
    call EF_TET_INIT()
    call EF_ST_BUILD(EF, ST, MGEO)

    do L=1,7
      do k=1,EF%NZP; do j=1,EF%NYP; do i=1,EF%NXP
        do q=1,MAXQ_EF
          if (EF%SEEDQ(i,j,k,L,q)) EF%PHIQ(i,j,k,L,q) = 0.0_DP
        end do
      end do; end do; end do
    end do

    do it = 1, MAXSW
      dmax = 0.0_DP; nupd = 0; nfirst = 0
      do sz = 0,1; do sy = 0,1; do sx = 0,1
        if (sx==0) then; i0=1; i1=EF%NXP; istp=1; else; i0=EF%NXP; i1=1; istp=-1; end if
        if (sy==0) then; j0=1; j1=EF%NYP; jstp=1; else; j0=EF%NYP; j1=1; jstp=-1; end if
        if (sz==0) then; k0=1; k1=EF%NZP; kstp=1; else; k0=EF%NZP; k1=1; kstp=-1; end if
        do k=k0,k1,kstp; do j=j0,j1,jstp; do i=i0,i1,istp

          do L=1,7
            nq=0
            do q=1,MAXQ_EF
              if (EF%TPQ(i,j,k,L,q) >= 0.0_DP) nq=nq+1
            end do
            if (nq == 0) cycle
            LE = EF_EDGE_LEN(MGEO, i,j,k,L)
            do q=1,nq
              if (.not. EF%DEFQ(i,j,k,L,q)) cycle
              if (EF%SEEDQ(i,j,k,L,q)) cycle
              if (EF%STREADY) then; if (EF%QTET(i,j,k,L,q)) cycle; end if
              told = EF%PHIQ(i,j,k,L,q)
              cand = BIGD_EF
              call EF_Q_CAND_MIX(EF, ST, MGEO, i,j,k,L,q, LE, ETA, DIRV, cand)
              if (cand < told) then
                if (told < BIGD_EF) then
                  if (told - cand > dmax) dmax = told - cand
                else
                  nfirst = nfirst + 1
                end if
                EF%PHIQ(i,j,k,L,q) = cand; nupd = nupd + 1
              end if
            end do
          end do

          nd = EFIELD_NDIDX(EF, i,j,k)
          if (.not. EF%DEFN(nd)) cycle
          told = EF%PHIN(nd)
          cand = BIGD_EF
          LNn = int(ST%NDLAY(i,j,k))
          X0 = (/ MGEO%X(i), MGEO%Y(j), MGEO%Z(k) /)
          do n = 1, NNB
            call EF_NBR_VALUE(EF, ST, MGEO, i,j,k, n, TN1, DL, ok1)
            if (.not. ok1) cycle
            if (TN1 >= BIGD_EF) cycle
            if (i+NBR14(1,n)<1 .or. i+NBR14(1,n)>EF%NXP) cycle
            if (j+NBR14(2,n)<1 .or. j+NBR14(2,n)>EF%NYP) cycle
            if (k+NBR14(3,n)<1 .or. k+NBR14(3,n)>EF%NZP) cycle
            UV = X0 - (/ MGEO%X(i+NBR14(1,n)), MGEO%Y(j+NBR14(2,n)), MGEO%Z(k+NBR14(3,n)) /)
            fac = EF_MIX_FAC(UV, DIRV, ETA)
            if (fac <= 1.0e-9_DP) cycle
            Fdir = 1.0_DP / max(EF_RATE(EF, LNn, MGEO%X(i), MGEO%Y(j))*fac, tiny(1.0_DP))
            if (TN1 + DL*Fdir < cand) cand = TN1 + DL*Fdir
          end do
          if (EF_TET_ON == 1) then
            RT = max(EF_RATE(EF, LNn, MGEO%X(i), MGEO%Y(j)), tiny(1.0_DP))
            do n = 1, NNB
              call EF_NBR_NODE_VALUE(EF, ST, MGEO, i,j,k, n, TNB(n), XNB(:,n), OKNB(n))
              if (OKNB(n)) then; if (TNB(n) >= BIGD_EF) OKNB(n) = .false.; end if
            end do
            do t = 1, NTRI
              nb1 = TRI36(1,t); nb2 = TRI36(2,t)
              if (.not. (OKNB(nb1) .and. OKNB(nb2))) cycle
              tlim = min(cand, told)
              if (min(TNB(nb1), TNB(nb2)) >= tlim) cycle
              dcur = EF_TRI_MIX(X0, XNB(:,nb1), XNB(:,nb2), TNB(nb1), TNB(nb2), RT, DIRV, ETA)
              if (dcur < cand) cand = dcur
            end do
            do t = 1, NTET
              nb1 = TET24(1,t); nb2 = TET24(2,t); nb3 = TET24(3,t)
              if (.not. (OKNB(nb1) .and. OKNB(nb2) .and. OKNB(nb3))) cycle
              tlim = min(cand, told)
              if (min(TNB(nb1), TNB(nb2), TNB(nb3)) >= tlim) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb1), j+NBR14(2,nb1), k+NBR14(3,nb1), TETM(1,t))) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb1), j+NBR14(2,nb1), k+NBR14(3,nb1), TETM(2,t))) cycle
              if (EF_RIDGE_HASQ(EF, i+NBR14(1,nb2), j+NBR14(2,nb2), k+NBR14(3,nb2), TETM(3,t))) cycle
              dcur = EF_TET_MIX(X0, XNB(:,nb1), XNB(:,nb2), XNB(:,nb3), TNB(nb1), TNB(nb2), TNB(nb3), RT, DIRV, ETA)
              if (dcur < cand) cand = dcur
            end do
          end if
          if (cand < told - 1.0d-12*max(1.0_DP, abs(told))) then
            if (told < BIGD_EF) then
              if (told - cand > dmax) dmax = told - cand
            else
              nfirst = nfirst + 1
            end if
            EF%PHIN(nd) = cand; nupd = nupd + 1
          end if

        end do; end do; end do
        call EF_ST_PASS(EF, MGEO, (sx == 1), .true., ETA, DIRV, nupd, nfirst, dmax)
      end do; end do; end do
      NSW = it
      if (it <= size(DMAXH)) then; DMAXH(it) = dmax; NUPDH(it) = nupd; end if
      if (nupd == 0) then; CONV = .true.; exit; end if
      if (nfirst == 0 .and. dmax <= EF_DTOL) then; CONV = .true.; exit; end if   ! 2026-12-05
      if (nfirst == 0 .and. dprev >= 0.0_DP .and. dmax >= dprev) then
        NOSC = NOSC + 1
      end if
      dprev = dmax
    end do
    if (.not. CONV) then
      IST = 0
      write(MSG,'(A,I0,A,ES11.4,A,I0)') &
        '[Etch field mix] not converged in ', NSW, ' sweeps (dmax=', dmax, ', nupd=', nupd
      MSG = trim(MSG)//')'
    end if
  end subroutine EFIELD_SOLVE_MIX

  !-- Table of the rate of each layer: LRATE(g) for TGTS(g), 1.0 for the others.
  subroutine EFIELD_SET_RATE(EF, NLN, TGTS, LRATE, NTGT)
    type(Efield), intent(inout) :: EF
    integer,      intent(in)    :: NLN, NTGT, TGTS(NTGT)
    real(DP),     intent(in)    :: LRATE(NTGT)
    integer :: g
    if (allocated(EF%RLN)) deallocate(EF%RLN)
    allocate(EF%RLN(max(NLN,1))); EF%RLN = 1.0_DP
    do g = 1, NTGT
      if (TGTS(g) >= 1 .and. TGTS(g) <= NLN) EF%RLN(TGTS(g)) = LRATE(g)
    end do
  end subroutine EFIELD_SET_RATE

  !-----------------------------------------------------------------------
  !-- Deallocates the field.
  subroutine EFIELD_FREE(EF)
    type(Efield), intent(inout) :: EF
    if (allocated(EF%PHIN))  deallocate(EF%PHIN)
    if (allocated(EF%DEFN))  deallocate(EF%DEFN)
    if (allocated(EF%SEEDN)) deallocate(EF%SEEDN)
    if (allocated(EF%PHIQ))  deallocate(EF%PHIQ)
    if (allocated(EF%DEFQ))  deallocate(EF%DEFQ)
    if (allocated(EF%SEEDQ)) deallocate(EF%SEEDQ)
    if (allocated(EF%MPSQ))  deallocate(EF%MPSQ)
    if (allocated(EF%TPQ))   deallocate(EF%TPQ)
    if (allocated(EF%RLN))   deallocate(EF%RLN)
    if (allocated(EF%TGL))   deallocate(EF%TGL)
    if (allocated(EF%STV))   deallocate(EF%STV)
    if (allocated(EF%STL))   deallocate(EF%STL)
    if (allocated(EF%STX))   deallocate(EF%STX)
    if (allocated(EF%QGI))   deallocate(EF%QGI)
    if (allocated(EF%QGMAP)) deallocate(EF%QGMAP)
    if (allocated(EF%QTET))  deallocate(EF%QTET)
    EF%NTG = 0; EF%NST = 0; EF%NQG = 0; EF%NSTC = 0; EF%NSTF = 0; EF%NSTSKIP = 0; EF%STREADY = .false.
    EF%NXP=0; EF%NYP=0; EF%NZP=0; EF%NNODE=0
    EF%NUNK_N=0; EF%NUNK_Q=0; EF%NSEED_N=0; EF%NSEED_Q=0
    EF%NQPT=0; EF%NQMAX_EDGE=0
    EF_DEPO_MODE = .false.
    if (allocated(CPX))  deallocate(CPX)
    if (allocated(CPNB)) deallocate(CPNB)
    if (allocated(CPNN)) deallocate(CPNN)
    if (allocated(CPN))  deallocate(CPN)
    if (allocated(CPQ))  deallocate(CPQ)
    if (allocated(CP_TG)) deallocate(CP_TG)
  end subroutine EFIELD_FREE

  pure real(DP) function MPC_TMAP(L, L2, t) result(s)
    integer,  intent(in) :: L, L2
    real(DP), intent(in) :: t
    if ((L == 2 .and. L2 == 5) .or. (L == 5 .and. L2 == 2)) then
      s = 1.0_DP - t
    else
      s = t
    end if
  end function MPC_TMAP

  pure integer function MPC_LNAT(ST, i, j, k, L, t) result(LN)
    type(Simstat), intent(in) :: ST
    integer,       intent(in) :: i, j, k, L
    real(DP),      intent(in) :: t
    integer  :: nq, LNI(MAXQ_EF+1), q
    integer  :: O1(3), O2(3)
    real(DP) :: TQ(MAXQ_EF)
    call EF_EXPAND_EDGE(ST, i, j, k, L, nq, TQ, LNI)
    LN = LNI(1)
    do q = 1, nq
      if (t >= TQ(q)) then; LN = LNI(q+1); else; exit; end if
    end do
    if (LN < 0) then
      call EF_ENDPT_OFF(L, O1, O2)
      if (t <= 0.5_DP) then
        LN = int(ST%NDLAY(i+O1(1), j+O1(2), k+O1(3)))
      else
        LN = int(ST%NDLAY(i+O2(1), j+O2(2), k+O2(3)))
      end if
    end if
  end function MPC_LNAT

  integer function MPC_LOOK_UP(ST, MGEO, NXP, NYP, NZP, i, j, k, L, t, QREF, &
                               TGTS, NTGT, CHKT) result(MPS)
    type(Simstat), intent(in) :: ST
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: NXP, NYP, NZP, i, j, k, L, QREF, NTGT, TGTS(NTGT), CHKT
    real(DP),      intent(in) :: t
    integer  :: kk, k1, LB, LP
    real(DP) :: s
    logical  :: hasNT, hasT, ISBASE
    hasNT = .false.; hasT = .false.

    if (L == 3) then
      do kk = k, NZP-1
        if (kk == k) then
          call MPC_SCAN_EDGE(ST, i, j, kk, 3, QREF, TGTS, NTGT, hasNT, hasT)
        else
          call MPC_SCAN_EDGE(ST, i, j, kk, 3, -1, TGTS, NTGT, hasNT, hasT)
        end if
        if (hasNT) exit
      end do
    else
      select case (L)
      case (1); LB = 1; LP = 6; ISBASE = .true.
      case (6); LB = 1; LP = 6; ISBASE = .false.
      case (2); LB = 2; LP = 5; ISBASE = .true.
      case (5); LB = 2; LP = 5; ISBASE = .false.
      case (4); LB = 4; LP = 7; ISBASE = .true.
      case (7); LB = 4; LP = 7; ISBASE = .false.
      case default; LB = 0; LP = 0; ISBASE = .true.
      end select
      if (LB > 0) then
        if (ISBASE) then; k1 = k; else; k1 = k + 1; end if
        do kk = k1, NZP-1
          s = MPC_TMAP(L, LP, t)
          call MPC_SCAN_POINT(ST, i, j, kk, LP, s, TGTS, NTGT, hasNT, hasT)
          if (hasNT) exit
          if (kk+1 <= NZP) then
            s = MPC_TMAP(L, LB, t)
            call MPC_SCAN_POINT(ST, i, j, kk+1, LB, s, TGTS, NTGT, hasNT, hasT)
            if (hasNT) exit
          end if
        end do
      end if
    end if

    if (hasNT) then
      MPS = 1
    else if (hasT .and. CHKT > 0) then
      MPS = 2
    else
      MPS = 0
    end if
  end function MPC_LOOK_UP

  !-- Directional etching: releases a waiting moving point when only vacant is above it.
  subroutine MPC_RELEASE_WAIT(EF, ST, MGEO, TGTS, NTGT, CHKT, NREL)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: NTGT, TGTS(NTGT), CHKT
    integer,       intent(out)   :: NREL
    integer :: i, j, k, L, q, ms
    NREL = 0
    if (CHKT <= 0) return
    do L = 1, 7
      do k = 1, EF%NZP
        do j = 1, EF%NYP
          do i = 1, EF%NXP
            do q = 1, MAXQ_EF
              if (EF%MPSQ(i,j,k,L,q) /= 2_1) cycle
              ms = MPC_LOOK_UP(ST, MGEO, EF%NXP, EF%NYP, EF%NZP, &
                               i, j, k, L, EF%TPQ(i,j,k,L,q), q, TGTS, NTGT, CHKT)
              if (ms /= 2) then
                EF%MPSQ(i,j,k,L,q) = int(ms,1)
                if (ms == 0) NREL = NREL + 1
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine MPC_RELEASE_WAIT

  subroutine MPC_SCAN_POINT(ST, i, j, k, L, s, TGTS, NTGT, hasNT, hasT)
    type(Simstat), intent(in)    :: ST
    integer,       intent(in)    :: i, j, k, L, NTGT, TGTS(NTGT)
    real(DP),      intent(in)    :: s
    logical,       intent(inout) :: hasNT, hasT
    integer :: LN
    LN = MPC_LNAT(ST, i, j, k, L, s)
    if (LN == int(LNVAC)) return
    if (IN_TGT(LN, TGTS, NTGT)) then; hasT = .true.; else; hasNT = .true.; end if
  end subroutine MPC_SCAN_POINT

  subroutine MPC_SCAN_EDGE(ST, i, j, k, L, QREF, TGTS, NTGT, hasNT, hasT)
    type(Simstat), intent(in)    :: ST
    integer,       intent(in)    :: i, j, k, L, QREF, NTGT, TGTS(NTGT)
    logical,       intent(inout) :: hasNT, hasT
    integer  :: nq, LNI(MAXQ_EF+1), q, q0, LN
    integer  :: O1(3), O2(3)
    real(DP) :: TQ(MAXQ_EF)
    call EF_EXPAND_EDGE(ST, i, j, k, L, nq, TQ, LNI)
    if (QREF >= 0) then; q0 = QREF + 1; else; q0 = 1; end if
    do q = q0, nq+1
      LN = LNI(q)
      if (LN < 0) then
        call EF_ENDPT_OFF(L, O1, O2)
        LN = int(ST%NDLAY(i+O1(1), j+O1(2), k+O1(3)))
      end if
      if (LN == int(LNVAC)) cycle
      if (IN_TGT(LN, TGTS, NTGT)) then
        hasT = .true.
      else
        hasNT = .true.; return
      end if
    end do
  end subroutine MPC_SCAN_EDGE

  subroutine MPC_DEST(ST, i, j, k, L, q, TGTS, NTGT, TDEST, FOUND)
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: i, j, k, L, q, NTGT, TGTS(NTGT)
    real(DP),      intent(out) :: TDEST
    logical,       intent(out) :: FOUND
    integer  :: nq, LNI(MAXQ_EF+1), O1(3), O2(3), m
    real(DP) :: TQ(MAXQ_EF)
    logical  :: tl, tr
    FOUND = .false.; TDEST = 0.0_DP
    call EF_EXPAND_EDGE(ST, i, j, k, L, nq, TQ, LNI)
    if (q < 1 .or. q > nq) return
    do m = 1, nq+1
      if (LNI(m) < 0) then
        call EF_ENDPT_OFF(L, O1, O2)
        LNI(m) = int(ST%NDLAY(i+O1(1), j+O1(2), k+O1(3)))
      end if
    end do
    tl = IN_TGT(LNI(q),   TGTS, NTGT)
    tr = IN_TGT(LNI(q+1), TGTS, NTGT)
    if (tr .and. LNI(q) == int(LNVAC)) then
      if (q+1 <= nq) then; TDEST = TQ(q+1); else; TDEST = 1.0_DP; end if
      FOUND = .true.
    else if (tl .and. LNI(q+1) == int(LNVAC)) then
      if (q-1 >= 1) then; TDEST = TQ(q-1); else; TDEST = 0.0_DP; end if
      FOUND = .true.
    end if
  end subroutine MPC_DEST

  pure integer function MPC_SEV(ms) result(sv)
    integer, intent(in) :: ms
    select case (ms); case (1); sv = 2; case (2); sv = 1; case default; sv = 0; end select
  end function MPC_SEV

  !-- Directional etching: classifies the moving points of the current list.
  subroutine MPC_CLASSIFY_LIST(EF, ST, MGEO, NMP, MPEK, MPQI, TGTS, NTGT, CHKT, NREL, NDW, NDF)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    integer,       intent(in)    :: NMP, MPEK(4,*), MPQI(*), NTGT, TGTS(NTGT), CHKT
    integer,       intent(out)   :: NREL, NDW, NDF
    integer  :: m, i, j, k, L, q, ms, msd, old
    real(DP) :: t, td
    logical  :: fd
    NREL = 0; NDW = 0; NDF = 0
    do m = 1, NMP
      i = MPEK(1,m); j = MPEK(2,m); k = MPEK(3,m); L = MPEK(4,m); q = MPQI(m) + 1
      if (q < 1 .or. q > MAXQ_EF) cycle
      select case (q)
      case (1); t = ST%SEG(i,j,k,L)%T0
      case (2); t = ST%SEG(i,j,k,L)%T1
      case default; t = ST%SEG(i,j,k,L)%T2
      end select
      if (t < 0.0_DP) cycle
      old = int(EF%MPSQ(i,j,k,L,q))
      ms = MPC_LOOK_UP(ST, MGEO, EF%NXP, EF%NYP, EF%NZP, i, j, k, L, t, q, TGTS, NTGT, CHKT)
      if (L /= 3) then
        call MPC_DEST(ST, i, j, k, L, q, TGTS, NTGT, td, fd)
        if (fd .and. (td <= 0.0_DP .or. td >= 1.0_DP)) then
          msd = MPC_LOOK_UP(ST, MGEO, EF%NXP, EF%NYP, EF%NZP, i, j, k, L, td, -1, TGTS, NTGT, CHKT)
          if (MPC_SEV(msd) > MPC_SEV(ms)) then
            ms = msd
            if (ms == 2) NDW = NDW + 1
            if (ms == 1) NDF = NDF + 1
          end if
        end if
      end if
      EF%MPSQ(i,j,k,L,q) = int(ms,1)
      if (old == 2 .and. ms == 0) NREL = NREL + 1
    end do
  end subroutine MPC_CLASSIFY_LIST

  !-- Builds the domain of the field of deposition and epitaxy (unknowns in vacant).
  subroutine EFIELD_BUILD_DEPO(EF, ST, MGEO, GROW, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    logical,          intent(in)    :: GROW(0:)
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: i, j, k, L, q, nd, nq, LNI(MAXQ_EF+1), oth, VAC
    real(DP) :: TQV(MAXQ_EF)
    logical  :: lv, rv
    IST = 0; MSG = ' '; VAC = int(LNVAC)
    call EFIELD_FREE(EF)
    EF_DEPO_MODE = .true.
    EF%NTG = 1; allocate(EF%TGL(1)); EF%TGL(1) = VAC
    EF%NXP = MGEO%NX + 1; EF%NYP = MGEO%NY + 1; EF%NZP = MGEO%NZ + 1
    EF%NNODE = EF%NXP * EF%NYP * EF%NZP
    allocate(EF%PHIN(EF%NNODE), EF%DEFN(EF%NNODE), EF%SEEDN(EF%NNODE))
    allocate(EF%PHIQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%DEFQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%SEEDQ(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%TPQ  (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    allocate(EF%MPSQ (EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    EF%PHIN = BIGD_EF; EF%DEFN = .false.; EF%SEEDN = .false.
    EF%PHIQ = BIGD_EF; EF%DEFQ = .false.; EF%SEEDQ = .false.
    EF%TPQ  = -1.0_DP; EF%MPSQ = 0_1
    EF%NUNK_N=0; EF%NUNK_Q=0; EF%NSEED_N=0; EF%NSEED_Q=0; EF%NQPT=0; EF%NQMAX_EDGE=0
    do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      nd = EFIELD_NDIDX(EF, i, j, k)
      if (int(ST%NDLAY(i,j,k)) == VAC) then; EF%DEFN(nd) = .true.; EF%NUNK_N = EF%NUNK_N + 1; end if
    end do; end do; end do
    do L = 1, 7
      do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
        call EF_EXPAND_EDGE(ST, i,j,k,L, nq, TQV, LNI)
        if (nq == 0) cycle
        EF%NQPT = EF%NQPT + nq
        if (nq > EF%NQMAX_EDGE) EF%NQMAX_EDGE = nq
        do q = 1, nq
          EF%TPQ(i,j,k,L,q) = TQV(q)
          lv = (LNI(q) == VAC); rv = (LNI(q+1) == VAC)
          if (.not. (lv .or. rv)) cycle
          EF%DEFQ(i,j,k,L,q) = .true.; EF%NUNK_Q = EF%NUNK_Q + 1
          if (lv .and. rv) cycle
          oth = LNI(q+1); if (rv) oth = LNI(q)
          if (oth < lbound(GROW,1) .or. oth > ubound(GROW,1)) cycle
          if (GROW(oth)) then
            EF%SEEDQ(i,j,k,L,q) = .true.; EF%NSEED_Q = EF%NSEED_Q + 1
          end if
        end do
      end do; end do; end do
    end do
    if (EF%NSEED_Q == 0) then
      IST = 147; MSG = '[Depo field] no starting point (no Q point between vacant and a growing material)'
    end if
  end subroutine EFIELD_BUILD_DEPO

  !-- Distance to the starting surface: carries the index of the nearest starting triangle to each point.
  subroutine EFIELD_CP_DEPO(EF, ST, MGEO, MAXSW, NSW, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(in)    :: MAXSW
    integer,          intent(out)   :: NSW, IST
    character(len=*), intent(out)   :: MSG
    integer  :: it, nupd, sx, sy, sz, i0,i1,istp, j0,j1,jstp, k0,k1,kstp, i,j,k,L,q,nq, nd, n, t, g, m
    integer  :: ei,ej,ek, eL, sd, QQ, LNSEG, ni,nj,nk, ai,aj,ak, bi,bj,bk, NCAND(16), nc_
    real(DP) :: XP(3), TT, dnew
    logical  :: ISQ
    IST = 0; MSG = ' '; NSW = 0
    CP_NTRI = 0; CP_NSW = 0; CP_NUNREACH = 0; CP_NORPH = 0
    call EF_TET_INIT()
    call EF_ST_BUILD(EF, ST, MGEO)
    if (.not. allocated(EF%QGMAP)) then
      allocate(EF%QGMAP(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF)); EF%QGMAP = 0
    end if
    if (.not. allocated(EF%QGI)) allocate(EF%QGI(6, 4096))
    call CP_COLLECT_FACES(EF, ST, MGEO)
    if (allocated(CPN)) deallocate(CPN)
    if (allocated(CPQ)) deallocate(CPQ)
    allocate(CPN(EF%NNODE), CPQ(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    CPN = 0; CPQ = 0
    EF%PHIN = BIGD_EF
    where (EF%DEFQ) EF%PHIQ = BIGD_EF
    where (EF%SEEDQ) EF%PHIQ = 0.0_DP
    do t = 1, CP_NTRI
      do m = 1, 3
        g = CP_TG(m, t)
        if (g <= 0) cycle
        do q = EF%QGI(5,g), EF%QGI(6,g)
          if (.not. EF%SEEDQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) cycle
          if (CPQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q) == 0) &
            CPQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q) = t
        end do
      end do
    end do
    do L = 1, 7; do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      do q = 1, MAXQ_EF
        if (.not. EF%SEEDQ(i,j,k,L,q)) cycle
        if (CPQ(i,j,k,L,q) /= 0) cycle
        call QPOS(i,j,k,L,q, XP)
        call CP_ADDTRI(XP, XP, XP, (/ 0, 0, 0 /))
        CPQ(i,j,k,L,q) = CP_NTRI; CP_NORPH = CP_NORPH + 1
      end do
    end do; end do; end do; end do
    do it = 1, MAXSW
      nupd = 0
      do sz = 0,1; do sy = 0,1; do sx = 0,1
        if (sx==0) then; i0=1; i1=EF%NXP; istp=1; else; i0=EF%NXP; i1=1; istp=-1; end if
        if (sy==0) then; j0=1; j1=EF%NYP; jstp=1; else; j0=EF%NYP; j1=1; jstp=-1; end if
        if (sz==0) then; k0=1; k1=EF%NZP; kstp=1; else; k0=EF%NZP; k1=1; kstp=-1; end if
        do k=k0,k1,kstp; do j=j0,j1,jstp; do i=i0,i1,istp
          do L = 1, 7
            nq = 0
            do q = 1, MAXQ_EF; if (EF%TPQ(i,j,k,L,q) >= 0.0_DP) nq = q; end do
            if (nq == 0) cycle
            call EF_EDGE_NODES(i,j,k,L, ai,aj,ak, bi,bj,bk)
            do q = 1, nq
              if (.not. EF%DEFQ(i,j,k,L,q)) cycle
              if (EF%SEEDQ(i,j,k,L,q)) cycle
              nc_ = 0
              if (q == 1) then
                if (IN_RANGE3(ai,aj,ak, EF%NXP,EF%NYP,EF%NZP)) call ADDC(CPN(EFIELD_NDIDX(EF,ai,aj,ak)))
              else
                call ADDC(CPQ(i,j,k,L,q-1))
              end if
              if (q == nq) then
                if (IN_RANGE3(bi,bj,bk, EF%NXP,EF%NYP,EF%NZP)) call ADDC(CPN(EFIELD_NDIDX(EF,bi,bj,bk)))
              else
                call ADDC(CPQ(i,j,k,L,q+1))
              end if
              if (nc_ == 0) cycle
              call QPOS(i,j,k,L,q, XP)
              call BEST(XP, CPQ(i,j,k,L,q), EF%PHIQ(i,j,k,L,q), t, dnew)
              if (t > 0) then
                CPQ(i,j,k,L,q) = t; EF%PHIQ(i,j,k,L,q) = dnew; nupd = nupd + 1
              end if
            end do
          end do
          nd = EFIELD_NDIDX(EF, i,j,k)
          if (.not. EF%DEFN(nd)) cycle
          nc_ = 0
          do n = 1, NNB
            ei = i + EMAP(1,n); ej = j + EMAP(2,n); ek = k + EMAP(3,n)
            eL = EMAP(4,n);     sd = EMAP(5,n)
            if (.not. IN_RANGE3(ei,ej,ek, EF%NXP,EF%NYP,EF%NZP)) cycle
            ni = i + NBR14(1,n); nj = j + NBR14(2,n); nk = k + NBR14(3,n)
            if (.not. IN_RANGE3(ni,nj,nk, EF%NXP,EF%NYP,EF%NZP)) cycle
            call EF_NEAR_ON_EDGE(EF, ST, ei,ej,ek,eL, sd, ISQ, QQ, TT, LNSEG)
            if (ISQ) then
              call ADDC(CPQ(ei,ej,ek,eL,QQ))
            else
              call ADDC(CPN(EFIELD_NDIDX(EF,ni,nj,nk)))
            end if
          end do
          if (nc_ == 0) cycle
          XP = (/ MGEO%X(i), MGEO%Y(j), MGEO%Z(k) /)
          call BEST(XP, CPN(nd), EF%PHIN(nd), t, dnew)
          if (t > 0) then
            CPN(nd) = t; EF%PHIN(nd) = dnew; nupd = nupd + 1
          end if
        end do; end do; end do
      end do; end do; end do
      NSW = it
      if (nupd == 0) exit
    end do
    CP_NSW = NSW
    call CP_CONFIRM()
    do nd = 1, EF%NNODE
      if (EF%DEFN(nd) .and. EF%PHIN(nd) >= BIGD_EF) CP_NUNREACH = CP_NUNREACH + 1
    end do
  contains
    subroutine CP_CONFIRM()
      integer,  parameter :: NBU = 4
      integer  :: nb(3), nblk, tt, b, c, ii, jj, kk, n1, tb, ib(3), m2
      integer,  allocatable :: BOF(:), BTR(:), TBK(:), BFILL(:)
      real(DP), allocatable :: TLO(:,:), THI(:,:), KLO(:,:), KHI(:,:)
      real(DP) :: X0(3), X1(3), X(3), CEN(3), best, d, e, lb2
      CP_NCONF = 0; CP_CONFSKIP = 0
      if (CP_NTRI <= 0) return
      if (.not. CP_FORCE) then
        if (any(EF%DEFQ .and. .not. EF%SEEDQ)) then; CP_CONFSKIP = 1; return; end if
      end if
      X0 = (/ MGEO%X(1), MGEO%Y(1), MGEO%Z(1) /)
      X1 = (/ MGEO%X(EF%NXP), MGEO%Y(EF%NYP), MGEO%Z(EF%NZP) /)
      nb(1) = max(1, (EF%NXP-1)/NBU); nb(2) = max(1, (EF%NYP-1)/NBU); nb(3) = max(1, (EF%NZP-1)/NBU)
      nblk = nb(1)*nb(2)*nb(3)
      allocate(TLO(3,CP_NTRI), THI(3,CP_NTRI), TBK(CP_NTRI), BOF(nblk+1), BFILL(nblk), KLO(3,nblk), KHI(3,nblk))
      BOF = 0; KLO = huge(1.0_DP); KHI = -huge(1.0_DP)
      do tt = 1, CP_NTRI
        TLO(:,tt) = minval(CPX(:,:,tt), dim=2); THI(:,tt) = maxval(CPX(:,:,tt), dim=2)
        CEN = (CPX(:,1,tt) + CPX(:,2,tt) + CPX(:,3,tt))/3.0_DP
        do c = 1, 3
          ib(c) = 1
          if (X1(c) > X0(c)) ib(c) = 1 + int((CEN(c) - X0(c))/(X1(c) - X0(c))*real(nb(c),DP))
          ib(c) = max(1, min(nb(c), ib(c)))
        end do
        b = ib(1) + nb(1)*((ib(2)-1) + nb(2)*(ib(3)-1))
        TBK(tt) = b; BOF(b+1) = BOF(b+1) + 1
        do c = 1, 3
          KLO(c,b) = min(KLO(c,b), TLO(c,tt)); KHI(c,b) = max(KHI(c,b), THI(c,tt))
        end do
      end do
      BOF(1) = 1
      do b = 1, nblk; BOF(b+1) = BOF(b) + BOF(b+1); end do
      allocate(BTR(CP_NTRI)); BFILL = 0
      do tt = 1, CP_NTRI
        b = TBK(tt); BTR(BOF(b) + BFILL(b)) = tt; BFILL(b) = BFILL(b) + 1
      end do
      do kk = 1, EF%NZP; do jj = 1, EF%NYP; do ii = 1, EF%NXP
        n1 = EFIELD_NDIDX(EF, ii,jj,kk)
        if (.not. EF%DEFN(n1)) cycle
        if (EF%PHIN(n1) >= BIGD_EF) cycle
        X = (/ MGEO%X(ii), MGEO%Y(jj), MGEO%Z(kk) /)
        best = EF%PHIN(n1); tb = 0
        do b = 1, nblk
          if (BOF(b+1) == BOF(b)) cycle
          lb2 = 0.0_DP
          do c = 1, 3
            e = max(KLO(c,b) - X(c), 0.0_DP, X(c) - KHI(c,b)); lb2 = lb2 + e*e
          end do
          if (lb2 >= best*best) cycle
          do m2 = BOF(b), BOF(b+1) - 1
            tt = BTR(m2)
            lb2 = 0.0_DP
            do c = 1, 3
              e = max(TLO(c,tt) - X(c), 0.0_DP, X(c) - THI(c,tt)); lb2 = lb2 + e*e
            end do
            if (lb2 >= best*best) cycle
            d = PT_TRI_DIST(X, CPX(:,1,tt), CPX(:,2,tt), CPX(:,3,tt))
            if (d < best) then; best = d; tb = tt; end if
          end do
        end do
        if (tb > 0) then
          if (EF%PHIN(n1) - best > 1.0e-12_DP*max(1.0_DP, best)) CP_NCONF = CP_NCONF + 1
          CPN(n1) = tb; EF%PHIN(n1) = best
        end if
      end do; end do; end do
      deallocate(TLO, THI, TBK, BOF, BFILL, KLO, KHI, BTR)
    end subroutine CP_CONFIRM
    subroutine ADDC(tc)
      integer, intent(in) :: tc
      integer :: c
      if (tc <= 0) return
      do c = 1, nc_; if (NCAND(c) == tc) return; end do
      if (nc_ < size(NCAND)) then; nc_ = nc_ + 1; NCAND(nc_) = tc; end if
    end subroutine ADDC
    subroutine BEST(X, TCUR, DCUR, TB, DB)
      real(DP), intent(in)  :: X(3), DCUR
      integer,  intent(in)  :: TCUR
      integer,  intent(out) :: TB
      real(DP), intent(out) :: DB
      integer  :: c, b, tc, tn
      real(DP) :: dd, dlim
      TB = 0; DB = DCUR
      dlim = DCUR - 1.0d-12*max(1.0_DP, abs(DCUR))
      if (DCUR >= BIGD_EF) dlim = BIGD_EF
      if (nc_ == 1 .and. NCAND(1) == TCUR .and. DCUR < BIGD_EF) return
      do c = 1, nc_
        tc = NCAND(c)
        dd = PT_TRI_DIST(X, CPX(:,1,tc), CPX(:,2,tc), CPX(:,3,tc))
        if (dd < dlim .and. dd < DB) then; DB = dd; TB = tc; end if
        do b = 1, CPNN(tc)
          tn = CPNB(b,tc)
          dd = PT_TRI_DIST(X, CPX(:,1,tn), CPX(:,2,tn), CPX(:,3,tn))
          if (dd < dlim .and. dd < DB) then; DB = dd; TB = tn; end if
        end do
      end do
    end subroutine BEST
    subroutine QPOS(i_, j_, k_, L_, q_, X)
      integer,  intent(in)  :: i_, j_, k_, L_, q_
      real(DP), intent(out) :: X(3)
      integer  :: a1,a2,a3, b1,b2,b3
      real(DP) :: tq, XA(3), XB(3)
      call EF_EDGE_NODES(i_,j_,k_,L_, a1,a2,a3, b1,b2,b3)
      tq = EF%TPQ(i_,j_,k_,L_,q_)
      XA = (/ MGEO%X(a1), MGEO%Y(a2), MGEO%Z(a3) /)
      XB = (/ MGEO%X(b1), MGEO%Y(b2), MGEO%Z(b3) /)
      X = XA + tq*(XB - XA)
    end subroutine QPOS
  end subroutine EFIELD_CP_DEPO

  logical function EF_ST_ISFIX(EF, REF) result(F)
    type(Efield), intent(in) :: EF
    integer,      intent(in) :: REF
    integer :: g, q, n
    F = .false.
    if (REF > 0) then
      F = GEO_FIXN(REF)
    else if (REF < 0) then
      g = -REF; n = 0; F = .true.
      do q = EF%QGI(5,g), EF%QGI(6,g)
        if (.not. EF%DEFQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) cycle
        n = n + 1
        if (.not. GEO_FIXQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q)) F = .false.
      end do
      if (n == 0) F = .false.
    end if
  end function EF_ST_ISFIX

  !-- Geometric shortest-path method for deposition and epitaxy.
  subroutine EFIELD_GEO_DEPO(EF, ST, MGEO, NSW, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(out)   :: NSW, IST
    character(len=*), intent(out)   :: MSG
    real(DP), allocatable :: DN(:), DQ(:,:,:,:,:), DMH(:)
    integer,  allocatable :: NUH(:), BOF(:), BTR(:), BFILL(:)
    integer  :: i, j, k, L, q, nd, nb(3), nblk, tt, lo(3), hi(3), ib, jb, kb, b, n1, nosc, vis
    real(DP) :: X0(3), X1(3), X(3), hmin, EPSL, RHO, XA(3), XB(3), tq
    logical  :: conv
    integer, save :: gseq = 0
    logical, allocatable :: UQ(:,:,:), MVN(:), MVQ(:,:,:,:,:)
    logical  :: nodeq
    IST = 0; MSG = ' '; NSW = 0
    GEO_NW = 0; GEO_GN = 0; GEO_GQ = 0; GEO_MN = 0; GEO_MQ = 0; GEO_EXC = 0; GEO_SHORT = 0
    GEO_BLK = 0
    GEO_LOWN = 0; GEO_LOWQ = 0; GEO_MINN = 0.0_DP; GEO_MINQ = 0.0_DP; GEO_MAXN = 0.0_DP; GEO_MAXQ = 0.0_DP
    if (allocated(GEO_FIXN)) deallocate(GEO_FIXN)
    if (allocated(GEO_FIXQ)) deallocate(GEO_FIXQ)
    GEO_ON = .false.
    CP_FORCE = .true.
    call EFIELD_CP_DEPO(EF, ST, MGEO, 30, NSW, IST, MSG)
    CP_FORCE = .false.
    if (IST /= 0) return
    if (EF_DEPO_MODE) then
      call GEO_COLLECT_WALLS(EF, ST, MGEO)
      if (GEO_NW == 0) return
    else
      where (EF%PHIN < BIGD_EF) EF%PHIN = EF%PHIN*GEO_FR
      where (EF%DEFQ .and. EF%PHIQ < BIGD_EF) EF%PHIQ = EF%PHIQ*GEO_FR
      call GEO_COLLECT_WALLS_ETCH(EF, ST, MGEO)
    end if
    hmin = min(minval(MGEO%X(2:EF%NXP) - MGEO%X(1:EF%NXP-1)), minval(MGEO%Y(2:EF%NYP) - MGEO%Y(1:EF%NYP-1)), &
               minval(MGEO%Z(2:EF%NZP) - MGEO%Z(1:EF%NZP-1)))
    EPSL = 1.0d-7*hmin; RHO = 1.0d-3*hmin
    X0 = (/ MGEO%X(1), MGEO%Y(1), MGEO%Z(1) /)
    X1 = (/ MGEO%X(EF%NXP), MGEO%Y(EF%NYP), MGEO%Z(EF%NZP) /)
    nb(1) = max(1, (EF%NXP-1)/2); nb(2) = max(1, (EF%NYP-1)/2); nb(3) = max(1, (EF%NZP-1)/2)
    nblk = nb(1)*nb(2)*nb(3)
    allocate(BOF(nblk+1), BFILL(nblk)); BOF = 0
    do n1 = 1, 2
      if (n1 == 2) then
        do b = nblk, 1, -1; BOF(b+1) = BOF(b); end do
        BOF(1) = 0
        do b = 1, nblk; BOF(b+1) = BOF(b+1) + BOF(b); end do
        allocate(BTR(max(BOF(nblk+1),1))); BFILL = 0
      end if
      do tt = 1, GEO_NW
        call BOXRANGE(minval(GWX(:,:,tt), dim=2), maxval(GWX(:,:,tt), dim=2), lo, hi)
        do kb = lo(3), hi(3); do jb = lo(2), hi(2); do ib = lo(1), hi(1)
          b = ib + (jb-1)*nb(1) + (kb-1)*nb(1)*nb(2)
          if (n1 == 1) then
            BOF(b) = BOF(b) + 1
          else
            BFILL(b) = BFILL(b) + 1; BTR(BOF(b) + BFILL(b)) = tt
          end if
        end do; end do; end do
      end do
    end do
    allocate(GEO_FIXN(EF%NNODE), GEO_FIXQ(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF))
    GEO_FIXN = .false.; GEO_FIXQ = .false.
    DN = EF%PHIN; DQ = EF%PHIQ
    block
      integer :: NC, NSR, LS, OFF(3)
      allocate(UQ(EF%NXP, EF%NYP, EF%NZP)); UQ = .false.
      do k = 1, EF%NZP - 1; do j = 1, EF%NYP - 1; do i = 1, EF%NXP - 1
        do NC = 1, 6
          do NSR = 0, 5
            call RIDGE_EDGE(NC, NSR, LS, OFF)
            if (any(EF%TPQ(i+OFF(1), j+OFF(2), k+OFF(3), abs(LS), :) >= 0.0_DP)) UQ(i,j,k) = .true.
          end do
        end do
      end do; end do; end do
      allocate(MVN(EF%NNODE), MVQ(EF%NXP, EF%NYP, EF%NZP, 7, MAXQ_EF)); MVN = .false.; MVQ = .false.
    end block
    do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      nd = EFIELD_NDIDX(EF, i, j, k)
      if (.not. EF%DEFN(nd)) cycle
      if (EF%PHIN(nd) >= BIGD_EF .or. CPN(nd) <= 0) then; EF%PHIN(nd) = BIGD_EF; GEO_MN = GEO_MN + 1; cycle; end if
      X = (/ MGEO%X(i), MGEO%Y(j), MGEO%Z(k) /)
      nodeq = any(UQ(max(i-1,1):min(i,EF%NXP-1), max(j-1,1):min(j,EF%NYP-1), max(k-1,1):min(k,EF%NZP-1)))
      if (nodeq) then; EF%PHIN(nd) = BIGD_EF; GEO_MN = GEO_MN + 1; cycle; end if
      GEO_KIND = 1
      call VISIBLE(X, CPN(nd), vis)
      if (nodeq) then
        if (vis == 1) MVN(nd) = .true.
        EF%PHIN(nd) = BIGD_EF; GEO_MN = GEO_MN + 1; cycle
      end if
      if (vis == 1) then
        GEO_FIXN(nd) = .true.; GEO_GN = GEO_GN + 1
      else
        EF%PHIN(nd) = BIGD_EF; GEO_MN = GEO_MN + 1
      end if
    end do; end do; end do
    do L = 1, 7; do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      do q = 1, MAXQ_EF
        if (.not. EF%DEFQ(i,j,k,L,q)) cycle
        if (EF%SEEDQ(i,j,k,L,q)) cycle
        if (EF%PHIQ(i,j,k,L,q) >= BIGD_EF .or. CPQ(i,j,k,L,q) <= 0) then
          EF%PHIQ(i,j,k,L,q) = BIGD_EF; GEO_MQ = GEO_MQ + 1; cycle
        end if
        call EF_EDGE_NODES(i,j,k,L, lo(1),lo(2),lo(3), hi(1),hi(2),hi(3))
        XA = (/ MGEO%X(lo(1)), MGEO%Y(lo(2)), MGEO%Z(lo(3)) /); XB = (/ MGEO%X(hi(1)), MGEO%Y(hi(2)), MGEO%Z(hi(3)) /)
        tq = EF%TPQ(i,j,k,L,q); X = XA + tq*(XB - XA)
        EF%PHIQ(i,j,k,L,q) = BIGD_EF; GEO_MQ = GEO_MQ + 1
      end do
    end do; end do; end do; end do
    GEO_ON = .true.
    allocate(DMH(16), NUH(16))
    call EFIELD_SOLVE(EF, ST, MGEO, 16, NSW, DMH, NUH, conv, nosc, IST, MSG)
    GEO_ON = .false.
    GEO_MINN = huge(1.0_DP); GEO_MINQ = huge(1.0_DP)
    do nd = 1, EF%NNODE
      if (.not. EF%DEFN(nd) .or. GEO_FIXN(nd)) cycle
      if (EF%PHIN(nd) >= BIGD_EF .or. DN(nd) >= BIGD_EF) cycle
      GEO_MINN = min(GEO_MINN, EF%PHIN(nd) - DN(nd)); GEO_MAXN = max(GEO_MAXN, EF%PHIN(nd) - DN(nd))
      if (EF%PHIN(nd) - DN(nd) < -0.1_DP) GEO_LOWN = GEO_LOWN + 1
    end do
    do L = 1, 7; do k = 1, EF%NZP; do j = 1, EF%NYP; do i = 1, EF%NXP
      do q = 1, MAXQ_EF
        if (.not. EF%DEFQ(i,j,k,L,q) .or. EF%SEEDQ(i,j,k,L,q) .or. GEO_FIXQ(i,j,k,L,q)) cycle
        if (EF%PHIQ(i,j,k,L,q) >= BIGD_EF .or. DQ(i,j,k,L,q) >= BIGD_EF) cycle
        GEO_MINQ = min(GEO_MINQ, EF%PHIQ(i,j,k,L,q) - DQ(i,j,k,L,q)); GEO_MAXQ = max(GEO_MAXQ, EF%PHIQ(i,j,k,L,q) - DQ(i,j,k,L,q))
        if (EF%PHIQ(i,j,k,L,q) - DQ(i,j,k,L,q) < -0.1_DP) GEO_LOWQ = GEO_LOWQ + 1
      end do
    end do; end do; end do; end do
    if (GEO_MINN > 1.0d100) GEO_MINN = 0.0_DP
    if (GEO_MINQ > 1.0d100) GEO_MINQ = 0.0_DP
    deallocate(GEO_FIXN, GEO_FIXQ, BOF, BTR, BFILL)
    if (.not. conv .and. len_trim(MSG) == 0) MSG = '[geo] mesh part not converged'
  contains
    subroutine BOXRANGE(PLO, PHI, lo3, hi3)
      real(DP), intent(in)  :: PLO(3), PHI(3)
      integer,  intent(out) :: lo3(3), hi3(3)
      integer :: cc
      do cc = 1, 3
        lo3(cc) = 1; hi3(cc) = 1
        if (X1(cc) > X0(cc)) then
          lo3(cc) = 1 + int((PLO(cc) - EPSL - X0(cc))/(X1(cc) - X0(cc))*real(nb(cc),DP))
          hi3(cc) = 1 + int((PHI(cc) + EPSL - X0(cc))/(X1(cc) - X0(cc))*real(nb(cc),DP))
        end if
        lo3(cc) = max(1, min(nb(cc), lo3(cc))); hi3(cc) = max(1, min(nb(cc), hi3(cc)))
      end do
    end subroutine BOXRANGE
    subroutine VISIBLE(XP, TRI, V)
      real(DP), intent(in)  :: XP(3)
      integer,  intent(in)  :: TRI
      integer,  intent(out) :: V
      real(DP) :: PC(3), U(3), LEN, XS(3), PS(3), dfull, dtrim
      integer  :: l3(3), h3(3), i2, j2, k2, b2, m2, t2
      logical  :: touch, inpl
      V = 1; inpl = .false.
      call PT_TRI_CLOSEST(XP, CPX(:,1,TRI), CPX(:,2,TRI), CPX(:,3,TRI), PC)
      U = PC - XP; LEN = sqrt(dot_product(U,U))
      if (LEN <= EPSL) return
      if (LEN <= 2.0_DP*RHO) then; V = 0; GEO_SHORT = GEO_SHORT + 1; return; end if
      U = U/LEN; XS = XP + RHO*U; PS = PC - RHO*U
      call BOXRANGE(min(XP, PC), max(XP, PC), l3, h3)
      touch = .false.
      do k2 = l3(3), h3(3); do j2 = l3(2), h3(2); do i2 = l3(1), h3(1)
        b2 = i2 + (j2-1)*nb(1) + (k2-1)*nb(1)*nb(2)
        do m2 = BOF(b2) + 1, BOF(b2+1)
          t2 = BTR(m2)
          dfull = SEG_TRI_DIST(XP, PC, GWX(:,1,t2), GWX(:,2,t2), GWX(:,3,t2))
          if (dfull > EPSL) cycle
          dtrim = SEG_TRI_DIST(XS, PS, GWX(:,1,t2), GWX(:,2,t2), GWX(:,3,t2))
          if (dtrim <= EPSL) then
            block
              real(DP) :: sa, sb
              sa = dot_product(XS - GWX(:,1,t2), GWN(:,t2)); sb = dot_product(PS - GWX(:,1,t2), GWN(:,t2))
              if (sa >= -EPSL .and. sb >= -EPSL) then
                if (abs(sa) <= EPSL .and. abs(sb) <= EPSL) then
                  inpl = .true.
                else
                  touch = .true.
                end if
                cycle
              end if
              V = 0
              if ((sa > EPSL .and. sb < -EPSL) .or. (sa < -EPSL .and. sb > EPSL)) then
                GEO_BLK(1,GEO_KIND) = GEO_BLK(1,GEO_KIND) + 1
              else
                GEO_BLK(3,GEO_KIND) = GEO_BLK(3,GEO_KIND) + 1
              end if
            end block
            return
          end if
          touch = .true.
        end do
      end do; end do; end do
      if (touch) GEO_EXC = GEO_EXC + 1
      if (inpl) GEO_BLK(2,GEO_KIND) = GEO_BLK(2,GEO_KIND) + 1
    end subroutine VISIBLE
    pure function CROSS3(a3, b3) result(c3)
      real(DP), intent(in) :: a3(3), b3(3)
      real(DP) :: c3(3)
      c3 = (/ a3(2)*b3(3)-a3(3)*b3(2), a3(3)*b3(1)-a3(1)*b3(3), a3(1)*b3(2)-a3(2)*b3(1) /)
    end function CROSS3
  end subroutine EFIELD_GEO_DEPO

  !-- Geometric shortest-path method for isotropic etching (used when all target layers have the same rate).
  subroutine EFIELD_GEO_ETCH(EF, ST, MGEO, USED, NSW, IST, MSG)
    type(Efield),     intent(inout) :: EF
    type(Simstat),    intent(in)    :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    integer,          intent(out)   :: USED, NSW, IST
    character(len=*), intent(out)   :: MSG
    integer  :: g, i, j
    real(DP) :: r, rmin, rmax
    USED = 0; NSW = 0; IST = 0; MSG = ' '; GEO_USED = 0
    if (EF_DEPO_MODE .or. EF%NTG < 1) return
    rmin = huge(1.0_DP); rmax = -huge(1.0_DP)
    do g = 1, EF%NTG
      do j = 1, EF%NYP; do i = 1, EF%NXP
        r = EF_RATE(EF, EF%TGL(g), MGEO%X(i), MGEO%Y(j))
        rmin = min(rmin, r); rmax = max(rmax, r)
      end do; end do
    end do
    if (rmax > rmin .or. rmin <= 0.0_DP) return
    GEO_FR = 1.0_DP/rmin
    call EFIELD_GEO_DEPO(EF, ST, MGEO, NSW, IST, MSG)
    GEO_FR = 1.0_DP
    USED = 1; GEO_USED = 1
  end subroutine EFIELD_GEO_ETCH

  subroutine GEO_COLLECT_WALLS_ETCH(EF, ST, MGEO)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Celldata) :: CL
    integer  :: ii, jj, kk, NCL, NSR, LS, OFF(3), qq, tt, v, nt, TL(256), f0, ref(4), MSV, RSV, ist2, nf, a, b, c, c2
    integer  :: SCHK(0:1), SOVL(0:1), SOK(0:1), SNG(0:1), r3(3), nn
    integer(8), allocatable :: KEY(:), K2(:)
    integer,  allocatable :: ORD(:)
    logical,  allocatable :: FTG(:), T2(:)
    real(DP), allocatable :: FX(:,:,:), X2(:,:,:), FNR(:,:), N2(:,:)
    real(DP) :: TV(3,4,256), nv(3), nl
    character(len=256) :: MSG2
    logical  :: HASQ, HASW, BAD, okf
    integer(8), parameter :: SH = 2097152_8
    integer, parameter :: FV(3,4) = reshape((/ 2,3,4, 1,3,4, 1,2,4, 1,2,3 /), (/ 3, 4 /))
    nf = 0; GEO_NW = 0
    allocate(FX(3, 3, 4096), KEY(4096), FNR(3, 4096), FTG(4096))
    if (allocated(GWX)) deallocate(GWX)
    if (allocated(GWN)) deallocate(GWN)
    call TD6_PUSH()
    MSV = G6_MODE; RSV = G6_REC_IN
    SCHK = G6_ADD_CHK; SOVL = G6_ADD_OVL; SOK = G6_ADD_OK; SNG = G6_ADD_NG
    G6_MODE = 0; G6_REC_IN = 0; G6_FIELD_ON = .true.
    do kk = 1, EF%NZP - 1; do jj = 1, EF%NYP - 1; do ii = 1, EF%NXP - 1
      do NCL = 1, 6
        HASQ = .false.; HASW = .false.
        do NSR = 0, 5
          call RIDGE_EDGE(NCL, NSR, LS, OFF)
          do qq = 1, MAXQ_EF
            if (EF%TPQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq) >= 0.0_DP) HASQ = .true.
            if (EF%DEFQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq) .and. &
                .not. EF%SEEDQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq)) HASW = .true.
          end do
        end do
        if (.not. (HASQ .and. HASW)) cycle
        call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, ii, jj, kk, NCL, CL, ist2, MSG2)
        if (ist2 == 0) call CONVERT_EDGE_TO_RIDGE(CL, NCL, ist2, MSG2)
        BAD = (ist2 /= 0)
        if (.not. BAD) then
          f0 = G6_FAIL
          call TETRA_DIVISION(CL, TV, TL, nt, 256, ist2, MSG2, CEPS=EF_CEPS, IJKN=(/ ii, jj, kk, NCL /))
          BAD = (ist2 /= 0 .or. G6_FAIL > f0)
        end if
        if (BAD) cycle
        do tt = 1, nt
          if (TL(tt) == int(LNVAC)) cycle
          do v = 1, 4
            call EF_ST_REF(EF, CL, ii, jj, kk, NCL, TV(:,v,tt), ref(v))
          end do
          do a = 1, 4
            okf = .true.
            do b = 1, 3
              r3(b) = ref(FV(b,a))
              if (r3(b) >= 0) then; okf = .false.; exit; end if
            end do
            if (.not. okf) cycle
            if (nf >= size(KEY)) then
              nn = size(KEY)
              allocate(K2(2*nn), X2(3,3,2*nn), N2(3,2*nn), T2(2*nn))
              K2(1:nn) = KEY; X2(:,:,1:nn) = FX; N2(:,1:nn) = FNR; T2(1:nn) = FTG
              call move_alloc(K2, KEY); call move_alloc(X2, FX); call move_alloc(N2, FNR); call move_alloc(T2, FTG)
            end if
            nf = nf + 1
            do b = 1, 3; r3(b) = -r3(b); FX(:,b,nf) = TV(:,FV(b,a),tt); end do
            nv(1) = (FX(2,2,nf)-FX(2,1,nf))*(FX(3,3,nf)-FX(3,1,nf)) - (FX(3,2,nf)-FX(3,1,nf))*(FX(2,3,nf)-FX(2,1,nf))
            nv(2) = (FX(3,2,nf)-FX(3,1,nf))*(FX(1,3,nf)-FX(1,1,nf)) - (FX(1,2,nf)-FX(1,1,nf))*(FX(3,3,nf)-FX(3,1,nf))
            nv(3) = (FX(1,2,nf)-FX(1,1,nf))*(FX(2,3,nf)-FX(2,1,nf)) - (FX(2,2,nf)-FX(2,1,nf))*(FX(1,3,nf)-FX(1,1,nf))
            nl = sqrt(dot_product(nv,nv)); if (nl > 0.0_DP) nv = nv/nl
            if (dot_product(nv, TV(:,a,tt) - FX(:,1,nf)) > 0.0_DP) nv = -nv
            FNR(:,nf) = nv; FTG(nf) = IN_TGT(TL(tt), EF%TGL, EF%NTG)
            call SORT3(r3)
            KEY(nf) = (int(r3(1),8)*SH + int(r3(2),8))*SH + int(r3(3),8)
          end do
        end do
      end do
    end do; end do; end do
    G6_FIELD_ON = .false.; G6_MODE = MSV; G6_REC_IN = RSV
    G6_ADD_CHK = SCHK; G6_ADD_OVL = SOVL; G6_ADD_OK = SOK; G6_ADD_NG = SNG
    call TD6_POP()
    allocate(ORD(max(nf,1)), GWX(3,3,max(nf,1)), GWN(3,max(nf,1)))
    call ISORT8(KEY, nf, ORD)
    a = 1
    do while (a <= nf)
      b = a
      do while (b < nf)
        if (KEY(ORD(b+1)) /= KEY(ORD(a))) exit
        b = b + 1
      end do
      if (b == a + 1) then
        c = ORD(a); c2 = ORD(b)
        if (FTG(c) .neqv. FTG(c2)) then
          if (FTG(c)) then; c = ORD(b); c2 = ORD(a); end if
          if (TRI_AREA(FX(:,1,c), FX(:,2,c), FX(:,3,c)) > 1.0d-12) then
            GEO_NW = GEO_NW + 1; GWX(:,:,GEO_NW) = FX(:,:,c); GWN(:,GEO_NW) = FNR(:,c)
          end if
        end if
      end if
      a = b + 1
    end do
    deallocate(KEY, ORD, FX, FNR, FTG)
  end subroutine GEO_COLLECT_WALLS_ETCH

  subroutine GEO_COLLECT_WALLS(EF, ST, MGEO)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Celldata) :: CL
    integer  :: ii, jj, kk, NCL, NSR, LS, OFF(3), qq, tt, v, nt, TL(256), f0, ref(4), MSV, RSV, ist2, nf, a, b, c
    integer  :: SCHK(0:1), SOVL(0:1), SOK(0:1), SNG(0:1), r3(3), nn, nseed
    integer(8), allocatable :: KEY(:), K2(:)
    integer,  allocatable :: ORD(:)
    real(DP), allocatable :: FX(:,:,:), X2(:,:,:), FNR(:,:), N2(:,:)
    real(DP) :: nv(3), nl
    real(DP) :: TV(3,4,256), tv1
    character(len=256) :: MSG2
    logical  :: HASQ, HASW, BAD, fixf, okf
    integer(8), parameter :: SH = 2097152_8
    integer, parameter :: FV(3,4) = reshape((/ 2,3,4, 1,3,4, 1,2,4, 1,2,3 /), (/ 3, 4 /))
    nf = 0; GEO_NW = 0
    allocate(FX(3, 3, 4096), KEY(4096), FNR(3, 4096))
    if (allocated(GWX)) deallocate(GWX)
    if (allocated(GWN)) deallocate(GWN)
    call TD6_PUSH()
    MSV = G6_MODE; RSV = G6_REC_IN
    SCHK = G6_ADD_CHK; SOVL = G6_ADD_OVL; SOK = G6_ADD_OK; SNG = G6_ADD_NG
    G6_MODE = 0; G6_REC_IN = 0; G6_FIELD_ON = .true.
    do kk = 1, EF%NZP - 1; do jj = 1, EF%NYP - 1; do ii = 1, EF%NXP - 1
      do NCL = 1, 6
        HASQ = .false.; HASW = .false.
        do NSR = 0, 5
          call RIDGE_EDGE(NCL, NSR, LS, OFF)
          do qq = 1, MAXQ_EF
            if (EF%TPQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq) >= 0.0_DP) HASQ = .true.
            if (EF%DEFQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq) .and. &
                .not. EF%SEEDQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq)) HASW = .true.
          end do
        end do
        if (.not. (HASQ .and. HASW)) cycle
        call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, ii, jj, kk, NCL, CL, ist2, MSG2)
        if (ist2 == 0) call CONVERT_EDGE_TO_RIDGE(CL, NCL, ist2, MSG2)
        BAD = (ist2 /= 0)
        if (.not. BAD) then
          f0 = G6_FAIL
          call TETRA_DIVISION(CL, TV, TL, nt, 256, ist2, MSG2, CEPS=EF_CEPS, IJKN=(/ ii, jj, kk, NCL /))
          BAD = (ist2 /= 0 .or. G6_FAIL > f0)
        end if
        if (BAD) cycle
        do tt = 1, nt
          if (TL(tt) == int(LNVAC)) cycle
          do v = 1, 4
            call EF_ST_REF(EF, CL, ii, jj, kk, NCL, TV(:,v,tt), ref(v))
          end do
          do a = 1, 4
            okf = .true.; nseed = 0
            do b = 1, 3
              r3(b) = ref(FV(b,a))
              if (r3(b) >= 0) then; okf = .false.; exit; end if
              call EF_ST_GET(EF, r3(b), tv1, fixf)
              if (fixf) then
                nseed = nseed + 1
              else if (.not. GROUP_HAS_DEF(-r3(b))) then
                okf = .false.; exit
              end if
            end do
            if (.not. okf .or. nseed == 3) cycle
            if (nf >= size(KEY)) then
              nn = size(KEY)
              allocate(K2(2*nn), X2(3,3,2*nn), N2(3,2*nn))
              K2(1:nn) = KEY; X2(:,:,1:nn) = FX; N2(:,1:nn) = FNR
              call move_alloc(K2, KEY); call move_alloc(X2, FX); call move_alloc(N2, FNR)
            end if
            nf = nf + 1
            do b = 1, 3; r3(b) = -r3(b); FX(:,b,nf) = TV(:,FV(b,a),tt); end do
            nv(1) = (FX(2,2,nf)-FX(2,1,nf))*(FX(3,3,nf)-FX(3,1,nf)) - (FX(3,2,nf)-FX(3,1,nf))*(FX(2,3,nf)-FX(2,1,nf))
            nv(2) = (FX(3,2,nf)-FX(3,1,nf))*(FX(1,3,nf)-FX(1,1,nf)) - (FX(1,2,nf)-FX(1,1,nf))*(FX(3,3,nf)-FX(3,1,nf))
            nv(3) = (FX(1,2,nf)-FX(1,1,nf))*(FX(2,3,nf)-FX(2,1,nf)) - (FX(2,2,nf)-FX(2,1,nf))*(FX(1,3,nf)-FX(1,1,nf))
            nl = sqrt(dot_product(nv,nv)); if (nl > 0.0_DP) nv = nv/nl
            if (dot_product(nv, TV(:,a,tt) - FX(:,1,nf)) > 0.0_DP) nv = -nv
            FNR(:,nf) = nv
            call SORT3(r3)
            KEY(nf) = (int(r3(1),8)*SH + int(r3(2),8))*SH + int(r3(3),8)
          end do
        end do
      end do
    end do; end do; end do
    G6_FIELD_ON = .false.; G6_MODE = MSV; G6_REC_IN = RSV
    G6_ADD_CHK = SCHK; G6_ADD_OVL = SOVL; G6_ADD_OK = SOK; G6_ADD_NG = SNG
    call TD6_POP()
    allocate(ORD(max(nf,1)), GWX(3,3,max(nf,1)), GWN(3,max(nf,1)))
    call ISORT8(KEY, nf, ORD)
    a = 1
    do while (a <= nf)
      b = a
      do while (b < nf)
        if (KEY(ORD(b+1)) /= KEY(ORD(a))) exit
        b = b + 1
      end do
      if (b == a) then
        c = ORD(a)
        if (TRI_AREA(FX(:,1,c), FX(:,2,c), FX(:,3,c)) > 1.0d-12) then
          GEO_NW = GEO_NW + 1; GWX(:,:,GEO_NW) = FX(:,:,c); GWN(:,GEO_NW) = FNR(:,c)
        end if
      end if
      a = b + 1
    end do
    deallocate(KEY, ORD, FX, FNR)
  contains
    logical function GROUP_HAS_DEF(g) result(H)
      integer, intent(in) :: g
      integer :: q2
      H = .false.
      do q2 = EF%QGI(5,g), EF%QGI(6,g)
        if (EF%DEFQ(EF%QGI(1,g), EF%QGI(2,g), EF%QGI(3,g), EF%QGI(4,g), q2)) H = .true.
      end do
    end function GROUP_HAS_DEF
  end subroutine GEO_COLLECT_WALLS

  subroutine PT_TRI_CLOSEST(P, A, B, C, PC)
    real(DP), intent(in)  :: P(3), A(3), B(3), C(3)
    real(DP), intent(out) :: PC(3)
    real(DP) :: u(3), v(3), w(3), nn, nrm(3), h, Pp(3), d00, d01, d11, d20, d21, den, bv, bw, best, d, Q3(3)
    integer  :: m
    u = B - A; v = C - A
    nrm = (/ u(2)*v(3)-u(3)*v(2), u(3)*v(1)-u(1)*v(3), u(1)*v(2)-u(2)*v(1) /)
    nn = dot_product(nrm, nrm)
    if (nn > 1.0d-24*max(dot_product(u,u)*dot_product(v,v), 1.0d-300)) then
      h = dot_product(P - A, nrm)/nn
      Pp = P - h*nrm
      w = Pp - A
      d00 = dot_product(u,u); d01 = dot_product(u,v); d11 = dot_product(v,v)
      d20 = dot_product(w,u); d21 = dot_product(w,v)
      den = d00*d11 - d01*d01
      bv = (d11*d20 - d01*d21)/den
      bw = (d00*d21 - d01*d20)/den
      if (bv >= 0.0_DP .and. bw >= 0.0_DP .and. bv + bw <= 1.0_DP) then
        PC = Pp; return
      end if
    end if
    best = huge(1.0_DP); PC = A
    do m = 1, 3
      if (m == 1) then; call SEGPT(A, B); else if (m == 2) then; call SEGPT(B, C); else; call SEGPT(C, A); end if
      d = dot_product(P - Q3, P - Q3)
      if (d < best) then; best = d; PC = Q3; end if
    end do
  contains
    subroutine SEGPT(S1, S2)
      real(DP), intent(in) :: S1(3), S2(3)
      real(DP) :: e(3), ee, tp
      e = S2 - S1; ee = dot_product(e,e); tp = 0.0_DP
      if (ee > 0.0_DP) tp = min(1.0_DP, max(0.0_DP, dot_product(P - S1, e)/ee))
      Q3 = S1 + tp*e
    end subroutine SEGPT
  end subroutine PT_TRI_CLOSEST

  pure real(DP) function SEG_SEG_DIST(P0, P1, Q0, Q1) result(d)
    real(DP), intent(in) :: P0(3), P1(3), Q0(3), Q1(3)
    real(DP) :: u(3), v(3), w(3), a, b, c, dd, e, den, s, tt
    u = P1 - P0; v = Q1 - Q0; w = P0 - Q0
    a = dot_product(u,u); b = dot_product(u,v); c = dot_product(v,v); dd = dot_product(u,w); e = dot_product(v,w)
    den = a*c - b*b
    d = min(PT_SEG_DIST(P0, Q0, Q1), PT_SEG_DIST(P1, Q0, Q1), PT_SEG_DIST(Q0, P0, P1), PT_SEG_DIST(Q1, P0, P1))
    if (den > 1.0d-14*max(a*c, 1.0d-300)) then
      s = (b*e - c*dd)/den; tt = (a*e - b*dd)/den
      if (s > 0.0_DP .and. s < 1.0_DP .and. tt > 0.0_DP .and. tt < 1.0_DP) &
        d = min(d, sqrt(dot_product(w + s*u - tt*v, w + s*u - tt*v)))
    end if
  end function SEG_SEG_DIST

  pure real(DP) function SEG_TRI_DIST(P0, P1, A, B, C) result(d)
    real(DP), intent(in) :: P0(3), P1(3), A(3), B(3), C(3)
    real(DP) :: u(3), v(3), nrm(3), s0, s1, tp, X(3), w(3), d00, d01, d11, d20, d21, den, bv, bw
    d = min(PT_TRI_DIST(P0, A, B, C), PT_TRI_DIST(P1, A, B, C), SEG_SEG_DIST(P0, P1, A, B), &
            SEG_SEG_DIST(P0, P1, B, C), SEG_SEG_DIST(P0, P1, C, A))
    u = B - A; v = C - A
    nrm = (/ u(2)*v(3)-u(3)*v(2), u(3)*v(1)-u(1)*v(3), u(1)*v(2)-u(2)*v(1) /)
    s0 = dot_product(P0 - A, nrm); s1 = dot_product(P1 - A, nrm)
    if ((s0 > 0.0_DP .and. s1 < 0.0_DP) .or. (s0 < 0.0_DP .and. s1 > 0.0_DP)) then
      tp = s0/(s0 - s1); X = P0 + tp*(P1 - P0); w = X - A
      d00 = dot_product(u,u); d01 = dot_product(u,v); d11 = dot_product(v,v)
      d20 = dot_product(w,u); d21 = dot_product(w,v)
      den = d00*d11 - d01*d01
      if (den > 0.0_DP) then
        bv = (d11*d20 - d01*d21)/den; bw = (d00*d21 - d01*d20)/den
        if (bv >= 0.0_DP .and. bw >= 0.0_DP .and. bv + bw <= 1.0_DP) d = 0.0_DP
      end if
    end if
  end function SEG_TRI_DIST

  subroutine CP_COLLECT_FACES(EF, ST, MGEO)
    type(Efield),  intent(inout) :: EF
    type(Simstat), intent(in)    :: ST
    type(Meshgeo), intent(in)    :: MGEO
    type(Celldata) :: CL
    integer  :: ii, jj, kk, NCL, NSR, LS, OFF(3), qq, tt, v, nt, TL(256), f0, ref(4), MSV, RSV, ist2, nf, a, b, c
    integer  :: SCHK(0:1), SOVL(0:1), SOK(0:1), SNG(0:1), r3(3), nn
    integer(8), allocatable :: KEY(:), EK(:), K2(:)
    integer,  allocatable :: FT(:,:), ORD(:), EORD(:), ET(:), F2(:,:)
    real(DP), allocatable :: FX(:,:,:), X2(:,:,:)
    real(DP) :: TV(3,4,256), tv1
    character(len=256) :: MSG2
    logical  :: HASQ, HASS, BAD, fixf, okf
    integer(8), parameter :: SH = 2097152_8
    integer, parameter :: FV(3,4) = reshape((/ 2,3,4, 1,3,4, 1,2,4, 1,2,3 /), (/ 3, 4 /))
    nf = 0
    allocate(FT(3, 4096), FX(3, 3, 4096), KEY(4096))
    if (allocated(CPX))   deallocate(CPX)
    if (allocated(CPNB))  deallocate(CPNB)
    if (allocated(CPNN))  deallocate(CPNN)
    if (allocated(CP_TG)) deallocate(CP_TG)
    CP_NTRI = 0
    call TD6_PUSH()
    MSV = G6_MODE; RSV = G6_REC_IN
    SCHK = G6_ADD_CHK; SOVL = G6_ADD_OVL; SOK = G6_ADD_OK; SNG = G6_ADD_NG
    G6_MODE = 0; G6_REC_IN = 0; G6_FIELD_ON = .true.
    do kk = 1, EF%NZP - 1; do jj = 1, EF%NYP - 1; do ii = 1, EF%NXP - 1
      do NCL = 1, 6
        HASQ = .false.; HASS = .false.
        do NSR = 0, 5
          call RIDGE_EDGE(NCL, NSR, LS, OFF)
          do qq = 1, MAXQ_EF
            if (EF%TPQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq) >= 0.0_DP) HASQ = .true.
            if (EF%SEEDQ(ii+OFF(1), jj+OFF(2), kk+OFF(3), abs(LS), qq)) HASS = .true.
          end do
        end do
        if (.not. (HASQ .and. HASS)) cycle
        call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, ii, jj, kk, NCL, CL, ist2, MSG2)
        if (ist2 == 0) call CONVERT_EDGE_TO_RIDGE(CL, NCL, ist2, MSG2)
        BAD = (ist2 /= 0)
        if (.not. BAD) then
          f0 = G6_FAIL
          call TETRA_DIVISION(CL, TV, TL, nt, 256, ist2, MSG2, CEPS=EF_CEPS, IJKN=(/ ii, jj, kk, NCL /))
          BAD = (ist2 /= 0 .or. G6_FAIL > f0)
        end if
        if (BAD) cycle
        do tt = 1, nt
          if (TL(tt) == int(LNVAC)) cycle
          do v = 1, 4
            call EF_ST_REF(EF, CL, ii, jj, kk, NCL, TV(:,v,tt), ref(v))
          end do
          do a = 1, 4
            okf = .true.
            do b = 1, 3
              r3(b) = ref(FV(b,a))
              if (r3(b) >= 0) then; okf = .false.; exit; end if
              call EF_ST_GET(EF, r3(b), tv1, fixf)
              if (.not. fixf) then; okf = .false.; exit; end if
            end do
            if (.not. okf) cycle
            if (nf >= size(KEY)) then
              nn = size(KEY)
              allocate(K2(2*nn), F2(3,2*nn), X2(3,3,2*nn))
              K2(1:nn) = KEY; F2(:,1:nn) = FT; X2(:,:,1:nn) = FX
              call move_alloc(K2, KEY); call move_alloc(F2, FT); call move_alloc(X2, FX)
            end if
            nf = nf + 1
            do b = 1, 3; r3(b) = -r3(b); FX(:,b,nf) = TV(:,FV(b,a),tt); end do
            call SORT3(r3); FT(:,nf) = r3
            KEY(nf) = (int(r3(1),8)*SH + int(r3(2),8))*SH + int(r3(3),8)
          end do
        end do
      end do
    end do; end do; end do
    G6_FIELD_ON = .false.; G6_MODE = MSV; G6_REC_IN = RSV
    G6_ADD_CHK = SCHK; G6_ADD_OVL = SOVL; G6_ADD_OK = SOK; G6_ADD_NG = SNG
    call TD6_POP()
    allocate(ORD(max(nf,1)))
    call ISORT8(KEY, nf, ORD)
    a = 1
    do while (a <= nf)
      b = a
      do while (b < nf)
        if (KEY(ORD(b+1)) /= KEY(ORD(a))) exit
        b = b + 1
      end do
      if (b == a) then
        c = ORD(a)
        if (TRI_AREA(FX(:,1,c), FX(:,2,c), FX(:,3,c)) > 1.0d-12) &
          call CP_ADDTRI(FX(:,1,c), FX(:,2,c), FX(:,3,c), FT(:,c))
      end if
      a = b + 1
    end do
    deallocate(KEY, ORD, FT, FX)
    nn = CP_NTRI
    allocate(EK(max(3*nn,1)), ET(max(3*nn,1)), EORD(max(3*nn,1)))
    do tt = 1, nn
      r3 = CP_TG(:,tt)
      EK(3*tt-2) = int(r3(1),8)*SH + int(r3(2),8); ET(3*tt-2) = tt
      EK(3*tt-1) = int(r3(1),8)*SH + int(r3(3),8); ET(3*tt-1) = tt
      EK(3*tt  ) = int(r3(2),8)*SH + int(r3(3),8); ET(3*tt  ) = tt
    end do
    call ISORT8(EK, 3*nn, EORD)
    a = 1
    do while (a <= 3*nn)
      b = a
      do while (b < 3*nn)
        if (EK(EORD(b+1)) /= EK(EORD(a))) exit
        b = b + 1
      end do
      do c = a, b; do v = a, b
        if (c == v) cycle
        call CP_ADDNB(ET(EORD(c)), ET(EORD(v)))
      end do; end do
      a = b + 1
    end do
    deallocate(EK, ET, EORD)
  end subroutine CP_COLLECT_FACES

  subroutine CP_ADDTRI(A, B, C, G3)
    real(DP), intent(in) :: A(3), B(3), C(3)
    integer,  intent(in) :: G3(3)
    real(DP), allocatable :: X2(:,:,:)
    integer,  allocatable :: N2(:,:), M2(:), T2(:,:)
    integer :: n
    if (.not. allocated(CPX)) then
      allocate(CPX(3,3,1024), CPNB(CP_MAXNB,1024), CPNN(1024), CP_TG(3,1024))
      CPNB = 0; CPNN = 0; CP_TG = 0
    end if
    n = size(CPNN)
    if (CP_NTRI >= n) then
      allocate(X2(3,3,2*n), N2(CP_MAXNB,2*n), M2(2*n), T2(3,2*n))
      N2 = 0; M2 = 0; T2 = 0
      X2(:,:,1:n) = CPX; N2(:,1:n) = CPNB; M2(1:n) = CPNN; T2(:,1:n) = CP_TG
      call move_alloc(X2, CPX); call move_alloc(N2, CPNB); call move_alloc(M2, CPNN); call move_alloc(T2, CP_TG)
    end if
    CP_NTRI = CP_NTRI + 1
    CPX(:,1,CP_NTRI) = A; CPX(:,2,CP_NTRI) = B; CPX(:,3,CP_NTRI) = C
    CP_TG(:,CP_NTRI) = G3; CPNN(CP_NTRI) = 0; CPNB(:,CP_NTRI) = 0
  end subroutine CP_ADDTRI

  subroutine CP_ADDNB(t1, t2)
    integer, intent(in) :: t1, t2
    integer :: b
    do b = 1, CPNN(t1); if (CPNB(b,t1) == t2) return; end do
    if (CPNN(t1) >= CP_MAXNB) return
    CPNN(t1) = CPNN(t1) + 1; CPNB(CPNN(t1), t1) = t2
  end subroutine CP_ADDNB

  pure subroutine SORT3(r)
    integer, intent(inout) :: r(3)
    integer :: s
    if (r(1) > r(2)) then; s = r(1); r(1) = r(2); r(2) = s; end if
    if (r(2) > r(3)) then; s = r(2); r(2) = r(3); r(3) = s; end if
    if (r(1) > r(2)) then; s = r(1); r(1) = r(2); r(2) = s; end if
  end subroutine SORT3

  subroutine ISORT8(KEY, N, ORD)
    integer(8), intent(in)  :: KEY(:)
    integer,    intent(in)  :: N
    integer,    intent(out) :: ORD(:)
    integer :: i, s, e, r, c, tmp
    do i = 1, N; ORD(i) = i; end do
    if (N < 2) return
    do s = N/2, 1, -1
      call SIFT(s, N)
    end do
    do e = N, 2, -1
      tmp = ORD(1); ORD(1) = ORD(e); ORD(e) = tmp
      call SIFT(1, e-1)
    end do
  contains
    subroutine SIFT(st, en)
      integer, intent(in) :: st, en
      r = st
      do
        c = 2*r
        if (c > en) exit
        if (c < en) then; if (KEY(ORD(c+1)) > KEY(ORD(c))) c = c + 1; end if
        if (KEY(ORD(r)) >= KEY(ORD(c))) exit
        tmp = ORD(r); ORD(r) = ORD(c); ORD(c) = tmp
        r = c
      end do
    end subroutine SIFT
  end subroutine ISORT8

  pure real(DP) function TRI_AREA(A, B, C) result(ar)
    real(DP), intent(in) :: A(3), B(3), C(3)
    real(DP) :: u(3), v(3), w(3)
    u = B - A; v = C - A
    w = (/ u(2)*v(3)-u(3)*v(2), u(3)*v(1)-u(1)*v(3), u(1)*v(2)-u(2)*v(1) /)
    ar = 0.5_DP*sqrt(dot_product(w,w))
  end function TRI_AREA

  pure real(DP) function PT_SEG_DIST(P, A, B) result(d)
    real(DP), intent(in) :: P(3), A(3), B(3)
    real(DP) :: e(3), ee, t
    e = B - A; ee = dot_product(e,e)
    if (ee <= 0.0_DP) then
      t = 0.0_DP
    else
      t = min(1.0_DP, max(0.0_DP, dot_product(P-A, e)/ee))
    end if
    d = sqrt(dot_product(P - (A + t*e), P - (A + t*e)))
  end function PT_SEG_DIST

  pure real(DP) function PT_TRI_DIST(P, A, B, C) result(d)
    real(DP), intent(in) :: P(3), A(3), B(3), C(3)
    real(DP) :: u(3), v(3), w(3), nn, nrm(3), h, Pp(3), d00, d01, d11, d20, d21, den, bv, bw
    u = B - A; v = C - A
    nrm = (/ u(2)*v(3)-u(3)*v(2), u(3)*v(1)-u(1)*v(3), u(1)*v(2)-u(2)*v(1) /)
    nn = dot_product(nrm, nrm)
    if (nn > 1.0d-24*max(dot_product(u,u)*dot_product(v,v), 1.0d-300)) then
      h = dot_product(P - A, nrm)/nn
      Pp = P - h*nrm
      w = Pp - A
      d00 = dot_product(u,u); d01 = dot_product(u,v); d11 = dot_product(v,v)
      d20 = dot_product(w,u); d21 = dot_product(w,v)
      den = d00*d11 - d01*d01
      bv = (d11*d20 - d01*d21)/den
      bw = (d00*d21 - d01*d20)/den
      if (bv >= 0.0_DP .and. bw >= 0.0_DP .and. bv + bw <= 1.0_DP) then
        d = abs(h)*sqrt(nn); return
      end if
    end if
    d = min(PT_SEG_DIST(P, A, B), PT_SEG_DIST(P, B, C), PT_SEG_DIST(P, C, A))
  end function PT_TRI_DIST

end module Etch_field
