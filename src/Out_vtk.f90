!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Out_vtk
  !-- Output of the state as a mesh: a uniform unit becomes one hexahedron, the other cells are divided
  !   into tetrahedra (TETRA_DIVISION).  Decision, at the end of a process, of the layer given to a
  !   region that the polyhedra of the layers do not cover (TD6_DECIDE).
  use Kinds
  use Const_topo, only: LNVAC
  use Pre_types,  only: Simstat, Meshgeo, Epsset
  use Td5_cell,    only: Celldata, CONVERT_EDGE_TO_RIDGE
  use Td5_bridge,  only: BUILD_CELL_DATA_FOR_TETRA
  use Td5_tiles,   only: TETRA_DIVISION
  use Td6_core,    only: G6_MODE, G6_REC_IN, G6_REC_OUT, G6_R_NEW, G6_R_KEEP, G6_R_REDO, G6_R_CAV, G6_R_TIE, G6_R_RES, &
                         G6_R_MULTI, TD6_RESET, TD6_PUSH, TD6_POP, G6_R_OPEN, G6_R_CLOSEDV, G6_R_CLOSED
  use Td6_rec,     only: G6_REC, TD6_REC_ENSURE
  use Td6_rec,     only: G6_NBF
  use Td6_core,    only: G6_NBR_IN, G6_NBR_FORCE, G6_NBR_OUT, G6_NBR_CAND, G6_NB_NEW, G6_NB_KEEP, G6_PKIND, G6_DEPOLN, G6_SQ_ON
  use Td6_core,    only: G6_SQ_N, G6_SQ_ID, G6_SQ_LN, G6_SQ_T
  use Sim_vtk,    only: WRITE_VTK_MIXED, WRITE_VTU_MIXED, TET_VOL
  use Pre_topo,   only: CELL_VERT, RIDGE_EDGE, EDGE_ENDPTS
  implicit none
  private
  public :: OUTPUT_VTK, OUTPUT_VTK_EXPOSE, TD6_DECIDE, TD6_SQUEEZE_APPLY

contains

  !-- Writes the mesh of the current state.
  subroutine OUTPUT_VTK(ST, MGEO, EPS, PATH, VTU, NCELL, IST, MSG, USED, LN2MAT)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    type(Epsset),     intent(in)  :: EPS
    character(len=*), intent(in)  :: PATH
    logical,          intent(in)  :: VTU
    integer,          intent(out) :: NCELL, IST
    character(len=*), intent(out) :: MSG
    logical, optional, intent(inout) :: USED(0:)
    integer, optional, intent(in)    :: LN2MAT(0:)
    integer :: NX, NY, NZ, KMAX, i, j, k, di, dj, dk, c, NC, t
    integer :: LN0, NT, NH, NFILT, MAXT, MAXH, nt2
    logical :: UNIFORM
    real(DP), allocatable :: TV(:,:,:), HV(:,:,:)
    integer,  allocatable :: TL(:), HL(:)
    real(DP) :: TVt(3,4,256); integer :: TLt(256)
    type(Celldata) :: CL
    integer :: CN(3,8)
    real(DP) :: VEPSO
    IST=0; MSG=' '; NCELL=0
    NX=MGEO%NX; NY=MGEO%NY; NZ=MGEO%NZ
    KMAX = min(int(ST%IZV), NZ)
    G6_MODE = 0
    VEPSO = EPS%VEPS
    if (KMAX < 1) then
      if (VTU) then; call WRITE_VTU_MIXED(PATH,0,TVt,TLt,0,TVt,TLt,EPS%VEPS,NFILT,IST,MSG,USED,LN2MAT)
      else;          call WRITE_VTK_MIXED(PATH,0,TVt,TLt,0,TVt,TLt,EPS%VEPS,NFILT,IST,MSG,USED,LN2MAT); end if
      return
    end if
    MAXH = NX*NY*KMAX
    MAXT = MAXH*72
    allocate(TV(3,4,MAXT), TL(MAXT), HV(3,8,MAXH), HL(MAXH))
    NT=0; NH=0

    do k=1,KMAX
      do j=1,NY
        do i=1,NX
          LN0 = int(ST%NDLAY(i,j,k)); UNIFORM=.true.
          do di=0,1; do dj=0,1; do dk=0,1
            if (int(ST%NDLAY(i+di,j+dj,k+dk)) /= LN0) UNIFORM=.false.
          end do; end do; end do

          if (UNIFORM) then
            if (UNIT_HAS_Q(ST, i, j, k)) UNIFORM = .false.
          end if
          if (UNIFORM) then
            if (LN0 == LNVAC) cycle
            CN(:,1)=[i,  j,  k  ]; CN(:,2)=[i+1,j,  k  ]; CN(:,3)=[i+1,j+1,k  ]; CN(:,4)=[i,  j+1,k  ]
            CN(:,5)=[i,  j,  k+1]; CN(:,6)=[i+1,j,  k+1]; CN(:,7)=[i+1,j+1,k+1]; CN(:,8)=[i,  j+1,k+1]
            NH=NH+1
            do c=1,8
              HV(1,c,NH)=MGEO%X(CN(1,c)); HV(2,c,NH)=MGEO%Y(CN(2,c)); HV(3,c,NH)=MGEO%Z(CN(3,c))
            end do
            HL(NH)=LN0
          else
            do NC=1,6
              call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i, j, k, NC, CL, IST, MSG); if (IST/=0) return
              call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG); if (IST/=0) return
              G6_REC_IN = 0
              if (allocated(G6_REC)) then
                if (i <= size(G6_REC,1) .and. j <= size(G6_REC,2) .and. k <= size(G6_REC,3)) G6_REC_IN = int(G6_REC(i,j,k,NC))
              end if
              G6_NBR_IN = NBF_GET(i, j, k, NC)
              call TETRA_DIVISION(CL, TVt, TLt, nt2, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ i, j, k, NC /))
              G6_NBR_IN = .false.
              if (IST/=0) then; call DUMP_FAIL_CELL(i, j, k, NC, CL); return; end if
              do t=1,nt2
                if (TLt(t) /= LNVAC) then
                  NT=NT+1
                  TV(:,:,NT)=TVt(:,:,t); TL(NT)=TLt(t)
                end if
              end do
            end do
          end if
        end do
      end do
    end do

    if (VTU) then
      call WRITE_VTU_MIXED(PATH, NT, TV, TL, NH, HV, HL, VEPSO, NFILT, IST, MSG, USED, LN2MAT)
    else
      call WRITE_VTK_MIXED(PATH, NT, TV, TL, NH, HV, HL, VEPSO, NFILT, IST, MSG, USED, LN2MAT)
    end if
    NCELL = NT + NH
    deallocate(TV, TL, HV, HL)
  end subroutine OUTPUT_VTK

  !-- At the end of a process: decides the layer given to each region that is not covered, and records it.
  subroutine TD6_DECIDE(ST, MGEO, EPS, LABEL)
    type(Simstat),    intent(in) :: ST
    type(Meshgeo),    intent(in) :: MGEO
    type(Epsset),     intent(in) :: EPS
    character(len=*), intent(in) :: LABEL
    integer :: NX, NY, NZ, KMAX, i, j, k, di, dj, dk, NC, LN0, nt2, IST
    logical :: UNIFORM
    real(DP) :: TVt(3,4,256); integer :: TLt(256)
    type(Celldata) :: CL
    character(len=256) :: MSG
    integer, allocatable, save :: CAND(:,:)
    logical,  allocatable :: DONE(:), HIT(:)
    real(DP), allocatable :: AD(:), AU(:)
    integer :: NCAND, c, NBNEW, NBMIX, NBFAIL, NROUND
    logical :: SQSV
    NX=MGEO%NX; NY=MGEO%NY; NZ=MGEO%NZ
    KMAX = min(int(ST%IZV), NZ)
    call TD6_REC_ENSURE(NX, NY, NZ)
    call NBF_ENSURE(NX, NY, NZ)
    if (.not. allocated(CAND)) allocate(CAND(5, 1024))
    NCAND = 0; G6_NB_NEW = 0; G6_NB_KEEP = 0
    call TD6_PUSH()
    call TD6_RESET()
    G6_MODE = 1
    do k=1,NZ
      do j=1,NY
        do i=1,NX
          if (k > KMAX) then; G6_REC(i,j,k,:) = 0_2; G6_NBF(i,j,k,:) = 0_1; cycle; end if
          LN0 = int(ST%NDLAY(i,j,k)); UNIFORM=.true.
          do di=0,1; do dj=0,1; do dk=0,1
            if (int(ST%NDLAY(i+di,j+dj,k+dk)) /= LN0) UNIFORM=.false.
          end do; end do; end do
          if (UNIFORM) then
            if (UNIT_HAS_Q(ST, i, j, k)) UNIFORM = .false.
          end if
          if (UNIFORM) then; G6_REC(i,j,k,:) = 0_2; G6_NBF(i,j,k,:) = 0_1; cycle; end if
          do NC=1,6
            G6_REC_IN = int(G6_REC(i,j,k,NC)); G6_REC_OUT = 0
            G6_NBR_IN = NBF_GET(i, j, k, NC); G6_NBR_OUT = .false.; G6_NBR_CAND = .false.; G6_NBR_FORCE = .false.
            call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i, j, k, NC, CL, IST, MSG)
            if (IST == 0) call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG)
            if (IST == 0) call TETRA_DIVISION(CL, TVt, TLt, nt2, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ i, j, k, NC /))
            if (IST /= 0) G6_REC_OUT = 0
            G6_NBR_IN = .false.
            if (IST == 0 .and. G6_REC_OUT == 0 .and. G6_NBR_CAND) then
              if (NCAND >= size(CAND, 2)) call CAND_GROW()
              NCAND = NCAND + 1; CAND(:, NCAND) = (/ i, j, k, NC, int(G6_REC(i,j,k,NC)) /)
            end if
            G6_NBF(i,j,k,NC) = 0_1
            if (IST == 0 .and. G6_REC_OUT > 0 .and. G6_NBR_OUT) G6_NBF(i,j,k,NC) = 1_1
            G6_REC(i,j,k,NC) = int(G6_REC_OUT, 2)
          end do
        end do
      end do
    end do
    NBNEW = 0; NBMIX = 0; NBFAIL = 0; NROUND = 0
    if (G6_PKIND == 1 .and. G6_DEPOLN >= 1 .and. NCAND > 0) then
      SQSV = G6_SQ_ON; G6_SQ_ON = .false.
      allocate(DONE(NCAND), HIT(NCAND), AD(NCAND), AU(NCAND))
      DONE = .false.
      do
        NROUND = NROUND + 1; HIT = .false.
        do c = 1, NCAND
          if (DONE(c)) cycle
          call NBR_TOUCH(ST, MGEO, EPS, CAND(:,c), KMAX, HIT(c), AD(c), AU(c))
        end do
        if (.not. any(HIT)) exit
        do c = 1, NCAND
          if (.not. HIT(c)) cycle
          DONE(c) = .true.
          i = CAND(1,c); j = CAND(2,c); k = CAND(3,c); NC = CAND(4,c)
          G6_MODE = 1; G6_REC_IN = CAND(5,c); G6_REC_OUT = 0
          G6_NBR_IN = .false.; G6_NBR_FORCE = .true.; G6_NBR_OUT = .false.
          call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i, j, k, NC, CL, IST, MSG)
          if (IST == 0) call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG)
          if (IST == 0) call TETRA_DIVISION(CL, TVt, TLt, nt2, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ i, j, k, NC /))
          G6_NBR_FORCE = .false.
          if (IST == 0 .and. G6_REC_OUT == G6_DEPOLN .and. G6_NBR_OUT) then
            G6_REC(i,j,k,NC) = int(G6_REC_OUT, 2); G6_NBF(i,j,k,NC) = 1_1; NBNEW = NBNEW + 1
            if (AD(c) < AU(c) * (1.0_DP - 1.0E-6_DP)) NBMIX = NBMIX + 1
          else
            NBFAIL = NBFAIL + 1
          end if
        end do
      end do
      deallocate(DONE, HIT, AD, AU)
      G6_SQ_ON = SQSV
    end if
    if (NBNEW > 0 .or. NBFAIL > 0) then
      write(*,'(A,A,A,I0,A,I0,A,I0,A,I0)') ' [td7] rule for a region that touches a neighbouring cell (', trim(LABEL), '): cells with a region not covered=', NCAND, &
           '  given the deposited layer of the neighbour=', NBNEW, '  of which the neighbours are mixed=', NBMIX, '  touching but could not be divided=', NBFAIL
    end if
    G6_MODE = 0
    call TD6_POP()
  contains
    subroutine CAND_GROW()
      integer, allocatable :: T(:,:)
      allocate(T(5, 2 * size(CAND, 2))); T(:, 1:size(CAND, 2)) = CAND
      call move_alloc(T, CAND)
    end subroutine CAND_GROW
  end subroutine TD6_DECIDE

  subroutine NBF_ENSURE(NX, NY, NZ)
    integer, intent(in) :: NX, NY, NZ
    if (allocated(G6_NBF)) then
      if (size(G6_NBF,1) == NX .and. size(G6_NBF,2) == NY .and. size(G6_NBF,3) == NZ) return
      deallocate(G6_NBF)
    end if
    allocate(G6_NBF(NX,NY,NZ,6)); G6_NBF = 0_1
  end subroutine NBF_ENSURE

  logical function NBF_GET(I, J, K, NC) result(L)
    integer, intent(in) :: I, J, K, NC
    L = .false.
    if (.not. allocated(G6_NBF)) return
    if (I > size(G6_NBF,1) .or. J > size(G6_NBF,2) .or. K > size(G6_NBF,3)) return
    L = (G6_NBF(I,J,K,NC) /= 0_1)
  end function NBF_GET

  subroutine NBR_TOUCH(ST, MGEO, EPS, C, KMAX, HIT, ADEP, AUNC)
    type(Simstat), intent(in) :: ST
    type(Meshgeo), intent(in) :: MGEO
    type(Epsset),  intent(in) :: EPS
    integer,  intent(in)  :: C(5), KMAX
    logical,  intent(out) :: HIT
    real(DP), intent(out) :: ADEP, AUNC
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/3,4/))
    type(Celldata) :: CL, C2
    real(DP) :: T1(3,4,256), T2(3,4,256), FP(3,3), NRM(3), HH, AF, ACOV, A, G(3), TOL, ATOL
    integer  :: L1(256), L2(256), n1, n2, IST, f, m, t, u, q, i2, j2, k2, n, LN0, di, dj, dk, ns, SH(3), w, MSV, RSV
    logical  :: UNIFORM, INS, ONP
    character(len=256) :: MSG
    HIT = .false.; ADEP = 0.0_DP; AUNC = 0.0_DP
    MSV = G6_MODE; RSV = G6_REC_IN
    G6_MODE = 0; G6_REC_IN = 0; G6_NBR_IN = .false.; G6_NBR_FORCE = .false.
    call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, C(1), C(2), C(3), C(4), CL, IST, MSG)
    if (IST == 0) call CONVERT_EDGE_TO_RIDGE(CL, C(4), IST, MSG)
    if (IST == 0) call TETRA_DIVISION(CL, T1, L1, n1, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ C(1), C(2), C(3), C(4) /))
    if (IST /= 0) then; G6_MODE = MSV; G6_REC_IN = RSV; return; end if
    HH = sqrt(sum((CL%P(:,1) - CL%P(:,0))**2)); TOL = 1.0E-9_DP * HH
    do f = 0, 3
      w = 0
      do m = 0, 3; if (m /= f) then; w = w + 1; FP(:,w) = CL%P(:,m); SH(w) = CL%NID(m); end if; end do
      NRM = CROSS3(FP(:,2) - FP(:,1), FP(:,3) - FP(:,1)); AF = 0.5_DP * sqrt(sum(NRM**2)); NRM = NRM / (2.0_DP * AF)
      ATOL = 1.0E-9_DP * AF
      ACOV = 0.0_DP
      do t = 1, n1
        do m = 1, 4
          if (.not. TRI_ONPLANE(T1(:,FI(1,m),t), T1(:,FI(2,m),t), T1(:,FI(3,m),t))) cycle
          ACOV = ACOV + TRI_AREA(T1(:,FI(1,m),t), T1(:,FI(2,m),t), T1(:,FI(3,m),t))
        end do
      end do
      if (AF - ACOV <= ATOL) cycle
      AUNC = AUNC + (AF - ACOV)
      do dk = -1, 1; do dj = -1, 1; do di = -1, 1
        i2 = C(1) + di; j2 = C(2) + dj; k2 = C(3) + dk
        if (i2 < 1 .or. j2 < 1 .or. k2 < 1 .or. i2 > MGEO%NX .or. j2 > MGEO%NY .or. k2 > KMAX) cycle
        do n = 1, 6
          if (di == 0 .and. dj == 0 .and. dk == 0 .and. n == C(4)) cycle
          call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i2, j2, k2, n, C2, IST, MSG)
          if (IST /= 0) cycle
          ns = 0
          do q = 0, 3; if (any(SH(1:3) == C2%NID(q))) ns = ns + 1; end do
          if (ns /= 3) cycle
          LN0 = int(ST%NDLAY(i2,j2,k2)); UNIFORM = .true.
          do q = 0, 7
            if (int(ST%NDLAY(i2+iand(q,1), j2+iand(ishft(q,-1),1), k2+ishft(q,-2))) /= LN0) UNIFORM = .false.
          end do
          if (UNIFORM) then
            if (UNIT_HAS_Q(ST, i2, j2, k2)) UNIFORM = .false.
          end if
          if (UNIFORM) then
            if (LN0 == G6_DEPOLN) ADEP = ADEP + (AF - ACOV)
            cycle
          end if
          call CONVERT_EDGE_TO_RIDGE(C2, n, IST, MSG)
          if (IST /= 0) cycle
          G6_REC_IN = int(G6_REC(i2,j2,k2,n)); G6_NBR_IN = NBF_GET(i2, j2, k2, n)
          call TETRA_DIVISION(C2, T2, L2, n2, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ i2, j2, k2, n /))
          G6_REC_IN = 0; G6_NBR_IN = .false.
          if (IST /= 0) cycle
          do u = 1, n2
            if (L2(u) /= G6_DEPOLN) cycle
            do m = 1, 4
              if (.not. TRI_ONPLANE(T2(:,FI(1,m),u), T2(:,FI(2,m),u), T2(:,FI(3,m),u))) cycle
              A = TRI_AREA(T2(:,FI(1,m),u), T2(:,FI(2,m),u), T2(:,FI(3,m),u))
              if (A <= ATOL) cycle
              G = (T2(:,FI(1,m),u) + T2(:,FI(2,m),u) + T2(:,FI(3,m),u)) / 3.0_DP
              INS = .false.
              do t = 1, n1
                do q = 1, 4
                  if (.not. TRI_ONPLANE(T1(:,FI(1,q),t), T1(:,FI(2,q),t), T1(:,FI(3,q),t))) cycle
                  if (PT_IN_TRI(G, T1(:,FI(1,q),t), T1(:,FI(2,q),t), T1(:,FI(3,q),t))) INS = .true.
                end do
              end do
              if (.not. INS) ADEP = ADEP + A
            end do
          end do
        end do
      end do; end do; end do
    end do
    HIT = (ADEP > 1.0E-9_DP * HH * HH)
    G6_MODE = MSV; G6_REC_IN = RSV
  contains
    logical function TRI_ONPLANE(A, B, D) result(L)
      real(DP), intent(in) :: A(3), B(3), D(3)
      L = abs(dot_product(A - FP(:,1), NRM)) <= TOL .and. abs(dot_product(B - FP(:,1), NRM)) <= TOL &
          .and. abs(dot_product(D - FP(:,1), NRM)) <= TOL
    end function TRI_ONPLANE
    real(DP) function TRI_AREA(A, B, D) result(S)
      real(DP), intent(in) :: A(3), B(3), D(3)
      S = 0.5_DP * sqrt(sum(CROSS3(B - A, D - A)**2))
    end function TRI_AREA
    logical function PT_IN_TRI(P, A, B, D) result(L)
      real(DP), intent(in) :: P(3), A(3), B(3), D(3)
      real(DP) :: S, S1, S2, S3
      S  = dot_product(CROSS3(B - A, D - A), NRM)
      L = .false.
      if (abs(S) <= 2.0_DP * ATOL) return
      S1 = dot_product(CROSS3(B - P, D - P), NRM) / S
      S2 = dot_product(CROSS3(D - P, A - P), NRM) / S
      S3 = dot_product(CROSS3(A - P, B - P), NRM) / S
      L = (S1 > 0.0_DP .and. S2 > 0.0_DP .and. S3 > 0.0_DP)
    end function PT_IN_TRI
    function CROSS3(A, B) result(R)
      real(DP), intent(in) :: A(3), B(3)
      real(DP) :: R(3)
      R = (/ A(2)*B(3) - A(3)*B(2), A(3)*B(1) - A(1)*B(3), A(1)*B(2) - A(2)*B(1) /)
    end function CROSS3
  end subroutine NBR_TOUCH

  logical function UNIT_HAS_Q(ST, I, J, K) result(L)
    type(Simstat), intent(in) :: ST
    integer,       intent(in) :: I, J, K
    integer :: NC, NSR, LS, OFF(3)
    L = .false.
    do NC = 1, 6
      do NSR = 0, 5
        call RIDGE_EDGE(NC, NSR, LS, OFF)
        if (ST%SEG(I+OFF(1), J+OFF(2), K+OFF(3), abs(LS))%T0 >= 0.0_DP) then; L = .true.; return; end if
      end do
    end do
  end function UNIT_HAS_Q

  !-- Applies to the state the Segs that the decision at the end of the process marked to be closed.
  subroutine TD6_SQUEEZE_APPLY(ST, NVAC, NSOL)
    type(Simstat), intent(inout) :: ST
    integer,       intent(out)   :: NVAC, NSOL
    real(DP), parameter :: TOL = 1.0e-9_DP
    integer  :: n, i, j, k, L, LS, OFF(3), ln, m, ns
    real(DP) :: ta, tb, T(0:4), LA, LB
    integer  :: LNS(4)
    NVAC = 0; NSOL = 0
    do n = 1, G6_SQ_N
      call RIDGE_EDGE(G6_SQ_ID(4,n), G6_SQ_ID(5,n), LS, OFF)
      i = G6_SQ_ID(1,n) + OFF(1); j = G6_SQ_ID(2,n) + OFF(2); k = G6_SQ_ID(3,n) + OFF(3); L = abs(LS)
      ta = G6_SQ_T(1,n); tb = G6_SQ_T(2,n); ln = G6_SQ_LN(n)
      if (LS < 0) then; ta = 1.0_DP - G6_SQ_T(2,n); tb = 1.0_DP - G6_SQ_T(1,n); end if
      associate (SG => ST%SEG(i,j,k,L))
        if (SG%T0 < 0.0_DP .or. SG%T1 < 0.0_DP) cycle
        ns = 3; if (SG%T2 >= 0.0_DP) ns = 4
        T(0) = 0.0_DP; T(1) = SG%T0; T(2) = SG%T1; T(ns) = 1.0_DP
        if (ns == 4) T(3) = SG%T2
        LNS = (/ int(SG%LNA), int(SG%LNB), int(SG%LNC), int(SG%LND) /)
        do m = 2, ns - 1
          if (LNS(m) /= ln) cycle
          if (abs(T(m-1) - ta) > TOL .or. abs(T(m) - tb) > TOL) cycle
          if (T(m) - T(m-1) <= 0.0_DP) cycle
          LA = T(m-1) - T(m-2); LB = T(m+1) - T(m)
          if (LA >= LB) then; T(m-1) = T(m); else; T(m) = T(m-1); end if
          if (ln == LNVAC) then
            NVAC = NVAC + 1
            if (m == 2) then
              SG%T0 = T(1); SG%LNB = SG%LNC
              if (ns == 4) then
                SG%T1 = SG%T2; SG%LNC = SG%LND; SG%T2 = -1.0_DP; SG%LND = -1_2; SG%NQ = 2_1
              else
                SG%T1 = -1.0_DP; SG%LNC = -1_2; SG%NQ = 1_1
              end if
              ST%QTRACK(i,j,k,L,1) = .false.; ST%RQPT(i,j,k,L,1) = 0.0_DP
              ST%QTRACK(i,j,k,L,2) = .false.; ST%RQPT(i,j,k,L,2) = 0.0_DP
            else
              SG%T1 = T(2); SG%LNC = SG%LND; SG%T2 = -1.0_DP; SG%LND = -1_2; SG%NQ = 2_1
              ST%QTRACK(i,j,k,L,2) = .false.; ST%RQPT(i,j,k,L,2) = 0.0_DP
            end if
          else
            NSOL = NSOL + 1
            SG%T0 = T(1); SG%T1 = T(2); if (ns == 4) SG%T2 = T(3)
          end if
          exit
        end do
      end associate
    end do
  end subroutine TD6_SQUEEZE_APPLY

  subroutine DUMP_FAIL_CELL(I, J, K, NC, CL)
    integer,        intent(in) :: I, J, K, NC
    type(Celldata), intent(in) :: CL
    integer :: R, M
    integer, parameter :: RPA(0:5) = (/0,0,0,2,3,1/)
    integer, parameter :: RPB(0:5) = (/1,2,3,3,1,2/)
    write(*,'(A,4(1x,I0))') 'TETRA_FAIL cell(i,j,k,NC)=', I, J, K, NC
    do R = 0, 3
      write(*,'(A,I0,A,3(1x,F0.3))') '  P', R, '=', &
        CL%P(1,R), CL%P(2,R), CL%P(3,R)
    end do
    do R = 0, 5
      write(*,'(A,I0,A,I0,A,I0,A,I0)',advance='no') '  ridge', R, &
        ' (P', RPA(R), '-P', RPB(R), ') n=', CL%RN(R)
      do M = 1, CL%RN(R)
        write(*,'(A,I0,A,F0.4,A,F0.4,A)',advance='no') '  [LN=', &
          CL%RLN(R,M), ' t=', CL%RTA(R,M), '..', CL%RTB(R,M), ']'
      end do
      write(*,'(A)') ' '
    end do
  end subroutine DUMP_FAIL_CELL

  !-- Writes the tetrahedra of the resist with the development rate at the vertices.
  subroutine OUTPUT_VTK_EXPOSE(ST, MGEO, EPS, PATH, TARGET_LN, NCELL, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    type(Epsset),     intent(in)  :: EPS
    character(len=*), intent(in)  :: PATH
    integer,          intent(in)  :: TARGET_LN
    integer,          intent(out) :: NCELL, IST
    character(len=*), intent(out) :: MSG
    integer :: NX, NY, NZ, KMAX, i, j, k, NC, t, v, vidx, nsr, LS, Li, nt2
    integer :: VOF(3,4), OFF(3), O1(3), O2(3), ow(3), sn(3), en(3)
    real(DP):: TVt(3,4,256); integer :: TLt(256)
    type(Celldata) :: CL
    real(DP):: TBLC(3,16), TBLR(16); integer :: NTBL
    real(DP):: sx,sy,sz,ex,ey,ez, tt, vol
    real(DP), allocatable :: OTV(:,:,:), OTR(:,:)
    integer :: NOUT, MAXO
    IST=0; MSG=' '; NCELL=0
    NX=MGEO%NX; NY=MGEO%NY; NZ=MGEO%NZ
    KMAX = min(int(ST%IZV), NZ)
    MAXO = max(1, NX*NY*max(KMAX,1)*72)
    allocate(OTV(3,4,MAXO), OTR(4,MAXO)); NOUT=0

    do k=1,KMAX; do j=1,NY; do i=1,NX; do NC=1,6
      call BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, i, j, k, NC, CL, IST, MSG); if (IST/=0) return
      NTBL=0
      call CELL_VERT(NC, VOF)
      do vidx=1,4
        sn = (/ i+VOF(1,vidx), j+VOF(2,vidx), k+VOF(3,vidx) /)
        if (ST%NTRACK(sn(1),sn(2),sn(3))) then
          NTBL=NTBL+1; TBLC(:,NTBL)=CL%P(:,vidx-1); TBLR(NTBL)=ST%RNODE(sn(1),sn(2),sn(3))
        end if
      end do
      do nsr=0,5
        call RIDGE_EDGE(NC, nsr, LS, OFF); Li=abs(LS)
        ow = (/ i+OFF(1), j+OFF(2), k+OFF(3) /)
        if (ST%SEG(ow(1),ow(2),ow(3),Li)%T0 < 0.0_DP) cycle
        call EDGE_ENDPTS(Li, O1, O2)
        sn = ow + O1; en = ow + O2
        sx=MGEO%X(min(sn(1),size(MGEO%X))); sy=MGEO%Y(min(sn(2),size(MGEO%Y))); sz=MGEO%Z(min(sn(3),size(MGEO%Z)))
        ex=MGEO%X(min(en(1),size(MGEO%X))); ey=MGEO%Y(min(en(2),size(MGEO%Y))); ez=MGEO%Z(min(en(3),size(MGEO%Z)))
        associate (Sg => ST%SEG(ow(1),ow(2),ow(3),Li))
          if (ST%QTRACK(ow(1),ow(2),ow(3),Li,1)) then
            tt=Sg%T0; NTBL=NTBL+1
            TBLC(:,NTBL)=(/ sx+tt*(ex-sx), sy+tt*(ey-sy), sz+tt*(ez-sz) /); TBLR(NTBL)=ST%RQPT(ow(1),ow(2),ow(3),Li,1)
          end if
          if (Sg%T1 >= 0.0_DP .and. ST%QTRACK(ow(1),ow(2),ow(3),Li,2)) then
            tt=Sg%T1; NTBL=NTBL+1
            TBLC(:,NTBL)=(/ sx+tt*(ex-sx), sy+tt*(ey-sy), sz+tt*(ez-sz) /); TBLR(NTBL)=ST%RQPT(ow(1),ow(2),ow(3),Li,2)
          end if
        end associate
      end do
      call CONVERT_EDGE_TO_RIDGE(CL, NC, IST, MSG); if (IST/=0) return
      call TETRA_DIVISION(CL, TVt, TLt, nt2, 256, IST, MSG, CEPS=EPS%CEPS, IJKN=(/ i, j, k, NC /)); if (IST/=0) return
      do t=1,nt2
        if (TLt(t) /= TARGET_LN) cycle
        vol = TET_VOL(TVt(:,1,t), TVt(:,2,t), TVt(:,3,t), TVt(:,4,t))
        if (vol <= EPS%VEPS) cycle
        NOUT=NOUT+1
        do v=1,4
          OTV(:,v,NOUT)=TVt(:,v,t)
          OTR(v,NOUT)=LOOKUP_RATE(TVt(:,v,t), TBLC, TBLR, NTBL)
        end do
      end do
    end do; end do; end do; end do

    open(unit=78, file=PATH, status='replace', action='write', iostat=IST)
    if (IST/=0) then; MSG='OUTPUT_VTK_EXPOSE: open failed'; return; end if
    write(78,'(A)') '# vtk DataFile Version 3.0'
    if (NOUT==0) then
      write(78,'(A)') 'TOP3D V5-ML Expose output (resist Layer, no tetras)'
      write(78,'(A)') 'ASCII'; write(78,'(A)') 'DATASET UNSTRUCTURED_GRID'
      write(78,'(A)') ''; write(78,'(A)') 'POINTS 0 float'
      write(78,'(A)') ''; write(78,'(A)') 'CELLS 0 0'
      write(78,'(A)') ''; write(78,'(A)') 'CELL_TYPES 0'
      close(78); NCELL=0; deallocate(OTV,OTR); return
    end if
    write(78,'(A)') 'TOP3D V5-ML Expose output (resist Layer + per-vertex rate)'
    write(78,'(A)') 'ASCII'; write(78,'(A)') 'DATASET UNSTRUCTURED_GRID'
    write(78,'(A)') ''; write(78,'(A,I0,A)') 'POINTS ', NOUT*4, ' float'
    do t=1,NOUT; do v=1,4
      write(78,'(A,1X,A,1X,A)') trim(F6(OTV(1,v,t))), trim(F6(OTV(2,v,t))), trim(F6(OTV(3,v,t)))
    end do; end do
    write(78,'(A)') ''; write(78,'(A,I0,1X,I0)') 'CELLS ', NOUT, NOUT*5
    do t=1,NOUT
      write(78,'(A,I0,1X,I0,1X,I0,1X,I0)') '4 ', (t-1)*4, (t-1)*4+1, (t-1)*4+2, (t-1)*4+3
    end do
    write(78,'(A)') ''; write(78,'(A,I0)') 'CELL_TYPES ', NOUT
    do t=1,NOUT; write(78,'(A)') '10'; end do
    write(78,'(A)') ''; write(78,'(A,I0)') 'CELL_DATA ', NOUT
    write(78,'(A)') 'SCALARS layer int 1'; write(78,'(A)') 'LOOKUP_TABLE default'
    do t=1,NOUT; write(78,'(I0)') TARGET_LN; end do
    write(78,'(A)') ''; write(78,'(A,I0)') 'POINT_DATA ', NOUT*4
    write(78,'(A)') 'SCALARS rate float 1'; write(78,'(A)') 'LOOKUP_TABLE default'
    do t=1,NOUT; do v=1,4; write(78,'(A)') trim(E6(OTR(v,t))); end do; end do
    close(78)
    NCELL=NOUT; deallocate(OTV,OTR)
  end subroutine OUTPUT_VTK_EXPOSE

  real(DP) function LOOKUP_RATE(VC, TBLC, TBLR, NTBL) result(R)
    real(DP), intent(in) :: VC(3), TBLC(3,*), TBLR(*); integer, intent(in) :: NTBL
    integer :: m; real(DP) :: bd, d2, dx, dy, dz
    R=0.0_DP; if (NTBL==0) return
    bd=huge(1.0_DP)
    do m=1,NTBL
      dx=TBLC(1,m)-VC(1); dy=TBLC(2,m)-VC(2); dz=TBLC(3,m)-VC(3); d2=dx*dx+dy*dy+dz*dz
      if (d2 < bd) then; bd=d2; R=TBLR(m); end if
    end do
  end function LOOKUP_RATE

  character(len=24) function F6(X) result(S)
    real(DP), intent(in) :: X; character(len=24) :: t
    write(t,'(F0.6)') X; t=adjustl(t)
    if (t(1:1)=='.') then; S='0'//trim(t)
    else if (t(1:2)=='-.') then; S='-0'//trim(t(2:))
    else; S=t; end if
  end function F6

  character(len=24) function E6(X) result(S)
    real(DP), intent(in) :: X; character(len=24) :: t; integer :: p
    write(t,'(ES14.6E2)') X; t=adjustl(t)
    do p=1,len_trim(t); if (t(p:p)=='E') t(p:p)='e'; end do
    S=t
  end function E6

end module Out_vtk
