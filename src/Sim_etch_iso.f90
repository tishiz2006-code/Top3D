!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_etch_iso
  !-- [Etch] with eta = 0 (isotropic etching), [CMP], and etching with a mask file.
  use Kinds
  use Const_topo, only: LNVAC, FLD_TAIL
  use Pre_types,  only: Simstat, Meshgeo, Prectx, Procrec
  use Inp_mask,      only: Maskin, LOAD_MASK, IS_INSIDE
  use Pre_topo,      only: EDGE_REAL
  use Sim_depo,      only: MASK_BOX_RELABEL_EDGE
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, &
                        GET_EPS_QR, RESOLVE_QEPS_ND, SETUP_QEPS, CLAMP_DT, EDGE_COUNT, &
                        COLUMN_TOP_Z, COMPUTE_IZV, MESH_MIN_WIDTH, &
                        PERFORATION_SNAP, SWEEP_FLOATING_SEG
  use Sim_moving_point, only: RATEQ_CORR, ARRIVAL_T, POS_AT_T, EDGE_LEN, &
                              EDGE_ENDP, EDGES_AT_NODE, NODE_AT_START
  use Etch_field,    only: Efield, EFIELD_BUILD, EFIELD_SET_RATE, EFIELD_SOLVE, &
                           EFIELD_T_AT, EFIELD_FREE, EFIELD_GEO_ETCH, CP_NTRI, CP_NSW, CP_NCONF, CP_NORPH, &
                           GEO_NW, GEO_GN, GEO_GQ, GEO_MN, GEO_MQ, GEO_BLK, GEO_MINN, GEO_MINQ, GEO_MAXN, GEO_MAXQ, GEO_LOWN, GEO_LOWQ
  use Sim_depo,      only: Dpinfo, FIELD_MP_VELOCITY, ETCH_SET_FIELD, ETCH_CLR_FIELD
  use Sim_degenerate,only: REMOVE_DEGENERATE_SEGMENTS
  use Top_listing,   only: LIS_WARN, LIS_COND, LIS_MPDT, LIS_STEPLINE, FMT_E5, FMT_G, &
                           LIS_STEP_WANT, LIS_STEP_HOLD, LIS_STEP_LASTNEED, LIS_STEP_LASTMP
  use Sim_etch_core
  implicit none
  private
  public :: EXECUTE_ETCH_ISO, EXECUTE_ETCH_MASK, EXECUTE_CMP

  integer, parameter :: ETCH_MAX_STEPS = 100000

  type(Efield), save :: G_EF
  logical,      save :: G_EF_OK  = .false.

contains

  subroutine COMPUTE_ETCH_MP_INFO_M(ST, MGEO, EI,EJ,EK,EL, QI, TGTS, NTGT, INFO, OK, IST, MSG)
    type(Simstat),  intent(in)  :: ST
    type(Meshgeo),  intent(in)  :: MGEO
    integer,        intent(in)  :: EI,EJ,EK,EL, QI, NTGT, TGTS(NTGT)
    type(Etinfo_M),   intent(out) :: INFO
    logical,        intent(out) :: OK
    integer,        intent(out) :: IST
    character(len=*),intent(out):: MSG
    type(Ivl) :: IV
    integer   :: MI, VI, DIR, S3(3), E3(3), NIV, NBLN, PBK, PBND(3), TARGET_LN, gg
    real(DP)  :: TPA, PBT, LE, LPP, V
    logical   :: ATND, ISTGT
    OK=.false.; IST=0; MSG=' '; PBND=0; NBLN=-1
    call INTERVALS_OF_EDGE(ST, (/EI,EJ,EK,EL/), IV, IST, MSG); if (IST/=0) return
    NIV = IV%N
    ISTGT=.false.; do gg=1,NTGT; if (IV%LN(QI+1)==TGTS(gg)) ISTGT=.true.; end do
    if (ISTGT) then; MI=QI; VI=QI+1; else; MI=QI+1; VI=QI; end if
    TARGET_LN = IV%LN(MI+1)
    if (MI < VI) then; TPA = IV%TB(MI+1); else; TPA = IV%TB(VI+1); end if
    if (MI < VI) then; DIR = -1; else; DIR = +1; end if
    call EDGE_ENDP((/EI,EJ,EK/), EL, S3, E3)
    if (DIR < 0) then
      if (MI == 0) then; ATND=.true.; PBND=S3; PBK=0; PBT=IV%TA(1)
      else;              ATND=.false.; PBK=1; NBLN=IV%LN(MI); PBT=IV%TB(MI)
      end if
    else
      if (MI == NIV-1) then; ATND=.true.; PBND=E3; PBK=0; PBT=IV%TB(NIV)
      else;                  ATND=.false.; PBK=1; NBLN=IV%LN(MI+2); PBT=IV%TB(MI+1)
      end if
    end if
    LE = EDGE_LEN(MGEO, (/EI,EJ,EK/), EL)
    LPP = abs(PBT - TPA) * LE
    if (LPP <= 0.0_DP) return
    block
      real(DP) :: TA_, TB_, SS
      logical  :: OKA, OKB
      if (.not. G_EF_OK) return
      call EFIELD_T_AT(G_EF, EI,EJ,EK,EL, TPA, TA_, OKA)
      call EFIELD_T_AT(G_EF, EI,EJ,EK,EL, PBT, TB_, OKB)
      if (.not.(OKA .and. OKB)) return
      SS = TB_ - TA_
      if (SS <= 0.0_DP) return
      V = LPP / SS
    end block
    if (V <= 0.0_DP) return
    INFO%D%EI=EI; INFO%D%EJ=EJ; INFO%D%EK=EK; INFO%D%EL=EL; INFO%D%QI=QI; INFO%D%DIR=DIR
    INFO%D%TPA=TPA; INFO%D%PBT=PBT; INFO%D%LEDGE=LE; INFO%D%LPAPB=LPP; INFO%D%V=V
    INFO%D%S = ARRIVAL_T(V, V, LPP)
    INFO%PBKIND=PBK; INFO%PBND=PBND; INFO%PBLN=NBLN
    OK=.true.
  end subroutine COMPUTE_ETCH_MP_INFO_M

  !-- Executes one [Etch] process with eta = 0.
  subroutine EXECUTE_ETCH_ISO(CTX, PR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: NMP, m, NI, stepc, CAP
    integer,      allocatable :: MPEK(:,:), MPQI(:)
    type(Etinfo_M), allocatable :: INFOS(:)
    real(DP) :: QND, QPHYS, MMIN, QEPS, SMIN, DT, CUM, TARGET, DTCAP
    type(Etinfo_M) :: INFO
    logical  :: OK
    real(DP) :: CUMLAST
    IST=0; MSG=' '
    call ISO_SETUP(NMP); if (IST/=0) return
    if (CTX%LISUN >= 0) then
      if (CTX%PIN%PROC(PR)%MPMETH) then
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      else if (G_EF_OK) then
        call LIS_COND(CTX%LISUN, 'method: direct')
      else
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping; no direct method for this process)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      end if
    end if
    if ((.not. CTX%PIN%PROC(PR)%MPMETH) .and. G_EF_OK) then
      block
        integer :: NEDG, NNOD, NSKIP, NNOV
        call ETCH_DIRECT_M(CTX%ST, CTX%MGEO, G_EF, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, &
                           CTX%PIN%PROC(PR)%TIME, NEDG, NNOD, NSKIP, NNOV, IST, MSG); if (IST/=0) return
        block
          character(len=160) :: l
          if (NSKIP > 0) then
            write(l,'(A,I0,A)') 'WARNING direct: ',NSKIP,' ridge line(s) not rewritten (over 4 intervals)'
            call LIS_WARN(CTX%LISUN, trim(l))
          end if
        end block
        call ETCH_SPECIAL_SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)
      end block
    else
      call ISO_STEP_LOOP(); if (IST/=0) return
    end if
    call ISO_FINALIZE(); if (IST/=0) return
  contains
    subroutine ISO_SETUP(NMP0)
      integer, intent(out) :: NMP0
      block
        real(DP) :: nrm
        associate (P => CTX%PIN%PROC(PR))
          nrm = sqrt(P%DIR(1)**2 + P%DIR(2)**2 + P%DIR(3)**2)
          if (nrm == 0.0_DP) then; IST=100; MSG='[Etch] direction missing or zero'; return; end if
          P%DIR = P%DIR / nrm
          if (.not.(P%DT > 0.0_DP)) then; IST=103; MSG='[Etch] dt missing or must be > 0'; return; end if
          if (P%DT > P%TIME)        then; IST=104; MSG='[Etch] dt must be <= time'; return; end if
          if (P%ETA /= 0.0_DP) then; IST=105; MSG='[Etch] eta missing or must be in [0,1]'; return; end if
        end associate
      end block
      CAP=EDGE_COUNT(CTX%MGEO); allocate(MPEK(4,CAP), MPQI(CAP), INFOS(CAP))
      QND = RESOLVE_QEPS_ND(CTX%EPS, CTX%PIN%PROC(PR)%QEPSD)
      G_VLAMDA = CTX%EPS%VLAMDA
      call SETUP_QEPS(CTX%ST, CTX%EPS, CTX%MGEO, QND, QPHYS, MMIN, IST, MSG); if (IST/=0) return
      QEPS = QPHYS
      block; integer :: gg
        do gg = 1, CTX%PIN%PROC(PR)%NLAYR
          if (CTX%PIN%PROC(PR)%MPMETH) &
          CTX%PIN%PROC(PR)%LRATE(gg) = RATEQ_CORR(CTX%PIN%PROC(PR)%LRATE(gg), QND)
        end do
        CTX%PIN%PROC(PR)%RATE = maxval(CTX%PIN%PROC(PR)%LRATE(1:CTX%PIN%PROC(PR)%NLAYR))
      end block
      call ETCH_SPECIAL_SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)
      call ECOLL_M(NMP0); if (IST/=0) return
      if (NMP0 == 0) then; IST=920; MSG='Etch: no open surface (target<->vacant), 0 moving points'; return; end if

      TARGET=CTX%PIN%PROC(PR)%TIME; DTCAP=CTX%PIN%PROC(PR)%DT; CUM=0.0_DP; stepc=0
      G_NDEF = 0; G_SNPUNRES = 0; G_SNPND1 = 0
      G_SNPFC_CNT = 0
      G_SNP_CAP = 4
      G_LISUN = CTX%LISUN
      if (CTX%PIN%PROC(PR)%DFIELD) then
        call ISO_BUILD_FIELD(CTX, PR, IST, MSG); if (IST/=0) return
      end if
      CUMLAST = 0.0_DP
    end subroutine ISO_SETUP
    subroutine ISO_STEP_LOOP()
      do while (CUM < TARGET)
        G_SNPDEFER = 0
        G_STEPC = stepc; G_TIME = CUM
        call ECOLL_M(NMP); if (IST/=0) return
        if (NMP==0) exit
        NI=0
        do m=1,NMP
          call COMPUTE_ETCH_MP_INFO_M(CTX%ST, CTX%MGEO, &
               MPEK(1,m),MPEK(2,m),MPEK(3,m),MPEK(4,m), MPQI(m), &
               CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, &
               INFO, OK, IST, MSG); if (IST/=0) return
          if (.not. OK) cycle
          NI=NI+1; INFOS(NI)=INFO
        end do
        if (NI==0) exit
        SMIN=huge(1.0_DP)
        do m=1,NI
          if (INFOS(m)%PBKIND == 0) then
            block
              integer :: nd3(3)
              nd3 = INFOS(m)%PBND
              if (IN_TGT(int(CTX%ST%NDLAY(nd3(1),nd3(2),nd3(3))), &
                         CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)) then
                if (.not. ETCH_SNP_FEASIBLE(CTX%ST, CTX%MGEO, nd3, &
                          CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)) cycle
              end if
            end block
          end if
          if (INFOS(m)%D%S < SMIN) SMIN=INFOS(m)%D%S
        end do
        DT = CLAMP_DT(SMIN, DTCAP, TARGET, CUM)
        call ETCH_FORCE_ARRIVAL_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, INFOS, NI, DT, QEPS, IST, MSG); if (IST/=0) return
        call ETCH_SPECIAL_SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)
        CUM = CUM + DT; stepc=stepc+1
        if (CTX%PIN%PROC(PR)%DFIELD) then
          if (CUM - CUMLAST >= CTX%PIN%PROC(PR)%FLDINT .and. TARGET - CUM >= FLD_TAIL) then
            call ISO_BUILD_FIELD(CTX, PR, IST, MSG); if (IST/=0) return
            CUMLAST = CUM
          end if
        end if
        if (CTX%LISUN >= 0) then
          if (LIS_STEP_WANT(CUM)) then
            block; integer :: NREM
              call ECOLL_M(NREM); if (IST/=0) return
              call LIS_STEPLINE(CTX%LISUN, stepc, CUM, DT, NREM, '')
            end block
          else
            call LIS_STEP_HOLD(stepc, CUM, DT)
          end if
        end if
        if (stepc > ETCH_MAX_STEPS) then; IST=921; MSG='Etch: step overflow'; return; end if
      end do
      if (CTX%LISUN >= 0) then
        if (LIS_STEP_LASTNEED()) then
          block; integer :: NREM
            call ECOLL_M(NREM); if (IST/=0) return
            call LIS_STEP_LASTMP(NREM, '')
          end block
        end if
      end if
    end subroutine ISO_STEP_LOOP
    subroutine ISO_FINALIZE()
      if (CTX%PIN%PROC(PR)%DFIELD) call ETCH_CLR_FIELD()
      block
        integer :: q, nd3(3)
        G_SNPUNRES = 0; G_SNPND1 = 0
        do q=1, G_NDEF
          nd3 = G_DEFND(:,q)
          if (.not. IN_TGT(int(CTX%ST%NDLAY(nd3(1),nd3(2),nd3(3))), &
                           CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)) cycle
          if (ETCH_SNP_FEASIBLE(CTX%ST, CTX%MGEO, nd3, &
                                CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)) cycle
          G_SNPUNRES = G_SNPUNRES + 1
          if (G_SNPUNRES == 1) G_SNPND1 = nd3
        end do
      end block
      call ETCH_RESOLVE_4SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, IST, MSG); if (IST/=0) return
      block
        integer :: NFLT
        call SWEEP_FLOATING_SEG(CTX%ST, CTX%MGEO, NFLT)
      end block
      call REMOVE_DEGENERATE_SEGMENTS(CTX%ST, CTX%MGEO, CTX%EPS, IST, MSG); if (IST/=0) return
      if (allocated(MPEK)) deallocate(MPEK, MPQI, INFOS)
    end subroutine ISO_FINALIZE
    subroutine ECOLL_M(N)
      integer, intent(out) :: N
      do
        call COLLECT_MULTI_MP(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, &
                              MPEK, MPQI, N, CAP, IST, MSG)
        if (IST==300) then
          CAP=CAP*2; deallocate(MPEK, MPQI, INFOS); allocate(MPEK(4,CAP), MPQI(CAP), INFOS(CAP)); IST=0; cycle
        end if
        exit
      end do
    end subroutine ECOLL_M
  end subroutine EXECUTE_ETCH_ISO

  !-- Executes one [CMP] process: removes everything above a height.
  subroutine EXECUTE_CMP(CTX, PR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Maskin) :: MASK
    integer  :: NX,NY,NZ, ix,iy,k, i,j,L, ncol, nln, g
    integer, allocatable :: ALLLN(:)
    real(DP) :: z_max, z_floor, LEPS, REPS, LMIN, xlo,xhi,ylo,yhi
    logical  :: found
    IST=0; MSG=' '
    NX=CTX%MGEO%NX; NY=CTX%MGEO%NY; NZ=CTX%MGEO%NZ
    LEPS=CTX%EPS%EPSL; REPS=CTX%EPS%REPS

    xlo = CTX%MGEO%X(1)    - 10.0_DP
    xhi = CTX%MGEO%X(NX+1) + 10.0_DP
    ylo = CTX%MGEO%Y(1)    - 10.0_DP
    yhi = CTX%MGEO%Y(NY+1) + 10.0_DP
    allocate(MASK%POLY(1))
    allocate(MASK%POLY(1)%VX(4), MASK%POLY(1)%VY(4))
    MASK%POLY(1)%VX = (/ xlo, xhi, xhi, xlo /)
    MASK%POLY(1)%VY = (/ ylo, ylo, yhi, yhi /)
    MASK%TITLE = 'CMP internal full-domain mask'

    nln = CTX%ST%NLN
    allocate(ALLLN(max(nln,1)))
    do g = 1, nln
      ALLLN(g) = g
    end do

    z_max = -1.0d30
    do iy=1,NY+1; do ix=1,NX+1
      do k=NZ+1,1,-1
        if (CTX%ST%NDLAY(ix,iy,k) /= int(LNVAC,2)) then
          if (CTX%MGEO%Z(k) > z_max) z_max = CTX%MGEO%Z(k)
          exit
        end if
      end do
    end do; end do
    if (z_max < -1.0d29) then
      IST=341; MSG='[CMP] no non-vacant node found'; return
    end if

    if (CTX%PIN%PROC(PR)%ZTOP >= 0.0_DP) then
      z_floor = CTX%PIN%PROC(PR)%ZTOP
    else
      z_floor = z_max - CTX%PIN%PROC(PR)%CMPTH
    end if
    do k=1,NZ+1
      if (abs(z_floor-CTX%MGEO%Z(k))<LEPS) then; z_floor=CTX%MGEO%Z(k)+REPS; exit; end if
    end do

    ncol=0
    if (z_floor < z_max) then
      LMIN = MESH_MIN_WIDTH(CTX%MGEO)
      do L=1,7
        do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1
          if (.not. EDGE_REAL(L,i,j,k,NX,NY,NZ)) cycle
          call MASK_BOX_RELABEL_EDGE(CTX%ST, CTX%MGEO, MASK, (/i,j,k,L/), z_floor, .false., &
                                     -1, int(LNVAC), REPS, LMIN, IST, MSG, FROMLNS=ALLLN(1:nln))
          if (IST/=0) return
        end do; end do; end do
      end do
      do iy=1,NY+1; do ix=1,NX+1
        found=.false.
        do k=1,NZ+1
          if (CTX%ST%NDLAY(ix,iy,k)/=int(LNVAC,2) .and. CTX%MGEO%Z(k)>=z_floor) then
            CTX%ST%NDLAY(ix,iy,k)=int(LNVAC,2); found=.true.
          end if
        end do
        if (found) ncol=ncol+1
      end do; end do
    end if

    CTX%ST%IZV = COMPUTE_IZV(CTX%ST, CTX%MGEO)
    CTX%ST%DT = 0.0_DP
  end subroutine EXECUTE_CMP

  !-- Executes one [Etch] process with a mask file (removal in a box).
  subroutine EXECUTE_ETCH_MASK(CTX, PR, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Maskin) :: MASK
    integer  :: NX,NY,NZ, ix,iy,k, ksurf, NTG, ncol, i,j,L, cix,ciy
    real(DP) :: z_surf, z_floor, LEPS, REPS, LMIN
    real(DP), parameter :: MEPS=1.0e-8_DP
    logical  :: found
    IST=0; MSG=' '
    NX=CTX%MGEO%NX; NY=CTX%MGEO%NY; NZ=CTX%MGEO%NZ
    LEPS=CTX%EPS%EPSL; REPS=CTX%EPS%REPS
    NTG = CTX%PIN%PROC(PR)%NLAYR
    call LOAD_MASK(trim(MASKDIR)//trim(CTX%PIN%PROC(PR)%MASK), MASK, IST, MSG); if (IST/=0) return
    if (.not.(CTX%PIN%PROC(PR)%TIME>0.0_DP)) then; IST=331; MSG='[Etch] mask: time <= 0'; return; end if
    found=.false.; cix=0; ciy=0
    outer: do ix=1,NX+1
      do iy=1,NY+1
        if (.not. IS_INSIDE(CTX%MGEO%X(ix),CTX%MGEO%Y(iy),MASK,MEPS)) cycle
        ksurf=0
        do k=NZ+1,1,-1
          if (CTX%ST%NDLAY(ix,iy,k)/=int(LNVAC,2)) then; ksurf=k; exit; end if
        end do
        if (ksurf/=0) then
        if (any(int(CTX%ST%NDLAY(ix,iy,ksurf))==CTX%PIN%PROC(PR)%LAYRS(1:NTG))) then
          cix=ix; ciy=iy; found=.true.; exit outer
        end if
        end if
      end do
    end do outer
    if (.not. found) then; IST=332; MSG='[Etch] mask: no exposed target column inside mask'; return; end if
    z_surf  = COLUMN_TOP_Z(CTX%ST, CTX%MGEO, cix, ciy)
    block
      integer  :: kk, lnk
      real(DP) :: trem, dzz, rr
      trem = CTX%PIN%PROC(PR)%TIME
      z_floor = CTX%MGEO%Z(1) - (CTX%MGEO%Z(2) - CTX%MGEO%Z(1))
      do kk = ksurf, 2, -1
        dzz = CTX%MGEO%Z(kk) - CTX%MGEO%Z(kk-1)
        if (kk == ksurf) dzz = z_surf - CTX%MGEO%Z(kk-1)
        lnk = int(CTX%ST%NDLAY(cix,ciy,kk))
        rr  = LN_RATE(lnk, CTX%PIN%PROC(PR)%LAYRS(1:NTG), CTX%PIN%PROC(PR)%LRATE(1:NTG), NTG)
        if (rr <= 0.0_DP) cycle
        if (dzz / rr >= trem) then
          z_floor = CTX%MGEO%Z(kk-1) + (dzz - trem*rr); trem = 0.0_DP; exit
        end if
        trem = trem - dzz / rr
      end do
    end block
    do k=1,NZ+1
      if (abs(z_floor-CTX%MGEO%Z(k))<LEPS) then; z_floor=CTX%MGEO%Z(k)+REPS; exit; end if
    end do
    ncol=0
    if (z_floor < z_surf) then
      LMIN = MESH_MIN_WIDTH(CTX%MGEO)
      do L=1,7
        do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1
          if (.not. EDGE_REAL(L,i,j,k,NX,NY,NZ)) cycle
          call MASK_BOX_RELABEL_EDGE(CTX%ST, CTX%MGEO, MASK, (/i,j,k,L/), z_floor, .false., &
                                     -1, int(LNVAC), REPS, LMIN, IST, MSG, &
                                     FROMLNS=CTX%PIN%PROC(PR)%LAYRS(1:NTG))
          if (IST/=0) return
        end do; end do; end do
      end do
      do iy=1,NY+1; do ix=1,NX+1
        if (.not. IS_INSIDE(CTX%MGEO%X(ix),CTX%MGEO%Y(iy),MASK,MEPS)) cycle
        found=.false.
        do k=1,NZ+1
          if (any(int(CTX%ST%NDLAY(ix,iy,k))==CTX%PIN%PROC(PR)%LAYRS(1:NTG)) .and. CTX%MGEO%Z(k)>=z_floor) then
            CTX%ST%NDLAY(ix,iy,k)=int(LNVAC,2); found=.true.
          end if
        end do
        if (found) ncol=ncol+1
      end do; end do
    end if
    CTX%ST%IZV = COMPUTE_IZV(CTX%ST, CTX%MGEO)
    CTX%ST%DT = 0.0_DP
  end subroutine EXECUTE_ETCH_MASK

  subroutine ISO_BUILD_FIELD(CTX, PR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    IST = 0; MSG = ' '
    if (G_EF_OK) then; call EFIELD_FREE(G_EF); G_EF_OK = .false.; end if
      block
        integer  :: NSW, NUPDH(16), NOSC
        real(DP) :: DMAXH(16)
        logical  :: CONV
        call EFIELD_BUILD(G_EF, CTX%ST, CTX%MGEO, &
             CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, IST, MSG, VLAM=CTX%EPS%VLAMDA)
        if (IST/=0) return
        call EFIELD_SET_RATE(G_EF, CTX%ST%NLN, CTX%PIN%PROC(PR)%LAYRS, &
             CTX%PIN%PROC(PR)%LRATE(1:CTX%PIN%PROC(PR)%NLAYR), CTX%PIN%PROC(PR)%NLAYR)
        block
          integer :: gused
          gused = 0
          call EFIELD_GEO_ETCH(G_EF, CTX%ST, CTX%MGEO, gused, NSW, IST, MSG)
          if (IST/=0) return
          if (gused == 1) then
            CONV = (len_trim(MSG) == 0); NOSC = 0
          end if
          if (gused == 0) call EFIELD_SOLVE(G_EF, CTX%ST, CTX%MGEO, 16, NSW, DMAXH, NUPDH, CONV, NOSC, IST, MSG)
        end block
        if (IST/=0) return
        G_EF_OK = .true.
        if (CTX%LISUN >= 0) then
          if (.not.CONV) call LIS_WARN(CTX%LISUN, 'WARNING '//trim(MSG))
        end if
        MSG = ' '
      end block
  end subroutine ISO_BUILD_FIELD

end module Sim_etch_iso
