!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_etch_ani
  !-- [Etch] with eta > 0: directional etching (eta = 1, MP method) and mixed etching (0 < eta < 1).
  use Kinds
  use Const_topo, only: LNVAC, FLD_TAIL
  use Pre_types,  only: Simstat, Meshgeo, Prectx, Procrec
  use Pre_topo,   only: EDGE_ENDPTS
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, SEGMENT_FROM_INTERVALS, MERGE_ADJ, &
                        GET_EPS_QR, RESOLVE_QEPS_ND, SETUP_QEPS, CLAMP_DT, EDGE_COUNT, &
                        PERFORATION_SNAP, SWEEP_FLOATING_SEG
  use Sim_moving_point, only: RATEQ_CORR, ARRIVAL_T, POS_AT_T, EDGE_LEN, &
                              EDGE_ENDP, EDGES_AT_NODE, NODE_AT_START
  use Etch_field,    only: Efield, EFIELD_BUILD, EFIELD_SET_RATE, EFIELD_SOLVE, &
                           EFIELD_T_AT, EFIELD_FREE, EFIELD_SOLVE_ANI, EFIELD_SOLVE_MIX, &
                           EFIELD_NDIDX, BIGD_EF, MPC_RELEASE_WAIT, MPC_CLASSIFY_LIST
  use Sim_depo,      only: Dpinfo
  use Sim_degenerate,only: REMOVE_DEGENERATE_SEGMENTS
  use Top_listing,   only: LIS_WARN, LIS_COND, LIS_MPDT, LIS_STEPLINE, FMT_E5, FMT_G, &
                           LIS_STEP_WANT, LIS_STEP_HOLD, LIS_STEP_LASTNEED, LIS_STEP_LASTMP
  use Sim_etch_core
  implicit none
  private
  real(DP), save :: G_RVMX_ANI = huge(1.0_DP)
  real(DP), parameter :: DT_INST = 1.0d-3
  type(Efield), save :: G_EF
  logical,      save :: G_EF_OK = .false.
  public :: EXECUTE_ETCH_ANI

  integer, parameter :: ETCH_MAX_STEPS = 100000

contains

  subroutine COMPUTE_ETCH_MP_INFO_M(ST, MGEO, EI,EJ,EK,EL, QI, TGTS, NTGT, PR, INFO, OK, IST, MSG)
    type(Simstat),  intent(in)  :: ST
    type(Meshgeo),  intent(in)  :: MGEO
    integer,        intent(in)  :: EI,EJ,EK,EL, QI, NTGT, TGTS(NTGT)
    type(Procrec),  intent(in)  :: PR
    type(Etinfo_M),   intent(out) :: INFO
    logical,        intent(out) :: OK
    integer,        intent(out) :: IST
    character(len=*),intent(out):: MSG
    type(Ivl) :: IV
    integer   :: MI, VI, DIR, S3(3), E3(3), NIV, NBLN, PBK, PBND(3), TARGET_LN, gg
    real(DP)  :: TPA, PBT, LE, LPP, DVEC(3), XS(3), XE(3), V
    logical   :: ATND, ISTGT
    OK=.false.; IST=0; MSG=' '; PBND=0; NBLN=-1
    call INTERVALS_OF_EDGE(ST, (/EI,EJ,EK,EL/), IV, IST, MSG); if (IST/=0) return
    NIV = IV%N
    ISTGT=.false.; do gg=1,NTGT; if (IV%LN(QI+1)==TGTS(gg)) ISTGT=.true.; end do
    if (ISTGT) then; MI=QI; VI=QI+1; else; MI=QI+1; VI=QI; end if
    if (MI < VI) then; TPA = IV%TB(MI+1); else; TPA = IV%TB(VI+1); end if
    if (MI < VI) then; DIR = -1; else; DIR = +1; end if
    do
      if (abs(IV%TB(MI+1) - IV%TA(MI+1)) > 1.0d-9) exit
      if (DIR < 0) then
        if (MI - 1 < 0) exit
        if (.not. IN_TGT(int(IV%LN(MI)), TGTS, NTGT)) exit
        MI = MI - 1
      else
        if (MI + 1 > NIV - 1) exit
        if (.not. IN_TGT(int(IV%LN(MI+2)), TGTS, NTGT)) exit
        MI = MI + 1
      end if
    end do
    TARGET_LN = IV%LN(MI+1)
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
    XS = (/ MGEO%X(S3(1)), MGEO%Y(S3(2)), MGEO%Z(S3(3)) /)
    XE = (/ MGEO%X(E3(1)), MGEO%Y(E3(2)), MGEO%Z(E3(3)) /)
    DVEC = (XE - XS) * real(DIR, DP)
    block
      real(DP) :: TA_, TB_, dD
      logical  :: OKA, OKB
      if (.not. G_EF_OK) return
      call EFIELD_T_AT(G_EF, EI,EJ,EK,EL, TPA, TA_, OKA)
      call EFIELD_T_AT(G_EF, EI,EJ,EK,EL, PBT, TB_, OKB)
      if (.not.(OKA .and. OKB)) return
      dD = TB_ - TA_
      if (PR%ETA >= 1.0_DP) then
        if (TB_ > G_TIME) then
          dD = TB_ - G_TIME
        else
          dD = DT_INST
        end if
      else
        if (dD <= 0.0_DP) return
      end if
      V = LPP / dD
    end block
    if (V <= 0.0_DP) return
    INFO%D%EI=EI; INFO%D%EJ=EJ; INFO%D%EK=EK; INFO%D%EL=EL; INFO%D%QI=QI; INFO%D%DIR=DIR
    INFO%D%TPA=TPA; INFO%D%PBT=PBT; INFO%D%LEDGE=LE; INFO%D%LPAPB=LPP; INFO%D%V=V
    INFO%D%S = ARRIVAL_T(V, V, LPP)
    INFO%PBKIND=PBK; INFO%PBND=PBND; INFO%PBLN=NBLN
    OK=.true.
  end subroutine COMPUTE_ETCH_MP_INFO_M

  subroutine ANI_BUILD_FIELD(CTX, PR, IST, MSG, OKF)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    logical, intent(out), optional  :: OKF
    integer  :: NSW, NOSC, NT
    logical  :: CONV
    real(DP) :: DMAXH(100)
    integer  :: NUPDH(100)
    IST=0; MSG=' '
    if (G_EF_OK) then; call EFIELD_FREE(G_EF); G_EF_OK=.false.; end if
    NT = CTX%PIN%PROC(PR)%NLAYR
    call EFIELD_BUILD(G_EF, CTX%ST, CTX%MGEO, &
                      CTX%PIN%PROC(PR)%LAYRS, NT, IST, MSG, VLAM=CTX%EPS%VLAMDA)
    if (IST/=0) return
    if (CTX%PIN%PROC(PR)%ETA >= 1.0_DP) then
      call EFIELD_SET_RATE(G_EF, CTX%ST%NLN, CTX%PIN%PROC(PR)%LAYRS, &
           CTX%PIN%PROC(PR)%LRATE(1:NT), NT)
      call EFIELD_SOLVE_ANI(G_EF, CTX%ST, CTX%MGEO, IST, MSG, &
           CTX%PIN%PROC(PR)%LAYRS, NT, CTX%PIN%PROC(PR)%CHKTIME)
      if (IST/=0) return
      NSW = 0
      G_EF_OK = .true.
      if (present(OKF)) OKF = any(G_EF%PHIN < BIGD_EF)
    else
      call EFIELD_SET_RATE(G_EF, CTX%ST%NLN, CTX%PIN%PROC(PR)%LAYRS, &
           CTX%PIN%PROC(PR)%LRATE(1:NT), NT)
      call EFIELD_SOLVE_MIX(G_EF, CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%ETA, &
           CTX%PIN%PROC(PR)%DIR, 100, NSW, DMAXH, NUPDH, CONV, NOSC, IST, MSG)
      if (IST/=0) return
      G_EF_OK = .true.
      if (present(OKF)) OKF = any(G_EF%PHIN < BIGD_EF)
      if (CTX%LISUN >= 0) then
        if (.not.CONV) call LIS_WARN(CTX%LISUN, 'WARNING '//trim(MSG))
        MSG = ' '
      end if
    end if
  end subroutine ANI_BUILD_FIELD

  !-- Executes one [Etch] process with eta > 0.
  subroutine EXECUTE_ETCH_ANI(CTX, PR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: NMP, m, NI, stepc, CAP
    integer,      allocatable :: MPEK(:,:), MPQI(:)
    type(Etinfo_M), allocatable :: INFOS(:)
    real(DP) :: QND, QPHYS, MMIN, QEPS, SMIN, DT, CUM, TARGET, DTCAP
    integer  :: RBCNT
    integer  :: NRELTOT
    logical  :: RECLS
    integer  :: NDWTOT, NDFTOT
    type(Etinfo_M) :: INFO
    logical  :: OK
    real(DP) :: CUMLAST
    IST=0; MSG=' '
    call ANI_SETUP(NMP); if (IST/=0) return
    if (CTX%LISUN >= 0) then
      if (.not. (G_EF_OK .and. CTX%PIN%PROC(PR)%ETA < 1.0_DP)) then
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping; no direct method for this process)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      else if (CTX%PIN%PROC(PR)%MPMETH) then
        call LIS_COND(CTX%LISUN, 'method: MP (time stepping)')
        call LIS_MPDT(CTX%LISUN, CTX%PIN%PROC(PR)%DT, CTX%PIN%PROC(PR)%QEPSD)
      else
        call LIS_COND(CTX%LISUN, 'method: direct')
      end if
    end if
    if ((.not. CTX%PIN%PROC(PR)%MPMETH) .and. G_EF_OK .and. CTX%PIN%PROC(PR)%ETA < 1.0_DP) then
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
      call ANI_STEP_LOOP(); if (IST/=0) return
    end if

    call ANI_FINALIZE(); if (IST/=0) return
  contains
    subroutine ANI_SETUP(NMP0)
      integer, intent(out) :: NMP0
      block
        real(DP) :: nrm
        associate (P => CTX%PIN%PROC(PR))
          nrm = sqrt(P%DIR(1)**2 + P%DIR(2)**2 + P%DIR(3)**2)
          if (nrm == 0.0_DP) then; IST=100; MSG='[Etch] direction missing or zero'; return; end if
          P%DIR = P%DIR / nrm
          if (.not.(P%DT > 0.0_DP)) then; IST=103; MSG='[Etch] dt missing or must be > 0'; return; end if
          if (P%DT > P%TIME)        then; IST=104; MSG='[Etch] dt must be <= time'; return; end if
          if (.not.(P%ETA > 0.0_DP .and. P%ETA <= 1.0_DP)) then; IST=105; MSG='[Etch] eta missing or must be in [0,1]'; return; end if
        end associate
      end block
      CAP=EDGE_COUNT(CTX%MGEO); allocate(MPEK(4,CAP), MPQI(CAP), INFOS(CAP))
      QND = RESOLVE_QEPS_ND(CTX%EPS, CTX%PIN%PROC(PR)%QEPSD)
      G_VLAMDA = CTX%EPS%VLAMDA
      call SETUP_QEPS(CTX%ST, CTX%EPS, CTX%MGEO, QND, QPHYS, MMIN, IST, MSG); if (IST/=0) return
      QEPS = QPHYS
      G_NDEF = 0; G_SNPUNRES = 0; G_SNPND1 = 0
      G_SNPFC_CNT = 0
      G_LISUN = CTX%LISUN
      block; integer :: gg
        do gg = 1, CTX%PIN%PROC(PR)%NLAYR
          if (.not.((.not. CTX%PIN%PROC(PR)%MPMETH) .and. CTX%PIN%PROC(PR)%ETA < 1.0_DP)) &
          CTX%PIN%PROC(PR)%LRATE(gg) = RATEQ_CORR(CTX%PIN%PROC(PR)%LRATE(gg), QND)
        end do
        CTX%PIN%PROC(PR)%RATE = maxval(CTX%PIN%PROC(PR)%LRATE(1:CTX%PIN%PROC(PR)%NLAYR))
      end block
      call ETCH_SPECIAL_SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR)
      call ECOLL_M(NMP0); if (IST/=0) return
      if (NMP0 == 0) then; IST=920; MSG='Etch: no open surface (target<->vacant), 0 moving points'; return; end if

      TARGET=CTX%PIN%PROC(PR)%TIME; DTCAP=CTX%PIN%PROC(PR)%DT; CUM=0.0_DP; stepc=0
      if (.not. CTX%PIN%PROC(PR)%DFIELD) then
        IST=160; MSG='[Etch] eta>0 (anisotropic/mixed) requires field mode'; return
      end if
      G_RVMX_ANI = CTX%EPS%ALEPS
      call ANI_BUILD_FIELD(CTX, PR, IST, MSG); if (IST/=0) return
      CUMLAST = 0.0_DP
      RBCNT = 0; NRELTOT = 0; RECLS = .true.; NDWTOT = 0; NDFTOT = 0
    end subroutine ANI_SETUP
    subroutine ANI_STEP_LOOP()
      do while (CUM < TARGET)
        G_SNPDEFER = 0
        G_STEPC = stepc; G_TIME = CUM
        call ECOLL_M(NMP); if (IST/=0) return
        if (NMP==0) exit
        if (CTX%PIN%PROC(PR)%ETA >= 1.0_DP .and. G_EF_OK .and. CTX%PIN%PROC(PR)%CHKTIME > 0) then
          block
            integer :: NREL, NDW, NDF
            call MPC_CLASSIFY_LIST(G_EF, CTX%ST, CTX%MGEO, NMP, MPEK, MPQI, &
                 CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, &
                 CTX%PIN%PROC(PR)%CHKTIME, NREL, NDW, NDF)
            NRELTOT = NRELTOT + NREL; NDWTOT = NDWTOT + NDW; NDFTOT = NDFTOT + NDF
            RECLS = .false.
          end block
        end if
        NI=0
        do m=1,NMP
          call COMPUTE_ETCH_MP_INFO_M(CTX%ST, CTX%MGEO, &
               MPEK(1,m),MPEK(2,m),MPEK(3,m),MPEK(4,m), MPQI(m), &
               CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, &
               CTX%PIN%PROC(PR), INFO, OK, IST, MSG); if (IST/=0) return
          if (.not. OK) cycle
          if (CTX%PIN%PROC(PR)%ETA > 0.0_DP .and. G_EF_OK) then
            if (G_EF%MPSQ(MPEK(1,m),MPEK(2,m),MPEK(3,m),MPEK(4,m),MPQI(m)+1) /= 0_1) cycle
          end if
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
        if (CUM - CUMLAST >= CTX%PIN%PROC(PR)%FLDINT .and. TARGET - CUM >= FLD_TAIL) then
          block
            type(Efield) :: EFSAVE
            logical      :: SAVED, OKF
            SAVED = G_EF_OK
            if (SAVED) then; EFSAVE = G_EF; G_EF_OK = .false.; end if
            call ANI_BUILD_FIELD(CTX, PR, IST, MSG, OKF); if (IST/=0) return
            if (OKF) then
              if (SAVED) call EFIELD_FREE(EFSAVE)
              CUMLAST = CUM
              RECLS = .true.
              RBCNT = RBCNT + 1
            else
              call EFIELD_FREE(G_EF)
              if (SAVED) then; G_EF = EFSAVE; G_EF_OK = .true.; end if
              CUMLAST = CUM
            end if
          end block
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
    end subroutine ANI_STEP_LOOP
    subroutine ANI_FINALIZE()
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
      if (G_EF_OK)  then; call EFIELD_FREE(G_EF);  G_EF_OK  = .false.; end if
      G_R4WIDE = 0; G_SNP_CAP = 4
      call ETCH_RESOLVE_4SEG_M(CTX%ST, CTX%MGEO, CTX%PIN%PROC(PR)%LAYRS, CTX%PIN%PROC(PR)%NLAYR, IST, MSG); if (IST/=0) return
      block
        integer :: NFLT
        character(len=64) :: lf
        call SWEEP_FLOATING_SEG(CTX%ST, CTX%MGEO, NFLT)
      end block
      call REMOVE_DEGENERATE_SEGMENTS(CTX%ST, CTX%MGEO, CTX%EPS, IST, MSG); if (IST/=0) return
      if (allocated(MPEK)) deallocate(MPEK, MPQI, INFOS)
    end subroutine ANI_FINALIZE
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
  end subroutine EXECUTE_ETCH_ANI

end module Sim_etch_ani
