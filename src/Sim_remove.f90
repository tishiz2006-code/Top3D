!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_remove
  !-- [Remove]: turns a layer (or all layers of a material) into vacant.
  use Kinds
  use Const_topo, only: LNVAC
  use Pre_types,  only: Simstat, Meshgeo, Prectx, Procrec
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE, MERGE_ADJ, SEGMENT_FROM_INTERVALS, &
                        MESH_MIN_WIDTH, COMPUTE_IZV, SWEEP_FLOATING_SEG
  use Pre_topo,   only: EDGE_REAL
  use Inp_mask,   only: Maskin, LOAD_MASK, IS_INSIDE
  use Sim_depo,   only: MASK_BOX_RELABEL_EDGE
  implicit none
  private
  public :: EXECUTE_REMOVE, REMOVE_TARGET_LN

contains

  !-- Layer numbers to be removed by a [Remove] block.
  subroutine REMOVE_TARGET_LN(ST, PR, TGT, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Procrec),    intent(in)  :: PR
    integer,          intent(out) :: TGT, IST
    character(len=*), intent(out) :: MSG
    integer :: ln
    IST = 0; MSG = ' '; TGT = -1
    if (PR%LAYR >= 0) then
      TGT = PR%LAYR
      if (TGT >= ST%NLN) then; IST=910; MSG='Remove: layer out of LSTACK range'; return; end if
      return
    end if
    do ln = ST%NLN-1, 1, -1
      if (ST%LSTK(2, ln+1) == PR%MATID) then; TGT = ln; return; end if
    end do
    IST = 911; MSG = 'Remove: material_id not found in LSTACK'
  end subroutine REMOVE_TARGET_LN

  subroutine COLLAPSE_DEGEN_VAC(IV)
    type(Ivl), intent(inout) :: IV
    type(Ivl) :: R
    integer   :: k
    R%N = 0
    do k = 1, IV%N
      if (IV%LN(k) == LNVAC .and. (IV%TB(k)-IV%TA(k)) < 1.0d-9) cycle
      R%N = R%N + 1; R%TA(R%N)=IV%TA(k); R%TB(R%N)=IV%TB(k); R%LN(R%N)=IV%LN(k)
    end do
    IV = R
  end subroutine COLLAPSE_DEGEN_VAC

  !-- Executes one [Remove] process.
  subroutine EXECUTE_REMOVE(CTX, PR, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    type(Procrec),    intent(in)    :: PR
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: TGT, i, j, k, L, m
    type(Ivl) :: IV
    logical   :: hit
    IST = 0; MSG = ' '
    call REMOVE_TARGET_LN(CTX%ST, PR, TGT, IST, MSG); if (IST/=0) return

    if (len_trim(PR%MASK) > 0) then
      call MASKED_REMOVE(CTX, PR, TGT, MASKDIR, IST, MSG); return
    end if

    associate (MG => CTX%MGEO, ST => CTX%ST)
    do k = 1, MG%NZ+2; do j = 1, MG%NY+2; do i = 1, MG%NX+2
      if (int(ST%NDLAY(i,j,k)) == TGT) ST%NDLAY(i,j,k) = int(LNVAC, 2)
    end do; end do; end do

    do L = 1, 7; do k = 1, MG%NZ+1; do j = 1, MG%NY+1; do i = 1, MG%NX+1
      if (ST%SEG(i,j,k,L)%T0 < 0.0_DP) cycle
      call INTERVALS_OF_EDGE(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
      hit = .false.
      do m = 1, IV%N; if (IV%LN(m) == TGT) hit = .true.; end do
      if (.not. hit) cycle
      do m = 1, IV%N; if (IV%LN(m) == TGT) IV%LN(m) = LNVAC; end do
      call COLLAPSE_DEGEN_VAC(IV)
      call MERGE_ADJ(IV)
      call SEGMENT_FROM_INTERVALS(ST, (/i,j,k,L/), IV, IST, MSG); if (IST/=0) return
    end do; end do; end do; end do
    end associate

    block
      integer :: NFLT
      call SWEEP_FLOATING_SEG(CTX%ST, CTX%MGEO, NFLT)
    end block
  end subroutine EXECUTE_REMOVE

  subroutine MASKED_REMOVE(CTX, PR, TGT, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    type(Procrec),    intent(in)    :: PR
    integer,          intent(in)    :: TGT
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Maskin) :: MASK
    integer  :: NX, NY, NZ, i, j, k, L, ncol
    real(DP) :: REPS, LMIN, ZTOP
    real(DP), parameter :: MEPS = 1.0e-8_DP
    IST=0; MSG=' '
    NX=CTX%MGEO%NX; NY=CTX%MGEO%NY; NZ=CTX%MGEO%NZ
    REPS=CTX%EPS%REPS; LMIN=MESH_MIN_WIDTH(CTX%MGEO)
    call LOAD_MASK(trim(MASKDIR)//trim(PR%MASK), MASK, IST, MSG); if (IST/=0) return
    ZTOP = CTX%MGEO%Z(NZ+1) + 1.0_DP
    do L=1,7
      do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1
        if (.not. EDGE_REAL(L,i,j,k,NX,NY,NZ)) cycle
        call MASK_BOX_RELABEL_EDGE(CTX%ST, CTX%MGEO, MASK, (/i,j,k,L/), &
             ZTOP, .true., TGT, int(LNVAC), REPS, LMIN, IST, MSG)
        if (IST/=0) return
      end do; end do; end do
    end do
    ncol=0
    do j=1,NY+1; do i=1,NX+1
      if (.not. IS_INSIDE(CTX%MGEO%X(i), CTX%MGEO%Y(j), MASK, MEPS)) cycle
      ncol=ncol+1
      do k=1,NZ+1
        if (int(CTX%ST%NDLAY(i,j,k))==TGT) CTX%ST%NDLAY(i,j,k)=int(LNVAC,2)
      end do
    end do; end do
    block
      integer :: NFLT
      call SWEEP_FLOATING_SEG(CTX%ST, CTX%MGEO, NFLT)
    end block
    CTX%ST%IZV = COMPUTE_IZV(CTX%ST, CTX%MGEO)
    CTX%ST%DT  = 0.0_DP
  end subroutine MASKED_REMOVE

end module Sim_remove
