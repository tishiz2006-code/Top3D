!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Pre_state
  !-- Builds the initial state (all vacant) and allocates the arrays of the state.
  use Kinds
  use Const_topo, only: LNVAC, NEPU
  use Pre_types,  only: Simstat, Meshgeo
  implicit none
  private
  public :: BUILD_INIT_STATE, ALLOC_STATE

contains

  subroutine ALLOC_STATE(ST, NX, NY, NZ)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: NX, NY, NZ
    allocate(ST%NDLAY(NX+2, NY+2, NZ+2))          ! node (1..NX+2)
    allocate(ST%SEG  (NX+1, NY+1, NZ+1, NEPU))
    allocate(ST%RNODE(NX+2, NY+2, NZ+2))
    allocate(ST%RQPT (NX+1, NY+1, NZ+1, NEPU, 2))
    allocate(ST%NTRACK(NX+2, NY+2, NZ+2))
    allocate(ST%QTRACK(NX+1, NY+1, NZ+1, NEPU, 2))
  end subroutine ALLOC_STATE

  !-- Builds the initial state (all vacant).
  subroutine BUILD_INIT_STATE(MGEO, ST)
    type(Meshgeo), intent(in)  :: MGEO
    type(Simstat), intent(out) :: ST
    integer :: NX, NY, NZ

    NX = MGEO%NX; NY = MGEO%NY; NZ = MGEO%NZ
    call ALLOC_STATE(ST, NX, NY, NZ)

    ST%NDLAY = int(LNVAC, 2)
    ST%RNODE = 0.0_DP
    ST%RQPT  = 0.0_DP
    ST%NTRACK = .false.
    ST%QTRACK = .false.
    ST%LSTK      = 0
    ST%LSTK(1,1) = 0             ! LSTACK[0] = (process_order=0,
    ST%LSTK(2,1) = 0             !             material_id=0 = vacant)
    ST%NLN   = 1
    ST%IZV   = NZ
    ST%IPORD = -1
    ST%TCUM  = 0.0_DP
    ST%DT    = 0.0_DP
    ST%EPSND = 0.0_DP
    ST%EPSLM = 0.0_DP
  end subroutine BUILD_INIT_STATE

end module Pre_state
