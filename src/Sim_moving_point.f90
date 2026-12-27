!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_moving_point
  !-- Common routines of the moving points: interpolation of the rate on a cell edge, arrival time,
  !   position after a time, geometry of the cell edges.
  use Kinds
  use Pre_types, only: Meshgeo
  use Pre_topo,  only: EDGE_ENDPTS, EDGE_REAL
  implicit none
  private
  public :: RATEQ_CORR, RATE_AT_T, ARRIVAL_T, POS_AT_T
  public :: EDGE_ENDP, EDGE_LEN, EDGES_AT_NODE, NODE_AT_START

  real(DP), parameter :: BETA_LIN = 1.0d-6

contains

  real(DP) function RATEQ_CORR(V, QEPS)
    real(DP), intent(in) :: V, QEPS
    RATEQ_CORR = V * (1.0_DP - QEPS)
  end function RATEQ_CORR

  !-- Linear interpolation of the rate on a cell edge.
  real(DP) function RATE_AT_T(VA, VB, T)
    real(DP), intent(in) :: VA, VB, T
    RATE_AT_T = VA + (VB - VA) * T
  end function RATE_AT_T

  !-- Time to go from Pa to Pb with a linearly varying rate.
  real(DP) function ARRIVAL_T(VA, VB, L)
    real(DP), intent(in) :: VA, VB, L
    real(DP) :: BETA
    if (L <= 0.0_DP) then; ARRIVAL_T = 0.0_DP; return; end if
    if (VA <= 0.0_DP .or. VB <= 0.0_DP) then
      ARRIVAL_T = huge(1.0_DP); return
    end if
    if (abs(VB - VA) < BETA_LIN * VA) then
      ARRIVAL_T = L / VA; return
    end if
    BETA = (VB - VA) / L
    ARRIVAL_T = (log(VB) - log(VA)) / BETA
  end function ARRIVAL_T

  !-- Distance from Pa after the time t.
  real(DP) function POS_AT_T(VA, VB, L, T)
    real(DP), intent(in) :: VA, VB, L, T
    real(DP) :: BETA
    if (T <= 0.0_DP .or. L <= 0.0_DP) then; POS_AT_T = 0.0_DP; return; end if
    if (VA <= 0.0_DP) then; POS_AT_T = 0.0_DP; return; end if
    BETA = (VB - VA) / L
    if (abs(BETA * T) < BETA_LIN) then
      POS_AT_T = VA * T * (1.0_DP + 0.5_DP * BETA * T); return
    end if
    POS_AT_T = (VA / BETA) * (exp(BETA * T) - 1.0_DP)
  end function POS_AT_T

  !-- Nodes of the two ends of a cell edge.
  subroutine EDGE_ENDP(UNIT, L, S, E)
    integer, intent(in)  :: UNIT(3), L
    integer, intent(out) :: S(3), E(3)
    integer :: O1(3), O2(3)
    call EDGE_ENDPTS(L, O1, O2)
    S = UNIT + O1
    E = UNIT + O2
  end subroutine EDGE_ENDP

  !-- Length of a cell edge.
  real(DP) function EDGE_LEN(MGEO, UNIT, L)
    type(Meshgeo), intent(in) :: MGEO
    integer,       intent(in) :: UNIT(3), L
    integer  :: S(3), E(3)
    real(DP) :: SX, SY, SZ, EX, EY, EZ
    call EDGE_ENDP(UNIT, L, S, E)
    SX = MGEO%X(min(S(1), size(MGEO%X)))
    SY = MGEO%Y(min(S(2), size(MGEO%Y)))
    SZ = MGEO%Z(min(S(3), size(MGEO%Z)))
    EX = MGEO%X(min(E(1), size(MGEO%X)))
    EY = MGEO%Y(min(E(2), size(MGEO%Y)))
    EZ = MGEO%Z(min(E(3), size(MGEO%Z)))
    EDGE_LEN = sqrt((EX-SX)**2 + (EY-SY)**2 + (EZ-SZ)**2)
  end function EDGE_LEN

  !-- Cell edges at a node (14 at most).
  subroutine EDGES_AT_NODE(NODE, NX, NY, NZ, EK, NE)
    integer, intent(in)  :: NODE(3), NX, NY, NZ
    integer, intent(out) :: EK(4, 14), NE
    integer :: L, O1(3), O2(3), U(3), SIDE
    NE = 0
    do L = 1, 7
      call EDGE_ENDPTS(L, O1, O2)
      do SIDE = 1, 2
        if (SIDE == 1) then
          U = NODE - O1
        else
          U = NODE - O2
        end if
        if (U(1) < 1 .or. U(1) > NX+1) cycle
        if (U(2) < 1 .or. U(2) > NY+1) cycle
        if (U(3) < 1 .or. U(3) > NZ+1) cycle
        if (.not. EDGE_REAL(L, U(1), U(2), U(3), NX, NY, NZ)) cycle
        NE = NE + 1
        EK(1,NE)=U(1); EK(2,NE)=U(2); EK(3,NE)=U(3); EK(4,NE)=L
      end do
    end do
  end subroutine EDGES_AT_NODE

  !-- True if the node is the end t = 0 of the cell edge.
  logical function NODE_AT_START(NODE, UNIT, L)
    integer, intent(in) :: NODE(3), UNIT(3), L
    integer :: S(3), E(3)
    call EDGE_ENDP(UNIT, L, S, E)
    NODE_AT_START = all(NODE == S)
  end function NODE_AT_START

end module Sim_moving_point
