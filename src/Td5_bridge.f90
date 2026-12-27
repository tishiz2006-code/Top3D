!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_bridge
  !-- Builds the data of one cell (vertices and the intervals on its six ridge lines) from the state.
  use Kinds
  use Pre_types,  only: Simstat, Meshgeo
  use Pre_topo,   only: CELL_VERT, RIDGE_EDGE
  use Sim_common, only: Ivl, INTERVALS_OF_EDGE
  use Td5_cell,   only: Celldata, MAXRI
  implicit none
  private
  public :: BUILD_CELL_DATA_FOR_TETRA

contains

  !-- Builds the data of the cell NC of the unit (i, j, k).
  subroutine BUILD_CELL_DATA_FOR_TETRA(ST, MGEO, I, J, K, NC, &
                                       CELL, IST, MSG)
    type(Simstat),    intent(in)  :: ST
    type(Meshgeo),    intent(in)  :: MGEO
    integer,          intent(in)  :: I, J, K, NC
    type(Celldata),   intent(out) :: CELL
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer   :: V(3,4), VTX, II, JJ, KK, NSR, LS, OFF(3), LI, EK(4), M
    type(Ivl) :: IV
    IST = 0; MSG = ' '
    CELL%RN = 0

    call CELL_VERT(NC, V)
    do VTX = 1, 4
      II = I + V(1,VTX); JJ = J + V(2,VTX); KK = K + V(3,VTX)
      CELL%P(1, VTX-1) = MGEO%X(II)
      CELL%P(2, VTX-1) = MGEO%Y(JJ)
      CELL%P(3, VTX-1) = MGEO%Z(KK)
      CELL%NID(VTX-1) = II + size(MGEO%X) * (JJ + size(MGEO%Y) * KK)
    end do

    do NSR = 0, 5
      call RIDGE_EDGE(NC, NSR, LS, OFF)
      LI = abs(LS)
      EK = (/ I+OFF(1), J+OFF(2), K+OFF(3), LI /)
      call INTERVALS_OF_EDGE(ST, EK, IV, IST, MSG)
      if (IST /= 0) return
      if (IV%N > MAXRI) then
        IST = 1
        MSG = 'build_cell_data_for_tetra: > 4 intervals on a ridge (A)'
        return
      end if
      CELL%RN(NSR) = IV%N
      do M = 1, IV%N
        CELL%RTA(NSR,M) = IV%TA(M)
        CELL%RTB(NSR,M) = IV%TB(M)
        CELL%RLN(NSR,M) = IV%LN(M)
      end do
    end do
  end subroutine BUILD_CELL_DATA_FOR_TETRA

end module Td5_bridge
