!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_cell
  !-- Data of one cell for the division into tetrahedra; conversion from the direction of the cell
  !   edges to the direction of the ridge lines.
  use Kinds
  use Pre_topo, only: RIDGE_EDGE, RIDGE_NODES
  implicit none
  private
  public :: Celldata, MAXRI, CONVERT_EDGE_TO_RIDGE, &
            RIDGE_POSITION, GET_ALL_LAYERS

  integer, parameter :: MAXRI = 4

  type Celldata
    real(DP) :: P(3,0:3)       = 0.0_DP
    integer  :: RN(0:5)        = 0
    real(DP) :: RTA(0:5,MAXRI) = 0.0_DP   ! t_s
    real(DP) :: RTB(0:5,MAXRI) = 0.0_DP   ! t_e
    integer  :: RLN(0:5,MAXRI) = 0        ! LN
    integer  :: NID(0:3)       = 0
  end type Celldata

contains

  !-- Converts the intervals from the direction of the cell edges to that of the ridge lines.
  subroutine CONVERT_EDGE_TO_RIDGE(CELL, NC, IST, MSG)
    type(Celldata),   intent(inout) :: CELL
    integer,          intent(in)    :: NC
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: NSR, LS, OFF(3), N, K
    real(DP) :: TA(MAXRI), TB(MAXRI)
    integer  :: LN(MAXRI)
    IST = 0; MSG = ' '
    do NSR = 0, 5
      call RIDGE_EDGE(NC, NSR, LS, OFF)
      if (LS > 0) cycle
      N = CELL%RN(NSR)
      do K = 1, N
        TA(K) = 1.0_DP - CELL%RTB(NSR, N-K+1)
        TB(K) = 1.0_DP - CELL%RTA(NSR, N-K+1)
        LN(K) = CELL%RLN(NSR, N-K+1)
      end do
      do K = 1, N
        CELL%RTA(NSR,K)=TA(K); CELL%RTB(NSR,K)=TB(K); CELL%RLN(NSR,K)=LN(K)
      end do
    end do
    do NSR = 0, 5
      do K = 1, CELL%RN(NSR)-1
        if (CELL%RLN(NSR,K) == CELL%RLN(NSR,K+1)) then
          IST = 1
          write(MSG,'(A,I0)') &
            'convert_edge_to_ridge: adjacent same-LN at ridge ', NSR
          return
        end if
      end do
    end do
  end subroutine CONVERT_EDGE_TO_RIDGE

  subroutine RIDGE_POSITION(CELL, NSR, T, XYZ)
    type(Celldata), intent(in)  :: CELL
    integer,        intent(in)  :: NSR
    real(DP),       intent(in)  :: T
    real(DP),       intent(out) :: XYZ(3)
    integer :: A, B
    call RIDGE_NODES(NSR, A, B)
    XYZ = (1.0_DP - T) * CELL%P(:,A) + T * CELL%P(:,B)
  end subroutine RIDGE_POSITION

  !-- Layer numbers (>= 1) that appear in the cell, in increasing order.
  subroutine GET_ALL_LAYERS(CELL, LNS, NL)
    type(Celldata), intent(in)  :: CELL
    integer,        intent(out) :: LNS(*), NL
    integer :: NSR, K, V, M
    logical :: FOUND
    NL = 0
    do NSR = 0, 5
      do K = 1, CELL%RN(NSR)
        V = CELL%RLN(NSR,K)
        if (V < 1) cycle
        FOUND = .false.
        do M = 1, NL; if (LNS(M) == V) FOUND = .true.; end do
        if (.not. FOUND) then; NL = NL + 1; LNS(NL) = V; end if
      end do
    end do
    call ISORT(LNS, NL)
  end subroutine GET_ALL_LAYERS

  subroutine ISORT(A, N)
    integer, intent(inout) :: A(*)
    integer, intent(in)    :: N
    integer :: I, J, T
    do I = 1, N-1
      do J = I+1, N
        if (A(J) < A(I)) then; T=A(I); A(I)=A(J); A(J)=T; end if
      end do
    end do
  end subroutine ISORT

end module Td5_cell
