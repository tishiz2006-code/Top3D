!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_substrate
  !-- [Substrate]: fills the bottom of the region with the first layer.
  use Kinds
  use Pre_types,  only: Prectx, Procrec
  use Sim_common, only: FILL_FLAT_LAYER
  implicit none
  private
  public :: EXECUTE_SUBSTRATE

contains

  !-- Executes the [Substrate] process.
  subroutine EXECUTE_SUBSTRATE(CTX, PR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    type(Procrec),    intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer  :: NEWLN
    real(DP) :: Z1
    Z1 = CTX%MGEO%Z(1)
    call FILL_FLAT_LAYER(CTX%ST, CTX%MGEO, CTX%EPS, Z1, PR%THICK, &
                         PR%MATID, PR%IPORD, NEWLN, IST, MSG)
    if (IST /= 0) return
    CTX%ST%DT = 0.0_DP                       ! current_time_step_sec = 0
  end subroutine EXECUTE_SUBSTRATE

end module Sim_substrate
