!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_coat
  !-- [Coat]: coats the surface with a new layer whose top is flat.
  !     height = the highest z of the interfaces between a material and vacant
  !     HH     = height + thickness: the top of the coat
  !   All vacant below HH becomes the new layer, including closed voids.
  use Kinds
  use Pre_types,  only: Prectx, Procrec
  use Sim_common, only: FILL_FLAT_LAYER, SURFACE_TOP_Z
  implicit none
  private
  public :: EXECUTE_COAT
contains
  !-- Executes one [Coat] process.  NEWLNOUT: layer number of the new layer.
  subroutine EXECUTE_COAT(CTX, PR, IST, MSG, NEWLNOUT)
    type(Prectx),     intent(inout) :: CTX
    type(Procrec),    intent(in)    :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer, optional, intent(out)  :: NEWLNOUT
    integer  :: NEWLN
    real(DP) :: HEIGHT, HH, BASEH, THK
    if (.not. (PR%THICK > 0.0_DP)) then
      IST = 61; MSG = '[Coat] thickness must be > 0'; return
    end if
    HEIGHT = SURFACE_TOP_Z(CTX%ST, CTX%MGEO, IST, MSG)
    if (IST /= 0) return
    HH = HEIGHT + PR%THICK
    BASEH = CTX%MGEO%Z(1) - 1.0_DP
    THK   = HH - BASEH
    call FILL_FLAT_LAYER(CTX%ST, CTX%MGEO, CTX%EPS, BASEH, THK, &
                         PR%MATID, PR%IPORD, NEWLN, IST, MSG)
    if (IST /= 0) return
    if (present(NEWLNOUT)) NEWLNOUT = NEWLN
    CTX%ST%DT = 0.0_DP
  end subroutine EXECUTE_COAT
end module Sim_coat
