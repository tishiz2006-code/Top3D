!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Pre_loader
  !-- Loads the three inputs in the order of dependence: material table, tolerances, process input.
  use Kinds
  use Pre_types,   only: Mattab, Epsset, Procin
  use Inp_mattab,  only: LOAD_MT
  use Inp_eps,     only: LOAD_EPS
  use Inp_process, only: LOAD_PROC
  implicit none
  private
  public :: LOAD_INPUTS

contains

  !-- Loads the material table, the tolerances and the process input.
  subroutine LOAD_INPUTS(PROCPATH, MTPATH, EPSPATH, MT, EP, PIN, IST, MSG)
    character(len=*), intent(in)  :: PROCPATH, MTPATH, EPSPATH
    type(Mattab),     intent(out) :: MT
    type(Epsset),     intent(out) :: EP
    type(Procin),     intent(out) :: PIN
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG

    IST = 0; MSG = ' '
    call LOAD_MT(MTPATH, MT, IST, MSG); if (IST /= 0) return
    if (len_trim(EPSPATH) /= 0) then
      call LOAD_EPS(EPSPATH, EP, IST, MSG); if (IST /= 0) return
    end if
    call LOAD_PROC(PROCPATH, MT, PIN, IST, MSG); if (IST /= 0) return
  end subroutine LOAD_INPUTS

end module Pre_loader
