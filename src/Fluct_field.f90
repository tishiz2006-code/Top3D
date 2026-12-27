!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Fluct_field
  !-- Random field of the rate for [Etch] and [Depo] (keyword fluct):
  !     R -> R * max(0, 1 + rrms * u(x,y)),  u: mean 0, variance 1.
  use Kinds
  use Pre_types,  only: Procrec
  implicit none
  private
  public :: FLUCT_LOAD, FLUCT_CLEAR, FLUCT_FACTOR

  integer, parameter :: MAXF = 8

  type Fluctf
    integer  :: nx = 0, ny = 0
    real(DP) :: x0 = 0.0_DP, y0 = 0.0_DP, dx = 1.0_DP, dy = 1.0_DP
    real(DP), allocatable :: u(:,:)        ! u(ix,iy)
  end type Fluctf

  integer      :: NREG = 0
  integer      :: RLN(MAXF) = -999
  real(DP)     :: RR(MAXF)  = 0.0_DP
  type(Fluctf) :: FLD(MAXF)

contains

  subroutine FLUCT_CLEAR()
    integer :: n
    do n = 1, NREG
      if (allocated(FLD(n)%u)) deallocate(FLD(n)%u)
      FLD(n)%nx = 0; FLD(n)%ny = 0
    end do
    NREG = 0; RLN = -999; RR = 0.0_DP
  end subroutine FLUCT_CLEAR

  !-- Loads the random fields named by fluct at the start of a process.
  subroutine FLUCT_LOAD(PR, MASKDIR, IST, MSG)
    type(Procrec),    intent(in)  :: PR
    character(len=*), intent(in)  :: MASKDIR
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: n
    IST = 0; MSG = ' '
    call FLUCT_CLEAR()
    do n = 1, PR%NFLC
      if (NREG >= MAXF) then; IST=180; MSG='fluct: too many fields'; return; end if
      NREG = NREG + 1
      RLN(NREG) = PR%FLN(n)
      RR(NREG)  = PR%FRRMS(n)
      call FF_READ(trim(MASKDIR)//trim(PR%FFILE(n)), FLD(NREG), IST, MSG)
      if (IST /= 0) return
    end do
  end subroutine FLUCT_LOAD

  subroutine FF_READ(PATH, F, IST, MSG)
    character(len=*), intent(in)    :: PATH
    type(Fluctf),     intent(inout) :: F
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: IU, IOS, i, j
    character(len=256) :: LINE, KEY
    logical :: EX
    IST = 0; MSG = ' '
    inquire(file=PATH, exist=EX)
    if (.not.EX) then; IST=186; MSG='fluct: file not found: '//trim(PATH); return; end if
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=186; MSG='fluct: cannot open: '//trim(PATH); return; end if
    do
      read(IU,'(A)',iostat=IOS) LINE
      if (IOS /= 0) then; IST=187; MSG='fluct: unexpected EOF (no data): '//trim(PATH); close(IU); return; end if
      LINE = adjustl(LINE)
      if (len_trim(LINE) == 0) cycle
      if (LINE(1:1) == '#') cycle
      read(LINE,*,iostat=IOS) KEY
      select case (trim(KEY))
      case ('grid');   read(LINE,*,iostat=IOS) KEY, F%nx, F%ny
      case ('origin'); read(LINE,*,iostat=IOS) KEY, F%x0, F%y0
      case ('pitch');  read(LINE,*,iostat=IOS) KEY, F%dx, F%dy
      case ('data');   exit
      case default
        IST=188; MSG='fluct: unknown keyword '//trim(KEY)//' in '//trim(PATH); close(IU); return
      end select
      if (IOS /= 0) then; IST=188; MSG='fluct: bad header line in '//trim(PATH); close(IU); return; end if
    end do
    if (F%nx < 2 .or. F%ny < 2) then; IST=189; MSG='fluct: grid must be >= 2x2: '//trim(PATH); close(IU); return; end if
    if (.not.(F%dx > 0.0_DP .and. F%dy > 0.0_DP)) then; IST=189; MSG='fluct: pitch must be > 0: '//trim(PATH); close(IU); return; end if
    allocate(F%u(F%nx, F%ny))
    read(IU,*,iostat=IOS) ((F%u(i,j), i=1,F%nx), j=1,F%ny)
    if (IOS /= 0) then; IST=187; MSG='fluct: data read error in '//trim(PATH); close(IU); return; end if
    close(IU)
  end subroutine FF_READ

  !-- Factor of the rate of the layer LN at (x, y); 1.0 for a layer without a field.
  pure real(DP) function FLUCT_FACTOR(LN, X, Y) result(F)
    integer,  intent(in) :: LN
    real(DP), intent(in) :: X, Y
    integer :: n
    F = 1.0_DP
    do n = 1, NREG
      if (RLN(n) == LN) then
        F = max(0.0_DP, 1.0_DP + RR(n)*FF_AT(FLD(n), X, Y))
        return
      end if
    end do
  end function FLUCT_FACTOR

  pure real(DP) function FF_AT(F, X, Y) result(U)
    type(Fluctf), intent(in) :: F
    real(DP),     intent(in) :: X, Y
    real(DP) :: tx, ty, fx, fy
    integer  :: i0, j0, i1, j1
    tx = (X - F%x0)/F%dx; ty = (Y - F%y0)/F%dy
    tx = min(max(tx, 0.0_DP), real(F%nx-1, DP))
    ty = min(max(ty, 0.0_DP), real(F%ny-1, DP))
    i0 = int(tx) + 1; j0 = int(ty) + 1
    i1 = min(i0+1, F%nx); j1 = min(j0+1, F%ny)
    fx = tx - real(i0-1, DP); fy = ty - real(j0-1, DP)
    U = (1.0_DP-fx)*(1.0_DP-fy)*F%u(i0,j0) + fx*(1.0_DP-fy)*F%u(i1,j0) &
      + (1.0_DP-fx)*fy*F%u(i0,j1)          + fx*fy*F%u(i1,j1)
  end function FF_AT

end module Fluct_field
