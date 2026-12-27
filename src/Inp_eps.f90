!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_eps
  !-- Reads the tolerance file (EPS-Parameters.txt).  A constant that is not given takes its default value.
  use Kinds
  use Pre_types,  only: Epsset
  use Inp_common, only: PARSE_LINE, MAXTOK, LTOK, SETMSG
  implicit none

  real(DP), parameter :: DEF_QEPS = 0.05d0

contains

  !-- Reads the tolerance file.  If the file does not exist, all defaults are used.
  subroutine LOAD_EPS(PATH, EP, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Epsset),     intent(out) :: EP
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG

    integer             :: IU, IOS, ILINE, NTOK, IDX
    character(len=512)  :: LINE
    character(len=LTOK) :: TOK(MAXTOK)
    logical             :: EX, SEEN(11)
    real(DP)            :: VAL

    IST = 0; MSG = ' '; SEEN = .false.
    inquire(file=PATH, exist=EX)
    if (.not. EX) return

    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then
      IST = 1; MSG = 'cannot open: '//trim(PATH); return
    end if

    ILINE = 0
    do
      read(IU, '(A)', iostat=IOS) LINE
      if (IOS /= 0) exit
      ILINE = ILINE + 1
      call PARSE_LINE(LINE, NTOK, TOK)
      if (NTOK == 0) cycle

      if (NTOK /= 2) then
        IST = 2; call SETMSG(MSG, PATH, ILINE, 'expected <NAME> <value>'); close(IU); return
      end if

      IDX = EPSIDX(TOK(1))
      if (IDX < 0) then
        IST = 3; call SETMSG(MSG, PATH, ILINE, 'unknown epsilon name: '//trim(TOK(1)))
        close(IU); return
      end if
      if (SEEN(IDX)) then
        IST = 4; call SETMSG(MSG, PATH, ILINE, 'duplicate epsilon entry'); close(IU); return
      end if

      read(TOK(2), *, iostat=IOS) VAL
      if (IOS /= 0) then
        IST = 5; call SETMSG(MSG, PATH, ILINE, 'value must be a real number'); close(IU); return
      end if
      if (.not. (VAL > 0.0_DP) .or. VAL /= VAL .or. VAL > huge(1.0_DP)) then
        IST = 6; call SETMSG(MSG, PATH, ILINE, 'value must be positive finite'); close(IU); return
      end if

      call SETEPS(EP, IDX, VAL)
      SEEN(IDX) = .true.
    end do
    close(IU)

    if (EP%QEPS < EP%REPS .or. EP%QEPS > 0.1_DP) EP%QEPS = DEF_QEPS
    if (EP%SEPS <= 0.0_DP .or. EP%SEPS > 0.5_DP) EP%SEPS = 0.1_DP
    if (EP%TSEPS <= 0.0_DP .or. EP%TSEPS > 1.0_DP) EP%TSEPS = 0.3_DP
    if (EP%ALEPS <= 0.0_DP .or. EP%ALEPS > 10.0_DP) EP%ALEPS = 0.8_DP
    if (EP%VLAMDA <= 0.0_DP .or. EP%VLAMDA > 10.0_DP) EP%VLAMDA = 0.1_DP
    if (EP%CEPS < EP%TEPS .or. EP%CEPS >= EP%REPS) then
      IST = 7
      write(MSG,'(A,ES10.3,A,ES10.3,A,ES10.3,A)') 'CEPS=', EP%CEPS, &
        ' violates TEPS<=CEPS<REPS (TEPS=', EP%TEPS, ', REPS=', EP%REPS, ')'
      return
    end if
  end subroutine LOAD_EPS

  integer function EPSIDX(NAME)
    character(len=*), intent(in) :: NAME
    select case (trim(NAME))
    case ('REPS');    EPSIDX = 1
    case ('QEPS');    EPSIDX = 2
    case ('TEPS');    EPSIDX = 3
    case ('VEPS');    EPSIDX = 4
    case ('LEPS');    EPSIDX = 5
    case ('PHI_EPS'); EPSIDX = 6
    case ('SEPS');    EPSIDX = 7
    case ('TSEPS');   EPSIDX = 8
    case ('ALEPS');   EPSIDX = 9
    case ('VLAMDA');  EPSIDX = 10
    case ('CEPS');    EPSIDX = 11
    case default;     EPSIDX = -1
    end select
  end function EPSIDX

  subroutine SETEPS(EP, IDX, VAL)
    type(Epsset), intent(inout) :: EP
    integer,      intent(in)    :: IDX
    real(DP),     intent(in)    :: VAL
    select case (IDX)
    case (1); EP%REPS   = VAL
    case (2); EP%QEPS   = VAL
    case (3); EP%TEPS   = VAL
    case (4); EP%VEPS   = VAL
    case (5); EP%EPSL   = VAL
    case (6); EP%CPEPS  = VAL
    case (7); EP%SEPS   = VAL
    case (8); EP%TSEPS  = VAL
    case (9); EP%ALEPS  = VAL
    case (10); EP%VLAMDA = VAL
    case (11); EP%CEPS   = VAL
    end select
  end subroutine SETEPS

end module Inp_eps
