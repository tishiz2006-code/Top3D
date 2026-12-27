!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Top_listing
  !-- Writer of the listing file (.lis).
  use Kinds
  implicit none
  private
  public :: LIS_OPEN, LIS_HEADER, LIS_PROC, LIS_COND, LIS_BLANK, LIS_RAW, LIS_WARN
  public :: LIS_FOOTER_OK, LIS_FOOTER_ERR, LIS_CLOSE, LIS_STEPLINE
  public :: LIS_STEP_BEGIN, LIS_STEP_END, LIS_ITEM, LIS_TIME, TOP_START, STAMP_NOW
  public :: LIS_STEP_WANT, LIS_STEP_HOLD, LIS_STEP_LASTNEED, LIS_STEP_LASTMP
  public :: FMT_E4, FMT_E5, FMT_F5, FMT_G, LIS_MPDT

  integer, parameter :: MAXCOL = 80

  character(len=*), parameter, public :: TOP3D_PROGVER = 'Top3D-ML03 v10-P'
  character(len=*), parameter, public :: TOP3D_SRCVER = '20261227-00'

  real(DP),    save :: T0CPU = 0.0_DP
  integer(8),  save :: T0WALL = 0_8, WRATE = 1_8
  logical,     save :: TINIT = .false.
  character(len=32), save :: G_START = ' '

  real(DP),          save :: SL_T = 0.0_DP
  integer,           save :: SL_K = 0, SL_NEXT = 1
  logical,           save :: SL_PEND = .false.
  character(len=96), save :: SL_LINE = ' '
  logical,           save :: SL_NOMP = .false.
  integer,           save :: SL_HSTEP = 0
  real(DP),          save :: SL_HCUM = 0.0_DP, SL_HDT = 0.0_DP
  integer,           save :: G_ITEM = 0
  logical,           save :: G_SCR1 = .true.

contains

  !-- Opens the listing file.
  subroutine LIS_OPEN(PATH, UN, IST)
    character(len=*), intent(in)  :: PATH
    integer,          intent(out) :: UN, IST
    open(unit=77, file=PATH, status='replace', action='write', iostat=IST)
    if (IST==0) then; UN=77; else; UN=-1; end if
  end subroutine LIS_OPEN

  subroutine LIS_RAW(UN, TEXT)
    integer,          intent(in) :: UN
    character(len=*), intent(in) :: TEXT
    character(len=MAXCOL) :: ln
    integer :: n
    if (UN < 0) return
    n = len_trim(TEXT)
    if (n > MAXCOL) n = MAXCOL
    ln = TEXT(1:n)
    write(UN,'(A)') trim(ln)
    flush(UN)
  end subroutine LIS_RAW

  !-- Start of the computation: records the starting time.
  subroutine TOP_START()
    if (TINIT) return
    call cpu_time(T0CPU)
    call system_clock(count=T0WALL, count_rate=WRATE)
    TINIT = .true.
    G_START = STAMP_NOW()
  end subroutine TOP_START

  !-- Current date and time as text.
  character(len=24) function STAMP_NOW() result(S)
    integer :: dt(8), y, m, d, w
    character(len=3), parameter :: MON(12) = &
      (/'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'/)
    character(len=3), parameter :: DOW(0:6) = (/'Sat','Sun','Mon','Tue','Wed','Thu','Fri'/)
    call date_and_time(values=dt)
    y = dt(1); m = dt(2); d = dt(3)
    if (m < 3) then; m = m + 12; y = y - 1; end if
    w = mod(d + (13*(m+1))/5 + mod(y,100) + mod(y,100)/4 + (y/100)/4 + 5*(y/100), 7)     ! Zeller
    write(S,'(A3,1X,A3,1X,I2,1X,I2.2,A1,I2.2,A1,I2.2,1X,I4)') DOW(w), MON(dt(2)), dt(3), dt(5), ':', dt(6), ':', dt(7), dt(1)
  end function STAMP_NOW

  !-- Writes the header of the listing.
  subroutine LIS_HEADER(UN, NX, NY, NZ)
    integer, intent(in) :: UN, NX, NY, NZ
    character(len=64) :: mline
    call TOP_START()
    call LIS_RAW(UN, ' '//TOP3D_PROGVER//' <'//TOP3D_SRCVER//'>')
    call LIS_RAW(UN, ' Started at '//trim(G_START))
    call LIS_RAW(UN, ' Top3D: three-dimensional topography simulation (multilayer version)')
    call LIS_BLANK(UN)
    write(mline,'(A,I0,A,I0,A,I0)') '   Mesh  NX=',NX,', NY=',NY,', NZ=',NZ
    call LIS_RAW(UN, trim(mline))
    call LIS_BLANK(UN)
  end subroutine LIS_HEADER

  !-- Writes the heading of a process.
  subroutine LIS_PROC(UN, NAME, ANNOT)
    integer, intent(in) :: UN
    character(len=*), intent(in) :: NAME
    character(len=*), intent(in), optional :: ANNOT
    if (present(ANNOT)) then
      if (len_trim(ANNOT) > 0) then
        call LIS_BLANK(UN); G_ITEM = 0
        call LIS_RAW(UN, ' <'//trim(NAME)//'>  '//trim(ANNOT)); return
      end if
    end if
    call LIS_BLANK(UN); G_ITEM = 0
    call LIS_RAW(UN, ' <'//trim(NAME)//'>')
  end subroutine LIS_PROC
  subroutine LIS_ITEM(UN, KIND); integer, intent(in) :: UN, KIND
    if (G_ITEM /= 0 .and. G_ITEM /= KIND) call LIS_BLANK(UN)
    G_ITEM = KIND
  end subroutine LIS_ITEM
  subroutine LIS_COND(UN, TEXT); integer, intent(in) :: UN; character(len=*), intent(in) :: TEXT
    call LIS_ITEM(UN, 1)
    call LIS_RAW(UN, '   '//trim(TEXT))
  end subroutine LIS_COND
  !-- Writes the time step and the tolerance of the MP method (qeps only when the block gives it).
  subroutine LIS_MPDT(UN, DT, QEPSD)
    integer,  intent(in) :: UN
    real(DP), intent(in) :: DT, QEPSD
    character(len=64) :: t
    if (UN < 0) return
    t = 'dt='//trim(FMT_F5(DT))
    if (QEPSD >= 0.0_DP) t = trim(t)//'  qeps='//trim(FMT_G(QEPSD))
    call LIS_COND(UN, trim(t))
  end subroutine LIS_MPDT
  subroutine LIS_STEP(UN, TEXT); integer, intent(in) :: UN; character(len=*), intent(in) :: TEXT
    call LIS_ITEM(UN, 2)
    call LIS_RAW(UN, '   '//trim(TEXT))
  end subroutine LIS_STEP
  !-- Writes a warning line.
  subroutine LIS_WARN(UN, TEXT); integer, intent(in) :: UN; character(len=*), intent(in) :: TEXT
    call LIS_RAW(UN, '   '//trim(TEXT))
  end subroutine LIS_WARN
  subroutine LIS_BLANK(UN); integer, intent(in) :: UN
    if (UN < 0) return; write(UN,'(A)') ''; flush(UN)
  end subroutine LIS_BLANK

  !-- Writes the last lines: date, CPU time and elapsed time.
  subroutine LIS_FOOTER_OK(UN)
    integer, intent(in) :: UN
    character(len=24) :: st
    st = STAMP_NOW()
    call LIS_BLANK(UN)
    call LIS_RAW(UN, ' Ended at '//trim(st))
    call LIS_RAW(UN, trim(TIME_TEXT()))
    call LIS_RAW(UN, ' End of Top3D Simulation')
    write(*,'(A)') ''
    write(*,'(A)') ' Ended at '//trim(st)
    write(*,'(A)') trim(TIME_TEXT())
    write(*,'(A)') ' End of Top3D Simulation'
  end subroutine LIS_FOOTER_OK

  !-- Writes the last lines after an error.
  subroutine LIS_FOOTER_ERR(UN, MESSAGE)
    integer, intent(in) :: UN; character(len=*), intent(in) :: MESSAGE
    call LIS_STEP_END(UN)
    call LIS_BLANK(UN)
    call LIS_RAW(UN, ' Calculation aborted: '//trim(MESSAGE))
    call LIS_RAW(UN, ' Ended at '//trim(STAMP_NOW()))
    call LIS_RAW(UN, trim(TIME_TEXT()))
  end subroutine LIS_FOOTER_ERR

  !-- Writes the CPU time and the elapsed time after a process.
  subroutine LIS_TIME(UN, NAME)
    integer, intent(in) :: UN; character(len=*), intent(in) :: NAME
    character(len=80) :: t
    t = TIME_TEXT()
    call LIS_ITEM(UN, 4)
    call LIS_RAW(UN, '  '//trim(t))
    if (G_SCR1) then; write(*,'(A)') ''; G_SCR1 = .false.; end if
    write(*,'(A)') ' '//NAME//' '//trim(t)
  end subroutine LIS_TIME

  character(len=80) function TIME_TEXT() result(TX)
    real(DP)    :: cpu, wall
    integer(8)  :: cnow
    character(len=40) :: left
    if (.not. TINIT) then; TX = ' CPU time: 0h 0m 0.0s                    Elapsed time : 0h 0m 0.0s'; return; end if
    call cpu_time(cpu); cpu = cpu - T0CPU
    call system_clock(count=cnow)
    wall = real(cnow - T0WALL, DP) / real(WRATE, DP)
    left = ' CPU time: '//trim(FMT_HMS(cpu))
    TX = left//' Elapsed time : '//trim(FMT_HMS(wall))
  end function TIME_TEXT

  character(len=24) function FMT_HMS(SEC) result(S)
    real(DP), intent(in) :: SEC
    real(DP) :: tot, ss; integer :: h, m
    character(len=12) :: cs
    tot = max(0.0_DP, SEC)
    h = int(tot / 3600.0_DP)
    m = int(mod(tot, 3600.0_DP) / 60.0_DP)
    ss = mod(tot, 60.0_DP)
    write(cs,'(F0.1)') ss; cs = adjustl(cs)
    if (cs(1:1)=='.') cs = '0'//trim(cs)
    write(S,'(I0,A,I0,A,A,A)') h, 'h ', m, 'm ', trim(cs), 's'
  end function FMT_HMS

  !-- Closes the listing file.
  subroutine LIS_CLOSE(UN); integer, intent(in) :: UN
    if (UN >= 0) close(UN)
  end subroutine LIS_CLOSE

  !-- Start of a process: resets the record of the time-step lines.
  subroutine LIS_STEP_BEGIN(TTOTAL)
    real(DP), intent(in) :: TTOTAL
    SL_T = TTOTAL; SL_K = 0; SL_NEXT = 1; SL_PEND = .false.; SL_LINE = ' '; SL_NOMP = .false.
  end subroutine LIS_STEP_BEGIN

  !-- End of a process: writes the last time-step line if it is not yet written.
  subroutine LIS_STEP_END(UN)
    integer, intent(in) :: UN
    if (SL_PEND) call LIS_STEP(UN, trim(SL_LINE))
    SL_PEND = .false.; SL_K = 0; SL_NOMP = .false.
  end subroutine LIS_STEP_END

  !-- True if the line of this time step is to be written (10 lines at most for a process).
  logical function LIS_STEP_WANT(CUM) result(W)
    real(DP), intent(in) :: CUM
    W = .true.
    if (SL_K == 0) return
    if (SL_T > 0.0_DP .and. SL_NEXT <= 8) then
      if (CUM >= SL_T * real(SL_NEXT, DP) / 9.0_DP .and. CUM < SL_T) return
    end if
    W = .false.
  end function LIS_STEP_WANT

  subroutine LIS_STEP_HOLD(STEP, CUM, DT)
    integer,  intent(in) :: STEP
    real(DP), intent(in) :: CUM, DT
    SL_K = SL_K + 1
    SL_PEND = .true.; SL_NOMP = .true.
    SL_HSTEP = STEP; SL_HCUM = CUM; SL_HDT = DT
  end subroutine LIS_STEP_HOLD

  logical function LIS_STEP_LASTNEED() result(W)
    W = SL_PEND .and. SL_NOMP
  end function LIS_STEP_LASTNEED

  subroutine LIS_STEP_LASTMP(MP, SUFFIX)
    integer,          intent(in) :: MP
    character(len=*), intent(in) :: SUFFIX
    if (.not. (SL_PEND .and. SL_NOMP)) return
    write(SL_LINE,'(A,I5,A,A,A,A,A,I6,A)') 'Step=',SL_HSTEP,'  Time=',trim(FMT_E4(SL_HCUM)), &
         '  DT=',trim(FMT_E4(SL_HDT)),'  MP=',MP, trim(SUFFIX)
    SL_NOMP = .false.
  end subroutine LIS_STEP_LASTMP

  !-- Writes a time-step line: step, time, dt, number of moving points.
  subroutine LIS_STEPLINE(UN, STEP, CUM, DT, MP, SUFFIX)
    integer,          intent(in) :: UN, STEP, MP
    real(DP),         intent(in) :: CUM, DT
    character(len=*), intent(in) :: SUFFIX
    character(len=96) :: ln
    write(ln,'(A,I5,A,A,A,A,A,I6,A)') 'Step=',STEP,'  Time=',trim(FMT_E4(CUM)), &
         '  DT=',trim(FMT_E4(DT)),'  MP=',MP, trim(SUFFIX)
    SL_K = SL_K + 1
    if (SL_K == 1) then
      call LIS_STEP(UN, trim(ln)); SL_PEND = .false.
      do while (SL_NEXT <= 8); if (CUM < SL_T * real(SL_NEXT, DP) / 9.0_DP) exit; SL_NEXT = SL_NEXT + 1; end do
      return
    end if
    if (SL_T > 0.0_DP .and. SL_NEXT <= 8) then
      if (CUM >= SL_T * real(SL_NEXT, DP) / 9.0_DP .and. CUM < SL_T) then
        call LIS_STEP(UN, trim(ln)); SL_PEND = .false.
        do while (SL_NEXT <= 8); if (CUM < SL_T * real(SL_NEXT, DP) / 9.0_DP) exit; SL_NEXT = SL_NEXT + 1; end do
        return
      end if
    end if
    SL_PEND = .true.; SL_LINE = ln; SL_NOMP = .false.
  end subroutine LIS_STEPLINE

  character(len=16) function FMT_E4(X) result(S)   ! %.4E
    real(DP), intent(in) :: X; character(len=16) :: t
    write(t,'(ES12.4E2)') X; S = adjustl(t)
  end function FMT_E4

  character(len=16) function FMT_E5(X) result(S)   ! %.5E
    real(DP), intent(in) :: X; character(len=16) :: t
    write(t,'(ES13.5E2)') X; S = adjustl(t)
  end function FMT_E5

  character(len=16) function FMT_F5(X) result(S)
    real(DP), intent(in) :: X; character(len=16) :: t
    write(t,'(F0.5)') X; t = adjustl(t)
    if (t(1:1)=='.') then; S = '0'//trim(t)
    else if (t(1:2)=='-.') then; S = '-0'//trim(t(2:))
    else; S = t; end if
  end function FMT_F5

  character(len=16) function FMT_G(X) result(S)
    real(DP), intent(in) :: X; character(len=16) :: t; integer :: k
    if (abs(X - nint(X)) < 1.0d-12) then
      write(t,'(I0)') nint(X); S = adjustl(t); return
    end if
    write(t,'(F0.6)') X; t = adjustl(t)
    if (t(1:1)=='.') t = '0'//trim(t)
    if (t(1:2)=='-.') t = '-0'//trim(t(2:))
    k = len_trim(t)
    do while (k>1 .and. t(k:k)=='0'); k=k-1; end do
    if (t(k:k)=='.') k=k-1
    S = t(1:k)
  end function FMT_G

end module Top_listing
