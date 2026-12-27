!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_common
  !-- Common routines for reading the input files (tokens, block names, error text).
  use Kinds, only: DP
  implicit none

  character(len=1), parameter :: CMNT = '*'
  integer,          parameter :: MAXTOK = 64
  integer,          parameter :: LTOK   = 64

contains

  !-- Lower case of a string.
  function LWR(S) result(R)
    character(len=*), intent(in) :: S
    character(len=len(S))        :: R
    integer :: I, IC
    do I = 1, len(S)
      IC = iachar(S(I:I))
      if (IC>=65 .and. IC<=90) then; R(I:I)=achar(IC+32); else; R(I:I)=S(I:I); end if
    end do
  end function LWR

  !-- Reads a real number from a token.
  logical function RDF(TOK, V)
    character(len=*), intent(in)  :: TOK
    real(DP),         intent(out) :: V
    integer :: IOS
    RDF = .false.; V = 0.0_DP
    read(TOK, *, iostat=IOS) V
    if (IOS == 0) RDF = .true.
  end function RDF

  !-- Builds an error text "path:line: what".
  subroutine SETMSG(MSG, PATH, ILINE, WHAT)
    character(len=*), intent(out) :: MSG
    character(len=*), intent(in)  :: PATH, WHAT
    integer,          intent(in)  :: ILINE
    character(len=12) :: NS
    write(NS, '(I0)') ILINE
    MSG = trim(PATH)//':'//trim(NS)//': '//WHAT
  end subroutine SETMSG

  !-- Removes the comment of a line and splits it into tokens.
  subroutine PARSE_LINE(RAW, NTOK, TOK)
    character(len=*),    intent(in)  :: RAW
    integer,             intent(out) :: NTOK
    character(len=LTOK), intent(out) :: TOK(MAXTOK)
    character(len=len(RAW)) :: BUF
    integer          :: ISTAR, I, L, J0
    logical          :: INTOK
    character(len=1) :: C

    BUF  = RAW
    TOK  = ' '
    NTOK = 0

    ISTAR = index(BUF, CMNT)
    if (ISTAR > 0) BUF(ISTAR:) = ' '

    call REPL_FWSP(BUF)

    INTOK = .false.
    J0    = 1
    L     = len(BUF)
    do I = 1, L
      C = BUF(I:I)
      if (C == ' ' .or. C == achar(9)) then
        if (INTOK) then
          NTOK = NTOK + 1
          if (NTOK <= MAXTOK) TOK(NTOK) = BUF(J0:I-1)
          INTOK = .false.
        end if
      else
        if (.not. INTOK) then
          INTOK = .true.
          J0    = I
        end if
      end if
    end do
    if (INTOK) then
      NTOK = NTOK + 1
      if (NTOK <= MAXTOK) TOK(NTOK) = BUF(J0:L)
    end if
  end subroutine PARSE_LINE

  subroutine REPL_FWSP(BUF)
    character(len=*), intent(inout) :: BUF
    character(len=3) :: FW
    integer          :: I
    FW = achar(227)//achar(128)//achar(128)
    do
      I = index(BUF, FW)
      if (I == 0) exit
      BUF(I:I+2) = '   '
    end do
  end subroutine REPL_FWSP

  logical function IS_BLKHDR(TOK)
    character(len=*), intent(in) :: TOK
    integer :: L
    IS_BLKHDR = .false.
    L = len_trim(TOK)
    if (L < 3) return
    if (TOK(1:1) /= '[') return
    if (TOK(L:L) /= ']') return
    if (index(TOK(2:L-1), '[') /= 0) return
    if (index(TOK(2:L-1), ']') /= 0) return
    IS_BLKHDR = .true.
  end function IS_BLKHDR

  !-- Returns the block name if the line is a single [Name].
  subroutine BLK_NAME(LINE, NAME, OK)
    character(len=*), intent(in)  :: LINE
    character(len=*), intent(out) :: NAME
    logical,          intent(out) :: OK
    integer             :: NTOK, L
    character(len=LTOK) :: TOK(MAXTOK)
    OK   = .false.
    NAME = ' '
    call PARSE_LINE(LINE, NTOK, TOK)
    if (NTOK /= 1) return
    if (.not. IS_BLKHDR(TOK(1))) return
    L    = len_trim(TOK(1))
    NAME = TOK(1)(2:L-1)
    OK   = .true.
  end subroutine BLK_NAME

end module Inp_common
