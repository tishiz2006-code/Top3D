!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_mattab
  !-- Material table: reading and look-up (name <-> ID, class).  ID = 0 is vacant.
  use Kinds
  use Const_topo, only: PVAC, PRES, PSEMI, PDIEL, PCOND, PLINR, LMNAM
  use Pre_types,  only: Mattab
  use Inp_common, only: PARSE_LINE, MAXTOK, LTOK, LWR, SETMSG
  implicit none

  integer,           parameter :: MVAC   = 0          ! VACANT_ID
  character(len=*),  parameter :: MVACNM = 'vacant'   ! VACANT_NAME
  integer,           parameter :: MAXMAT = 1024

contains

  !-- Reads the material table.
  subroutine LOAD_MT(PATH, MT, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Mattab),     intent(out) :: MT
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG

    integer              :: IU, IOS, ILINE, NTOK, MID, IPRP, I, NM
    character(len=512)   :: LINE
    character(len=LTOK)  :: TOK(MAXTOK)
    logical              :: EX
    integer              :: TID(MAXMAT), TPRP(MAXMAT)
    character(len=LMNAM) :: TNAM(MAXMAT)
    real(DP)             :: TLRT(MAXMAT), VRT

    IST = 0; MSG = ' '; NM = 0
    inquire(file=PATH, exist=EX)
    if (.not. EX) then
      IST = 1; MSG = 'material table not found: '//trim(PATH); return
    end if

    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then
      IST = 2; MSG = 'cannot open: '//trim(PATH); return
    end if

    ILINE = 0
    do
      read(IU, '(A)', iostat=IOS) LINE
      if (IOS /= 0) exit
      ILINE = ILINE + 1
      call PARSE_LINE(LINE, NTOK, TOK)
      if (NTOK == 0) cycle

      if (NTOK /= 3 .and. NTOK /= 4) then
        IST = 3; call SETMSG(MSG, PATH, ILINE, 'expected <ID> <name> <property> [liner_rate]')
        close(IU); return
      end if

      !-- ID
      read(TOK(1), *, iostat=IOS) MID
      if (IOS /= 0) then
        IST = 4; call SETMSG(MSG, PATH, ILINE, 'ID must be integer'); close(IU); return
      end if
      if (MID < 0) then
        IST = 5; call SETMSG(MSG, PATH, ILINE, 'ID must be >= 0'); close(IU); return
      end if

      !-- name
      if (len_trim(TOK(2)) == 0) then
        IST = 6; call SETMSG(MSG, PATH, ILINE, 'empty material name'); close(IU); return
      end if
      if (len_trim(TOK(2)) > LMNAM) then
        IST = 15; call SETMSG(MSG, PATH, ILINE, 'material name too long (raise LMNAM)')
        close(IU); return
      end if

      !-- property
      IPRP = PROPCD(TOK(3))
      if (IPRP < 0) then
        IST = 7; call SETMSG(MSG, PATH, ILINE, 'unknown property: '//trim(TOK(3)))
        close(IU); return
      end if

      do I = 1, NM
        if (TID(I) == MID) then
          IST = 8; call SETMSG(MSG, PATH, ILINE, 'duplicate Material ID'); close(IU); return
        end if
        if (trim(TNAM(I)) == trim(TOK(2))) then
          IST = 9; call SETMSG(MSG, PATH, ILINE, 'duplicate material name'); close(IU); return
        end if
      end do

      if (MID == MVAC .and. trim(TOK(2)) /= MVACNM) then
        IST = 10; call SETMSG(MSG, PATH, ILINE, 'ID 0 reserved for vacant'); close(IU); return
      end if
      if (trim(TOK(2)) == MVACNM .and. MID /= MVAC) then
        IST = 11; call SETMSG(MSG, PATH, ILINE, 'name vacant reserved for ID 0'); close(IU); return
      end if

      VRT = 0.2_DP
      if (NTOK == 4) then
        if (IPRP /= PLINR) then
          IST = 16; call SETMSG(MSG, PATH, ILINE, '4th column (rate) allowed only for liner')
          close(IU); return
        end if
        read(TOK(4), *, iostat=IOS) VRT
        if (IOS /= 0 .or. .not.(VRT > 0.0_DP)) then
          IST = 17; call SETMSG(MSG, PATH, ILINE, 'liner rate must be > 0')
          close(IU); return
        end if
      end if

      NM = NM + 1
      if (NM > MAXMAT) then
        IST = 12; MSG = 'too many materials (raise MAXMAT)'; close(IU); return
      end if
      TID(NM)  = MID
      TNAM(NM) = TOK(2)
      TPRP(NM) = IPRP
      TLRT(NM) = VRT
    end do
    close(IU)

    if (NM == 0) then
      IST = 13; MSG = 'material table is empty'; return
    end if
    if (.not. ANY(TID(1:NM) == MVAC)) then
      IST = 14; MSG = "required entry '0 vacant' is missing"; return
    end if

    MT%NMAT = NM
    allocate(MT%MTID(NM), MT%MTNAM(NM), MT%MTPRP(NM), MT%MTLRT(NM))
    MT%MTID(1:NM)  = TID(1:NM)
    MT%MTNAM(1:NM) = TNAM(1:NM)
    MT%MTPRP(1:NM) = TPRP(1:NM)
    MT%MTLRT(1:NM) = TLRT(1:NM)
  end subroutine LOAD_MT

  integer function PROPCD(STR)
    character(len=*), intent(in) :: STR
    character(len=len(STR)) :: S
    S = LWR(trim(STR))
    select case (trim(S))
    case ('vacant');        PROPCD = PVAC
    case ('resist');        PROPCD = PRES
    case ('semiconductor'); PROPCD = PSEMI
    case ('dielectric');    PROPCD = PDIEL
    case ('conductor');     PROPCD = PCOND
    case ('liner');         PROPCD = PLINR
    case default;           PROPCD = -1
    end select
  end function PROPCD

  !-- Material name -> ID (-1 if not found).
  integer function RESOLVE(MT, NAME)
    type(Mattab),     intent(in) :: MT
    character(len=*), intent(in) :: NAME
    integer :: I
    RESOLVE = -1
    do I = 1, MT%NMAT
      if (trim(MT%MTNAM(I)) == trim(NAME)) then
        RESOLVE = MT%MTID(I); return
      end if
    end do
  end function RESOLVE

  !-- Material ID -> name (blank if not found).
  subroutine NAMEOF(MT, MID, NAME)
    type(Mattab),     intent(in)  :: MT
    integer,          intent(in)  :: MID
    character(len=*), intent(out) :: NAME
    integer :: I
    NAME = ' '
    do I = 1, MT%NMAT
      if (MT%MTID(I) == MID) then
        NAME = MT%MTNAM(I); return
      end if
    end do
  end subroutine NAMEOF

  !-- Material ID -> code of the class (-1 if not found).
  integer function PROPOF(MT, MID)
    type(Mattab), intent(in) :: MT
    integer,      intent(in) :: MID
    integer :: I
    PROPOF = -1
    do I = 1, MT%NMAT
      if (MT%MTID(I) == MID) then
        PROPOF = MT%MTPRP(I); return
      end if
    end do
  end function PROPOF

  !-- True if the table has the material name.
  logical function HASNAM(MT, NAME)
    type(Mattab),     intent(in) :: MT
    character(len=*), intent(in) :: NAME
    HASNAM = (RESOLVE(MT, NAME) >= 0)
  end function HASNAM

  !-- True if the material ID is vacant.
  logical function ISVACM(MID)
    integer, intent(in) :: MID
    ISVACM = (MID == MVAC)
  end function ISVACM

end module Inp_mattab
