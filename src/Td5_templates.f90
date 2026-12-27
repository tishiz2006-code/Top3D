!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_templates
  !-- Table of the tetrahedra of each type of polyhedron (canonical form).
  use Kinds
  implicit none
  private
  public :: GET_TEMPLATE, HAS_MULTI_FORM

contains

  !-- True if the type has two forms.
  logical function HAS_MULTI_FORM(UTYPE) result(R)
    character(len=*), intent(in) :: UTYPE
    select case (trim(UTYPE))
    case ('U03-0','U03-1','U04-1','U05','U12','U20','U43C-0','U43C-1')
      R = .true.
    case default
      R = .false.
    end select
  end function HAS_MULTI_FORM

  !-- Tetrahedra of (type, form).
  subroutine GET_TEMPLATE(UTYPE, FORM, TET, NT, IST, MSG)
    character(len=*), intent(in)  :: UTYPE, FORM
    integer,          intent(out) :: TET(4,12), NT, IST
    character(len=*), intent(out) :: MSG
    character(len=1) :: F
    IST = 0; MSG = ' '; NT = 0
    F = 'A'
    if (HAS_MULTI_FORM(UTYPE)) then
      if (FORM=='B') F='B'
    end if
    select case (trim(UTYPE))
    case ('U00','U01'); NT = 0
    case ('U02'); call SET(TET,NT, (/4,5,10,11/))
    case ('U03-0')
      if (F=='A') then
        call SET(TET,NT,(/4,5,11,14, 4,10,11,14, 4,10,15,14/))
      else
        call SET(TET,NT,(/4,5,15,10, 15,5,14,11, 15,11,10,5/))
      end if
    case ('U03-1')
      if (F=='A') then
        call SET(TET,NT,(/8,9,11,14, 8,10,11,14, 8,10,15,14/))
      else
        call SET(TET,NT,(/9,8,15,10, 9,15,11,14, 15,11,10,9/))
      end if
    case ('U03-2')
      call SET(TET,NT,(/6,10,11,14, 7,6,10,14, 15,7,10,14/))
    case ('U04-0')
      call SET(TET,NT,(/4,5,11,14, 4,10,11,14, 4,10,15,14, &
                        6,4,15,10, 6,7,15,10, 4,6,10,11/))
    case ('U04-1')
      if (F=='A') then
        call SET(TET,NT,(/5,14,11,15, 9,4,15,5,  5,11,9,15, &
                          4,8,15,9,   9,10,11,15, 15,10,9,8/))
      else
        call SET(TET,NT,(/5,9,14,15,  9,15,4,5,  14,9,11,15, &
                          4,8,15,9,   9,10,11,15, 15,10,9,8/))
      end if
    case ('U05')
      if (F=='A') then
        call SET(TET,NT,(/5,14,11,15, 9,4,15,5,  5,11,9,15,  &
                          4,8,15,9,   9,10,11,15, 15,10,9,8, &
                          4,6,8,15,   6,8,10,15, 6,7,10,15/))
      else
        call SET(TET,NT,(/5,9,14,15,  9,15,4,5,  14,9,11,15, &
                          4,8,15,9,   9,10,11,15, 15,10,9,8, &
                          4,6,8,15,   6,8,10,15, 6,7,10,15/))
      end if
    case ('U06')
      call SET(TET,NT,(/5,14,11,15, 9,4,15,5,  5,11,9,15,    &
                        4,8,15,9,   9,10,11,15, 15,10,9,8,   &
                        4,6,8,15,   6,8,10,15, 6,7,10,15,    &
                        5,11,13,14, 5,9,11,12, 5,11,12,13/))
    case ('U10')
      call SET(TET,NT,(/3,8,10,12/))
    case ('U11')
      call SET(TET,NT,(/10,12,8,4, 10,12,4,5, 3,12,8,10/))
    case ('U12')
      if (F=='A') then
        call SET(TET,NT,(/10,12,8,4, 10,12,4,5, 3,12,8,10, &
                          4,6,8,10,  4,6,7,10,  4,5,7,10/))
      else
        call SET(TET,NT,(/3,7,8,12, 4,6,8,12,  4,6,7,12, &
                          3,7,10,12, 6,7,8,12, 4,5,7,12/))
      end if
    case ('U13')
      call SET(TET,NT,(/10,12,8,4, 10,12,4,5, 3,12,8,10,    &
                        4,6,8,10,  4,6,7,10,  4,5,7,10,     &
                        5,10,12,14, 5,7,10,14, 7,10,14,15/))
    case ('U20')
      if (F=='A') then
        call SET(TET,NT,(/2,3,6,12, 2,6,12,14, 3,6,8,12/))
      else
        call SET(TET,NT,(/2,3,8,14, 2,6,8,14, 3,8,12,14/))
      end if
    case ('U21')
      call SET(TET,NT,(/2,3,6,12, 2,6,12,14, 3,6,8,12,    &
                        4,5,6,12, 4,6,8,12,  5,6,12,14/))
    case ('U30')
      call SET(TET,NT,(/1,2,3,4, 2,3,4,6, 3,4,6,8/))
    case ('U34C')
      call SET(TET,NT,(/0,4,8,10, 1,5,12,10, 0,4,10,2,    &
                        4,5,10,2, 5,1,10,2/))
    case ('U40')
      call SET(TET,NT,(/0,1,2,3/))
    case ('U42C')
      call SET(TET,NT,(/10,4,0,2,  10,5,4,2,  10,5,2,1,   &
                        11,4,0,3,  11,10,4,0, 11,5,4,3,   &
                        11,5,3,1,  11,10,5,1/))
    case ('U43C-0')
      if (F=='A') then
        call SET(TET,NT,(/0,4,10,11, 3,4,5,11, 1,5,11,14,  &
                          2,4,10,15, 2,10,0,4, 11,3,4,0,   &
                          3,11,5,1,  4,5,11,10/))
      else
        call SET(TET,NT,(/0,4,10,11, 3,4,5,11, 1,5,11,14,  &
                          2,4,10,15, 2,10,0,4, 11,3,4,0,   &
                          3,11,5,1/))
      end if
    case ('U43C-1')
      if (F=='A') then
        call SET(TET,NT,(/2,8,10,15, 3,9,11,14, 1,8,9,14,  &
                          0,8,14,15, 0,1,14,8,  1,3,14,9,  &
                          0,2,15,8,  8,9,14,15/))
      else
        call SET(TET,NT,(/2,8,10,15, 3,9,11,14, 1,8,9,14,  &
                          0,8,14,15, 0,1,14,8,  1,3,14,9,  &
                          0,2,15,8/))
      end if
    case default
      IST = 1
      MSG = 'GET_TEMPLATE: unknown UTYPE '//trim(UTYPE)
    end select
  end subroutine GET_TEMPLATE

  subroutine SET(TET, NT, FLAT)
    integer, intent(out) :: TET(4,12), NT
    integer, intent(in)  :: FLAT(:)
    NT = size(FLAT)/4
    TET(:,1:NT) = reshape(FLAT, (/4,NT/))
  end subroutine SET

end module Td5_templates
