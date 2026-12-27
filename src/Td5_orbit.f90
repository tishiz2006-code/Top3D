!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_orbit
  !-- Rotations of a cell (even permutations of the four vertices) that map a polyhedron to its
  !   canonical form.
  use Kinds
  implicit none
  private
  public :: FIND_ORBIT_ROTATION, COMPUTE_ROTATION_MAP, NUTYPE_ORB

  integer, parameter :: NUTYPE_ORB = 22
  integer, parameter :: RPA(0:5) = (/0,0,0,2,3,1/)
  integer, parameter :: RPB(0:5) = (/1,2,3,3,1,2/)
  integer, parameter :: PERMS(0:3,12) = reshape( (/ &
     0,1,2,3,  0,2,3,1,  0,3,1,2,  1,0,3,2,  1,2,0,3,  1,3,2,0, &
     2,0,1,3,  2,1,3,0,  2,3,0,1,  3,0,2,1,  3,1,0,2,  3,2,1,0 /), (/4,12/) )
  character(len=6), parameter :: UNAME(NUTYPE_ORB) = (/ &
    'U00   ','U01   ','U02   ','U03-0 ','U03-1 ','U03-2 ','U04-0 ','U04-1 ', &
    'U05   ','U06   ','U10   ','U11   ','U12   ','U13   ','U20   ','U21   ', &
    'U30   ','U34C  ','U40   ','U42C  ','U43C-0','U43C-1' /)
  integer, parameter :: REPNN(0:3,NUTYPE_ORB) = reshape( (/ &
    0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, &
    0,0,0,0, 0,0,0,0, 0,0,0,1, 0,0,0,1, 0,0,0,1, 0,0,0,1, 0,0,1,1, 0,0,1,1, &
    0,1,1,1, 1,1,1,0, 1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1 /), (/4,NUTYPE_ORB/) )
  integer, parameter :: REPMID(0:5,NUTYPE_ORB) = reshape( (/ &
    0,0,0,0,0,0, 1,0,0,0,0,0, 1,0,0,1,0,0, 1,0,0,1,0,1, 0,0,1,1,0,1, &
    0,1,0,1,0,1, 1,1,0,1,0,1, 1,0,1,1,0,1, 1,1,1,1,0,1, 1,1,1,1,1,1, &
    0,0,0,0,0,0, 1,0,0,0,0,0, 1,1,0,0,0,0, 1,1,0,0,0,1, 0,0,0,0,0,0, &
    1,0,0,0,0,0, 0,0,0,0,0,0, 1,0,0,0,0,0, 0,0,0,0,0,0, 1,0,0,1,0,0, &
    1,0,0,1,0,1, 0,0,1,1,0,1 /), (/6,NUTYPE_ORB/) )

contains

  subroutine PAIR2RIDGE(NA, NB, R, SGN)
    integer, intent(in)  :: NA, NB
    integer, intent(out) :: R, SGN
    integer :: K
    R = -1; SGN = 0
    do K = 0, 5
      if (RPA(K)==NA .and. RPB(K)==NB) then; R=K; SGN=1;  return; end if
      if (RPA(K)==NB .and. RPB(K)==NA) then; R=K; SGN=-1; return; end if
    end do
  end subroutine PAIR2RIDGE

  integer function UNDIR(NA, NB) result(R)
    integer, intent(in) :: NA, NB
    integer :: K
    R = -1
    do K = 0, 5
      if ((RPA(K)==NA.and.RPB(K)==NB) .or. &
          (RPA(K)==NB.and.RPB(K)==NA)) then; R=K; return; end if
    end do
  end function UNDIR

  subroutine COMPUTE_ROTATION_MAP(PERM, SMAP)
    integer, intent(in)  :: PERM(0:3)
    integer, intent(out) :: SMAP(0:15)
    integer :: I, Q, R, ROLE, A, B, NA, NB, NR, SGN, NROLE
    do I = 0, 3; SMAP(I) = PERM(I); end do
    do Q = 0, 11
      R = Q/2; ROLE = mod(Q,2)
      A = RPA(R); B = RPB(R); NA = PERM(A); NB = PERM(B)
      call PAIR2RIDGE(NA, NB, NR, SGN)
      if (SGN > 0) then; NROLE = ROLE; else; NROLE = 1 - ROLE; end if
      SMAP(4+Q) = 4 + 2*NR + NROLE
    end do
  end subroutine COMPUTE_ROTATION_MAP

  subroutine APPLY_PERM_NN(PERM, NN, OUT)
    integer, intent(in)  :: PERM(0:3), NN(0:3)
    integer, intent(out) :: OUT(0:3)
    integer :: I
    do I = 0, 3; OUT(PERM(I)) = NN(I); end do
  end subroutine APPLY_PERM_NN

  subroutine APPLY_PERM_MID(PERM, MID, OUT)
    integer, intent(in)  :: PERM(0:3), MID(0:5)
    integer, intent(out) :: OUT(0:5)
    integer :: R, NR
    OUT = 0
    do R = 0, 5
      if (MID(R)==1) then
        NR = UNDIR(PERM(RPA(R)), PERM(RPB(R)))
        OUT(NR) = 1
      end if
    end do
  end subroutine APPLY_PERM_MID

  !-- Finds the rotation that maps the polyhedron to its canonical form.
  subroutine FIND_ORBIT_ROTATION(TNN, TMID, UTYPE, SMAP, FOUND)
    integer,          intent(in)  :: TNN(0:3), TMID(0:5)
    character(len=*), intent(in)  :: UTYPE
    integer,          intent(out) :: SMAP(0:15)
    logical,          intent(out) :: FOUND
    integer :: U, PI, RNN(0:3), RMID(0:5)
    FOUND = .false.; SMAP = 0
    U = UIDX(UTYPE)
    if (U < 1) return
    do PI = 1, 12
      call APPLY_PERM_NN (PERMS(:,PI), REPNN(:,U),  RNN)
      call APPLY_PERM_MID(PERMS(:,PI), REPMID(:,U), RMID)
      if (all(RNN==TNN) .and. all(RMID==TMID)) then
        call COMPUTE_ROTATION_MAP(PERMS(:,PI), SMAP)
        FOUND = .true.; return
      end if
    end do
  end subroutine FIND_ORBIT_ROTATION

  integer function UIDX(NAME) result(U)
    character(len=*), intent(in) :: NAME
    integer :: K
    U = -1
    do K = 1, NUTYPE_ORB
      if (trim(UNAME(K)) == trim(NAME)) then; U = K; return; end if
    end do
  end function UIDX

end module Td5_orbit
