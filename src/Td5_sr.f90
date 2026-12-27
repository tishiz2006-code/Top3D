!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_sr
  !-- Choice of the form (A or B) of the polyhedra that have two forms in a cell.
  use Kinds
  use Td5_templates, only: HAS_MULTI_FORM
  implicit none
  private
  public :: DETERMINE_CELL_FORMS, G_SRFORM_UNREG
  integer, save :: G_SRFORM_UNREG = 0

contains

  integer function GET_UTYPE_NN(UT) result(N)
    character(len=*), intent(in) :: UT
    select case (trim(UT))
    case ('U10','U11','U12','U13','U34C'); N = MERGE_NN(trim(UT))
    case ('U20','U21'); N = 2
    case ('U30'); N = 3
    case ('U40','U42C','U43C-0','U43C-1'); N = 4
    case default; N = 0
    end select
  contains
    integer function MERGE_NN(S) result(M)
      character(len=*),intent(in)::S
      select case (S)
      case ('U10','U11','U12','U13'); M=1
      case ('U34C'); M=3
      case default; M=0
      end select
    end function
  end function GET_UTYPE_NN

  subroutine RESOLVE_PAIRED_FORM(LU, FU, FORM, IST, MSG)
    character(len=*), intent(in)  :: LU, FU
    character(len=1), intent(out) :: FORM
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    character(len=2) :: RULE
    IST = 0; MSG = ' '; RULE = '  '
    if      (trim(LU)=='U43C-0'.and.trim(FU)=='U03-0') then; RULE='AB'
    else if (trim(LU)=='U43C-1'.and.trim(FU)=='U03-1') then; RULE='AB'
    else if (trim(LU)=='U20'   .and.trim(FU)=='U05')   then; RULE='AB'
    else if (trim(LU)=='U20'   .and.trim(FU)=='U12')   then; RULE='AA'
    else if (trim(LU)=='U20'   .and.trim(FU)=='U03-0') then; RULE='AA'
    else if (trim(LU)=='U20'   .and.trim(FU)=='U03-1') then; RULE='AA'
    end if
    if (RULE=='AA') then; FORM='A'
    else if (RULE=='AB') then; FORM='B'
    else
      G_SRFORM_UNREG = G_SRFORM_UNREG + 1
      if (G_SRFORM_UNREG <= 5) write(*,'(A,A,A,A)') ' [td7] types ', &
           trim(LU), '/', trim(FU)//': no registered paired form; form A is used'
      FORM='A'
    end if
  end subroutine RESOLVE_PAIRED_FORM

  !-- Decides the forms of the polyhedra of a cell.
  subroutine DETERMINE_CELL_FORMS(NPOLY, UT, NN, FORM, HASF, IST, MSG)
    integer,          intent(in)  :: NPOLY
    character(len=*), intent(in)  :: UT(NPOLY)
    integer,          intent(in)  :: NN(0:3,NPOLY)
    character(len=1), intent(out) :: FORM(NPOLY)
    logical,          intent(out) :: HASF(NPOLY)
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: MI(NPOLY), NM, P, K, U4, LEAD, ORD(NPOLY), I, J, TMP
    integer :: NF, FP(2)
    logical :: ISP
    IST = 0; MSG = ' '
    FORM = 'A'; HASF = .false.

    NM = 0
    do P = 1, NPOLY
      if (HAS_MULTI_FORM(UT(P))) then
        NM=NM+1; MI(NM)=P
      else
        HASF(P)=.false.
      end if
    end do
    if (NM == 0) return
    if (NM == 1) then; FORM(MI(1))='A'; HASF(MI(1))=.true.; return; end if

    U4 = 0
    do K=1,NM
      if (trim(UT(MI(K)))=='U04-1') then; U4=MI(K); exit; end if
    end do
    if (U4 > 0) then
      FORM(U4)='A'; HASF(U4)=.true.
      do K=1,NM
        P=MI(K); if (P==U4) cycle
        HASF(P)=.true.
        if (trim(UT(P))=='U20') then
          call FILLED_PAIR(NN(:,P), FP, NF, ISP)
          if (ISP .and. FP(1)==0 .and. FP(2)==2) then
            FORM(P)='B'
          else; FORM(P)='A'; end if
        else
          FORM(P)='A'
        end if
      end do
      return
    end if

    do K=1,NM; ORD(K)=MI(K); end do
    do I=1,NM-1
      do J=1,NM-1
        if (GREATER_KEY(UT(ORD(J+1)), UT(ORD(J)))) then
          TMP=ORD(J); ORD(J)=ORD(J+1); ORD(J+1)=TMP
        end if
      end do
    end do
    LEAD = ORD(1)
    FORM(LEAD)='A'; HASF(LEAD)=.true.
    do K=2,NM
      P=ORD(K); HASF(P)=.true.
      if (trim(UT(P))==trim(UT(LEAD))) then
        FORM(P)='A'
      else
        call RESOLVE_PAIRED_FORM(UT(LEAD), UT(P), FORM(P), IST, MSG)
        if (IST/=0) return
      end if
    end do
  end subroutine DETERMINE_CELL_FORMS

  logical function GREATER_KEY(UB, UA) result(SWAP)
    character(len=*), intent(in) :: UB, UA
    integer :: NA, NB
    NA = GET_UTYPE_NN(UA); NB = GET_UTYPE_NN(UB)
    if (NB > NA) then; SWAP=.true.
    else if (NB < NA) then; SWAP=.false.
    else; SWAP = (trim(UB) < trim(UA)); end if
  end function GREATER_KEY

  subroutine FILLED_PAIR(NN, FP, NF, ISP)
    integer, intent(in)  :: NN(0:3)
    integer, intent(out) :: FP(2), NF
    logical, intent(out) :: ISP
    integer :: I
    NF=0; FP=0
    do I=0,3; if (NN(I)==1) then; NF=NF+1; if (NF<=2) FP(NF)=I; end if; end do
    ISP = (NF==2)
  end subroutine FILLED_PAIR

end module Td5_sr
