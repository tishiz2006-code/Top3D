!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_utype
  !-- Classification of a polyhedron in a cell into its type.
  use Kinds
  implicit none
  private
  public :: CLASSIFY_UTYPE, COMPUTE_FEATURES

  integer, parameter :: RP(2,0:5) = reshape( &
    (/ 0,1, 0,2, 0,3, 2,3, 3,1, 1,2 /), (/2,6/) )
  integer, parameter :: FR(3,0:3) = reshape( &
    (/ 3,4,5, 1,2,3, 0,2,4, 0,1,5 /), (/3,4/) )

contains

  subroutine COMPUTE_FEATURES(NN, MID, NNS, FSEG, FILSEG, ONE1, FTRI, FS3)
    integer, intent(in)  :: NN(0:3), MID(0:5)
    integer, intent(out) :: NNS, FSEG, FILSEG, ONE1, FTRI, FS3
    integer :: R, A, B, SA, SB, P, CNT, NMID, MIDS(6), F, K
    NNS = sum(NN)
    FSEG=0; FILSEG=0; ONE1=0
    do R = 0, 5
      A = RP(1,R); B = RP(2,R); SA = NN(A); SB = NN(B)
      if (SA==0 .and. SB==0) then
        if (MID(R)==1) FSEG = FSEG + 1
      else if (SA==1 .and. SB==1) then
        if (MID(R)==1) then; ONE1 = ONE1 + 1; else; FILSEG = FILSEG + 1; end if
      end if
    end do
    FTRI = 0
    if (NNS==0) then
      NMID=0
      do R=0,5; if (MID(R)==1) then; NMID=NMID+1; MIDS(NMID)=R; end if; end do
      if (NMID==3) then
        do P=0,3
          CNT=0
          do K=1,3
            if (RP(1,MIDS(K))==P .or. RP(2,MIDS(K))==P) CNT=CNT+1
          end do
          if (CNT==3) then; FTRI=1; exit; end if
        end do
      end if
    end if
    !-- 3 FS on a face
    FS3 = 0
    if (NNS==0 .and. FSEG==4) then
      do F=0,3
        if (MID(FR(1,F))==1 .and. MID(FR(2,F))==1 .and. MID(FR(3,F))==1) then
          FS3=1; exit
        end if
      end do
    end if
  end subroutine COMPUTE_FEATURES

  !-- Returns the type of a polyhedron.
  function CLASSIFY_UTYPE(NN, MID, P) result(U)
    integer,  intent(in) :: NN(0:3), MID(0:5)
    real(DP), intent(in) :: P(3,0:3)
    character(len=12) :: U
    integer :: NNS, FSEG, FILSEG, ONE1, FTRI, FS3
    integer :: NMID, MIDS(6), R, F, CH
    integer :: PA(2), PB(2)
    U = ' '
    if (NN(0)==0 .and. NN(1)==0 .and. NN(2)==0 .and. NN(3)==0) then
      NMID=0
      do R=0,5
        if (MID(R)==1) then; NMID=NMID+1; MIDS(NMID)=R; end if
      end do
      if (NMID==2) then
        PA=(/RP(1,MIDS(1)),RP(2,MIDS(1))/); PB=(/RP(1,MIDS(2)),RP(2,MIDS(2))/)
        if (PA(1)==PB(1).or.PA(1)==PB(2).or.PA(2)==PB(1).or.PA(2)==PB(2)) then
          U='U2X'; return
        end if
      else if (NMID==3) then
        do F=0,3
          if (SAMESET(MIDS, FR(:,F))) then; U='U3X'; return; end if
        end do
      end if
    end if

    call COMPUTE_FEATURES(NN, MID, NNS, FSEG, FILSEG, ONE1, FTRI, FS3)

    if (NNS==4 .and. FSEG==0 .and. FTRI==0 .and. FS3==0) then
      if ((FILSEG==5 .and. ONE1==1) .or. &
          (FILSEG==4 .and. ONE1==2) .or. &      ! U40-2X or U42C
          (FILSEG==3 .and. ONE1==3)) then       ! U40-3X or U43C-*
        if (MID_RIDGES_COPLANAR(MID)) then
          U = 'U40'; return
        end if
      end if
    end if

    !-- UTYPE_LOOKUP
    if      (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,0,0,0,0,0)) then; U='U00'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,1,0,0,0,0)) then; U='U01'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,2,0,0,0,0)) then; U='U02'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,3,0,0,1,0)) then; U='U03-2'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,3,0,0,0,0)) then
      CH = PATH_CHIR(NN, MID, P, .false.)
      if (CH==0) then
        U='U03-?'
      else if (CH>0) then
        U='U03-0'
      else
        U='U03-1'
      end if
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,4,0,0,0,1)) then; U='U04-0'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,4,0,0,0,0)) then; U='U04-1'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,5,0,0,0,0)) then; U='U05'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 0,6,0,0,0,0)) then; U='U06'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 1,0,0,0,0,0)) then; U='U10'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 1,1,0,0,0,0)) then; U='U11'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 1,2,0,0,0,0)) then; U='U12'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 1,3,0,0,0,0)) then; U='U13'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 2,0,1,0,0,0)) then; U='U20'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 2,1,1,0,0,0)) then; U='U21'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 3,0,3,0,0,0)) then; U='U30'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 3,0,2,1,0,0)) then; U='U34C'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 4,0,6,0,0,0)) then; U='U40'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 4,0,4,2,0,0)) then; U='U42C'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 4,0,3,2,0,0)) then; U='U42C'
    else if (EQ6(NNS,FSEG,FILSEG,ONE1,FTRI,FS3, 4,0,3,3,0,0)) then
      CH = PATH_CHIR(NN, MID, P, .true.)
      if (CH>0) then; U='U43C-0'; else; U='U43C-1'; end if
    else
      U = 'NONE'
    end if
  end function CLASSIFY_UTYPE

  logical function MID_RIDGES_COPLANAR(MID) result(R)
    integer, intent(in) :: MID(0:5)
    integer :: F, RG
    logical :: IN_FACE
    R = .false.
    do F = 0, 3
      IN_FACE = .true.
      do RG = 0, 5
        if (MID(RG)==1) then
          if (RG /= FR(1,F) .and. RG /= FR(2,F) .and. RG /= FR(3,F)) then
            IN_FACE = .false.
            exit
          end if
        end if
      end do
      if (IN_FACE) then; R = .true.; return; end if
    end do
  end function MID_RIDGES_COPLANAR

  integer function PATH_CHIR(NN, MID, P, USEFILL) result(CH)
    integer,  intent(in) :: NN(0:3), MID(0:5)
    real(DP), intent(in) :: P(3,0:3)
    logical,  intent(in) :: USEFILL
    logical :: ADJ(0:3,0:3)
    integer :: R, A, B, SA, SB, DEG(0:3), NEP, EPS(4), PATH(4)
    integer :: PREV, CUR, NXT, K, NB
    logical :: COND
    real(DP) :: PD, CD
    CH = 0
    ADJ = .false.
    do R=0,5
      A=RP(1,R); B=RP(2,R); SA=NN(A); SB=NN(B)
      if (USEFILL) then
        COND=(SA==1 .and. SB==1)
      else
        COND=(SA==0 .and. SB==0)
      end if
      if (COND .and. MID(R)==1) then; ADJ(A,B)=.true.; ADJ(B,A)=.true.; end if
    end do
    DEG=0
    do A=0,3; do B=0,3; if (ADJ(A,B)) DEG(A)=DEG(A)+1; end do; end do
    NEP=0
    do A=0,3
      if (DEG(A)==1) then; NEP=NEP+1; if(NEP<=4) EPS(NEP)=A; end if
    end do
    if (NEP/=2) return
    PATH(1)=min(EPS(1),EPS(2)); PREV=-1; CUR=PATH(1)
    do K=2,4
      NXT=-1
      do NB=0,3
        if (ADJ(CUR,NB) .and. NB/=PREV) then; NXT=NB; exit; end if
      end do
      if (NXT<0) return
      PATH(K)=NXT; PREV=CUR; CUR=NXT
    end do
    PD = DET3(P(:,PATH(2))-P(:,PATH(1)), &
              P(:,PATH(3))-P(:,PATH(1)), &
              P(:,PATH(4))-P(:,PATH(1)))
    CD = DET3(P(:,1)-P(:,0), P(:,2)-P(:,0), P(:,3)-P(:,0))
    if (PD/CD > 0.0_DP) then; CH=1; else; CH=-1; end if
  end function PATH_CHIR

  real(DP) function DET3(A, B, C) result(D)
    real(DP), intent(in) :: A(3), B(3), C(3)
    D = A(1)*(B(2)*C(3)-B(3)*C(2)) &
      - A(2)*(B(1)*C(3)-B(3)*C(1)) &
      + A(3)*(B(1)*C(2)-B(2)*C(1))
  end function DET3

  logical function EQ6(A1,A2,A3,A4,A5,A6, B1,B2,B3,B4,B5,B6) result(R)
    integer,intent(in)::A1,A2,A3,A4,A5,A6,B1,B2,B3,B4,B5,B6
    R = (A1==B1 .and. A2==B2 .and. A3==B3 .and. &
         A4==B4 .and. A5==B5 .and. A6==B6)
  end function EQ6

  logical function SAMESET(M3, F3) result(R)   ! {M3(1:3)} == {F3(1:3)}
    integer,intent(in)::M3(6),F3(3); integer::i,j; logical::fnd
    R=.true.
    do i=1,3
      fnd=.false.; do j=1,3; if (F3(i)==M3(j)) fnd=.true.; end do
      if (.not.fnd) R=.false.
    end do
  end function SAMESET

end module Td5_utype
