!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_degenerate
  !-- Removal of degenerate (zero-length) Segs after a process.
  use Kinds
  use Const_topo, only: LNVAC
  use Pre_types,  only: Simstat, Meshgeo, Epsset
  use Pre_topo,   only: RIDGE_EDGE
  implicit none
  private
  public :: REMOVE_DEGENERATE_SEGMENTS

  integer, parameter :: NCELL = 6, NRID = 6

contains

  !-- Removes degenerate Segs.
  subroutine REMOVE_DEGENERATE_SEGMENTS(ST, MGEO, EPS, IST, MSG)
    type(Simstat),    intent(inout) :: ST
    type(Meshgeo),    intent(in)    :: MGEO
    type(Epsset),     intent(in)    :: EPS
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer, allocatable :: IQ(:,:,:,:)
    integer :: i,j,k,L,NC, ci,cj,ck, ndeg
    integer :: CE(4,NRID), NCS, e, ln
    real(DP):: TEPS
    logical :: anydeg
    IST=0; MSG=" "; TEPS=EPS%TEPS
    allocate(IQ(MGEO%NX+1, MGEO%NY+1, MGEO%NZ+1, 7)); IQ = -1
    anydeg=.false.

    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (IS_DEGEN(ST%SEG(i,j,k,L), TEPS)) then; IQ(i,j,k,L)=0; anydeg=.true.; end if
    end do; end do; end do; end do
    if (.not. anydeg) then; deallocate(IQ); return; end if

    do ck=1,MGEO%NZ; do cj=1,MGEO%NY; do ci=1,MGEO%NX; do NC=1,NCELL
      call GATHER_CELL(ST, ci,cj,ck, NC, CE, NCS)
      do e=1,NCS
        i=CE(1,e); j=CE(2,e); k=CE(3,e); L=CE(4,e)
        if (IQ(i,j,k,L)==0 .and. IS_DEGEN(ST%SEG(i,j,k,L), TEPS)) then
          ln = DEGEN_LN(ST%SEG(i,j,k,L), TEPS)
          if (CELL_HAS_NORMAL(ST, CE, NCS, ln, TEPS)) IQ(i,j,k,L)=2
        end if
      end do
    end do; end do; end do; end do

    do ck=1,MGEO%NZ; do cj=1,MGEO%NY; do ci=1,MGEO%NX; do NC=1,NCELL
      call GATHER_CELL(ST, ci,cj,ck, NC, CE, NCS)
      do e=1,NCS
        i=CE(1,e); j=CE(2,e); k=CE(3,e); L=CE(4,e)
        if (IQ(i,j,k,L)==0 .and. IS_DEGEN(ST%SEG(i,j,k,L), TEPS)) then
          ln = DEGEN_LN(ST%SEG(i,j,k,L), TEPS)
          if (.not. CELL_HAS_NORMAL(ST, CE, NCS, ln, TEPS)) IQ(i,j,k,L)=1
        end if
      end do
    end do; end do; end do; end do

    ndeg=0
    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (IQ(i,j,k,L)==0) ndeg=ndeg+1
    end do; end do; end do; end do
    if (ndeg>0) then; IST=1; MSG='remove_degenerate: IQST=0 leftover'; deallocate(IQ); return; end if

    do i=1,MGEO%NX+1; do j=1,MGEO%NY+1; do k=1,MGEO%NZ+1; do L=1,7
      if (IQ(i,j,k,L)==1) then
        associate (SG => ST%SEG(i,j,k,L))
          if (SG%T2 >= 0.0_DP .and. (SG%T2-SG%T1) < TEPS .and. int(SG%LNC) > 0) then
            call DELETE_DEGEN_C(ST, i,j,k,L)
          else
            call DELETE_DEGEN_B(ST, i,j,k,L)
          end if
        end associate
      end if
    end do; end do; end do; end do
    deallocate(IQ)
  end subroutine REMOVE_DEGENERATE_SEGMENTS

  logical function IS_DEGEN(SG, TEPS) result(R)
    use Pre_types, only: Lineseg
    type(Lineseg), intent(in) :: SG; real(DP), intent(in) :: TEPS
    R = .false.
    if (SG%T0 < 0.0_DP) return
    if (SG%T1 >= 0.0_DP) then
      if ((SG%T1 - SG%T0) < TEPS .and. int(SG%LNB) > 0) R = .true.
      if (SG%T2 >= 0.0_DP) then
        if ((SG%T2 - SG%T1) < TEPS .and. int(SG%LNC) > 0) R = .true.
      end if
    end if
  end function IS_DEGEN

  integer function DEGEN_LN(SG, TEPS) result(LN)
    use Pre_types, only: Lineseg
    type(Lineseg), intent(in) :: SG; real(DP), intent(in) :: TEPS
    LN = -1
    if (SG%T0 < 0.0_DP) return
    if (SG%T1 >= 0.0_DP) then
      if ((SG%T1 - SG%T0) < TEPS .and. int(SG%LNB) > 0) LN = int(SG%LNB)
      if (SG%T2 >= 0.0_DP) then
        if ((SG%T2 - SG%T1) < TEPS .and. int(SG%LNC) > 0) LN = int(SG%LNC)
      end if
    end if
  end function DEGEN_LN

  subroutine GATHER_CELL(ST, ci,cj,ck, NC, CE, NCS)
    type(Simstat), intent(in)  :: ST
    integer,       intent(in)  :: ci,cj,ck, NC
    integer,       intent(out) :: CE(4,NRID), NCS
    integer :: NSR, LS, OFF(3), Li, ei,ej,ek
    NCS=0
    do NSR=0,NRID-1
      call RIDGE_EDGE(NC, NSR, LS, OFF)
      Li=abs(LS); ei=ci+OFF(1); ej=cj+OFF(2); ek=ck+OFF(3)
      if (ST%SEG(ei,ej,ek,Li)%T0 >= 0.0_DP) then
        NCS=NCS+1; CE(:,NCS)=(/ei,ej,ek,Li/)
      end if
    end do
  end subroutine GATHER_CELL

  logical function CELL_HAS_NORMAL(ST, CE, NCS, LN, TEPS) result(R)
    type(Simstat), intent(in) :: ST
    integer,       intent(in) :: CE(4,NRID), NCS, LN
    real(DP),      intent(in) :: TEPS
    integer :: e, i,j,k,L
    real(DP):: lenA
    R=.false.
    do e=1,NCS
      i=CE(1,e); j=CE(2,e); k=CE(3,e); L=CE(4,e)
      associate (SG => ST%SEG(i,j,k,L))
        if (int(SG%LNA)==LN) then
          if (SG%T0 >= 0.0_DP) then; lenA=SG%T0; else; lenA=1.0_DP; end if
          if (lenA > TEPS) then; R=.true.; return; end if
        end if
        if (SG%T1 >= 0.0_DP) then
          if (int(SG%LNB)==LN .and. (SG%T1-SG%T0) > TEPS) then; R=.true.; return; end if
          if (SG%T2 >= 0.0_DP) then                                   ! 4 seg: LNC=[T1,T2], LND=[T2,1]
            if (int(SG%LNC)==LN .and. (SG%T2-SG%T1) > TEPS) then; R=.true.; return; end if
            if (int(SG%LND)==LN .and. (1.0_DP-SG%T2) > TEPS) then; R=.true.; return; end if
          else                                                        ! 3 seg: LNC=[T1,1]
            if (int(SG%LNC)==LN .and. (1.0_DP-SG%T1) > TEPS) then; R=.true.; return; end if
          end if
        else
          if (int(SG%LNB)==LN .and. (1.0_DP-SG%T0) > TEPS) then; R=.true.; return; end if
        end if
      end associate
    end do
  end function CELL_HAS_NORMAL

  subroutine DELETE_DEGEN_C(ST, i,j,k,L)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: i,j,k,L
    associate (SG => ST%SEG(i,j,k,L))
      SG%T2=-1.0_DP; SG%LNC=SG%LND; SG%LND=-1; SG%NQ=2
      if (SG%LNB == SG%LNC) then
        SG%T1=-1.0_DP; SG%LNC=-1; SG%NQ=1
        if (SG%LNA == SG%LNB) then
          SG%T0=-1.0_DP; SG%LNA=-1; SG%LNB=-1; SG%NQ=0
          ST%QTRACK(i,j,k,L,1)=.false.; ST%RQPT(i,j,k,L,1)=0.0_DP
          ST%QTRACK(i,j,k,L,2)=.false.; ST%RQPT(i,j,k,L,2)=0.0_DP
        end if
      end if
    end associate
  end subroutine DELETE_DEGEN_C

  subroutine DELETE_DEGEN_B(ST, i,j,k,L)
    type(Simstat), intent(inout) :: ST
    integer,       intent(in)    :: i,j,k,L
    associate (SG => ST%SEG(i,j,k,L))
    if (SG%LNA == SG%LNC) then
      SG%T0=-1.0_DP; SG%T1=-1.0_DP; SG%T2=-1.0_DP; SG%LNA=-1; SG%LNB=-1; SG%LNC=-1; SG%LND=-1; SG%NQ=0
      ST%QTRACK(i,j,k,L,1)=.false.; ST%RQPT(i,j,k,L,1)=0.0_DP
      ST%QTRACK(i,j,k,L,2)=.false.; ST%RQPT(i,j,k,L,2)=0.0_DP
    else
      SG%T1=-1.0_DP; SG%T2=-1.0_DP; SG%LNB=SG%LNC; SG%LNC=-1; SG%LND=-1; SG%NQ=1
    end if
    end associate
  end subroutine DELETE_DEGEN_B

end module Sim_degenerate
