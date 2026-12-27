!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_expose
  !-- [Expose]: gives the development rate to the resist from the mask and the tone.
  use Kinds
  use Const_topo, only: LNVAC, NEPU, TPOSI, TNEGA
  use Pre_types,  only: Prectx
  use Pre_topo,   only: EDGE_ENDPTS
  use Inp_mask,   only: Maskin, LOAD_MASK, IS_INSIDE
  implicit none
  private
  public :: EXECUTE_EXPOSE

  real(DP), parameter :: MEPS = 1.0d-8

contains

  !-- Executes one [Expose] process.
  subroutine EXECUTE_EXPOSE(CTX, PR, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    integer,          intent(in)    :: PR
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    type(Maskin) :: MASK
    integer :: NX, NY, NZ, TGT, i, j, k, L, ii
    integer, parameter :: LSET(6) = (/1,2,4,5,6,7/)
    IST=0; MSG=' '
    call LOAD_MASK(trim(MASKDIR)//trim(CTX%PIN%PROC(PR)%MASK), MASK, IST, MSG)
    if (IST/=0) return
    if (CTX%ST%NLN < 2) then; IST=1; MSG='Expose: NLN<2 (no resist)'; return; end if
    TGT = CTX%ST%NLN - 1
    NX=CTX%MGEO%NX; NY=CTX%MGEO%NY; NZ=CTX%MGEO%NZ

    CTX%ST%RNODE = 0.0_DP; CTX%ST%RQPT = 0.0_DP
    CTX%ST%NTRACK = .false.; CTX%ST%QTRACK = .false.

    do k=1,NZ+2; do j=1,NY+2; do i=1,NX+2
      if (int(CTX%ST%NDLAY(i,j,k)) == TGT) CTX%ST%NTRACK(i,j,k)=.true.
    end do; end do; end do
    do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1; do L=1,NEPU
      if (CTX%ST%SEG(i,j,k,L)%T0 >= 0.0_DP) then
        if (int(CTX%ST%SEG(i,j,k,L)%LNA)==TGT .or. int(CTX%ST%SEG(i,j,k,L)%LNB)==TGT) CTX%ST%QTRACK(i,j,k,L,1)=.true.
        if (CTX%ST%SEG(i,j,k,L)%T1 >= 0.0_DP) then
          if (int(CTX%ST%SEG(i,j,k,L)%LNB)==TGT .or. int(CTX%ST%SEG(i,j,k,L)%LNC)==TGT) CTX%ST%QTRACK(i,j,k,L,2)=.true.
        end if
      end if
    end do; end do; end do; end do

    do k=NZ+1,1,-1; do j=1,NY+1; do i=1,NX+1
      call PROC_EDGE(i,j,k,3)
    end do; end do; end do
    do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1; do ii=1,6
      call PROC_EDGE(i,j,k,LSET(ii))
    end do; end do; end do; end do

    !-- Phase 3: floor
    do k=1,NZ+2; do j=1,NY+2; do i=1,NX+2
      if (CTX%ST%NTRACK(i,j,k) .and. CTX%ST%RNODE(i,j,k) < CTX%PIN%PROC(PR)%RATMN) CTX%ST%RNODE(i,j,k)=CTX%PIN%PROC(PR)%RATMN
    end do; end do; end do
    do k=1,NZ+1; do j=1,NY+1; do i=1,NX+1; do L=1,NEPU; do ii=1,2
      if (CTX%ST%QTRACK(i,j,k,L,ii) .and. CTX%ST%RQPT(i,j,k,L,ii) < CTX%PIN%PROC(PR)%RATMN) CTX%ST%RQPT(i,j,k,L,ii)=CTX%PIN%PROC(PR)%RATMN
    end do; end do; end do; end do; end do

    CTX%ST%DT = 0.0_DP

  contains
    subroutine PROC_EDGE(i,j,k,L)
      integer, intent(in) :: i,j,k,L
      integer  :: O1(3), O2(3), si, sj, sk, ei, ej, ek
      real(DP) :: sx, sy, ex, ey, t0, t1, xx, yy, r
      call EDGE_ENDPTS(L, O1, O2)
      si=i+O1(1); sj=j+O1(2); sk=k+O1(3); ei=i+O2(1); ej=j+O2(2); ek=k+O2(3)
      if (CTX%ST%NTRACK(si,sj,sk)) then
        r = BINRATE(CTX%MGEO%X(min(si,NX+2)), CTX%MGEO%Y(min(sj,NY+2)))
        if (r > CTX%ST%RNODE(si,sj,sk)) CTX%ST%RNODE(si,sj,sk)=r
      end if
      if (CTX%ST%NTRACK(ei,ej,ek)) then
        r = BINRATE(CTX%MGEO%X(min(ei,NX+2)), CTX%MGEO%Y(min(ej,NY+2)))
        if (r > CTX%ST%RNODE(ei,ej,ek)) CTX%ST%RNODE(ei,ej,ek)=r
      end if
      if (CTX%ST%SEG(i,j,k,L)%T0 < 0.0_DP) return
      sx=CTX%MGEO%X(min(si,NX+2)); sy=CTX%MGEO%Y(min(sj,NY+2))
      ex=CTX%MGEO%X(min(ei,NX+2)); ey=CTX%MGEO%Y(min(ej,NY+2))
      t0=CTX%ST%SEG(i,j,k,L)%T0; t1=CTX%ST%SEG(i,j,k,L)%T1
      if (CTX%ST%QTRACK(i,j,k,L,1)) then
        xx=sx+t0*(ex-sx); yy=sy+t0*(ey-sy); r=BINRATE(xx,yy)
        if (r > CTX%ST%RQPT(i,j,k,L,1)) CTX%ST%RQPT(i,j,k,L,1)=r
      end if
      if (t1 >= 0.0_DP .and. CTX%ST%QTRACK(i,j,k,L,2)) then
        xx=sx+t1*(ex-sx); yy=sy+t1*(ey-sy); r=BINRATE(xx,yy)
        if (r > CTX%ST%RQPT(i,j,k,L,2)) CTX%ST%RQPT(i,j,k,L,2)=r
      end if
    end subroutine PROC_EDGE

    real(DP) function BINRATE(x,y) result(r)
      real(DP), intent(in) :: x, y
      logical :: ins
      ins = IS_INSIDE(x, y, MASK, MEPS)
      if (CTX%PIN%PROC(PR)%ITONE == TPOSI) then
        if (ins) then; r=CTX%PIN%PROC(PR)%RATE; else; r=0.0_DP; end if
      else
        if (ins) then; r=0.0_DP; else; r=CTX%PIN%PROC(PR)%RATE; end if
      end if
    end function BINRATE
  end subroutine EXECUTE_EXPOSE

end module Sim_expose
