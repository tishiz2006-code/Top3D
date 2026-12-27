!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
!=======================================================================
!  Depo_field : isotropic-dominant deposition via a static distance field.
!    (1) DEPO_BUILD_PSI  : scan cells x 6 tetra-units -> CELL_SURFACE
!        gives interface facets (P0,NRM); seed node signed distance psi
!        (facet-plane projection, min|.| rule). Non-growth materials ->
!        barrier nodes (front slides along = selective depo).
!    (2) DEPO_SWEEP      : Fast Sweeping (Godunov eikonal |grad phi|=1)
!        from the seeded near-band -> phi (distance) in vacant.
!  phi=0 at interface; phi=d contour is the depo surface after thickness d.
!=======================================================================
module Depo_field
  !-- Distance field of deposition (DEPO_FIELD_PHI, fast sweeping) and arrival-time field of
  !   development (DEVELOP_FIELD_T) on the rectilinear grid.
  use Pre_types,   only: Simstat, Meshgeo, DP, Mattab
  use Const_topo,  only: LNVAC, PRES
  use Inp_mattab,  only: PROPOF
  use Td5_cell,    only: Celldata, CONVERT_EDGE_TO_RIDGE
  use Td5_bridge,  only: BUILD_CELL_DATA_FOR_TETRA
  use Sim_common,  only: Ivl, INTERVALS_OF_EDGE
  implicit none
  private
  public :: DEPO_BUILD_PSI, DEPO_FIELD_PHI, DEVELOP_FIELD_T
  public :: SWEEP_FIELD, BC_OPEN, BC_NEUMANN
  public :: DEPO_FIELD_GROWTH
  real(DP), save :: F_G(3) = 1.0_DP
  integer,  save :: F_SHP = 0
  real(DP), parameter :: BIGD = 1.0d30
  integer, parameter :: BC_OPEN = 0, BC_NEUMANN = 1

contains

  !-- Sets the ratio of the growth rate in the x, y and z directions (keyword growth).
  subroutine DEPO_FIELD_GROWTH(G, SHP)
    real(DP), intent(in) :: G(3)
    integer,  intent(in), optional :: SHP
    F_G = G
    F_SHP = 0; if (present(SHP)) F_SHP = SHP
  end subroutine DEPO_FIELD_GROWTH

  !-- Arrival-time field of development: solves |grad T| = 1/rate on the rectilinear grid.
  subroutine DEVELOP_FIELD_T(MGEO, RATEFLD, PSI, SEEDED, BARRIER, RMIN, PHI, IST, MSG)
    type(Meshgeo), intent(in)  :: MGEO
    real(DP),      intent(in)  :: RATEFLD(:), PSI(:), RMIN
    logical,       intent(in)  :: SEEDED(:), BARRIER(:)
    real(DP),      intent(out) :: PHI(:)
    integer,       intent(out) :: IST
    character(*),  intent(out) :: MSG
    IST=0; MSG=' '
    if (.not.any(SEEDED)) then
      IST=148; MSG='[Develop] field: no BC (empty seed)'; return
    end if
    call SWEEP_FIELD(MGEO, PSI, SEEDED, BARRIER, PHI, IST, MSG, &
         BC_NEUMANN, BC_NEUMANN, BC_OPEN, RATEFLD=RATEFLD, RMIN=RMIN)
  end subroutine DEVELOP_FIELD_T

  !-- one-shot: build node distance field phi (grow from all non-vacant
  !   materials into vacant). PHI 1D, NID-indexed. --
  subroutine DEPO_FIELD_PHI(ST, MGEO, MT, SEEDMAT, NSEED, INMASK, PHI, IST, MSG)
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    type(Mattab),  intent(in)  :: MT
    integer,       intent(in)  :: NSEED, SEEDMAT(:)
    logical,       intent(in)  :: INMASK(:)
    real(DP),      intent(out) :: PHI(:)
    integer,       intent(out) :: IST
    character(*),  intent(out) :: MSG
    real(DP), allocatable :: psi(:)
    logical,  allocatable :: sd(:), bar(:)
    integer,  allocatable :: gm(:)
    integer :: NN, ln, ng, s
    logical :: hit
    NN=(MGEO%NX+1)*(MGEO%NY+1)*(MGEO%NZ+1)
    allocate(psi(NN), sd(NN), bar(NN), gm(max(ST%NLN,1)))
    ng=0
    if (NSEED <= 0) then
      do ln=1,ST%NLN
        if (PROPOF(MT, int(ST%LSTK(2,ln+1))) == PRES) cycle
        ng=ng+1; gm(ng)=ln
      end do
    else
      do ln=1,ST%NLN
        hit=.false.
        do s=1,NSEED; if (ST%LSTK(2,ln+1)==SEEDMAT(s)) hit=.true.; end do
        if (hit) then; ng=ng+1; gm(ng)=ln; end if
      end do
      if (ng==0) then
        IST=146; MSG='[Epi] seed material is absent (no layer of that material)'
        deallocate(psi,sd,bar,gm); return
      end if
    end if
    call DEPO_BUILD_PSI(ST, MGEO, gm, ng, INMASK, psi, sd, bar, IST, MSG, &
                        NOBAR_NONGROW=.true.)
    if (IST/=0) then; deallocate(psi,sd,bar,gm); return; end if
    if (NSEED>0 .and. .not.any(sd)) then
      IST=147; MSG='[Epi] seed material is not exposed to vacant (no growth surface)'
      deallocate(psi,sd,bar,gm); return
    end if
    call SWEEP_FIELD(MGEO, psi, sd, bar, PHI, IST, MSG, BC_OPEN, BC_OPEN, BC_OPEN)
    deallocate(psi, sd, bar, gm)
  end subroutine DEPO_FIELD_PHI

  !-- global node index (ix,iy,iz), ix in 1..NX+1 etc. --
  pure integer function NID(ix,iy,iz,NXP,NYP)
    integer,intent(in)::ix,iy,iz,NXP,NYP
    NID = ix + (iy-1)*NXP + (iz-1)*NXP*NYP
  end function

  !-- Seeds of the field: signed distance of the nodes near the interface, from the Segs.
  subroutine DEPO_BUILD_PSI(ST, MGEO, GROWMAT, NGROW, INMASK, PSI, SEEDED, BARRIER, IST, MSG, POSMAT, NOBAR_NONGROW, POSMATS, NPOS)
    type(Simstat), intent(in)  :: ST
    type(Meshgeo), intent(in)  :: MGEO
    integer,       intent(in)  :: NGROW, GROWMAT(NGROW)
    logical,       intent(in)  :: INMASK(:)
    real(DP),      intent(out) :: PSI(:)
    logical,       intent(out) :: SEEDED(:), BARRIER(:)
    integer,       intent(out) :: IST
    character(*),  intent(out) :: MSG
    integer,       intent(in), optional :: POSMAT
    integer,       intent(in), optional :: POSMATS(:), NPOS
    logical,       intent(in), optional :: NOBAR_NONGROW
    integer  :: NX,NY,NZ,NXP,NYP,ix,iy,iz,nd,ax,dirn,g,pm,m
    integer  :: ei,ej,ek,el, lnP, lnPos
    real(DP) :: Lax(3), LL, elen, ssum, dd, tcut
    logical  :: nobar, hasany, growok, found
    type(Ivl):: IV
    IST=0; MSG=' '
    pm=0; if (present(POSMAT)) pm=POSMAT
    nobar=.false.; if (present(NOBAR_NONGROW)) nobar=NOBAR_NONGROW
    NX=MGEO%NX; NY=MGEO%NY; NZ=MGEO%NZ; NXP=NX+1; NYP=NY+1
    PSI=BIGD; SEEDED=.false.; BARRIER=.false.

    do iz=1,NZ+1; do iy=1,NY+1; do ix=1,NX+1
      nd=NID(ix,iy,iz,NXP,NYP)
      lnP = int(ST%NDLAY(ix,iy,iz))
      if (IS_POS(lnP)) cycle
      Lax = -1.0_DP; hasany=.false.; growok=.false.
      do ax=1,3
        do dirn=-1,1,2
          ei=ix; ej=iy; ek=iz; el=ax
          if (dirn<0) then
            if (ax==1) ei=ix-1
            if (ax==2) ej=iy-1
            if (ax==3) ek=iz-1
            if (ei<1 .or. ej<1 .or. ek<1) cycle
          else
            if (ax==1 .and. ix>NX) cycle
            if (ax==2 .and. iy>NY) cycle
            if (ax==3 .and. iz>NZ) cycle
          end if
          call INTERVALS_OF_EDGE(ST, (/ei,ej,ek,el/), IV, IST, MSG)
          if (IST/=0) then; IST=0; cycle; end if
          found=.false.; tcut=0.0_DP; lnPos=-1
          if (dirn>0) then
            do m=1,IV%N
              if (IS_POS(int(IV%LN(m)))) then; tcut=IV%TA(m); lnPos=int(IV%LN(m)); found=.true.; exit; end if
            end do
          else
            do m=IV%N,1,-1
              if (IS_POS(int(IV%LN(m)))) then; tcut=1.0_DP-IV%TB(m); lnPos=int(IV%LN(m)); found=.true.; exit; end if
            end do
          end if
          if (.not.found) cycle
          if (ax==1) then; elen = MGEO%X(ei+1)-MGEO%X(ei)
          else if (ax==2) then; elen = MGEO%Y(ej+1)-MGEO%Y(ej)
          else; elen = MGEO%Z(ek+1)-MGEO%Z(ek); end if
          LL = tcut * elen / F_G(ax)
          if (LL < 0.0_DP) LL = 0.0_DP
          if (Lax(ax) < 0.0_DP .or. LL < Lax(ax)) Lax(ax) = LL
          hasany=.true.
          do g=1,NGROW
            if (lnP==GROWMAT(g) .or. lnPos==GROWMAT(g)) growok=.true.
          end do
        end do
      end do
      if (.not.hasany) cycle
      if (.not.growok) then
        if (.not.nobar) BARRIER(nd)=.true.
        cycle
      end if
      if (F_SHP == 1) then
        dd = BIGD
        do ax=1,3
          if (Lax(ax) < 0.0_DP) cycle
          if (Lax(ax) < dd) dd = Lax(ax)
        end do
        if (dd >= BIGD) cycle
        PSI(nd) = -dd; SEEDED(nd) = .true.
        cycle
      end if
      ssum=0.0_DP
      do ax=1,3
        if (Lax(ax) < 0.0_DP) cycle
        if (Lax(ax) <= 0.0_DP) then; ssum=-1.0_DP; exit; end if
        ssum = ssum + 1.0_DP/(Lax(ax)*Lax(ax))
      end do
      if (ssum < 0.0_DP) then
        dd = 0.0_DP
      else if (ssum <= 0.0_DP) then
        cycle
      else
        dd = 1.0_DP/sqrt(ssum)
      end if
      PSI(nd) = -dd; SEEDED(nd) = .true.
    end do; end do; end do
  contains
    logical function IS_POS(LN)
      integer, intent(in) :: LN
      integer :: q
      IS_POS=.false.
      if (present(POSMATS) .and. present(NPOS)) then
        do q=1,NPOS; if (LN==POSMATS(q)) then; IS_POS=.true.; return; end if; end do
      else
        IS_POS = (LN == pm)
      end if
    end function IS_POS
  end subroutine DEPO_BUILD_PSI

  subroutine SWEEP_FIELD(MGEO, PSI, SEEDED, BARRIER, PHI, IST, MSG, &
                         bcx, bcy, bcz, RATEFLD, RMIN)
    type(Meshgeo), intent(in)  :: MGEO
    real(DP),      intent(in)  :: PSI(:)
    logical,       intent(in)  :: SEEDED(:), BARRIER(:)
    real(DP),      intent(out) :: PHI(:)
    integer,       intent(out) :: IST
    character(*),  intent(out) :: MSG
    integer,       intent(in)  :: bcx, bcy, bcz
    real(DP), intent(in), optional :: RATEFLD(:), RMIN
    integer :: NXP,NYP,NZP,ix,iy,iz,it,sx,sy,sz,nd
    logical,allocatable :: froze(:)
    real(DP),allocatable :: PPREV(:)
    real(DP) :: dmaxc, pa, pb
    IST=0; MSG=' '
    NXP=MGEO%NX+1; NYP=MGEO%NY+1; NZP=MGEO%NZ+1
    allocate(froze(size(PSI)))
    do iz=1,NZP; do iy=1,NYP; do ix=1,NXP
       nd=NID(ix,iy,iz,NXP,NYP)
       if (BARRIER(nd)) then
          PHI(nd)=BIGD; froze(nd)=.true.
       else if (SEEDED(nd)) then
          PHI(nd)=PSI(nd); froze(nd)=.true.
       else
          PHI(nd)=BIGD; froze(nd)=.false.
       end if
    end do; end do; end do
    allocate(PPREV(size(PHI)))
    do it=1,8
       PPREV = PHI
       do sz=1,-1,-2; do sy=1,-1,-2; do sx=1,-1,-2
          call one_sweep_u(MGEO,PHI,froze,sx,sy,sz,bcx,bcy,bcz,RATEFLD,RMIN)
       end do; end do; end do
       dmaxc = 0.0_DP
       do nd = 1, size(PHI)
          pa = PPREV(nd); pb = PHI(nd)
          if (pa >= BIGD .and. pb >= BIGD) cycle
          if (pa >= BIGD .or.  pb >= BIGD) then; dmaxc = BIGD; exit; end if
          if (abs(pb-pa) > dmaxc) dmaxc = abs(pb-pa)
       end do
       if (dmaxc == 0.0_DP) exit
    end do
    deallocate(PPREV)
    deallocate(froze)
  end subroutine SWEEP_FIELD

  subroutine one_sweep_u(MGEO,PHI,froze,sx,sy,sz,bcx,bcy,bcz,RATEFLD,RMIN)
    type(Meshgeo),intent(in)::MGEO; real(DP),intent(inout)::PHI(:)
    logical,intent(in)::froze(:); integer,intent(in)::sx,sy,sz
    integer,intent(in)::bcx,bcy,bcz
    real(DP),intent(in),optional::RATEFLD(:),RMIN
    integer::NXP,NYP,NZP,ix,iy,iz,ls,le,ms,me,ns,ne,nd
    real(DP)::a,b,c,hx,hy,hz,p,rt,F,rmn
    logical::urate
    urate=present(RATEFLD); rmn=0.0_DP; if(present(RMIN))rmn=RMIN
    NXP=MGEO%NX+1;NYP=MGEO%NY+1;NZP=MGEO%NZ+1
    if(sx>0)then;ls=1;le=NXP;else;ls=NXP;le=1;endif
    if(sy>0)then;ms=1;me=NYP;else;ms=NYP;me=1;endif
    if(sz>0)then;ns=1;ne=NZP;else;ns=NZP;ne=1;endif
    do iz=ns,ne,sz; do iy=ms,me,sy; do ix=ls,le,sx
       nd=NID(ix,iy,iz,NXP,NYP)
       if(froze(nd))cycle
       if(urate)then
          rt=RATEFLD(nd)
          if(rt<rmn)cycle
          F=1.0_DP/rt                           ! slowness = 1/rate
       else
          F=1.0_DP
       endif
       call upwind_ah(nbr(PHI,ix-1,iy,iz,NXP,NYP,NZP,bcx,bcy,bcz), &
                          nbr(PHI,ix+1,iy,iz,NXP,NYP,NZP,bcx,bcy,bcz), &
                      MGEO%X,ix,MGEO%NX, a,hx)
       call upwind_ah(nbr(PHI,ix,iy-1,iz,NXP,NYP,NZP,bcx,bcy,bcz), &
                          nbr(PHI,ix,iy+1,iz,NXP,NYP,NZP,bcx,bcy,bcz), &
                      MGEO%Y,iy,MGEO%NY, b,hy)
       call upwind_ah(nbr(PHI,ix,iy,iz-1,NXP,NYP,NZP,bcx,bcy,bcz), &
                          nbr(PHI,ix,iy,iz+1,NXP,NYP,NZP,bcx,bcy,bcz), &
                      MGEO%Z,iz,MGEO%NZ, c,hz)
       if (F_SHP == 1) then
          p=min(a+hx/F_G(1)*F, b+hy/F_G(2)*F, c+hz/F_G(3)*F)
       else
          p=godunov3_rate(a,b,c,hx/F_G(1),hy/F_G(2),hz/F_G(3),F)
       end if
       if(p<PHI(nd))PHI(nd)=p
    end do; end do; end do
  end subroutine one_sweep_u

  pure real(DP) function nbr(PHI,ix,iy,iz,NXP,NYP,NZP,bcx,bcy,bcz) result(v)
    real(DP),intent(in)::PHI(:); integer,intent(in)::ix,iy,iz,NXP,NYP,NZP,bcx,bcy,bcz
    integer::jx,jy,jz,nd
    jx=ix; jy=iy; jz=iz
    if(ix<1.or.ix>NXP)then
       if(bcx==BC_NEUMANN)then; jx=min(max(ix,1),NXP); else; v=BIGD; return; endif
    endif
    if(iy<1.or.iy>NYP)then
       if(bcy==BC_NEUMANN)then; jy=min(max(iy,1),NYP); else; v=BIGD; return; endif
    endif
    if(iz<1.or.iz>NZP)then
       if(bcz==BC_NEUMANN)then; jz=min(max(iz,1),NZP); else; v=BIGD; return; endif
    endif
    nd=jx+(jy-1)*NXP+(jz-1)*NXP*NYP
    if(nd<1.or.nd>size(PHI))then; v=BIGD; return; endif
    v=PHI(nd)
  end function

  pure subroutine upwind_ah(vm, vp, C, i, N, a, h)
    real(DP), intent(in)  :: vm, vp
    real(DP), intent(in)  :: C(:)
    integer,  intent(in)  :: i, N
    real(DP), intent(out) :: a, h
    if (vm <= vp) then
       a = vm
       if (i>=2) then; h = C(i)-C(i-1); else; h = C(2)-C(1); end if
    else
       a = vp
       if (i<=N) then; h = C(i+1)-C(i); else; h = C(N+1)-C(N); end if
    end if
    if (h <= 0.0_DP) h = 1.0_DP
  end subroutine upwind_ah

  pure real(DP) function axh(C,i,N)
    real(DP),intent(in)::C(:); integer,intent(in)::i,N
    if(i<=1)then; axh=C(2)-C(1)
    else if(i>=N+1)then; axh=C(N+1)-C(N)
    else; axh=0.5_DP*(C(i+1)-C(i-1)); endif
    if(axh<=0.0_DP)axh=1.0_DP
  end function

  !-- Godunov solve of ((p-a)/hx)^2+((p-b)/hy)^2+((p-c)/hz)^2 = 1 --

  pure real(DP) function godunov3_rate(a,b,c,hx,hy,hz,F) result(p)
    real(DP),intent(in)::a,b,c,hx,hy,hz,F
    real(DP)::v(3),hh(3),tmp; integer::m,kk
    v=(/a,b,c/); hh=(/hx,hy,hz/)
    do m=1,2; do kk=1,3-m
       if(v(kk)>v(kk+1))then
          tmp=v(kk);v(kk)=v(kk+1);v(kk+1)=tmp
          tmp=hh(kk);hh(kk)=hh(kk+1);hh(kk+1)=tmp
       endif
    end do; end do
    p=v(1)+hh(1)*F
    if(p<=v(2)+1.0d-12)return
    p=two_term_rate(v(1),v(2),hh(1),hh(2),F)
    if(p<=v(3)+1.0d-12)return
    p=three_term_rate(v(1),v(2),v(3),hh(1),hh(2),hh(3),F)
  end function
  pure real(DP) function two_term_rate(a,b,ha,hb,F) result(p)
    real(DP),intent(in)::a,b,ha,hb,F; real(DP)::ia,ib,s,disc
    ia=1.0_DP/(ha*ha); ib=1.0_DP/(hb*hb); s=ia+ib
    disc=(a*ia+b*ib)**2 - s*(a*a*ia+b*b*ib-F*F)
    if(disc<0.0_DP)disc=0.0_DP
    p=( a*ia+b*ib + sqrt(disc) )/s
  end function
  pure real(DP) function three_term_rate(a,b,c,ha,hb,hc,F) result(p)
    real(DP),intent(in)::a,b,c,ha,hb,hc,F; real(DP)::ia,ib,ic,s,q,disc
    ia=1.0_DP/(ha*ha); ib=1.0_DP/(hb*hb); ic=1.0_DP/(hc*hc)
    s=ia+ib+ic; q=a*ia+b*ib+c*ic
    disc=q*q - s*(a*a*ia+b*b*ib+c*c*ic-F*F)
    if(disc<0.0_DP)disc=0.0_DP
    p=(q+sqrt(disc))/s
  end function

end module Depo_field
