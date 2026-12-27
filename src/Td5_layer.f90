!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_layer
  !-- Extraction of the polyhedron of each layer in a cell.
  use Kinds
  use Td5_cell,  only: Celldata
  use Td5_utype, only: CLASSIFY_UTYPE
  implicit none
  private
  public :: Polystate, EXTRACT_POLYHEDRA, MAXPOLY

  integer, parameter :: MAXSEG = 24, MAXPOLY = 16
  real(DP), parameter :: EPS = 1.0d-9
  integer, parameter :: RPA(0:5) = (/0,0,0,2,3,1/)
  integer, parameter :: RPB(0:5) = (/1,2,3,3,1,2/)

  type Polystate
    integer :: NN(0:3)   = 0
    integer :: MID(0:5)  = 0
    logical :: MQHAS(0:11) = .false.
    integer :: MQI(0:11) = 0
    integer :: MQJ(0:11) = 0
  end type Polystate

  type Seg
    integer  :: R, PA, PB, J0, J1
    real(DP) :: T0, T1
    logical  :: TA, TB, FL
  end type Seg

contains

  !-- Extracts the polyhedron of the layer LN in the cell.
  subroutine EXTRACT_POLYHEDRA(CELL, LAYER, POLYS, NP, IST, MSG)
    type(Celldata),   intent(in)  :: CELL
    integer,          intent(in)  :: LAYER
    type(Polystate),  intent(out) :: POLYS(MAXPOLY)
    integer,          intent(out) :: NP, IST
    character(len=*), intent(out) :: MSG
    type(Seg) :: SEGS(MAXSEG)
    integer   :: NSEG, VIDX(MAXSEG), NV, FIDX(MAXSEG), NF
    integer   :: PGSEG(MAXSEG, MAXPOLY), PGN(MAXPOLY), NPG
    integer   :: REM(MAXSEG), NREM, ASG(MAXSEG), NASG
    integer   :: COMP(MAXSEG, MAXSEG), CN(MAXSEG), NCOMP, C, K
    integer   :: VP(MAXSEG), NVP, NNV(0:3), MIDV(0:5)
    character(len=12) :: BUT
    character(len=3)  :: BKEY
    integer :: I
    IST = 0; MSG = ' '; NP = 0; NPG = 0

    call COLLECT_LAYER_SEGS(CELL, LAYER, SEGS, NSEG)
    if (NSEG < 0) then
      IST = 1; write(MSG,'(A,I0,A,I0)') 'extract_polyhedra: MAXSEG exceeded (layer ', LAYER, ', limit ', MAXSEG; MSG = trim(MSG)//')'
      return
    end if
    if (NSEG == 0) return

    NV=0; NF=0
    do I=1,NSEG
      if (SEGS(I)%FL) then
        NF=NF+1; FIDX(NF)=I
      else
        NV=NV+1; VIDX(NV)=I
      end if
    end do

    if (NV > 0) then
      call VERTEX_COMPONENTS(SEGS, VIDX, NV, COMP, CN, NCOMP)
      NREM=0; do I=1,NF; NREM=NREM+1; REM(NREM)=FIDX(I); end do
      do C=1,NCOMP
        NVP=0; do K=1,CN(C); NVP=NVP+1; VP(NVP)=COMP(K,C); end do
        call SEGS_TO_NN_MID(CELL, LAYER, SEGS, VP, NVP, NNV, MIDV)
        BUT = CLASSIFY_UTYPE(NNV, MIDV, CELL%P)
        BKEY = BUT(1:3)
        if (BKEY=='U10' .or. BKEY=='U20') then
          call ABSORB_FLOATING(CELL, LAYER, SEGS, VP, NVP, BKEY, &
                               REM, NREM, ASG, NASG)
          if (NPG >= MAXPOLY) then; call OVER(); return; end if
          NPG=NPG+1; PGN(NPG)=0
          do K=1,NVP; PGN(NPG)=PGN(NPG)+1; PGSEG(PGN(NPG),NPG)=VP(K); end do
          do K=1,NASG; PGN(NPG)=PGN(NPG)+1; PGSEG(PGN(NPG),NPG)=ASG(K); end do
        else
          if (NPG >= MAXPOLY) then; call OVER(); return; end if
          NPG=NPG+1; PGN(NPG)=0
          do K=1,NVP; PGN(NPG)=PGN(NPG)+1; PGSEG(PGN(NPG),NPG)=VP(K); end do
        end if
      end do
      call GROUP_FLOATING(SEGS, REM, NREM, PGSEG, PGN, NPG)
    else
      call GROUP_FLOATING(SEGS, FIDX, NF, PGSEG, PGN, NPG)
    end if
    if (NPG < 0) then; call OVER(); return; end if

    do C=1,NPG
      if (PGN(C)==0) cycle
      NP = NP+1
      call SEGS_TO_NN_MID(CELL, LAYER, SEGS, PGSEG(:,C), PGN(C), &
                          POLYS(NP)%NN, POLYS(NP)%MID)
      call BUILD_MULTI_Q(SEGS, PGSEG(:,C), PGN(C), POLYS(NP))
    end do
  contains
    subroutine OVER()
      IST = 1; NP = 0
      write(MSG,'(A,I0,A,I0)') 'extract_polyhedra: MAXPOLY exceeded (layer ', LAYER, ', limit ', MAXPOLY
      MSG = trim(MSG)//')'
    end subroutine OVER
  end subroutine EXTRACT_POLYHEDRA

  subroutine COLLECT_LAYER_SEGS(CELL, LAYER, SEGS, NSEG)
    type(Celldata), intent(in)  :: CELL
    integer,        intent(in)  :: LAYER
    type(Seg),      intent(out) :: SEGS(MAXSEG)
    integer,        intent(out) :: NSEG
    integer :: R, K
    NSEG = 0
    do R = 0, 5
      do K = 1, CELL%RN(R)
        if (CELL%RLN(R,K) /= LAYER) cycle
        if (NSEG >= MAXSEG) then; NSEG = -1; return; end if
        NSEG = NSEG + 1
        SEGS(NSEG)%R=R; SEGS(NSEG)%PA=RPA(R); SEGS(NSEG)%PB=RPB(R)
        SEGS(NSEG)%T0=CELL%RTA(R,K); SEGS(NSEG)%T1=CELL%RTB(R,K)
        SEGS(NSEG)%TA = (SEGS(NSEG)%T0 < EPS)
        SEGS(NSEG)%TB = (SEGS(NSEG)%T1 > 1.0_DP - EPS)
        SEGS(NSEG)%FL = (.not. SEGS(NSEG)%TA) .and. (.not. SEGS(NSEG)%TB)
        SEGS(NSEG)%J0 = K-1; SEGS(NSEG)%J1 = K
      end do
    end do
  end subroutine COLLECT_LAYER_SEGS

  subroutine VERTEX_COMPONENTS(SEGS, VIDX, NV, COMP, CN, NCOMP)
    type(Seg), intent(in)  :: SEGS(MAXSEG)
    integer,   intent(in)  :: VIDX(MAXSEG), NV
    integer,   intent(out) :: COMP(MAXSEG,MAXSEG), CN(MAXSEG), NCOMP
    integer :: PAR(MAXSEG), I, J, P, ROOTI, ROOTJ, R, CROOT(MAXSEG)
    integer :: NODESEG(0:3, MAXSEG), NODN(0:3)
    do I=1,NV; PAR(I)=I; end do
    NODN=0
    do I=1,NV
      if (SEGS(VIDX(I))%TA) then
        P=SEGS(VIDX(I))%PA
        NODN(P)=NODN(P)+1; NODESEG(P,NODN(P))=I
      end if
      if (SEGS(VIDX(I))%TB) then
        P=SEGS(VIDX(I))%PB
        NODN(P)=NODN(P)+1; NODESEG(P,NODN(P))=I
      end if
    end do
    do P=0,3
      do J=2,NODN(P)
        ROOTI=FINDP(PAR,NODESEG(P,1))
        ROOTJ=FINDP(PAR,NODESEG(P,J))
        PAR(ROOTI)=ROOTJ
      end do
    end do
    NCOMP=0; CN=0
    do I=1,NV
      R=FINDP(PAR,I)
      J=0
      do P=1,NCOMP; if (CROOT(P)==R) then; J=P; exit; end if; end do
      if (J==0) then; NCOMP=NCOMP+1; J=NCOMP; CN(J)=0; CROOT(J)=R; end if
      CN(J)=CN(J)+1; COMP(CN(J),J)=VIDX(I)
    end do
  end subroutine VERTEX_COMPONENTS

  integer function FINDP(PAR, X) result(R)
    integer, intent(inout) :: PAR(MAXSEG)
    integer, intent(in)    :: X
    R = X
    do while (PAR(R) /= R); PAR(R)=PAR(PAR(R)); R=PAR(R); end do
  end function FINDP

  subroutine SEGS_TO_NN_MID(CELL, LAYER, SEGS, IDX, N, NN, MID)
    type(Celldata), intent(in)  :: CELL
    integer,        intent(in)  :: LAYER, IDX(MAXSEG), N
    type(Seg),      intent(in)  :: SEGS(MAXSEG)
    integer,        intent(out) :: NN(0:3), MID(0:5)
    integer :: K, R, S
    logical :: HASF, HASA, HASB
    NN=0; MID=0
    do K=1,N
      S=IDX(K)
      if (SEGS(S)%TA) NN(SEGS(S)%PA)=1
      if (SEGS(S)%TB) NN(SEGS(S)%PB)=1
    end do
    do R=0,5
      HASF=.false.; HASA=.false.; HASB=.false.
      do K=1,N
        S=IDX(K)
        if (SEGS(S)%R/=R) cycle
        if (SEGS(S)%FL) HASF=.true.
        if (SEGS(S)%TA) HASA=.true.
        if (SEGS(S)%TB) HASB=.true.
      end do
      if (HASF) then
        MID(R)=1
      else if (HASA .and. HASB) then
        if (CELL%RN(R)==3 .and. CELL%RLN(R,2)/=LAYER) MID(R)=1
      end if
    end do
  end subroutine SEGS_TO_NN_MID

  subroutine ABSORB_FLOATING(CELL, LAYER, SEGS, VP, NVP, BKEY, &
                             REM, NREM, ASG, NASG)
    type(Celldata),   intent(in)    :: CELL
    integer,          intent(in)    :: LAYER, VP(MAXSEG), NVP
    type(Seg),        intent(in)    :: SEGS(MAXSEG)
    character(len=3), intent(in)    :: BKEY
    integer,          intent(inout) :: REM(MAXSEG), NREM
    integer,          intent(out)   :: ASG(MAXSEG), NASG
    integer :: MAXN, TRIAL(MAXSEG), NT, K, FI, FOUNDPOS, NNV(0:3), MIDV(0:5), M
    character(len=12) :: UT
    if (BKEY=='U10') then; MAXN=3; else; MAXN=1; end if
    NASG=0
    do while (NASG < MAXN)
      FOUNDPOS=0
      do FI=1,NREM
        NT=0
        do K=1,NVP; NT=NT+1; TRIAL(NT)=VP(K); end do
        do K=1,NASG; NT=NT+1; TRIAL(NT)=ASG(K); end do
        NT=NT+1; TRIAL(NT)=REM(FI)
        call SEGS_TO_NN_MID(CELL, LAYER, SEGS, TRIAL, NT, NNV, MIDV)
        UT = CLASSIFY_UTYPE(NNV, MIDV, CELL%P)
        if (trim(UT)/='' .and. (UT(1:2)=='U1' .or. UT(1:2)=='U2') &
            .and. index(UT,'?')==0 .and. trim(UT)/='U2X') then
          FOUNDPOS=FI; exit
        end if
      end do
      if (FOUNDPOS==0) exit
      NASG=NASG+1; ASG(NASG)=REM(FOUNDPOS)
      do M=FOUNDPOS, NREM-1; REM(M)=REM(M+1); end do
      NREM=NREM-1
    end do
  end subroutine ABSORB_FLOATING

  subroutine GROUP_FLOATING(SEGS, FIDX, NF, PGSEG, PGN, NPG)
    type(Seg), intent(in)    :: SEGS(MAXSEG)
    integer,   intent(in)    :: FIDX(MAXSEG), NF
    integer,   intent(inout) :: PGSEG(MAXSEG,MAXPOLY), PGN(MAXPOLY), NPG
    integer :: GRIDGES(6,MAXPOLY), GRN(MAXPOLY), NG0, I, G, FR, K
    logical :: PLACED, USED
    NG0 = NPG
    do I=1,NF
      FR = SEGS(FIDX(I))%R
      PLACED=.false.
      do G=NG0+1,NPG
        USED=.false.; do K=1,GRN(G); if (GRIDGES(K,G)==FR) USED=.true.; end do
        if (.not. USED) then
          PGN(G)=PGN(G)+1; PGSEG(PGN(G),G)=FIDX(I)
          GRN(G)=GRN(G)+1; GRIDGES(GRN(G),G)=FR
          PLACED=.true.; exit
        end if
      end do
      if (.not. PLACED) then
        if (NPG >= MAXPOLY) then; NPG = -1; return; end if
        NPG=NPG+1; PGN(NPG)=1; PGSEG(1,NPG)=FIDX(I)
        GRN(NPG)=1; GRIDGES(1,NPG)=FR
      end if
    end do
  end subroutine GROUP_FLOATING

  subroutine BUILD_MULTI_Q(SEGS, IDX, N, PS)
    type(Seg),       intent(in)    :: SEGS(MAXSEG)
    integer,         intent(in)    :: IDX(MAXSEG), N
    type(Polystate), intent(inout) :: PS
    integer  :: R, K, S, NC, JJ(8), II, MNJ, MXJ
    real(DP) :: TT(8), MNT, MXT
    logical  :: DUP
    do R=0,5
      NC=0
      do K=1,N
        S=IDX(K); if (SEGS(S)%R/=R) cycle
        if (.not. SEGS(S)%TA) call ADDC(TT,JJ,NC, SEGS(S)%T0, SEGS(S)%J0)
        if (.not. SEGS(S)%TB) call ADDC(TT,JJ,NC, SEGS(S)%T1, SEGS(S)%J1)
      end do
      if (NC==0) cycle
      MNT=TT(1); MNJ=JJ(1); MXT=TT(1); MXJ=JJ(1)
      do II=2,NC
        if (TT(II) < MNT .or. (TT(II) == MNT .and. JJ(II) < MNJ)) then
          MNT=TT(II); MNJ=JJ(II)
        end if
        if (TT(II) > MXT .or. (TT(II) == MXT .and. JJ(II) > MXJ)) then
          MXT=TT(II); MXJ=JJ(II)
        end if
      end do
      PS%MQHAS(2*R)=.true.;   PS%MQI(2*R)=R;   PS%MQJ(2*R)=MNJ
      PS%MQHAS(2*R+1)=.true.; PS%MQI(2*R+1)=R; PS%MQJ(2*R+1)=MXJ
    end do
  contains
    subroutine ADDC(TT, JJ, NC, T, J)
      real(DP), intent(inout) :: TT(8)
      integer,  intent(inout) :: JJ(8), NC
      real(DP), intent(in)    :: T
      integer,  intent(in)    :: J
      integer::m
      DUP=.false.
      do m=1,NC; if (abs(TT(m)-T)<1d-12 .and. JJ(m)==J) DUP=.true.; end do
      if (.not.DUP) then; NC=NC+1; TT(NC)=T; JJ(NC)=J; end if
    end subroutine
  end subroutine BUILD_MULTI_Q

end module Td5_layer
