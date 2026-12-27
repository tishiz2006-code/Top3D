!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_mask
  !-- Mask file: [Title] and one or more [Polygon] blocks (vertex x y).
  !   Test whether a point is inside the union of the polygons (the boundary is inside).
  use Kinds
  use Inp_common, only: PARSE_LINE, BLK_NAME, MAXTOK, LTOK, LWR, RDF
  implicit none
  private
  public :: Maskin, Maskpoly, LOAD_MASK, IS_INSIDE, MASK_EDGE_CUT

  integer, parameter :: MAXLN_  = 20000
  integer, parameter :: MAXPOLY = 256
  integer, parameter :: MAXVTX  = 4096
  integer, parameter :: LLINE   = 512
  real(DP), parameter :: LEPS_DEF = 1.0d-8

  type Maskpoly
    real(DP), allocatable :: VX(:), VY(:)
  end type Maskpoly

  type Maskin
    character(len=:), allocatable :: TITLE
    type(Maskpoly),   allocatable :: POLY(:)
  end type Maskin

contains

  !-- Reads a mask file.
  subroutine LOAD_MASK(PATH, MASK, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Maskin),     intent(out) :: MASK
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG

    character(len=LLINE), allocatable :: TXT(:)
    character(len=LTOK)  :: TOK(MAXTOK), NM
    real(DP)             :: VX(MAXVTX, MAXPOLY), VY(MAXVTX, MAXPOLY)
    integer              :: NVTX(MAXPOLY), HDRLN(MAXPOLY)
    integer              :: NLIN, IU, IOS, I, NTOK, CUR, NPOLY, K
    logical              :: EX, SEENT, OK
    real(DP)             :: X, Y
    character(len=LLINE) :: S

    IST = 0; MSG = ' '; NPOLY = 0; CUR = 0; SEENT = .false.
    MASK%TITLE = ''

    inquire(file=PATH, exist=EX)
    if (.not. EX) then; IST=1; MSG='mask not found: '//trim(PATH); return; end if

    allocate(TXT(MAXLN_))
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=2; MSG='cannot open: '//trim(PATH); return; end if
    NLIN = 0
    do
      read(IU,'(A)',iostat=IOS) TXT(min(NLIN+1,MAXLN_))
      if (IOS /= 0) exit
      NLIN = NLIN + 1
      if (NLIN >= MAXLN_) exit
    end do
    close(IU)

    do I = 1, NLIN
      call BLK_NAME(TXT(I), NM, OK)
      if (OK) then
        select case (trim(NM))
        case ('Title')
          if (SEENT) then; IST=3; MSG='duplicate [Title]'; return; end if
          CUR = 1; SEENT = .true.
        case ('Polygon')
          NPOLY = NPOLY + 1
          if (NPOLY > MAXPOLY) then; IST=4; MSG='too many polygons'; return; end if
          NVTX(NPOLY) = 0; HDRLN(NPOLY) = I; CUR = 2
        case default
          IST = 5; MSG = 'unknown mask block ['//trim(NM)//']'; return
        end select
        cycle
      end if

      if (CUR == 0) then
        call PARSE_LINE(TXT(I), NTOK, TOK)
        if (NTOK > 0) then; IST=6; MSG='content before first [Block] header'; return; end if
        cycle
      else if (CUR == 1) then
        call PARSE_LINE(TXT(I), NTOK, TOK)
        if (NTOK == 0) cycle
        if (len_trim(MASK%TITLE) == 0) then
          S = TXT(I)
          K = index(S, '*'); if (K > 0) S = S(:K-1)
          MASK%TITLE = trim(adjustl(S))
        end if
      else   ! Polygon body
        call PARSE_LINE(TXT(I), NTOK, TOK)
        if (NTOK == 0) cycle
        if (LWR(trim(TOK(1))) /= 'vertex') then
          IST = 7; MSG = "expected 'vertex <x> <y>'"; return
        end if
        if (NTOK /= 3) then; IST=8; MSG="'vertex' expects 2 values (x y)"; return; end if
        if (.not. RDF(TOK(2), X) .or. .not. RDF(TOK(3), Y)) then
          IST = 9; MSG = 'vertex coordinates must be numbers'; return
        end if
        NVTX(NPOLY) = NVTX(NPOLY) + 1
        if (NVTX(NPOLY) > MAXVTX) then; IST=10; MSG='too many vertices'; return; end if
        VX(NVTX(NPOLY), NPOLY) = X
        VY(NVTX(NPOLY), NPOLY) = Y
      end if
    end do

    do K = 1, NPOLY
      if (NVTX(K) < 3) then; IST=11; MSG='[Polygon] needs >= 3 vertices'; return; end if
      call VALID_SIMPLE(VX(1:NVTX(K),K), VY(1:NVTX(K),K), NVTX(K), IST, MSG)
      if (IST /= 0) return
    end do

    allocate(MASK%POLY(NPOLY))
    do K = 1, NPOLY
      allocate(MASK%POLY(K)%VX(NVTX(K)), MASK%POLY(K)%VY(NVTX(K)))
      MASK%POLY(K)%VX = VX(1:NVTX(K), K)
      MASK%POLY(K)%VY = VY(1:NVTX(K), K)
    end do
  end subroutine LOAD_MASK

  !-- True if (X, Y) is inside one of the polygons (the boundary is inside).
  logical function IS_INSIDE(X, Y, MASK, EPS)
    real(DP),     intent(in) :: X, Y
    type(Maskin), intent(in) :: MASK
    real(DP), intent(in), optional :: EPS
    real(DP) :: E
    integer  :: K
    E = LEPS_DEF
    if (present(EPS)) E = EPS
    IS_INSIDE = .false.
    if (.not. allocated(MASK%POLY)) return
    do K = 1, size(MASK%POLY)
      if (PIP(X, Y, MASK%POLY(K)%VX, MASK%POLY(K)%VY, size(MASK%POLY(K)%VX), E)) then
        IS_INSIDE = .true.; return
      end if
    end do
  end function IS_INSIDE

  !-- First crossing of the segment (XS,YS)-(XE,YE) with the outline of the mask.
  real(DP) function MASK_EDGE_CUT(XS, YS, XE, YE, MASK) result(TC)
    real(DP),     intent(in) :: XS, YS, XE, YE
    type(Maskin), intent(in) :: MASK
    integer  :: K, I, J, N
    real(DP) :: dx, dy, ex, ey, cx, cy, den, t, s, best
    best = 2.0_DP
    dx = XE - XS; dy = YE - YS
    if (allocated(MASK%POLY)) then
      do K = 1, size(MASK%POLY)
        N = size(MASK%POLY(K)%VX)
        J = N
        do I = 1, N
          ex = MASK%POLY(K)%VX(I) - MASK%POLY(K)%VX(J)      ! polygon edge J->I
          ey = MASK%POLY(K)%VY(I) - MASK%POLY(K)%VY(J)
          den = dx*ey - dy*ex
          if (abs(den) > 1.0e-30_DP) then
            cx = MASK%POLY(K)%VX(J) - XS
            cy = MASK%POLY(K)%VY(J) - YS
            t = (cx*ey - cy*ex) / den
            s = (cx*dy - cy*dx) / den
            if (t > 0.0_DP .and. t <= 1.0_DP .and. s >= 0.0_DP .and. s <= 1.0_DP) then
              if (t < best) best = t
            end if
          end if
          J = I
        end do
      end do
    end if
    if (best <= 1.0_DP) then; TC = best; else; TC = -1.0_DP; end if
  end function MASK_EDGE_CUT

  logical function PIP(X, Y, PX, PY, N, EPS)
    real(DP), intent(in) :: X, Y, PX(:), PY(:), EPS
    integer,  intent(in) :: N
    integer  :: I, J
    logical  :: INS
    J = N
    do I = 1, N
      if (PT_ON_SEG(X, Y, PX(J), PY(J), PX(I), PY(I), EPS)) then
        PIP = .true.; return
      end if
      J = I
    end do
    INS = .false.
    J = N
    do I = 1, N
      if ((PY(I) > Y) .neqv. (PY(J) > Y)) then
        if (X < (PX(J)-PX(I)) * (Y-PY(I)) / (PY(J)-PY(I)) + PX(I)) INS = .not. INS
      end if
      J = I
    end do
    PIP = INS
  end function PIP

  logical function PT_ON_SEG(PX, PY, AX, AY, BX, BY, EPS)
    real(DP), intent(in) :: PX, PY, AX, AY, BX, BY, EPS
    real(DP) :: DX, DY, DEN, T, CX, CY, EX, EY
    DX = BX - AX; DY = BY - AY
    DEN = DX*DX + DY*DY
    if (DEN <= 0.0_DP) then
      EX = PX - AX; EY = PY - AY
      PT_ON_SEG = (EX*EX + EY*EY) <= EPS*EPS
      return
    end if
    T = ((PX-AX)*DX + (PY-AY)*DY) / DEN
    if (T < 0.0_DP) T = 0.0_DP
    if (T > 1.0_DP) T = 1.0_DP
    CX = AX + T*DX; CY = AY + T*DY
    EX = PX - CX; EY = PY - CY
    PT_ON_SEG = (EX*EX + EY*EY) <= EPS*EPS
  end function PT_ON_SEG

  subroutine VALID_SIMPLE(PX, PY, N, IST, MSG)
    real(DP), intent(in)  :: PX(:), PY(:)
    integer,  intent(in)  :: N
    integer,  intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: I, J, I1, J1
    IST = 0; MSG = ' '
    do I = 1, N
      I1 = mod(I, N) + 1
      do J = I+1, N
        J1 = mod(J, N) + 1
        if (J - I == 1) cycle
        if (I == 1 .and. J == N) cycle
        if (SEG_CROSS(PX(I),PY(I), PX(I1),PY(I1), PX(J),PY(J), PX(J1),PY(J1))) then
          IST = 12; MSG = '[Polygon] is not a simple polygon (self-intersect)'; return
        end if
      end do
    end do
  end subroutine VALID_SIMPLE

  logical function SEG_CROSS(X1,Y1, X2,Y2, X3,Y3, X4,Y4)
    real(DP), intent(in) :: X1,Y1,X2,Y2,X3,Y3,X4,Y4
    real(DP) :: D1X,D1Y,D2X,D2Y,DEN,RX,RY,T,U
    D1X = X2-X1; D1Y = Y2-Y1
    D2X = X4-X3; D2Y = Y4-Y3
    DEN = CRS(D1X,D1Y,D2X,D2Y)
    SEG_CROSS = .false.
    if (DEN == 0.0_DP) return
    RX = X3-X1; RY = Y3-Y1
    T = CRS(RX,RY,D2X,D2Y) / DEN
    U = CRS(RX,RY,D1X,D1Y) / DEN
    SEG_CROSS = (T > 0.0_DP .and. T < 1.0_DP .and. U > 0.0_DP .and. U < 1.0_DP)
  end function SEG_CROSS

  real(DP) function CRS(AX, AY, BX, BY)
    real(DP), intent(in) :: AX, AY, BX, BY
    CRS = AX*BY - AY*BX
  end function CRS

end module Inp_mask
