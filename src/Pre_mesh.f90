!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Pre_mesh
  !-- Expands the three axes of [Mesh] into node coordinates (equal or graded spacing).
  use Kinds
  use Pre_types, only: Procin, Meshgeo, Meshax, Meshseg
  implicit none
  private
  public :: EXPAND_MESH, EXPAND_AXIS, SOLVE_RATIO

contains

  !-- Expands the three axes into node coordinates.
  subroutine EXPAND_MESH(PIN, MGEO, IST, MSG)
    type(Procin),  intent(in)  :: PIN
    type(Meshgeo), intent(out) :: MGEO
    integer,       intent(out) :: IST
    character(len=*), intent(out) :: MSG
    IST = 0; MSG = ' '
    call EXPAND_AXIS(PIN%AXX, MGEO%X, MGEO%NX, IST, MSG); if (IST/=0) return
    call EXPAND_AXIS(PIN%AXY, MGEO%Y, MGEO%NY, IST, MSG); if (IST/=0) return
    call EXPAND_AXIS(PIN%AXZ, MGEO%Z, MGEO%NZ, IST, MSG); if (IST/=0) return
  end subroutine EXPAND_MESH

  subroutine EXPAND_AXIS(AX, X, NCELL, IST, MSG)
    type(Meshax),          intent(in)  :: AX
    real(DP), allocatable, intent(out) :: X(:)
    integer,               intent(out) :: NCELL
    integer,               intent(out) :: IST
    character(len=*),      intent(out) :: MSG
    integer  :: NSEG, NBP, I, J, IP, K, N, M, HALF
    real(DP) :: TLO, THI, L, STEP, DX, LASTDX, ADX, XM

    IST = 0; MSG = ' '
    NSEG = size(AX%MSG)
    NBP  = size(AX%BRK)
    if (NBP /= NSEG + 1) then
      IST = 1; MSG = 'axis '//AX%NAME//': breakpoints/segments inconsistent'; return
    end if

    NCELL = 0
    do I = 1, NSEG
      if (AX%MSG(I)%HASDX .and. AX%MSG(I)%N < 0) then
        K = -AX%MSG(I)%N
        if (mod(K,2) == 1) K = K + 1
        NCELL = NCELL + K
      else
        NCELL = NCELL + AX%MSG(I)%N
      end if
    end do
    allocate(X(NCELL + 2))

    IP = 1
    X(1) = AX%BRK(1)
    do I = 1, NSEG
      TLO = AX%BRK(I)
      THI = AX%BRK(I+1)
      L   = THI - TLO
      N   = AX%MSG(I)%N
      if (L <= 0.0_DP) then
        IST = 2; MSG = 'axis '//AX%NAME//': non-positive segment length'; return
      end if

      if (.not. AX%MSG(I)%HASDX) then
        STEP = L / real(N, DP)
        do J = 1, N-1
          IP = IP + 1
          X(IP) = TLO + STEP * real(J, DP)
        end do
      else
        DX  = AX%MSG(I)%DX
        ADX = abs(DX)
        if (N < 0) then
          M = -N
          if (mod(M,2) == 1) M = M + 1
          if (ADX*real(M,DP) > L .or. ISCLOSE(ADX*real(M,DP), L, 1.0d-12)) then
            STEP = L / real(M, DP)
            do J = 1, M-1
              IP = IP + 1; X(IP) = TLO + STEP * real(J, DP)
            end do
          else
            HALF = M / 2
            XM = TLO + L * 0.5_DP
            call EMIT_GEOM(X, IP, TLO, L*0.5_DP, HALF, ADX, .true.,  IST, MSG)
            if (IST /= 0) return
            IP = IP + 1; X(IP) = XM
            call EMIT_GEOM(X, IP, XM,  L*0.5_DP, HALF, ADX, .false., IST, MSG)
            if (IST /= 0) return
          end if
        else
          if (ADX*real(N,DP) > L .or. ISCLOSE(ADX*real(N,DP), L, 1.0d-12)) then
            STEP = L / real(N, DP)
            do J = 1, N-1
              IP = IP + 1; X(IP) = TLO + STEP * real(J, DP)
            end do
          else
            call EMIT_GEOM(X, IP, TLO, L, N, ADX, (DX > 0.0_DP), IST, MSG)
            if (IST /= 0) return
          end if
        end if
      end if

      IP = IP + 1
      X(IP) = THI
    end do

    do K = 2, IP
      if (.not. (X(K) > X(K-1))) then
        IST = 3; MSG = 'axis '//AX%NAME//': nodes not strictly increasing'; return
      end if
    end do

    LASTDX = X(IP) - X(IP-1)
    X(IP+1) = X(IP) + LASTDX
  end subroutine EXPAND_AXIS

  subroutine EMIT_GEOM(X, IP, TLO, L, N, DX, FROMLEFT, IST, MSG)
    real(DP), intent(inout) :: X(:)
    integer,  intent(inout) :: IP
    real(DP), intent(in)    :: TLO, L, DX
    integer,  intent(in)    :: N
    logical,  intent(in)    :: FROMLEFT
    integer,  intent(out)   :: IST
    character(len=*), intent(out) :: MSG
    real(DP) :: R, RK, POS, S, W(N), TMP
    integer  :: K

    IST = 0; MSG = ' '
    if (N == 1) return

    call SOLVE_RATIO(N, DX, L, R, IST, MSG)
    if (IST /= 0) return

    RK = 1.0_DP
    do K = 1, N
      W(K) = DX * RK
      RK   = RK * R
    end do
    if (.not. FROMLEFT) then
      do K = 1, N/2
        TMP = W(K); W(K) = W(N-K+1); W(N-K+1) = TMP
      end do
    end if

    S = sum(W)
    if (abs(S - L) > 1.0d-9 * abs(L) + 1.0d-12) then
      IST = 10; MSG = 'geometric widths do not sum to L'; return
    end if

    POS = TLO
    do K = 1, N-1
      POS = POS + W(K)
      IP = IP + 1
      X(IP) = POS
    end do
  end subroutine EMIT_GEOM

  subroutine SOLVE_RATIO(N, DX, L, R, IST, MSG)
    integer,  intent(in)  :: N
    real(DP), intent(in)  :: DX, L
    real(DP), intent(out) :: R
    integer,  intent(out) :: IST
    character(len=*), intent(out) :: MSG

    IST = 0; MSG = ' '; R = 1.0_DP
    if (N < 2)        then; IST=20; MSG='geometric ratio requires n >= 2'; return; end if
    if (DX <= 0.0_DP) then; IST=21; MSG='geometric ratio requires dx > 0'; return; end if
    if (L  <= 0.0_DP) then; IST=22; MSG='geometric ratio requires L > 0'; return; end if
    if (DX >= L)      then; IST=23; MSG='geometric ratio: dx must be < L'; return; end if

    if (ISCLOSE(DX*real(N,DP), L, 1.0d-12)) then
      R = 1.0_DP; return
    end if
    if (DX*real(N,DP) > L) then
      IST = 24; MSG = 'geometric ratio: smallest cell exceeds L/n'; return
    end if

    call SOLVE_GROW(N, DX, L, R, IST, MSG)
  end subroutine SOLVE_RATIO

  subroutine SOLVE_GROW(N, DX, L, R, IST, MSG)
    integer,  intent(in)  :: N
    real(DP), intent(in)  :: DX, L
    real(DP), intent(out) :: R
    integer,  intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer,  parameter :: MAXIT = 200
    real(DP), parameter :: TOLR = 1.0d-15
    real(DP) :: RLO, RHI, RN, FF, DF, TOLF, RNEW
    integer  :: IT

    IST = 0; MSG = ' '
    RLO = 1.0_DP + 1.0d-12
    RHI = 2.0_DP
    do while (FUNF(RHI, N, DX, L) <= 0.0_DP)
      RHI = RHI * 2.0_DP
      if (RHI > 1.0d12) then
        IST = 30; MSG = 'geometric ratio: failed to bracket'; return
      end if
    end do

    TOLF = 1.0d-15 * abs(L)
    R = 0.5_DP * (RLO + RHI)
    do IT = 1, MAXIT
      FF = FUNF(R, N, DX, L)
      if (abs(FF) <= TOLF) return
      if (FF < 0.0_DP) then
        RLO = R
      else
        RHI = R
      end if
      DF = FUNDF(R, N, DX)
      if (DF > 0.0_DP) then
        RN = R - FF / DF
        if (RLO < RN .and. RN < RHI) then
          RNEW = RN
        else
          RNEW = 0.5_DP * (RLO + RHI)
        end if
      else
        RNEW = 0.5_DP * (RLO + RHI)
      end if
      if (abs(RNEW - R) <= TOLR * max(1.0_DP, abs(R))) then
        R = RNEW; return
      end if
      R = RNEW
    end do
    IST = 31; MSG = 'geometric ratio: did not converge'
  end subroutine SOLVE_GROW

  real(DP) function FUNF(R, N, DX, L)
    real(DP), intent(in) :: R, DX, L
    integer,  intent(in) :: N
    FUNF = DX * (R**N - 1.0_DP) / (R - 1.0_DP) - L
  end function FUNF

  real(DP) function FUNDF(R, N, DX)
    real(DP), intent(in) :: R, DX
    integer,  intent(in) :: N
    real(DP) :: RN, RNM1, NUM, DEN
    RN   = R**N
    RNM1 = R**(N-1)
    NUM  = real(N,DP) * RNM1 * (R - 1.0_DP) - (RN - 1.0_DP)
    DEN  = (R - 1.0_DP)**2
    FUNDF = DX * NUM / DEN
  end function FUNDF

  logical function ISCLOSE(A, B, RT)
    real(DP), intent(in) :: A, B, RT
    ISCLOSE = (abs(A - B) <= RT * max(abs(A), abs(B)))
  end function ISCLOSE

end module Pre_mesh
