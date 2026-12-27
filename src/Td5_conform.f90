!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_conform
  !-- Division of a polyhedron in a cell into tetrahedra so that the triangles on the cell faces
  !   agree with those of the neighbouring cells.
  use Kinds
  implicit none
  private
  public :: CONFORM_DIVIDE, FDB_LOOKUP

  integer, parameter :: MAXV = 16
  integer, parameter :: MAXF = 40
  integer, parameter :: MAXT = 48
  integer, parameter :: RPA(0:5) = (/0,0,0,2,3,1/)
  integer, parameter :: RPB(0:5) = (/1,2,3,3,1,2/)

  include 'Td5_facedb.inc'
  integer, save :: G_DBG = 0

contains

  !-- (type, form) -> index of the table of faces (0 if none).
  integer function FDB_LOOKUP(UTYPE, FORM) result(IDX)
    character(len=*), intent(in) :: UTYPE, FORM
    integer :: k
    character(len=1) :: f
    IDX = 0
    f = '-'
    if (FORM == 'A' .or. FORM == 'B') f = FORM
    do k = 1, NFDB
      if (trim(FDB_UT(k)) == trim(UTYPE)) then
        if (FDB_FM(k) == f) then; IDX = k; return; end if
        if (FDB_FM(k) == '-' .and. IDX == 0) IDX = k
      end if
    end do
    if (IDX == 0) then
      do k = 1, NFDB
        if (trim(FDB_UT(k)) == trim(UTYPE) .and. FDB_FM(k) == 'A') then; IDX = k; return; end if
      end do
    end if
  end function FDB_LOOKUP

  !-- Divides one polyhedron into tetrahedra.
  subroutine CONFORM_DIVIDE(IDX, SMAP, FOUND, X, HAS, TR, GKEY, CEPS, DEGACC, TET, NT, IST, MSG)
    integer,          intent(in)    :: IDX, SMAP(0:15)
    logical,          intent(in)    :: FOUND
    real(DP),         intent(in)    :: X(3,0:15), TR(0:15), CEPS
    logical,          intent(in)    :: HAS(0:15)
    integer,          intent(in)    :: GKEY(3,0:15)
    integer,          intent(inout) :: DEGACC(0:15)
    integer,          intent(out)   :: TET(4,MAXT), NT, IST
    character(len=*), intent(out)   :: MSG

    integer  :: REP(0:15)
    integer  :: POLY(6), NPV, k, m, v, i, j
    integer  :: F(3,MAXF), NF
    integer  :: TRI(3,14), NTRI
    integer  :: VL(MAXV), NV
    logical  :: INV(0:15)
    integer  :: sym, NI, IT(3,8)

    IST = 0; MSG = ' '; NT = 0; NF = 0
    if (IDX < 1) then; IST = 1; MSG = 'conform: no FACE_DB entry'; return; end if

    call MERGE_ZERO(X, HAS, TR, CEPS, REP)

    do k = 1, FDB_NB(IDX)
      NPV = 0
      do m = 1, FDB_BN(IDX,k)
        sym = FDB_BV(IDX,k,m)
        if (FOUND) sym = SMAP(sym)
        sym = REP(sym)
        if (NPV > 0) then
          if (sym == POLY(NPV)) cycle
        end if
        NPV = NPV + 1; POLY(NPV) = sym
      end do
      if (NPV >= 2) then
        if (POLY(NPV) == POLY(1)) NPV = NPV - 1
      end if
      if (NPV < 3) cycle
      call CANON_TRI(NPV, POLY, X, GKEY, TRI, NTRI)
      do m = 1, NTRI
        if (NF >= MAXF) then; IST=1; MSG='conform: MAXF'; return; end if
        NF = NF + 1; F(:,NF) = TRI(:,m)
      end do
    end do
    NI = 0
    do k = 1, FDB_NI(IDX)
      do m = 1, 3
        sym = FDB_IV(IDX,k,m)
        if (FOUND) sym = SMAP(sym)
        TRI(m,1) = REP(sym)
      end do
      if (TRI(1,1)==TRI(2,1) .or. TRI(2,1)==TRI(3,1) .or. TRI(1,1)==TRI(3,1)) cycle
      NI = NI + 1; IT(:,NI) = TRI(:,1)
    end do
    call REFAN_FACETS(NI, IT, X, GKEY, F, NF, IST, MSG)
    if (IST /= 0) return
    if (NF < 4) return

    INV = .false.
    do k = 1, NF
      do m = 1, 3; INV(F(m,k)) = .true.; end do
    end do
    NV = 0
    do v = 0, 15
      if (INV(v)) then; NV = NV + 1; VL(NV) = v; end if
    end do
    if (NV < 4) return

    call DIVIDE_REGION(NV, VL, NF, F, X, GKEY, DEGACC, TET, NT, 0, IST, MSG)
    if (IST /= 0 .and. G_DBG < 3) then
      G_DBG = G_DBG + 1
      write(*,'(A,I0,A,L1)') ' [conform-dbg] IDX=', IDX, ' FOUND=', FOUND
      write(*,'(A,16I3)') '   SMAP=', SMAP
      do v = 0, 15
        if (INV(v)) write(*,'(A,I2,A,3F12.6,A,3I8,A,F10.6,A,I2)') '   v', v, ' X=', X(:,v), ' K=', GKEY(:,v), ' t=', TR(v), ' rep=', REP(v)
      end do
      do k = 1, NF
        write(*,'(A,3I3)') '   F ', F(:,k)
      end do
    end if
  end subroutine CONFORM_DIVIDE

  subroutine MERGE_ZERO(X, HAS, TR, CEPS, REP)
    real(DP), intent(in)  :: X(3,0:15), TR(0:15), CEPS
    logical,  intent(in)  :: HAS(0:15)
    integer,  intent(out) :: REP(0:15)
    integer :: r, qa, qb, pa, pb, s
    do s = 0, 15; REP(s) = s; end do
    do r = 0, 5
      qa = 4 + 2*r; qb = qa + 1; pa = RPA(r); pb = RPB(r)
      if (HAS(qa)) then
        if (TR(qa) <= CEPS) REP(qa) = pa
        if (1.0_DP - TR(qa) <= CEPS) REP(qa) = pb
      end if
      if (HAS(qb)) then
        if (TR(qb) <= CEPS) REP(qb) = pa
        if (1.0_DP - TR(qb) <= CEPS) REP(qb) = pb
      end if
      if (HAS(qa) .and. HAS(qb)) then
        if (abs(TR(qa) - TR(qb)) <= CEPS) REP(qb) = REP(qa)
      end if
    end do
  end subroutine MERGE_ZERO

  recursive subroutine DIVIDE_REGION(NV, VL, NF, F, X, GKEY, DEGACC, TET, NT, DEPTH, IST, MSG)
    integer,          intent(in)    :: NV, VL(MAXV), NF, F(3,MAXF), GKEY(3,0:15), DEPTH
    real(DP),         intent(in)    :: X(3,0:15)
    integer,          intent(inout) :: DEGACC(0:15), TET(4,MAXT), NT
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    logical  :: CONVEX, STAR(MAXV)
    integer  :: apex, i, k, best, deg(MAXV), bestdeg, m
    real(DP) :: CEN(3)
    integer  :: NA, NB, VA(MAXV), VB(MAXV), FA(3,MAXF), FB(3,MAXF), NFA, NFB
    integer  :: CUT(3,14), NCUT
    IST = 0; MSG = ' '

    CEN = 0.0_DP
    do i = 1, NV; CEN = CEN + X(:,VL(i)); end do
    CEN = CEN / real(NV, DP)

    do i = 1, NV
      STAR(i) = IS_STAR(VL(i), NF, F, X, CEN)
    end do
    CONVEX = all(STAR(1:NV))

    if (any(STAR(1:NV))) then
      best = 0; bestdeg = huge(0)
      do i = 1, NV
        if (.not. STAR(i)) cycle
        deg(i) = 0
        do k = 1, NF
          if (F(1,k)==VL(i) .or. F(2,k)==VL(i) .or. F(3,k)==VL(i)) deg(i) = deg(i) + 1
        end do
        deg(i) = DEGACC(VL(i)) + (NF - deg(i))
        if (best == 0) then
          best = i; bestdeg = deg(i)
        else if (deg(i) < bestdeg .or. (deg(i) == bestdeg .and. KEY_LT(GKEY(:,VL(i)), GKEY(:,VL(best))))) then
          best = i; bestdeg = deg(i)
        end if
      end do
      apex = VL(best)
      do k = 1, NF
        if (F(1,k)==apex .or. F(2,k)==apex .or. F(3,k)==apex) cycle
        if (NT >= MAXT) then; IST=1; MSG='conform: MAXT'; return; end if
        NT = NT + 1
        TET(:,NT) = (/ apex, F(1,k), F(2,k), F(3,k) /)
        call ORIENT(TET(:,NT), X)
        do m = 1, 4; DEGACC(TET(m,NT)) = DEGACC(TET(m,NT)) + 1; end do
      end do
      return
    end if

    if (DEPTH >= 2) then; IST = 1; MSG = 'conform: non-convex, no star vertex (depth)'; return; end if
    call SPLIT_CONVEX(NV, VL, NF, F, X, GKEY, NA, VA, NFA, FA, NB, VB, NFB, FB, IST, MSG)
    if (IST /= 0) return
    call DIVIDE_REGION(NA, VA, NFA, FA, X, GKEY, DEGACC, TET, NT, DEPTH+1, IST, MSG); if (IST/=0) return
    call DIVIDE_REGION(NB, VB, NFB, FB, X, GKEY, DEGACC, TET, NT, DEPTH+1, IST, MSG)
  end subroutine DIVIDE_REGION

  logical function IS_STAR(v, NF, F, X, CEN) result(OK)
    integer,  intent(in) :: v, NF, F(3,MAXF)
    real(DP), intent(in) :: X(3,0:15), CEN(3)
    integer  :: k
    real(DP) :: N(3), A(3), s, sc, nl
    OK = .true.
    do k = 1, NF
      if (F(1,k)==v .or. F(2,k)==v .or. F(3,k)==v) cycle
      A = X(:,F(1,k))
      N = CROSS(X(:,F(2,k))-A, X(:,F(3,k))-A)
      nl = sqrt(sum(N*N)); if (nl <= 0.0_DP) cycle
      N = N / nl
      sc = dot_product(N, CEN - A)
      if (sc < 0.0_DP) N = -N
      s = dot_product(N, X(:,v) - A)
      if (s <= 1.0e-12_DP) then; OK = .false.; return; end if
    end do
  end function IS_STAR

  subroutine SPLIT_CONVEX(NV, VL, NF, F, X, GKEY, NA, VA, NFA, FA, NB, VB, NFB, FB, IST, MSG)
    integer,          intent(in)  :: NV, VL(MAXV), NF, F(3,MAXF), GKEY(3,0:15)
    real(DP),         intent(in)  :: X(3,0:15)
    integer,          intent(out) :: NA, VA(MAXV), NFA, FA(3,MAXF), NB, VB(MAXV), NFB, FB(3,MAXF), IST
    character(len=*), intent(out) :: MSG
    integer  :: i, j, k, m, a, b, c, side(MAXV), nz, zl(MAXV), POLY(6), NPV
    real(DP) :: N(3), P0(3), s, nl, CENA(3), CENB(3)
    integer  :: TRI(3,14), NTRI, t
    logical  :: okA, okB, onA, onB
    IST = 1; MSG = 'conform: split failed'
    do i = 1, NV-2
      do j = i+1, NV-1
        do k = j+1, NV
          a = VL(i); b = VL(j); c = VL(k)
          P0 = X(:,a); N = CROSS(X(:,b)-P0, X(:,c)-P0)
          nl = sqrt(sum(N*N)); if (nl < 1.0e-14_DP) cycle
          N = N / nl
          nz = 0
          do m = 1, NV
            s = dot_product(N, X(:,VL(m)) - P0)
            if (abs(s) <= 1.0e-10_DP) then; side(m) = 0; nz = nz + 1; zl(nz) = VL(m)
            else if (s > 0.0_DP) then; side(m) = 1
            else; side(m) = -1; end if
          end do
          if (nz < 3 .or. nz > 6) cycle
          if (count(side(1:NV)==1) == 0 .or. count(side(1:NV)==-1) == 0) cycle
          okA = .true.
          do m = 1, NF
            onA = .false.; onB = .false.
            do t = 1, 3
              s = SIDE_OF(F(t,m), NV, VL, side)
              if (s > 0) onA = .true.
              if (s < 0) onB = .true.
            end do
            if (onA .and. onB) then; okA = .false.; exit; end if
          end do
          if (.not. okA) cycle
          call ORDER_ON_PLANE(nz, zl, X, N, POLY, NPV)
          if (NPV < 3) cycle
          call CANON_TRI(NPV, POLY, X, GKEY, TRI, NTRI)
          NA = 0; NB = 0
          do m = 1, NV
            if (side(m) >= 0) then; NA = NA + 1; VA(NA) = VL(m); end if
            if (side(m) <= 0) then; NB = NB + 1; VB(NB) = VL(m); end if
          end do
          NFA = 0; NFB = 0
          do m = 1, NF
            onA = .false.; onB = .false.
            do t = 1, 3
              s = SIDE_OF(F(t,m), NV, VL, side)
              if (s > 0) onA = .true.
              if (s < 0) onB = .true.
            end do
            if (onA .or. (.not. onB)) then
              if (onA) then; NFA = NFA + 1; FA(:,NFA) = F(:,m); end if
            end if
            if (onB) then; NFB = NFB + 1; FB(:,NFB) = F(:,m); end if
            if (.not. onA .and. .not. onB) then
              continue
            end if
          end do
          do t = 1, NTRI
            if (NFA >= MAXF .or. NFB >= MAXF) exit
            NFA = NFA + 1; FA(:,NFA) = TRI(:,t)
            NFB = NFB + 1; FB(:,NFB) = TRI(:,t)
          end do
          if (NFA < 4 .or. NFB < 4) cycle
          CENA = 0.0_DP; do m = 1, NA; CENA = CENA + X(:,VA(m)); end do; CENA = CENA/real(NA,DP)
          CENB = 0.0_DP; do m = 1, NB; CENB = CENB + X(:,VB(m)); end do; CENB = CENB/real(NB,DP)
          okA = .false.; do m = 1, NA; if (IS_STAR(VA(m), NFA, FA, X, CENA)) okA = .true.; end do
          okB = .false.; do m = 1, NB; if (IS_STAR(VB(m), NFB, FB, X, CENB)) okB = .true.; end do
          if (okA .and. okB) then; IST = 0; MSG = ' '; return; end if
        end do
      end do
    end do
  end subroutine SPLIT_CONVEX

  integer function SIDE_OF(v, NV, VL, side) result(s)
    integer, intent(in) :: v, NV, VL(MAXV), side(MAXV)
    integer :: m
    s = 0
    do m = 1, NV
      if (VL(m) == v) then; s = side(m); return; end if
    end do
  end function SIDE_OF

  subroutine ORDER_ON_PLANE(nz, zl, X, N, POLY, NPV)
    integer,  intent(in)  :: nz, zl(MAXV)
    real(DP), intent(in)  :: X(3,0:15), N(3)
    integer,  intent(out) :: POLY(6), NPV
    real(DP) :: C(3), U(3), V(3), ang(16), tmp
    integer  :: i, j, idx(16), ti
    NPV = min(nz, 6)
    C = 0.0_DP; do i = 1, nz; C = C + X(:,zl(i)); end do; C = C / real(nz,DP)
    U = X(:,zl(1)) - C; U = U - dot_product(U,N)*N
    if (sqrt(sum(U*U)) < 1.0e-14_DP) then; U = (/1.0_DP,0.0_DP,0.0_DP/); U = U - dot_product(U,N)*N; end if
    U = U / sqrt(sum(U*U)); V = CROSS(N, U)
    do i = 1, nz
      ang(i) = atan2(dot_product(X(:,zl(i))-C, V), dot_product(X(:,zl(i))-C, U)); idx(i) = i
    end do
    do i = 1, nz-1
      do j = i+1, nz
        if (ang(idx(j)) < ang(idx(i))) then; ti = idx(i); idx(i) = idx(j); idx(j) = ti; end if
      end do
    end do
    do i = 1, NPV; POLY(i) = zl(idx(i)); end do
  end subroutine ORDER_ON_PLANE

  subroutine CANON_TRI(N, POLY, X, GKEY, TRI, NTRI)
    integer,  intent(in)  :: N, POLY(6), GKEY(3,0:15)
    real(DP), intent(in)  :: X(3,0:15)
    integer,  intent(out) :: TRI(3,14), NTRI
    integer :: i, m, a, b, c, ip, inx
    logical :: onrun(6), colin(6), anyok
    real(DP) :: ar
    NTRI = 0
    if (N < 3) return
    do i = 1, N
      ip = mod(i-2+N, N) + 1; inx = mod(i, N) + 1
      colin(i) = IS_COLLINEAR(X(:,POLY(ip)), X(:,POLY(i)), X(:,POLY(inx)))
    end do
    do i = 1, N
      ip = mod(i-2+N, N) + 1; inx = mod(i, N) + 1
      onrun(i) = colin(i) .or. colin(ip) .or. colin(inx)
    end do
    anyok = .not. all(onrun(1:N))
    m = 0
    do i = 1, N
      if (anyok .and. onrun(i)) cycle
      if (m == 0) then
        m = i
      else if (KEY_LT(GKEY(:,POLY(i)), GKEY(:,POLY(m)))) then
        m = i
      end if
    end do
    do i = 1, N-2
      a = mod(m - 1 + i,     N) + 1
      b = mod(m - 1 + i + 1, N) + 1
      c = POLY(m)
      if (IS_COLLINEAR(X(:,c), X(:,POLY(a)), X(:,POLY(b)))) cycle
      NTRI = NTRI + 1
      TRI(:,NTRI) = (/ c, POLY(a), POLY(b) /)
    end do
  end subroutine CANON_TRI

  logical function IS_COLLINEAR(A, B, C) result(L)
    real(DP), intent(in) :: A(3), B(3), C(3)
    real(DP) :: u(3), v(3), w(3), lu, lv
    u = B - A; v = C - A; w = CROSS(u, v)
    lu = sqrt(sum(u*u)); lv = sqrt(sum(v*v))
    if (lu <= 0.0_DP .or. lv <= 0.0_DP) then; L = .true.; return; end if
    L = (sqrt(sum(w*w)) <= 1.0e-9_DP * lu * lv)
  end function IS_COLLINEAR

  subroutine REFAN_FACETS(NI, IT, X, GKEY, F, NF, IST, MSG)
    integer,          intent(in)    :: NI, IT(3,8), GKEY(3,0:15)
    real(DP),         intent(in)    :: X(3,0:15)
    integer,          intent(inout) :: F(3,MAXF), NF
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    logical :: used(8)
    integer :: i, j, k, m, sh(2), nsh, o1, o2, ra, rb, POLY(6), TRI(3,14), NTRI
    IST = 0; MSG = ' '
    used = .false.
    do i = 1, NI-1
      if (used(i)) cycle
      do j = i+1, NI
        if (used(j)) cycle
        nsh = 0
        do k = 1, 3
          do m = 1, 3
            if (IT(k,i) == IT(m,j)) then
              if (nsh < 2) then; nsh = nsh + 1; sh(nsh) = IT(k,i); else; nsh = 3; end if
            end if
          end do
        end do
        if (nsh /= 2) cycle
        if (sh(1) < 4 .or. sh(2) < 4) cycle
        ra = (sh(1)-4)/2; rb = (sh(2)-4)/2
        if (mod(ra+3,6) /= rb) cycle
        o1 = -1; o2 = -1
        do k = 1, 3
          if (IT(k,i) /= sh(1) .and. IT(k,i) /= sh(2)) o1 = IT(k,i)
          if (IT(k,j) /= sh(1) .and. IT(k,j) /= sh(2)) o2 = IT(k,j)
        end do
        if (o1 < 0 .or. o2 < 0 .or. o1 == o2) cycle
        POLY(1) = sh(1); POLY(2) = o1; POLY(3) = sh(2); POLY(4) = o2
        call CANON_TRI(4, POLY, X, GKEY, TRI, NTRI)
        do k = 1, NTRI
          if (NF >= MAXF) then; IST=1; MSG='conform: MAXF'; return; end if
          NF = NF + 1; F(:,NF) = TRI(:,k)
        end do
        used(i) = .true.; used(j) = .true.
        exit
      end do
    end do
    do i = 1, NI
      if (used(i)) cycle
      if (NF >= MAXF) then; IST=1; MSG='conform: MAXF'; return; end if
      NF = NF + 1; F(:,NF) = IT(:,i)
    end do
  end subroutine REFAN_FACETS

  logical function KEY_LT(a, b) result(LT)
    integer, intent(in) :: a(3), b(3)
    integer :: m
    LT = .false.
    do m = 1, 3
      if (a(m) < b(m)) then; LT = .true.; return; end if
      if (a(m) > b(m)) return
    end do
  end function KEY_LT

  subroutine ORIENT(T, X)
    integer,  intent(inout) :: T(4)
    real(DP), intent(in)    :: X(3,0:15)
    real(DP) :: v
    integer  :: tmp
    v = dot_product(CROSS(X(:,T(2))-X(:,T(1)), X(:,T(3))-X(:,T(1))), X(:,T(4))-X(:,T(1)))
    if (v < 0.0_DP) then; tmp = T(3); T(3) = T(4); T(4) = tmp; end if
  end subroutine ORIENT

  function CROSS(a, b) result(c)
    real(DP), intent(in) :: a(3), b(3)
    real(DP) :: c(3)
    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
  end function CROSS

end module Td5_conform
