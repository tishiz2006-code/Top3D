!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td6_core
  !-- TD6: division of the polyhedra of the layers in one cell into tetrahedra that conform across
  !   the cell faces.  The faces of a polyhedron are taken from the table of Td6_partdb and are
  !   triangulated by a fixed rule; a region that the polyhedra do not cover is divided separately.
  !   A cell that cannot be divided is reported (TD6_END_REPORT).
  use Kinds
  use Pre_topo,   only: RIDGE_NODES
  use Td5_cell,   only: Celldata
  use Td5_layer,  only: Polystate
  use Td6_partdb
  implicit none
  private
  public :: TD6_CELL, TD6_END_REPORT, TD6_MAXT

  integer,  parameter :: MAXV = 48
  integer,  parameter :: MAXN = 96
  integer,  parameter :: MAXTR = 96
  integer,  parameter :: TD6_MAXT = 512
  integer,  parameter :: MAXD = 64
  real(DP), parameter :: FLAT_REL = 1.0d-9
  real(DP), parameter :: VOL_REL  = 1.0d-7
  integer,  parameter :: BUDGET = 400000

  integer  :: NV
  real(DP) :: VX(3, MAXV)
  integer  :: VKEY(3, MAXV)
  integer  :: VFM(MAXV)
  logical  :: CE(MAXV, MAXV)
  real(DP) :: CELLVOL
  integer  :: RVN(0:5), RVL(5, 0:5)

  integer  :: SNV, SV(MAXV), SNT, STK(4, MAXD), SNODES
  integer  :: SONT, SOT(3, MAXTR)
  real(DP) :: SVOL

  integer, save :: FCNT(0:MAXV*MAXV*MAXV-1) = 0, FOWN(0:MAXV*MAXV*MAXV-1) = 0
  integer :: NTOUCH, TOUCH(4*TD6_MAXT)

  integer, save, public :: G6_CELLS = 0, G6_TETS = 0, G6_FAIL = 0, G6_FILL_CELLS = 0, G6_FILL_TETS = 0, &
                           G6_FILL_VAC = 0, G6_FILL_UNRES = 0, G6_VOL_GAP = 0, G6_VOL_OVL = 0, &
                           G6_FACE_BAD = 0, G6_G3 = 0, G6_NOENT = 0, G6_ZEROPOLY = 0, G6_FILL_FAIL = 0, G6_DEGEN = 0
  integer, save :: G6_LASTFILL = 0
  logical, save :: G6_BIG = .false.
  real(DP), save :: G6_FILL_VOL = 0.0_DP, G6_GAPV = 0.0_DP, G6_OVLV = 0.0_DP
  integer, save :: G6_DBG = 0
  integer, save, public :: G6_STEP3 = 0, G6_STEP4 = 0, G6_STEINER = 0
  integer, parameter :: MAXCB = 64
  integer, save :: G6_T_NL = 0, G6_T_U02S = 0, G6_T_U02SV = 0, G6_T_U02V = 0, G6_T_F30 = 0, G6_T_F50 = 0, G6_T_U02FAIL = 0
  integer, save :: G6_NCB = 0, G6_CBN(MAXCB) = 0, G6_CBF(MAXCB) = 0
  character(len=160), save :: G6_CB(MAXCB) = ' '
  logical, save :: G6_HASVAC = .false.
  real(DP), save :: G6_FV0 = 0.0_DP
  integer, parameter :: MAXFREC = 50, FRLEN = 200
  integer, save :: G6_NFREC = 0, G6_VACCELLS = 0
  logical, save, public :: G6_EPI(0:1023) = .false.
  integer,  save, public :: G6_MODE = 0
  integer,  save, public :: G6_PKIND = 0
  real(DP), save, public :: G6_PRATE(0:1023) = 0.0_DP
  integer,  save, public :: G6_REC_IN = 0, G6_REC_OUT = 0
  integer,  save, public :: G6_R_NEW = 0, G6_R_KEEP = 0, G6_R_REDO = 0, G6_R_CAV = 0, G6_R_TIE = 0
  integer,  save, public :: G6_R_NOREC = 0, G6_R_MULTI = 0, G6_R_RES = 0
  integer,  save, public :: G6_R_OPEN = 0, G6_R_CLOSEDV = 0, G6_R_CLOSED = 0, G6_DEPOLN = 0
  public :: TD6_PUSH, TD6_POP, TD6_RESET
  integer, save, public :: G6_VACUNK = 0, G6_FILL_VCELLS = 0, G6_FILL_CAV = 0, G6_FILL_VFAIL = 0
  logical, save :: G6_RELAX = .false., G6_CLS = .false.
  integer, save :: UFN = 0, UFL(8) = 0
  logical, save :: UFVAC = .false., G6_UFTRY = .false.
  integer, save, public :: G6_UF_NEW = 0, G6_UF_KEEP = 0, G6_UF_OUT = 0, G6_UF_FAIL = 0
  logical, save, public :: G6_NBR_IN = .false., G6_NBR_FORCE = .false., G6_NBR_OUT = .false., G6_NBR_CAND = .false.
  integer, save, public :: G6_NB_NEW = 0, G6_NB_KEEP = 0
  integer, save :: G6_ID4(4) = 0
  character(len=FRLEN), save :: G6_FREC(12, MAXFREC) = ' '
  integer, parameter, public :: MAXFLIP = 8
  logical, save, public :: G6_FLIP_REQ = .false.
  logical, save, public :: G6_FLIP_TRY = .false.
  logical, save, public :: G6_FLIP_BAD = .false.
  logical, save, public :: G6_FLIP_OFF = .false.
  integer, save, public :: G6_FLIP_N = 0, G6_FLIP_C(2, MAXFLIP) = 0, G6_FLIP_D(2) = 0
  integer, save, public :: G6_FLIP_OK(0:1) = 0, G6_FLIP_NG(0:1) = 0, G6_FLIP_USED = 0
  integer, save, public :: G6_WHY = 0
  logical :: PFAIL
  logical,  save, public :: G6_ADD_REQ = .false.
  logical,  save, public :: G6_ADD_TRY = .false.
  logical,  save, public :: G6_ADD_OFF = .false.
  logical,  save, public :: G6_ADD_BAD = .false.
  integer,  save, public :: G6_ADD_R = 0, G6_ADD_INS = 0, G6_ADD_LN = 0, G6_ADD_LA = 0
  real(DP), save, public :: G6_ADD_T = 0.0_DP, G6_ADD_OV = 0.0_DP
  integer,  save, public :: G6_ADD_CHK(0:1) = 0, G6_ADD_OVL(0:1) = 0, G6_ADD_OK(0:1) = 0, G6_ADD_NG(0:1) = 0
  logical,  save, public :: G6_KEEPVAC = .false.
  logical,  save, public :: G6_FIELD_ON = .false.
  integer,  save :: G6_NLH(0:9, 0:1) = 0
  real(DP), parameter :: OVL_REL = 1.0d-10
  public :: TD6_ADD_CELL
  integer, save :: G6_NFU = 0, G6_FUC(32) = 0
  character(len=12), save :: G6_FUT(32) = ' '
  integer, save :: SVI(40) = 0, SV_CBN(MAXCB) = 0, SV_CBF(MAXCB) = 0, SV_FUC(32) = 0
  real(DP), save :: SVR(3) = 0.0_DP
  character(len=160), save :: SV_CB(MAXCB) = ' '
  character(len=12), save :: SV_FUT(32) = ' '
  character(len=FRLEN), save :: SV_FREC(12, MAXFREC) = ' '
  integer, save :: S2I(40) = 0, S2_CBN(MAXCB) = 0, S2_CBF(MAXCB) = 0, S2_FUC(32) = 0, S2_NFREC = 0, S2_NCB = 0, S2_NFU = 0, &
                   S2_VACCELLS = 0, S2_ADD(0:1, 4) = 0
  real(DP), save :: S2R(3) = 0.0_DP
  character(len=160), save :: S2_CB(MAXCB) = ' ', X2_CB(MAXCB) = ' '
  character(len=12), save :: S2_FUT(32) = ' ', X2_FUT(32) = ' '
  character(len=FRLEN), save :: S2_FREC(12, MAXFREC) = ' ', X2_FREC(12, MAXFREC) = ' '
  public :: TD6_SAVE2, TD6_REST2
  logical, save, public :: G6_STRIP_TRY = .false.
  logical, save, public :: G6_STRIP_BAD = .false.
  integer, save, public :: G6_STRIP_OK(0:1) = 0, G6_STRIP_NG(0:1) = 0
  integer, save :: S3I(40) = 0, S3_CBN(MAXCB) = 0, S3_CBF(MAXCB) = 0, S3_FUC(32) = 0, S3_NFREC = 0, S3_NCB = 0, S3_NFU = 0, &
                   S3_VACCELLS = 0, S3_ADD(0:1, 4) = 0
  real(DP), save :: S3R(3) = 0.0_DP
  character(len=160), save :: S3_CB(MAXCB) = ' ', X3_CB(MAXCB) = ' '
  character(len=12), save :: S3_FUT(32) = ' ', X3_FUT(32) = ' '
  character(len=FRLEN), save :: S3_FREC(12, MAXFREC) = ' ', X3_FREC(12, MAXFREC) = ' '
  public :: TD6_SAVE3, TD6_REST3, TD6_STRIP_CELL
  integer, parameter, public :: MAXSQ = 4096
  logical,  save, public :: G6_SQ_ON = .false.
  integer,  save, public :: G6_SQ_N = 0, G6_SQ_ID(5, MAXSQ) = 0, G6_SQ_LN(MAXSQ) = 0
  real(DP), save, public :: G6_SQ_T(2, MAXSQ) = 0.0_DP
  public :: TD6_SQ_CELL

contains

  !-- TD6 division of one cell.
  subroutine TD6_CELL(CELL, NP, PS, PLN, PUT, SMAP, FOUND, CEPS, NT, TV, TL, NVO, VXO, VKO, OK, IJKN)
    integer, intent(in), optional  :: IJKN(4)
    integer :: ID4(4)
    type(Celldata),    intent(in)  :: CELL
    integer,           intent(in)  :: NP, PLN(NP), SMAP(0:15, NP)
    type(Polystate),   intent(in)  :: PS(NP)
    character(len=12), intent(in)  :: PUT(NP)
    logical,           intent(in)  :: FOUND(NP)
    real(DP),          intent(in)  :: CEPS
    integer,           intent(out) :: NT, TV(4, TD6_MAXT), TL(TD6_MAXT), NVO, VKO(3, MAXV)
    real(DP),          intent(out) :: VXO(3, MAXV)
    logical,           intent(out) :: OK
    G6_FV0 = G6_FILL_VOL; G6_HASVAC = .false.; G6_REC_OUT = 0
    ID4 = 0; if (present(IJKN)) ID4 = IJKN
    G6_ID4 = ID4
    call TD6_CELL_CORE(CELL, NP, PS, PLN, PUT, SMAP, FOUND, CEPS, NT, TV, TL, NVO, VXO, VKO, OK)
    if (G6_ADD_REQ) return
    if (G6_FLIP_REQ .or. (G6_FLIP_TRY .and. G6_FLIP_BAD)) return
    if (.not. OK) call REC_FAIL(CELL, NP, PLN, PUT, CEPS, ID4)
  end subroutine TD6_CELL

  subroutine REC_FAIL(CELL, NP, PLN, PUT, CEPS, ID4)
    integer,           intent(in) :: ID4(4)
    type(Celldata),    intent(in) :: CELL
    integer,           intent(in) :: NP, PLN(NP)
    character(len=12), intent(in) :: PUT(NP)
    real(DP),          intent(in) :: CEPS
    character(len=5), parameter :: RL(0:5) = (/ 'P0-P1','P0-P2','P0-P3','P2-P3','P3-P1','P1-P2' /)
    character(len=FRLEN) :: L
    character(len=120) :: W
    integer :: i, r, k, q
    logical :: FIRST
    if (G6_NFREC >= MAXFREC) return
    G6_NFREC = G6_NFREC + 1
    select case (G6_WHY)
    case (2);  W = 'type not in PART_DB'
    case (3);  W = 'a polyhedron cannot be divided into tetrahedra'
    case (4, 6); W = 'the outline of the uncovered region is not closed'
    case (5);  W = 'the part of the uncovered region on a cell face has 7 or more vertices'
    case (7);  W = 'the uncovered region cannot be divided into tetrahedra'
    case (9);  W = 'polyhedra overlap (no point to add a degenerate Seg, or not divided after adding)'
    case default; W = 'the number of vertices or faces exceeds the limit'
    end select
    if (ID4(4) > 0) then
      write(L,'(A,I0,A,3(1X,I0),2A)') ' [td7-fail] cell ', ID4(4), '  i,j,k=', ID4(1:3), '  reason: ', trim(W)
    else
      write(L,'(A,4(1X,I0),2A)') ' [td7-fail] nodes', CELL%NID, '  reason: ', trim(W)
    end if
    q = len_trim(L)
    L(q+1:) = '  types:'; q = len_trim(L)
    do i = 1, NP
      if (q > FRLEN - 24) exit
      if (PLN(i) < 1) then
        L(q+1:) = ' vac:' // trim(PUT(i))
      else
        write(W,'(A,I0,A)') ' L', PLN(i), ':'; L(q+1:) = trim(W) // trim(PUT(i))
      end if
      q = len_trim(L)
    end do
    G6_FREC(1, G6_NFREC) = L
    if (ID4(4) > 0) then
      write(L,'(A,I0,A,3(1X,I0))') 'cell ', ID4(4), '  i,j,k=', ID4(1:3)
    else
      write(L,'(A,4(I0,:,"-"))') 'cell ', CELL%NID
    end if
    G6_FREC(2, G6_NFREC) = L
    do i = 0, 3
      write(L,'(A,I1,A,3F10.3)') '* P', i, '= (', CELL%P(:,i); G6_FREC(3+i, G6_NFREC) = L
    end do
    do r = 0, 5
      L = '* ' // RL(r) // ': `'; q = len_trim(L); FIRST = .true.
      do k = 1, CELL%RN(r)
        if (q > FRLEN - 40) exit
        if (.not. FIRST) then; L(q+1:q+3) = ' | '; q = q + 3; end if
        FIRST = .false.
        if (CELL%RTB(r,k) - CELL%RTA(r,k) <= CEPS) then
          if (CELL%RLN(r,k) < 1) then
            write(W,'(A,F4.2)') 'vac(0)@', CELL%RTA(r,k)
          else
            write(W,'(A,I0,A,F4.2)') 'L', CELL%RLN(r,k), '(0)@', CELL%RTA(r,k)
          end if
        else if (CELL%RLN(r,k) < 1) then
          write(W,'(A,F4.2,A,F4.2,A)') '[', CELL%RTA(r,k), ',', CELL%RTB(r,k), ']vac'
        else
          write(W,'(A,F4.2,A,F4.2,A,I0)') '[', CELL%RTA(r,k), ',', CELL%RTB(r,k), ']L', CELL%RLN(r,k)
        end if
        L(q+1:) = trim(W); q = len_trim(L)
      end do
      L(q+1:q+1) = '`'
      G6_FREC(7+r, G6_NFREC) = L
    end do
  end subroutine REC_FAIL

  subroutine TD6_CELL_CORE(CELL, NP, PS, PLN, PUT, SMAP, FOUND, CEPS, NT, TV, TL, NVO, VXO, VKO, OK)
    type(Celldata),    intent(in)  :: CELL
    integer,           intent(in)  :: NP, PLN(NP), SMAP(0:15, NP)
    type(Polystate),   intent(in)  :: PS(NP)
    character(len=12), intent(in)  :: PUT(NP)
    logical,           intent(in)  :: FOUND(NP)
    real(DP),          intent(in)  :: CEPS
    integer,           intent(out) :: NT, TV(4, TD6_MAXT), TL(TD6_MAXT), NVO, VKO(3, MAXV)
    real(DP),          intent(out) :: VXO(3, MAXV)
    logical,           intent(out) :: OK
    integer  :: VID(0:5, 0:4), r, k, a, b, p, e, i, j, n, s, q, act, m, t, kk
    integer  :: CID(0:4), c0, c1, rep, jn
    real(DP) :: TB(0:4), tmin, tmax, tt, E1(3), E2(3), E3(3), VSUM
    integer  :: NPF(NP), PFN(MAXF6, NP), PFV(6, MAXF6, NP), PE(NP), PSV(0:15, NP), NT3, T3(4, MAXD)
    logical  :: PFI(MAXF6, NP), HASVAC, ISI, VACOK
    integer  :: SEQ(6), NTRI, TRI(3, MAXTR), NTR1, TR1(3, 4), u, w
    logical  :: SOK, OK3
    integer  :: SV7(7), AST, SVF(8)

    OK = .false.; NT = 0; NVO = 0; G6_WHY = 1; PFAIL = .false.
    SV7 = (/ G6_CELLS, G6_DEGEN, G6_STEP3, G6_STEP4, G6_ZEROPOLY, G6_G3, G6_STEINER /)
    G6_CELLS = G6_CELLS + 1
    E1 = CELL%P(:,1) - CELL%P(:,0); E2 = CELL%P(:,2) - CELL%P(:,0); E3 = CELL%P(:,3) - CELL%P(:,0)
    CELLVOL = abs(DOT3(CROSS3(E1, E2), E3)) / 6.0_DP

    NV = 4
    do i = 1, 4
      VX(:,i) = CELL%P(:,i-1); VKEY(:,i) = (/ CELL%NID(i-1), CELL%NID(i-1), 0 /)
      VFM(i) = 15 - ishft(1, i-1)
    end do
    HASVAC = .false.; VACOK = .true.; G6_RELAX = .false.; G6_CLS = .false.
    do r = 0, 5
      call RIDGE_NODES(r, a, b)
      n = CELL%RN(r)
      if (n < 1 .or. n > 4) then; G6_FAIL = G6_FAIL + 1; return; end if
      do k = 1, n; if (CELL%RLN(r,k) < 1) HASVAC = .true.; end do
      TB(0) = CELL%RTA(r,1)
      do k = 1, n; TB(k) = CELL%RTB(r,k); end do
      CID(0) = 0
      do k = 1, n
        if (TB(k) - TB(k-1) <= CEPS) then; CID(k) = CID(k-1); else; CID(k) = CID(k-1) + 1; end if
      end do
      c0 = 0
      do while (c0 <= n)
        c1 = c0
        do while (c1 < n)
          if (CID(c1+1) /= CID(c0)) exit
          c1 = c1 + 1
        end do
        tmin = TB(c0); tmax = TB(c1)
        if (tmin <= CEPS) then
          VID(r, c0:c1) = a + 1
        else if (1.0_DP - tmax <= CEPS) then
          VID(r, c0:c1) = b + 1
        else
          if (CELL%NID(a) < CELL%NID(b)) then
            rep = c0; jn = c0
          else
            rep = c1; jn = n - c1
          end if
          if (NV >= MAXV) then; G6_FAIL = G6_FAIL + 1; return; end if
          NV = NV + 1
          tt = TB(rep)
          VX(:,NV) = (1.0_DP - tt)*CELL%P(:,a) + tt*CELL%P(:,b)
          VKEY(:,NV) = (/ min(CELL%NID(a), CELL%NID(b)), max(CELL%NID(a), CELL%NID(b)), jn /)
          VFM(NV) = 15 - ishft(1, a) - ishft(1, b)
          VID(r, c0:c1) = NV
        end if
        c0 = c1 + 1
      end do
    end do

    do r = 0, 5
      RVN(r) = 0
      do k = 0, CELL%RN(r)
        if (RVN(r) > 0) then
          if (RVL(RVN(r), r) == VID(r, k)) cycle
        end if
        RVN(r) = RVN(r) + 1; RVL(RVN(r), r) = VID(r, k)
      end do
    end do

    UFN = 0; UFVAC = .false.
    do r = 0, 5
      do k = 1, CELL%RN(r)
        if (VID(r, k-1) == VID(r, k)) cycle
        if (CELL%RLN(r,k) < 1) then; UFVAC = .true.; cycle; end if
        if (any(PLN(1:NP) == CELL%RLN(r,k))) cycle
        if (any(UFL(1:UFN) == CELL%RLN(r,k))) cycle
        if (UFN < 8) then; UFN = UFN + 1; UFL(UFN) = CELL%RLN(r,k); end if
      end do
    end do

    CE(1:NV, 1:NV) = .false.
    do p = 1, NP
      NPF(p) = 0
      e = 0
      do i = 1, NENT6
        if (trim(ENT6_NAME(i)) == trim(PUT(p))) then; e = i; exit; end if
      end do
      if (e == 0 .and. PLN(p) < 1) then; PE(p) = 0; VACOK = .false.; cycle; end if
      if (e == 0) then
        G6_WHY = 2; G6_NOENT = G6_NOENT + 1; call COUNT_UT(PUT(p)); G6_FAIL = G6_FAIL + 1; return
      end if
      PE(p) = e
      do s = 0, 15
        if (FOUND(p)) then; act = SMAP(s, p); else; act = s; end if
        if (act < 4) then
          PSV(s, p) = act + 1
        else
          q = act - 4
          call RIDGE_NODES(q/2, a, b); PSV(s, p) = a + 1
          if (PS(p)%MQHAS(q)) then
            r = PS(p)%MQI(q); kk = PS(p)%MQJ(q)
            if (kk >= 0 .and. kk <= CELL%RN(r)) PSV(s, p) = VID(r, kk)
          end if
        end if
      end do
      do i = 1, ENT6_NF(e)
        n = 0
        do j = 1, ENT6_F(2, i, e)
          m = PSV(ENT6_F(2+j, i, e), p)
          if (n > 0) then
            if (SEQ(n) == m) cycle
          end if
          n = n + 1; SEQ(n) = m
        end do
        if (n > 1) then
          if (SEQ(1) == SEQ(n)) n = n - 1
        end if
        if (NDISTINCT(n, SEQ) < 3) cycle
        NPF(p) = NPF(p) + 1
        PFN(NPF(p), p) = n; PFV(1:n, NPF(p), p) = SEQ(1:n); PFI(NPF(p), p) = (ENT6_F(1, i, e) == 4)
        do j = 1, n
          u = SEQ(j); w = SEQ(mod(j, n) + 1)
          CE(u, w) = .true.; CE(w, u) = .true.
        end do
      end do
    end do

    do p = 1, NP
      NTRI = 0
      do i = 1, NPF(p)
        n = PFN(i, p); SEQ(1:n) = PFV(1:n, i, p); ISI = PFI(i, p)
        call TRI_POLY(n, SEQ, ISI, NTR1, TR1)
        if (NTRI + NTR1 > MAXTR) then
          if (PLN(p) < 1) then; VACOK = .false.; exit; end if
          G6_FAIL = G6_FAIL + 1; return
        end if
        TRI(:, NTRI+1:NTRI+NTR1) = TR1(:, 1:NTR1); NTRI = NTRI + NTR1
      end do
      i = 1
      do while (i < NTRI)
        m = 0
        do j = i + 1, NTRI
          if (KEY_ENC(TRI(1,i), TRI(2,i), TRI(3,i)) == KEY_ENC(TRI(1,j), TRI(2,j), TRI(3,j))) then; m = j; exit; end if
        end do
        if (m > 0) then
          TRI(:, m) = TRI(:, NTRI); NTRI = NTRI - 1
          TRI(:, i) = TRI(:, NTRI); NTRI = NTRI - 1
          G6_DEGEN = G6_DEGEN + 1
        else
          i = i + 1
        end if
      end do
      if (PLN(p) < 1 .and. (.not. VACOK .or. PE(p) == 0)) cycle
      if (NTRI < 4) then; G6_ZEROPOLY = G6_ZEROPOLY + 1; cycle; end if
      if (ENT6_NB(PE(p)) > 0) then
        call BASIC_SPLIT(PE(p), PSV(:, p), NTRI, TRI, NT3, T3, OK3)
        if (OK3) then
          G6_STEP3 = G6_STEP3 + 1
          if (NT + NT3 > TD6_MAXT) then; G6_FAIL = G6_FAIL + 1; return; end if
          do t = 1, NT3
            NT = NT + 1; TV(:, NT) = T3(:, t); TL(NT) = PLN(p)
          end do
          cycle
        end if
        G6_STEP4 = G6_STEP4 + 1
      end if
      call SOLVE(NTRI, TRI, SOK)
      if (.not. SOK) call STEINER(SOK)
      if (.not. SOK .and. PLN(p) < 1) then; VACOK = .false.; cycle; end if
      if (.not. SOK) then
        G6_FAIL = G6_FAIL + 1; call COUNT_UT(PUT(p))
        G6_WHY = 3
        return
      end if
      if (SNT == 0) then; G6_ZEROPOLY = G6_ZEROPOLY + 1; cycle; end if
      if (NT + SNT > TD6_MAXT) then; G6_FAIL = G6_FAIL + 1; return; end if
      do t = 1, SNT
        NT = NT + 1; TV(:, NT) = STK(:, t); TL(NT) = PLN(p)
      end do
    end do

    if (PFAIL) return
    call OVL_RULE(CELL, NT, TV, TL, VID, AST)
    if (AST == 1 .and. .not. (G6_ADD_OFF .or. G6_ADD_TRY)) then
      G6_CELLS = SV7(1); G6_DEGEN = SV7(2); G6_STEP3 = SV7(3); G6_STEP4 = SV7(4)
      G6_ZEROPOLY = SV7(5); G6_G3 = SV7(6); G6_STEINER = SV7(7)
      AST = min(max(G6_MODE, 0), 1); G6_ADD_CHK(AST) = G6_ADD_CHK(AST) - 1
      G6_ADD_REQ = .true.; NT = 0; return
    else if (AST /= 0) then
      G6_WHY = 9; G6_FAIL = G6_FAIL + 1; NT = 0; return
    end if
    G6_WHY = 8
    G6_HASVAC = HASVAC
    if (HASVAC) G6_VACCELLS = G6_VACCELLS + 1
    if (HASVAC .and. .not. VACOK) then
      G6_VACUNK = G6_VACUNK + 1; G6_RELAX = .true.
      m = 0
      do t = 1, NT
        if (TL(t) >= 1) then; m = m + 1; TV(:, m) = TV(:, t); TL(m) = TL(t); end if
      end do
      NT = m
    else
      SVF = (/ G6_R_RES, G6_R_KEEP, G6_R_REDO, G6_R_NEW, G6_UF_KEEP, G6_UF_OUT, G6_UF_NEW, G6_FILL_FAIL /)
      call FILL_RESIDUAL(HASVAC, NT, TV, TL, SOK)
      if (.not. SOK .and. G6_UFTRY .and. (G6_FLIP_REQ .or. G6_FLIP_TRY)) then
        G6_CELLS = SV7(1); G6_DEGEN = SV7(2); G6_STEP3 = SV7(3); G6_STEP4 = SV7(4)
        G6_ZEROPOLY = SV7(5); G6_G3 = SV7(6); G6_STEINER = SV7(7)
        AST = min(max(G6_MODE, 0), 1); G6_ADD_CHK(AST) = G6_ADD_CHK(AST) - 1
        if (HASVAC) G6_VACCELLS = G6_VACCELLS - 1
        G6_R_RES = SVF(1); G6_R_KEEP = SVF(2); G6_R_REDO = SVF(3); G6_R_NEW = SVF(4)
        G6_UF_KEEP = SVF(5); G6_UF_OUT = SVF(6); G6_UF_NEW = SVF(7); G6_FILL_FAIL = SVF(8)
        G6_REC_OUT = 0
        if (G6_FLIP_TRY) G6_FLIP_BAD = .true.
        NT = 0; return
      end if
      if (.not. SOK .and. G6_UFTRY) then
        G6_UF_FAIL = G6_UF_FAIL + 1; G6_RELAX = .true.; G6_REC_OUT = 0; G6_WHY = 8; SOK = .true.
      end if
      if (.not. SOK) then
        G6_FAIL = G6_FAIL + 1; if (HASVAC) G6_FILL_VFAIL = G6_FILL_VFAIL + 1; return
      end if
    end if

    if (.not. (G6_FIELD_ON .and. G6_KEEPVAC)) then
    m = 0
    do t = 1, NT
      if (TL(t) >= 1) then; m = m + 1; TV(:, m) = TV(:, t); TL(m) = TL(t); end if
    end do
    NT = m
    end if
    G6_TETS = G6_TETS + count(TL(1:NT) > 0)
    NVO = NV; VXO(:, 1:NV) = VX(:, 1:NV); VKO(:, 1:NV) = VKEY(:, 1:NV)
    OK = .true.; G6_WHY = 0
  end subroutine TD6_CELL_CORE

  subroutine OVL_RULE(CELL, NT, TV, TL, VID, AST)
    type(Celldata), intent(in)  :: CELL
    integer,        intent(in)  :: NT, TV(4, TD6_MAXT), TL(TD6_MAXT), VID(0:5, 0:4)
    integer,        intent(out) :: AST
    integer  :: t, u, i, j, k, r, n, m, md, LA, LB, NL, LL(16), NF, FK(3, 4*TD6_MAXT), FC(4*TD6_MAXT), f(3), tmp, vc, nin, vout, c0, c1, ins
    real(DP) :: VS, OV, PA(3,4), PB(3,4)
    logical  :: INB(MAXV), FND
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/ 3, 4 /))
    AST = 0
    md = min(max(G6_MODE, 0), 1)
    VS = 0.0_DP
    do t = 1, NT; VS = VS + abs(VOL6(TV(1,t), TV(2,t), TV(3,t), TV(4,t))) / 6.0_DP; end do
    if (abs(VS - CELLVOL) <= VOL_REL*CELLVOL) return
    G6_ADD_CHK(md) = G6_ADD_CHK(md) + 1
    NL = 0
    do t = 1, NT
      if (TL(t) < 1) cycle
      if (.not. any(LL(1:NL) == TL(t))) then
        if (NL >= 16) return
        NL = NL + 1; LL(NL) = TL(t)
      end if
    end do
    do i = 1, NL - 1
      do j = i + 1, NL
        if (LL(j) < LL(i)) then; tmp = LL(i); LL(i) = LL(j); LL(j) = tmp; end if
      end do
    end do
    FND = .false.
    outer: do i = 1, NL - 1
      do j = i + 1, NL
        LA = LL(i); LB = LL(j); OV = 0.0_DP
        do t = 1, NT
          if (TL(t) /= LA) cycle
          do k = 1, 4; PA(:,k) = VX(:, TV(k,t)); end do
          do u = 1, NT
            if (TL(u) /= LB) cycle
            do k = 1, 4; PB(:,k) = VX(:, TV(k,u)); end do
            OV = OV + TET_OVL(PA, PB)
          end do
        end do
        if (OV > OVL_REL*CELLVOL) then; FND = .true.; exit outer; end if
      end do
    end do outer
    if (.not. FND) return
    G6_ADD_OVL(md) = G6_ADD_OVL(md) + 1
    G6_ADD_LA = LA; G6_ADD_LN = LB; G6_ADD_OV = OV / CELLVOL
    AST = 2
    INB(1:NV) = .false.
    do t = 1, NT
      if (TL(t) == LB) INB(TV(:,t)) = .true.
    end do
    NF = 0
    do t = 1, NT
      if (TL(t) /= LA) cycle
      do k = 1, 4
        f = (/ TV(FI(1,k),t), TV(FI(2,k),t), TV(FI(3,k),t) /)
        if (f(1) > f(2)) then; tmp = f(1); f(1) = f(2); f(2) = tmp; end if
        if (f(2) > f(3)) then; tmp = f(2); f(2) = f(3); f(3) = tmp; end if
        if (f(1) > f(2)) then; tmp = f(1); f(1) = f(2); f(2) = tmp; end if
        m = 0
        do u = 1, NF
          if (all(FK(:,u) == f)) then; m = u; exit; end if
        end do
        if (m > 0) then
          FC(m) = FC(m) + 1
        else
          NF = NF + 1; FK(:,NF) = f; FC(NF) = 1
        end if
      end do
    end do
    vc = 0
    do u = 1, NF
      if (FC(u) /= 1) cycle
      if (iand(iand(VFM(FK(1,u)), VFM(FK(2,u))), VFM(FK(3,u))) /= 0) cycle
      nin = 0; vout = 0
      do k = 1, 3
        if (INB(FK(k,u))) then; nin = nin + 1; else; vout = FK(k,u); end if
      end do
      if (nin /= 2 .or. vout <= 4) cycle
      if (vc == 0) then
        vc = vout
      else if (vc /= vout) then
        return
      end if
    end do
    if (vc == 0) return
    r = -1
    do i = 0, 5
      n = CELL%RN(i)
      do k = 1, n - 1
        if (VID(i, k) == vc) then; r = i; exit; end if
      end do
      if (r >= 0) exit
    end do
    if (r < 0) return
    n = CELL%RN(r)
    if (n >= 4) return
    c0 = 0; c1 = 0
    do k = 1, n - 1
      if (VID(r, k) == vc) then
        if (c0 == 0) c0 = k
        c1 = k
      end if
    end do
    ins = c0 + 1
    do k = c0 + 1, c1
      if (CELL%RLN(r, k) < LB) ins = k + 1
    end do
    if (CELL%RLN(r, ins-1) == LB) return
    if (ins <= n) then
      if (CELL%RLN(r, ins) == LB) return
    end if
    G6_ADD_R = r; G6_ADD_INS = ins; G6_ADD_T = CELL%RTB(r, c0)
    AST = 1
  end subroutine OVL_RULE

  !-- Makes a copy of the cell with the degenerate Segs added by the rule for overlapping polyhedra.
  subroutine TD6_ADD_CELL(CELL, CELL2, OK)
    type(Celldata), intent(in)  :: CELL
    type(Celldata), intent(out) :: CELL2
    logical,        intent(out) :: OK
    integer :: r, n, m, ins
    CELL2 = CELL; OK = .false.
    r = G6_ADD_R; ins = G6_ADD_INS
    if (r < 0 .or. r > 5) return
    n = CELL%RN(r)
    if (n >= 4 .or. ins < 2 .or. ins > n) return
    do m = n, ins, -1
      CELL2%RTA(r, m+1) = CELL%RTA(r, m); CELL2%RTB(r, m+1) = CELL%RTB(r, m); CELL2%RLN(r, m+1) = CELL%RLN(r, m)
    end do
    CELL2%RTA(r, ins) = G6_ADD_T; CELL2%RTB(r, ins) = G6_ADD_T; CELL2%RLN(r, ins) = G6_ADD_LN
    CELL2%RN(r) = n + 1
    OK = .true.
  end subroutine TD6_ADD_CELL

  real(DP) function TET_OVL(PA, PB) result(V)
    real(DP), intent(in) :: PA(3,4), PB(3,4)
    integer, parameter :: MX = 128
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/ 3, 4 /)), OP(4) = (/ 4, 3, 2, 1 /)
    real(DP) :: L1(3,4,MX), L2(3,4,MX), NRM(3), D0, D(4), Q(3,6), SC, E1(3), E2(3), E3(3), X(3,4)
    integer  :: N1, N2, k, t, i, nin, IN(4), OUT(4), no, a, b
    V = 0.0_DP
    do i = 1, 3
      if (minval(PA(i,:)) >= maxval(PB(i,:)) .or. minval(PB(i,:)) >= maxval(PA(i,:))) return
    end do
    N1 = 1; L1(:,:,1) = PA
    do k = 1, 4
      E1 = PB(:,FI(2,k)) - PB(:,FI(1,k)); E2 = PB(:,FI(3,k)) - PB(:,FI(1,k))
      NRM = CROSS3(E1, E2); SC = sqrt(DOT3(NRM, NRM))
      if (SC <= 0.0_DP) return
      NRM = NRM / SC
      D0 = DOT3(NRM, PB(:,OP(k)) - PB(:,FI(1,k)))
      if (D0 < 0.0_DP) then; NRM = -NRM; D0 = -D0; end if
      if (D0 <= 0.0_DP) return
      N2 = 0
      do t = 1, N1
        X = L1(:,:,t); nin = 0; no = 0
        do i = 1, 4
          D(i) = DOT3(NRM, X(:,i) - PB(:,FI(1,k)))
          if (D(i) >= 0.0_DP) then; nin = nin + 1; IN(nin) = i; else; no = no + 1; OUT(no) = i; end if
        end do
        if (nin == 0) cycle
        if (N2 + 3 > MX) return
        if (nin == 4) then
          N2 = N2 + 1; L2(:,:,N2) = X
        else if (nin == 1) then
          a = IN(1)
          N2 = N2 + 1; L2(:,1,N2) = X(:,a)
          do i = 1, 3
            b = OUT(i); L2(:,1+i,N2) = X(:,a) + (D(a)/(D(a) - D(b)))*(X(:,b) - X(:,a))
          end do
        else if (nin == 3) then
          b = OUT(1)
          do i = 1, 3
            a = IN(i); Q(:,i) = X(:,a); Q(:,3+i) = X(:,a) + (D(a)/(D(a) - D(b)))*(X(:,b) - X(:,a))
          end do
          N2 = N2 + 1; L2(:,1,N2) = Q(:,1); L2(:,2,N2) = Q(:,2); L2(:,3,N2) = Q(:,3); L2(:,4,N2) = Q(:,4)
          N2 = N2 + 1; L2(:,1,N2) = Q(:,2); L2(:,2,N2) = Q(:,3); L2(:,3,N2) = Q(:,4); L2(:,4,N2) = Q(:,5)
          N2 = N2 + 1; L2(:,1,N2) = Q(:,3); L2(:,2,N2) = Q(:,4); L2(:,3,N2) = Q(:,5); L2(:,4,N2) = Q(:,6)
        else
          do i = 1, 2
            a = IN(i); Q(:,3*i-2) = X(:,a)
            Q(:,3*i-1) = X(:,a) + (D(a)/(D(a) - D(OUT(1))))*(X(:,OUT(1)) - X(:,a))
            Q(:,3*i)   = X(:,a) + (D(a)/(D(a) - D(OUT(2))))*(X(:,OUT(2)) - X(:,a))
          end do
          N2 = N2 + 1; L2(:,1,N2) = Q(:,1); L2(:,2,N2) = Q(:,2); L2(:,3,N2) = Q(:,3); L2(:,4,N2) = Q(:,4)
          N2 = N2 + 1; L2(:,1,N2) = Q(:,2); L2(:,2,N2) = Q(:,3); L2(:,3,N2) = Q(:,4); L2(:,4,N2) = Q(:,5)
          N2 = N2 + 1; L2(:,1,N2) = Q(:,3); L2(:,2,N2) = Q(:,4); L2(:,3,N2) = Q(:,5); L2(:,4,N2) = Q(:,6)
        end if
      end do
      N1 = N2; L1(:,:,1:N1) = L2(:,:,1:N2)
      if (N1 == 0) return
    end do
    do t = 1, N1
      E1 = L1(:,2,t) - L1(:,1,t); E2 = L1(:,3,t) - L1(:,1,t); E3 = L1(:,4,t) - L1(:,1,t)
      V = V + abs(DOT3(CROSS3(E1, E2), E3)) / 6.0_DP
    end do
  end function TET_OVL

  subroutine FILL_RESIDUAL(HASVAC, NT, TV, TL, OK)
    logical, intent(in)    :: HASVAC
    integer, intent(inout) :: NT, TV(4, TD6_MAXT), TL(TD6_MAXT)
    logical, intent(out)   :: OK
    integer :: i, k, a, b, c, NO, OT(3, MAXTR), LMAX, x, y, z, t, NADD, f, m, r, n, NPE, SEQ(6), NTR1, TR1(3, 4)
    integer :: EC(MAXV, MAXV)
    logical :: PE(MAXV, MAXV), SOK, TOUCHV
    real(DP) :: VR, ARL(16), R1
    integer :: NADJ, ADJ(16), LSEL, CMP(MAXV), NCMP
    logical :: CHG
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/3,4/))
    real(DP) :: V
    integer :: OWN(MAXTR), NO0
    OK = .true.
    call FACE_COUNT(NT, TV, TL)
    NO = 0; LMAX = -1; TOUCHV = .false.; NADJ = 0
    do i = 1, NTOUCH
      k = TOUCH(i)
      if (FCNT(k) == 1 .and. .not. KEY_ONFACE(k)) then
        if (NO >= MAXTR - 8) then; call FACE_CLEAR(); OK = .false.; return; end if
        NO = NO + 1
        call KEY_DEC(k, OT(1,NO), OT(2,NO), OT(3,NO))
        OWN(NO) = FOWN(k)
        if (FOWN(k) >= 1) then
          LMAX = max(LMAX, FOWN(k))
          m = 0
          do n = 1, NADJ; if (ADJ(n) == FOWN(k)) m = n; end do
          if (m == 0 .and. NADJ < 16) then; NADJ = NADJ + 1; ADJ(NADJ) = FOWN(k); ARL(NADJ) = 0.0_DP; m = NADJ; end if
          if (m > 0) ARL(m) = ARL(m) + AREA2(OT(1,NO), OT(2,NO), OT(3,NO))
        end if
        if (FOWN(k) == 0) TOUCHV = .true.
      end if
    end do
    call FACE_CLEAR()
    if (NO == 0) return
    G6_R_RES = G6_R_RES + 1
    LSEL = 0
    if (G6_REC_IN > 0) then
      do n = 1, NADJ; if (ADJ(n) == G6_REC_IN) LSEL = G6_REC_IN; end do
    end if
    if (LSEL > 0) then
      if (G6_MODE == 1) G6_R_KEEP = G6_R_KEEP + 1
    else if (G6_MODE == 1) then
      if (G6_REC_IN > 0) G6_R_REDO = G6_R_REDO + 1
      if (G6_PKIND == 1 .and. G6_DEPOLN >= 1) then
        do n = 1, NADJ; if (ADJ(n) == G6_DEPOLN) LSEL = G6_DEPOLN; end do
        if (LSEL > 0) G6_R_NEW = G6_R_NEW + 1
      end if
    end if
    G6_UFTRY = .false.
    if (LSEL < 1 .and. UFN > 0) then
      if (G6_REC_IN > 0) then
        if (any(UFL(1:UFN) == G6_REC_IN)) then
          LSEL = G6_REC_IN; G6_UFTRY = .true.
          if (G6_MODE == 1) then
            G6_UF_KEEP = G6_UF_KEEP + 1; G6_R_KEEP = G6_R_KEEP + 1; G6_R_REDO = G6_R_REDO - 1
          else
            G6_UF_OUT = G6_UF_OUT + 1
          end if
        end if
      end if
      if (LSEL < 1 .and. G6_MODE == 1 .and. G6_PKIND == 1 .and. G6_DEPOLN >= 1 .and. .not. UFVAC) then
        if (any(UFL(1:UFN) == G6_DEPOLN)) then
          LSEL = G6_DEPOLN; G6_UFTRY = .true.; G6_UF_NEW = G6_UF_NEW + 1; G6_R_NEW = G6_R_NEW + 1
        end if
      end if
    end if
    G6_NBR_OUT = .false.
    if (LSEL < 1 .and. G6_NBR_IN .and. G6_REC_IN > 0) then
      LSEL = G6_REC_IN; G6_NBR_OUT = .true.
      if (G6_MODE == 1) then; G6_NB_KEEP = G6_NB_KEEP + 1; G6_R_KEEP = G6_R_KEEP + 1; G6_R_REDO = G6_R_REDO - 1; end if
    end if
    if (LSEL < 1 .and. G6_NBR_FORCE .and. G6_MODE == 1 .and. G6_DEPOLN >= 1) then
      LSEL = G6_DEPOLN; G6_NBR_OUT = .true.; G6_NB_NEW = G6_NB_NEW + 1; G6_R_NEW = G6_R_NEW + 1
    end if
    if (LSEL < 1 .and. G6_MODE == 1 .and. G6_PKIND == 1 .and. G6_DEPOLN >= 1) G6_NBR_CAND = .true.
    G6_REC_OUT = max(LSEL, 0)
    if (LSEL < 1) then
      G6_FILL_CAV = G6_FILL_CAV + 1; G6_RELAX = .true.
      if (TOUCHV) then
        G6_R_OPEN = G6_R_OPEN + 1
      else if (HASVAC) then
        G6_R_CLOSEDV = G6_R_CLOSEDV + 1
      else
        G6_R_CLOSED = G6_R_CLOSED + 1
      end if
      return
    end if

    NADD = 0
    do f = 0, 3
      EC(1:NV, 1:NV) = 0
      do t = 1, NT
        do m = 1, 4
          a = TV(FI(1,m), t); b = TV(FI(2,m), t); c = TV(FI(3,m), t)
          if (.not. (btest(VFM(a), f) .and. btest(VFM(b), f) .and. btest(VFM(c), f))) cycle
          EC(a,b) = EC(a,b) + 1; EC(b,a) = EC(b,a) + 1
          EC(b,c) = EC(b,c) + 1; EC(c,b) = EC(c,b) + 1
          EC(a,c) = EC(a,c) + 1; EC(c,a) = EC(c,a) + 1
        end do
      end do
      PE(1:NV, 1:NV) = .false.; NPE = 0
      do a = 1, NV
        do b = a + 1, NV
          if (EC(a,b) /= 1) cycle
          if (ONRIDGE(a, b)) cycle
          PE(a,b) = .true.; PE(b,a) = .true.; NPE = NPE + 1
        end do
      end do
      do r = 0, 5
        call RIDGE_NODES(r, a, b)
        if (a == f .or. b == f) cycle
        do k = 1, RVN(r) - 1
          x = RVL(k, r); y = RVL(k+1, r)
          if (EC(x,y) == 0) then; PE(x,y) = .true.; PE(y,x) = .true.; NPE = NPE + 1; end if
        end do
      end do
      if (NPE == 0) cycle
      do a = 1, NV
        k = count(PE(a, 1:NV))
        if (k /= 0 .and. k /= 2) then; G6_WHY = 4; G6_FILL_UNRES = G6_FILL_UNRES + 1; OK = .false.; return; end if
      end do
      do a = 1, NV
        if (.not. any(PE(a, 1:NV))) cycle
        n = 0; x = a; y = 0
        do
          n = n + 1
          if (n > 6) then; G6_WHY = 5; G6_FILL_UNRES = G6_FILL_UNRES + 1; OK = .false.; return; end if
          SEQ(n) = x
          z = 0
          do b = 1, NV
            if (PE(x,b) .and. b /= y) then; z = b; exit; end if
          end do
          if (z == 0) then; G6_WHY = 6; G6_FILL_UNRES = G6_FILL_UNRES + 1; OK = .false.; return; end if
          PE(x,z) = .false.; PE(z,x) = .false.
          y = x; x = z
          if (x == a) exit
        end do
        if (n < 3) then; G6_WHY = 6; G6_FILL_UNRES = G6_FILL_UNRES + 1; OK = .false.; return; end if
        call TRI_POLY(n, SEQ, .false., NTR1, TR1)
        if (NO + NADD + NTR1 > MAXTR) then; OK = .false.; return; end if
        OT(:, NO+NADD+1:NO+NADD+NTR1) = TR1(:, 1:NTR1); NADD = NADD + NTR1
      end do
    end do
    i = NO + 1
    do while (i <= NO + NADD)
      if (AREA2(OT(1,i), OT(2,i), OT(3,i)) <= 1.0d-12*CELLVOL**(2.0_DP/3.0_DP)) then
        OT(:, i) = OT(:, NO+NADD); NADD = NADD - 1
      else
        i = i + 1
      end if
    end do
    NO0 = NO
    call SOLVE(NO + NADD, OT, SOK)
    if (.not. SOK .and. G6_UFTRY .and. .not. G6_FLIP_TRY .and. .not. G6_FLIP_OFF) call FLIP_CANDIDATES(NO0, OT, OWN)
    if (.not. SOK .or. SNT == 0) then; G6_WHY = 7; G6_FILL_FAIL = G6_FILL_FAIL + 1; OK = .false.; return; end if
    if (NT + SNT > TD6_MAXT) then; OK = .false.; return; end if
    CMP(1:NV) = 0; NCMP = 0
    do i = 1, NO + NADD
      if (all(CMP(OT(:,i)) == 0)) then; NCMP = NCMP + 1; CMP(OT(:,i)) = NCMP; end if
    end do
    CHG = .true.
    do while (CHG)
      CHG = .false.
      do i = 1, NO + NADD
        m = 0
        do n = 1, 3; if (CMP(OT(n,i)) > 0) then; if (m == 0 .or. CMP(OT(n,i)) < m) m = CMP(OT(n,i)); end if; end do
        do n = 1, 3
          if (CMP(OT(n,i)) /= m) then
            if (CMP(OT(n,i)) > 0) then
              where (CMP(1:NV) == CMP(OT(n,i))) CMP(1:NV) = m
            else
              CMP(OT(n,i)) = m
            end if
            CHG = .true.
          end if
        end do
      end do
    end do
    m = 0
    do i = 1, NV
      if (CMP(i) > 0) then
        if (count(CMP(1:i-1) == CMP(i)) == 0) m = m + 1
      end if
    end do
    if (m > 1) G6_R_MULTI = G6_R_MULTI + 1
    LMAX = LSEL
    G6_LASTFILL = LMAX
    G6_FILL_CELLS = G6_FILL_CELLS + 1; G6_FILL_TETS = G6_FILL_TETS + SNT
    if (HASVAC) G6_FILL_VCELLS = G6_FILL_VCELLS + 1
    do t = 1, SNT
      NT = NT + 1; TV(:, NT) = STK(:, t); TL(NT) = LMAX
      V = abs(VOL6(STK(1,t), STK(2,t), STK(3,t), STK(4,t))) / 6.0_DP
      G6_FILL_VOL = G6_FILL_VOL + V / CELLVOL
    end do
  end subroutine FILL_RESIDUAL

  subroutine FLIP_CANDIDATES(NO, OT, OWN)
    integer, intent(in) :: NO, OT(3, MAXTR), OWN(MAXTR)
    integer  :: i, j, m, n, u, w, a, b, sh(3), ns, t2(2), k
    real(DP) :: NRM(3), S1, S2, AR
    logical  :: SWAP
    G6_FLIP_N = 0; G6_FLIP_REQ = .false.
    do i = 1, NO - 1
      if (OWN(i) < 1) cycle
      do j = i + 1, NO
        if (OWN(j) /= OWN(i)) cycle
        ns = 0; a = 0; b = 0
        do m = 1, 3
          if (any(OT(:,j) == OT(m,i))) then; ns = ns + 1; sh(ns) = OT(m,i); else; a = OT(m,i); end if
        end do
        if (ns /= 2) cycle
        do m = 1, 3; if (.not. any(OT(:,i) == OT(m,j))) b = OT(m,j); end do
        u = sh(1); w = sh(2)
        if (abs(VOL6(u, w, a, b)) / 6.0_DP > FLAT_REL*CELLVOL) cycle
        NRM = CROSS3(VX(:,w) - VX(:,u), VX(:,a) - VX(:,u)); AR = DOT3(NRM, NRM)
        S1 = DOT3(CROSS3(VX(:,b) - VX(:,a), VX(:,u) - VX(:,a)), NRM)
        S2 = DOT3(CROSS3(VX(:,b) - VX(:,a), VX(:,w) - VX(:,a)), NRM)
        if (.not. (S1*S2 < 0.0_DP .and. min(abs(S1), abs(S2)) > 1.0d-9*AR)) cycle
        if (G6_FLIP_N >= MAXFLIP) cycle
        if (QLESS(b, a)) then; t2 = (/ b, a /); else; t2 = (/ a, b /); end if
        G6_FLIP_N = G6_FLIP_N + 1; G6_FLIP_C(:, G6_FLIP_N) = t2
      end do
    end do
    do n = 1, G6_FLIP_N - 1
      do k = n + 1, G6_FLIP_N
        SWAP = QLESS(G6_FLIP_C(1,k), G6_FLIP_C(1,n))
        if (G6_FLIP_C(1,k) == G6_FLIP_C(1,n)) SWAP = QLESS(G6_FLIP_C(2,k), G6_FLIP_C(2,n))
        if (SWAP) then; t2 = G6_FLIP_C(:,n); G6_FLIP_C(:,n) = G6_FLIP_C(:,k); G6_FLIP_C(:,k) = t2; end if
      end do
    end do
    G6_FLIP_REQ = (G6_FLIP_N > 0)
  end subroutine FLIP_CANDIDATES

  subroutine TRI_POLY(N, PG, ISI, NTR, TR)
    integer, intent(in)  :: N, PG(6)
    logical, intent(in)  :: ISI
    integer, intent(out) :: NTR, TR(3, 4)
    integer  :: ORD(6), i, j, k, a, b, c, tmp, i0, NC, CT(3, 4)
    real(DP) :: SCALE, D
    logical  :: GOOD, D0, D1
    NTR = 0
    if (N == 3) then
      NTR = 1; TR(:,1) = PG(1:3); return
    end if
    if (G6_FLIP_TRY .and. N == 4) then
      D0 = (PG(1) == G6_FLIP_D(1) .and. PG(3) == G6_FLIP_D(2)) .or. (PG(1) == G6_FLIP_D(2) .and. PG(3) == G6_FLIP_D(1))
      D1 = (PG(2) == G6_FLIP_D(1) .and. PG(4) == G6_FLIP_D(2)) .or. (PG(2) == G6_FLIP_D(2) .and. PG(4) == G6_FLIP_D(1))
      if (D0 .or. D1) then
        NTR = 2; G6_FLIP_USED = G6_FLIP_USED + 1
        if (D0) then
          TR(:,1) = (/ PG(1), PG(2), PG(3) /); TR(:,2) = (/ PG(1), PG(3), PG(4) /)
        else
          TR(:,1) = (/ PG(2), PG(3), PG(4) /); TR(:,2) = (/ PG(2), PG(4), PG(1) /)
        end if
        return
      end if
    end if
    if (ISI .and. N == 4) then
      D0 = CE(PG(1), PG(3)); D1 = CE(PG(2), PG(4))
      if (D0 .neqv. D1) then
        G6_G3 = G6_G3 + 1
        NTR = 2
        if (D0) then
          TR(:,1) = (/ PG(1), PG(2), PG(3) /); TR(:,2) = (/ PG(1), PG(3), PG(4) /)
        else
          TR(:,1) = (/ PG(2), PG(3), PG(4) /); TR(:,2) = (/ PG(2), PG(4), PG(1) /)
        end if
        return
      end if
    end if
    SCALE = 0.0_DP
    do i = 1, N - 1
      do j = i + 1, N
        D = sum((VX(:,PG(i)) - VX(:,PG(j)))**2); SCALE = max(SCALE, D)
      end do
    end do
    do i = 1, N; ORD(i) = i; end do
    do i = 1, N - 1
      do j = i + 1, N
        if (QLESS(PG(ORD(j)), PG(ORD(i)))) then
          tmp = ORD(i); ORD(i) = ORD(j); ORD(j) = tmp
        end if
      end do
    end do
    do k = 1, N
      i0 = ORD(k); NC = 0; GOOD = .true.
      do j = 1, N - 2
        a = PG(i0); b = PG(mod(i0 - 1 + j, N) + 1); c = PG(mod(i0 + j, N) + 1)
        NC = NC + 1; CT(:,NC) = (/ a, b, c /)
        if (AREA2(a, b, c) <= 1.0d-7*SCALE) GOOD = .false.                           ! G1
        if (ISI) then
          if (iand(iand(VFM(a), VFM(b)), VFM(c)) /= 0) GOOD = .false.                ! G2
        end if
      end do
      if (GOOD .or. k == 1) then
        if (GOOD .or. NTR == 0) then
          NTR = NC; TR(:, 1:NC) = CT(:, 1:NC)
        end if
        if (GOOD) return
      end if
    end do
  end subroutine TRI_POLY

  subroutine BASIC_SPLIT(E, PSVP, NTRI, TRI, NTO, TO, OK)
    integer, intent(in)  :: E, PSVP(0:15), NTRI, TRI(3, MAXTR)
    integer, intent(out) :: NTO, TO(4, MAXD)
    logical, intent(out) :: OK
    integer :: b, i, j, n, m, SEQ(6), NTF, TF(3, MAXTR), NTR1, TR1(3, 4), ii, jj, mm, k, t, c1, nb
    integer :: FK(4*MAXD), NFK
    logical :: SOK
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/3,4/))
    OK = .false.; NTO = 0
    do b = 1, ENT6_NB(E)
      NTF = 0
      do i = 1, BF6_NF(b, E)
        n = 0
        do j = 1, BF6_F(2, i, b, E)
          m = PSVP(BF6_F(2+j, i, b, E))
          if (n > 0) then
            if (SEQ(n) == m) cycle
          end if
          n = n + 1; SEQ(n) = m
        end do
        if (n > 1) then
          if (SEQ(1) == SEQ(n)) n = n - 1
        end if
        if (NDISTINCT(n, SEQ) < 3) cycle
        if (BF6_F(1, i, b, E) == 5) then
          call TRI_POLY(n, SEQ, .true., NTR1, TR1)
        else if (n == 3) then
          NTR1 = 1; TR1(:,1) = SEQ(1:3)
          if (.not. INTRI(NTRI, TRI, SEQ(1), SEQ(2), SEQ(3))) cycle
        else if (n == 4) then
          NTR1 = 2
          if (INTRI(NTRI, TRI, SEQ(1), SEQ(2), SEQ(3)) .and. INTRI(NTRI, TRI, SEQ(1), SEQ(3), SEQ(4))) then
            TR1(:,1) = (/ SEQ(1), SEQ(2), SEQ(3) /); TR1(:,2) = (/ SEQ(1), SEQ(3), SEQ(4) /)
          else if (INTRI(NTRI, TRI, SEQ(2), SEQ(3), SEQ(4)) .and. INTRI(NTRI, TRI, SEQ(2), SEQ(4), SEQ(1))) then
            TR1(:,1) = (/ SEQ(2), SEQ(3), SEQ(4) /); TR1(:,2) = (/ SEQ(2), SEQ(4), SEQ(1) /)
          else
            return
          end if
        else
          return
        end if
        TF(:, NTF+1:NTF+NTR1) = TR1(:, 1:NTR1); NTF = NTF + NTR1
      end do
      ii = 1
      do while (ii < NTF)
        mm = 0
        do jj = ii + 1, NTF
          if (KEY_ENC(TF(1,ii), TF(2,ii), TF(3,ii)) == KEY_ENC(TF(1,jj), TF(2,jj), TF(3,jj))) then; mm = jj; exit; end if
        end do
        if (mm > 0) then
          TF(:, mm) = TF(:, NTF); NTF = NTF - 1
          TF(:, ii) = TF(:, NTF); NTF = NTF - 1
        else
          ii = ii + 1
        end if
      end do
      if (NTF < 4) cycle
      call SOLVE(NTF, TF, SOK)
      if (.not. SOK) return
      if (NTO + SNT > MAXD) return
      TO(:, NTO+1:NTO+SNT) = STK(:, 1:SNT); NTO = NTO + SNT
    end do
    if (NTO == 0) return
    NFK = 0
    do t = 1, NTO
      do m = 1, 4
        NFK = NFK + 1; FK(NFK) = KEY_ENC(TO(FI(1,m),t), TO(FI(2,m),t), TO(FI(3,m),t))
      end do
    end do
    nb = 0
    do i = 1, NFK
      c1 = 0
      do j = 1, NFK; if (FK(j) == FK(i)) c1 = c1 + 1; end do
      if (c1 > 2) return
      if (c1 == 1) then
        nb = nb + 1
        call KEY_DEC(FK(i), k, m, n)
        if (.not. INTRI(NTRI, TRI, k, m, n)) return
      end if
    end do
    if (nb /= NTRI) return
    OK = .true.
  end subroutine BASIC_SPLIT

  logical function INTRI(NTRI, TRI, a, b, c) result(L)
    integer, intent(in) :: NTRI, TRI(3, MAXTR), a, b, c
    integer :: i, k
    k = KEY_ENC(a, b, c); L = .false.
    do i = 1, NTRI
      if (KEY_ENC(TRI(1,i), TRI(2,i), TRI(3,i)) == k) then; L = .true.; return; end if
    end do
  end function INTRI

  subroutine STEINER(OK)
    logical, intent(out) :: OK
    integer  :: i, nw
    real(DP) :: C(3), V
    OK = .false.
    if (SONT < 4 .or. SONT > MAXD .or. NV >= MAXV .or. SNV < 4) return
    C = 0.0_DP
    do i = 1, SNV; C = C + VX(:, SV(i)); end do
    nw = NV + 1
    VX(:, nw) = C / real(SNV, DP); VFM(nw) = 0
    do i = 1, SONT
      V = -VOL6(SOT(1,i), SOT(2,i), SOT(3,i), nw) / 6.0_DP
      if (V <= FLAT_REL*SVOL) return
    end do
    NV = nw
    G6_STEINER = G6_STEINER + 1
    VKEY(:, nw) = (/ -1, G6_STEINER, 0 /)
    do i = 1, SONT
      STK(:, i) = (/ SOT(1,i), SOT(2,i), SOT(3,i), nw /)
    end do
    SNT = SONT
    OK = .true.
  end subroutine STEINER

  logical function QLESS(a, b) result(L)
    integer, intent(in) :: a, b
    logical :: PA, PB
    integer :: i
    PA = (VKEY(1,a) == VKEY(2,a)); PB = (VKEY(1,b) == VKEY(2,b))
    if (PA .neqv. PB) then; L = PB; return; end if
    L = .false.
    do i = 1, 3
      if (VKEY(i,a) < VKEY(i,b)) then; L = .true.; return; end if
      if (VKEY(i,a) > VKEY(i,b)) return
    end do
  end function QLESS

  subroutine SOLVE(NTRI, TRI, OK)
    integer, intent(in)  :: NTRI, TRI(3, MAXTR)
    logical, intent(out) :: OK
    integer  :: T(3, MAXTR), COMP(MAXTR), NC, i, j, k, a, b, c, QH, QT, QUE(MAXTR), NSH, jj, tmp
    integer  :: ND(3, MAXN), u, w, m
    logical  :: INV(MAXV), SAMEDIR
    real(DP) :: CV(MAXTR), VT
    integer  :: ORG(MAXTR)
    OK = .false.; SNT = 0; SONT = 0
    if (NTRI > MAXN) return
    T(:, 1:NTRI) = TRI(:, 1:NTRI)
    COMP(1:NTRI) = 0; NC = 0
    do i = 1, NTRI
      if (COMP(i) /= 0) cycle
      NC = NC + 1; COMP(i) = NC; QH = 1; QT = 1; QUE(1) = i
      do while (QH <= QT)
        k = QUE(QH); QH = QH + 1
        do m = 1, 3
          u = T(m, k); w = T(mod(m, 3) + 1, k)
          NSH = 0; jj = 0
          do j = 1, NTRI
            if (j == k) cycle
            if (any(T(:,j) == u) .and. any(T(:,j) == w)) then; NSH = NSH + 1; jj = j; end if
          end do
          if (NSH /= 1) cycle
          SAMEDIR = .false.
          do a = 1, 3
            if (T(a, jj) == u .and. T(mod(a, 3) + 1, jj) == w) SAMEDIR = .true.
          end do
          if (COMP(jj) == 0) then
            if (SAMEDIR) then; tmp = T(2, jj); T(2, jj) = T(3, jj); T(3, jj) = tmp; end if
            COMP(jj) = NC; QT = QT + 1; QUE(QT) = jj
          end if
        end do
      end do
    end do
    CV(1:NC) = 0.0_DP; ORG(1:NC) = 0
    do i = 1, NTRI
      a = T(1,i); b = T(2,i); c = T(3,i)
      if (ORG(COMP(i)) == 0) ORG(COMP(i)) = a
      k = ORG(COMP(i))
      CV(COMP(i)) = CV(COMP(i)) + DOT3(VX(:,a) - VX(:,k), CROSS3(VX(:,b) - VX(:,k), VX(:,c) - VX(:,k))) / 6.0_DP
    end do
    do i = 1, NTRI
      if (CV(COMP(i)) < 0.0_DP) then; tmp = T(2, i); T(2, i) = T(3, i); T(3, i) = tmp; end if
    end do
    VT = sum(abs(CV(1:NC)))
    if (VT <= 1.0d-12*CELLVOL) then; OK = .true.; return; end if
    SVOL = VT
    INV(1:NV) = .false.
    do i = 1, NTRI; INV(T(1,i)) = .true.; INV(T(2,i)) = .true.; INV(T(3,i)) = .true.; end do
    SNV = 0
    do i = 1, NV
      if (INV(i)) then; SNV = SNV + 1; SV(SNV) = i; end if
    end do
    ND(:, 1:NTRI) = T(:, 1:NTRI)
    SONT = NTRI; SOT(:, 1:NTRI) = T(:, 1:NTRI)
    SNODES = 0
    call DFS(NTRI, ND, VT, 0, OK)
  end subroutine SOLVE

  recursive subroutine DFS(NN, ND, REM, DEPTH, OK)
    integer,  intent(in)  :: NN, ND(3, MAXN), DEPTH
    real(DP), intent(in)  :: REM
    logical,  intent(out) :: OK
    integer  :: a, b, c, d, i, j, N2, D2(3, MAXN), G(3, 3), h
    real(DP) :: V
    logical  :: BAD
    OK = .false.
    if (NN == 0) then
      if (abs(REM) <= VOL_REL*SVOL) then; OK = .true.; SNT = DEPTH; end if
      return
    end if
    if (DEPTH >= MAXD .or. SNODES > BUDGET) return
    SNODES = SNODES + 1
    a = ND(1,1); b = ND(2,1); c = ND(3,1)
    do i = 1, SNV
      d = SV(i)
      if (d == a .or. d == b .or. d == c) cycle
      V = -VOL6(a, b, c, d) / 6.0_DP
      if (V <= FLAT_REL*SVOL) cycle
      if (V > REM + VOL_REL*SVOL) cycle
      N2 = NN - 1
      D2(:, 1:N2) = ND(:, 2:NN)
      G(:,1) = (/ a, d, b /); G(:,2) = (/ b, d, c /); G(:,3) = (/ c, d, a /)
      BAD = .false.
      do j = 1, 3
        h = FINDF(N2, D2, G(1,j), G(2,j), G(3,j))
        if (h > 0) then
          D2(:, h) = D2(:, N2); N2 = N2 - 1; cycle
        end if
        if (FINDF(N2, D2, G(1,j), G(3,j), G(2,j)) > 0) then; BAD = .true.; exit; end if
        if (N2 >= MAXN) then; BAD = .true.; exit; end if
        N2 = N2 + 1; D2(:, N2) = (/ G(1,j), G(3,j), G(2,j) /)
      end do
      if (BAD) cycle
      STK(:, DEPTH + 1) = (/ a, b, c, d /)
      call DFS(N2, D2, REM - V, DEPTH + 1, OK)
      if (OK) return
    end do
  end subroutine DFS

  integer function FINDF(N, D, a, b, c) result(h)
    integer, intent(in) :: N, D(3, MAXN), a, b, c
    integer :: i
    h = 0
    do i = 1, N
      if (D(1,i) == a) then
        if (D(2,i) == b .and. D(3,i) == c) then; h = i; return; end if
      else if (D(1,i) == b) then
        if (D(2,i) == c .and. D(3,i) == a) then; h = i; return; end if
      else if (D(1,i) == c) then
        if (D(2,i) == a .and. D(3,i) == b) then; h = i; return; end if
      end if
    end do
  end function FINDF

  subroutine FACE_COUNT(NT, TV, TL)
    integer, intent(in) :: NT, TV(4, TD6_MAXT), TL(TD6_MAXT)
    integer :: t, m, a, b, c, k
    integer, parameter :: FI(3,4) = reshape((/ 1,2,3, 1,2,4, 1,3,4, 2,3,4 /), (/3,4/))
    NTOUCH = 0
    do t = 1, NT
      do m = 1, 4
        a = TV(FI(1,m), t); b = TV(FI(2,m), t); c = TV(FI(3,m), t)
        k = KEY_ENC(a, b, c)
        if (FCNT(k) == 0) then; NTOUCH = NTOUCH + 1; TOUCH(NTOUCH) = k; end if
        FCNT(k) = FCNT(k) + 1; FOWN(k) = TL(t)
      end do
    end do
  end subroutine FACE_COUNT

  subroutine FACE_CLEAR()
    integer :: i
    do i = 1, NTOUCH; FCNT(TOUCH(i)) = 0; FOWN(TOUCH(i)) = 0; end do
    NTOUCH = 0
  end subroutine FACE_CLEAR

  integer function KEY_ENC(a, b, c) result(k)
    integer, intent(in) :: a, b, c
    integer :: x, y, z
    x = min(a, b, c); z = max(a, b, c); y = a + b + c - x - z
    k = ((x - 1)*MAXV + (y - 1))*MAXV + (z - 1)
  end function KEY_ENC

  subroutine KEY_DEC(k, a, b, c)
    integer, intent(in)  :: k
    integer, intent(out) :: a, b, c
    c = mod(k, MAXV) + 1; b = mod(k/MAXV, MAXV) + 1; a = k/(MAXV*MAXV) + 1
  end subroutine KEY_DEC

  logical function ONRIDGE(a, b) result(L)
    integer, intent(in) :: a, b
    L = (popcnt(iand(VFM(a), VFM(b))) >= 2)
  end function ONRIDGE

  logical function KEY_ONFACE(k) result(L)
    integer, intent(in) :: k
    integer :: a, b, c
    call KEY_DEC(k, a, b, c)
    L = (iand(iand(VFM(a), VFM(b)), VFM(c)) /= 0)
  end function KEY_ONFACE

  real(DP) function VOL6(a, b, c, d) result(V)
    integer, intent(in) :: a, b, c, d
    V = DOT3(CROSS3(VX(:,b) - VX(:,a), VX(:,c) - VX(:,a)), VX(:,d) - VX(:,a))
  end function VOL6

  real(DP) function AREA2(a, b, c) result(AR)
    integer, intent(in) :: a, b, c
    real(DP) :: NRM(3)
    NRM = CROSS3(VX(:,b) - VX(:,a), VX(:,c) - VX(:,a)); AR = sqrt(DOT3(NRM, NRM))
  end function AREA2

  pure function CROSS3(a, b) result(c)
    real(DP), intent(in) :: a(3), b(3)
    real(DP) :: c(3)
    c(1) = a(2)*b(3) - a(3)*b(2); c(2) = a(3)*b(1) - a(1)*b(3); c(3) = a(1)*b(2) - a(2)*b(1)
  end function CROSS3

  pure real(DP) function DOT3(a, b) result(d)
    real(DP), intent(in) :: a(3), b(3)
    d = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
  end function DOT3

  integer function NDISTINCT(N, S) result(ND)
    integer, intent(in) :: N, S(6)
    integer :: i, j
    logical :: DUP
    ND = 0
    do i = 1, N
      DUP = .false.
      do j = 1, i - 1; if (S(j) == S(i)) DUP = .true.; end do
      if (.not. DUP) ND = ND + 1
    end do
  end function NDISTINCT

  subroutine COUNT_UT(UT)
    character(len=*), intent(in) :: UT
    integer :: i
    do i = 1, G6_NFU
      if (trim(G6_FUT(i)) == trim(UT)) then; G6_FUC(i) = G6_FUC(i) + 1; return; end if
    end do
    if (G6_NFU < 32) then; G6_NFU = G6_NFU + 1; G6_FUT(G6_NFU) = UT; G6_FUC(G6_NFU) = 1; end if
  end subroutine COUNT_UT

  subroutine TD6_WARN_FAIL(IU)
    integer, intent(in) :: IU
    integer :: i, j
    if (G6_FAIL == 0) return
    write(IU,'(A,I0,A)') ' [td7] *** ', G6_FAIL, ' cell(s) could not be divided by TD7.  For these cells the tetrahedra of each polyhedron are written (overlaps and uncovered regions remain) ***'
    if (IU /= 6) then
      do i = 1, G6_NFREC
        do j = 1, 12; write(IU,'(A)') trim(G6_FREC(j, i)); end do
      end do
      if (G6_FAIL > G6_NFREC) write(IU,'(A,I0,A)') ' [td7-fail] the other ', G6_FAIL - G6_NFREC, ' are omitted'
    else
      write(IU,'(A)') ' [td7] the Segs of the failed cells are written to the .lis file'
    end if
  end subroutine TD6_WARN_FAIL

  !-- Called at the end of the computation: warns of the cells that could not be divided.
  subroutine TD6_END_REPORT(IU, RESET)
    integer, intent(in) :: IU
    logical, intent(in) :: RESET
    call TD6_WARN_FAIL(IU)
    if (RESET) call TD6_RESET()
  end subroutine TD6_END_REPORT

  subroutine TD6_PUSH()
    SVI(1) = G6_CELLS
    SVI(2) = G6_TETS
    SVI(3) = G6_FAIL
    SVI(4) = G6_FILL_CELLS
    SVI(5) = G6_FILL_TETS
    SVI(6) = G6_FILL_VAC
    SVI(7) = G6_FILL_UNRES
    SVI(8) = G6_VOL_GAP
    SVI(9) = G6_VOL_OVL
    SVI(10) = G6_FACE_BAD
    SVI(11) = G6_G3
    SVI(12) = G6_NOENT
    SVI(13) = G6_ZEROPOLY
    SVI(14) = G6_FILL_FAIL
    SVI(15) = G6_DEGEN
    SVI(16) = G6_STEP3
    SVI(17) = G6_STEP4
    SVI(18) = G6_STEINER
    SVI(19) = G6_T_NL
    SVI(20) = G6_T_U02S
    SVI(21) = G6_T_U02SV
    SVI(22) = G6_T_U02V
    SVI(23) = G6_T_F30
    SVI(24) = G6_T_F50
    SVI(25) = G6_T_U02FAIL
    SVI(26) = G6_NCB
    SVI(27) = G6_NFREC
    SVI(28) = G6_VACCELLS
    SVI(29) = G6_VACUNK
    SVI(30) = G6_FILL_VCELLS
    SVI(31) = G6_FILL_CAV
    SVI(32) = G6_FILL_VFAIL
    SVI(33) = G6_NFU
    SVI(34) = G6_R_NOREC
    SVI(35) = G6_R_MULTI
    SVI(36) = G6_R_RES
    SVI(37) = G6_R_OPEN
    SVI(38) = G6_R_CLOSEDV
    SVI(39) = G6_R_CLOSED
    SVR(1) = G6_FILL_VOL
    SVR(2) = G6_GAPV
    SVR(3) = G6_OVLV
    SV_CBN = G6_CBN; SV_CBF = G6_CBF; SV_CB = G6_CB; SV_FUC = G6_FUC; SV_FUT = G6_FUT; SV_FREC = G6_FREC
  end subroutine TD6_PUSH

  subroutine TD6_POP()
    G6_CELLS = SVI(1)
    G6_TETS = SVI(2)
    G6_FAIL = SVI(3)
    G6_FILL_CELLS = SVI(4)
    G6_FILL_TETS = SVI(5)
    G6_FILL_VAC = SVI(6)
    G6_FILL_UNRES = SVI(7)
    G6_VOL_GAP = SVI(8)
    G6_VOL_OVL = SVI(9)
    G6_FACE_BAD = SVI(10)
    G6_G3 = SVI(11)
    G6_NOENT = SVI(12)
    G6_ZEROPOLY = SVI(13)
    G6_FILL_FAIL = SVI(14)
    G6_DEGEN = SVI(15)
    G6_STEP3 = SVI(16)
    G6_STEP4 = SVI(17)
    G6_STEINER = SVI(18)
    G6_T_NL = SVI(19)
    G6_T_U02S = SVI(20)
    G6_T_U02SV = SVI(21)
    G6_T_U02V = SVI(22)
    G6_T_F30 = SVI(23)
    G6_T_F50 = SVI(24)
    G6_T_U02FAIL = SVI(25)
    G6_NCB = SVI(26)
    G6_NFREC = SVI(27)
    G6_VACCELLS = SVI(28)
    G6_VACUNK = SVI(29)
    G6_FILL_VCELLS = SVI(30)
    G6_FILL_CAV = SVI(31)
    G6_FILL_VFAIL = SVI(32)
    G6_NFU = SVI(33)
    G6_R_NOREC = SVI(34)
    G6_R_MULTI = SVI(35)
    G6_R_RES = SVI(36)
    G6_R_OPEN = SVI(37)
    G6_R_CLOSEDV = SVI(38)
    G6_R_CLOSED = SVI(39)
    G6_FILL_VOL = SVR(1)
    G6_GAPV = SVR(2)
    G6_OVLV = SVR(3)
    G6_CBN = SV_CBN; G6_CBF = SV_CBF; G6_CB = SV_CB; G6_FUC = SV_FUC; G6_FUT = SV_FUT; G6_FREC = SV_FREC
  end subroutine TD6_POP

  subroutine TD6_RESET()
    G6_R_NEW = 0; G6_R_KEEP = 0; G6_R_REDO = 0; G6_R_CAV = 0; G6_R_TIE = 0; G6_R_NOREC = 0; G6_R_MULTI = 0; G6_R_RES = 0
    G6_R_OPEN = 0; G6_R_CLOSEDV = 0; G6_R_CLOSED = 0
    G6_UF_NEW = 0; G6_UF_KEEP = 0; G6_UF_OUT = 0; G6_UF_FAIL = 0
    G6_FLIP_OK = 0; G6_FLIP_NG = 0
    G6_NFREC = 0; G6_VACCELLS = 0; G6_VACUNK = 0; G6_FILL_VCELLS = 0; G6_FILL_CAV = 0; G6_FILL_VFAIL = 0
    G6_T_NL = 0; G6_T_U02S = 0; G6_T_U02SV = 0; G6_T_U02V = 0; G6_T_F30 = 0; G6_T_F50 = 0; G6_T_U02FAIL = 0; G6_NCB = 0
    G6_CELLS = 0; G6_TETS = 0; G6_FAIL = 0; G6_FILL_CELLS = 0; G6_FILL_TETS = 0; G6_FILL_VAC = 0
    G6_FILL_UNRES = 0; G6_VOL_GAP = 0; G6_VOL_OVL = 0; G6_FACE_BAD = 0; G6_G3 = 0; G6_NOENT = 0
    G6_ZEROPOLY = 0; G6_FILL_FAIL = 0; G6_DEGEN = 0; G6_STEP3 = 0; G6_STEP4 = 0; G6_FILL_VOL = 0.0_DP; G6_GAPV = 0.0_DP; G6_OVLV = 0.0_DP
    G6_NFU = 0; G6_FUC = 0
    G6_ADD_CHK = 0; G6_ADD_OVL = 0; G6_ADD_OK = 0; G6_ADD_NG = 0
    G6_STRIP_OK = 0; G6_STRIP_NG = 0
  end subroutine TD6_RESET

  subroutine TD6_SAVE2()
    integer :: TI(40), TCN(MAXCB), TCF(MAXCB), TFC(32)
    real(DP) :: TR(3)
    TI = SVI; TR = SVR; TCN = SV_CBN; TCF = SV_CBF; TFC = SV_FUC
    S2_CB = SV_CB; S2_FUT = SV_FUT; S2_FREC = SV_FREC
    call TD6_PUSH()
    S2I = SVI; S2R = SVR; S2_CBN = SV_CBN; S2_CBF = SV_CBF; S2_FUC = SV_FUC
    X2_CB = SV_CB; X2_FUT = SV_FUT; X2_FREC = SV_FREC
    S2_NFREC = G6_NFREC; S2_NCB = G6_NCB; S2_NFU = G6_NFU; S2_VACCELLS = G6_VACCELLS
    S2_ADD(:,1) = G6_ADD_CHK; S2_ADD(:,2) = G6_ADD_OVL; S2_ADD(:,3) = G6_ADD_OK; S2_ADD(:,4) = G6_ADD_NG
    SVI = TI; SVR = TR; SV_CBN = TCN; SV_CBF = TCF; SV_FUC = TFC
    SV_CB = S2_CB; SV_FUT = S2_FUT; SV_FREC = S2_FREC
  end subroutine TD6_SAVE2

  subroutine TD6_REST2()
    integer :: TI(40), TCN(MAXCB), TCF(MAXCB), TFC(32)
    real(DP) :: TR(3)
    TI = SVI; TR = SVR; TCN = SV_CBN; TCF = SV_CBF; TFC = SV_FUC
    S2_CB = SV_CB; S2_FUT = SV_FUT; S2_FREC = SV_FREC
    SVI = S2I; SVR = S2R; SV_CBN = S2_CBN; SV_CBF = S2_CBF; SV_FUC = S2_FUC
    SV_CB = X2_CB; SV_FUT = X2_FUT; SV_FREC = X2_FREC
    call TD6_POP()
    G6_NFREC = S2_NFREC; G6_NCB = S2_NCB; G6_NFU = S2_NFU; G6_VACCELLS = S2_VACCELLS
    G6_ADD_CHK = S2_ADD(:,1); G6_ADD_OVL = S2_ADD(:,2); G6_ADD_OK = S2_ADD(:,3); G6_ADD_NG = S2_ADD(:,4)
    SVI = TI; SVR = TR; SV_CBN = TCN; SV_CBF = TCF; SV_FUC = TFC
    SV_CB = S2_CB; SV_FUT = S2_FUT; SV_FREC = S2_FREC
  end subroutine TD6_REST2

  subroutine TD6_SAVE3()
    integer :: TI(40), TCN(MAXCB), TCF(MAXCB), TFC(32)
    real(DP) :: TR(3)
    TI = SVI; TR = SVR; TCN = SV_CBN; TCF = SV_CBF; TFC = SV_FUC
    S3_CB = SV_CB; S3_FUT = SV_FUT; S3_FREC = SV_FREC
    call TD6_PUSH()
    S3I = SVI; S3R = SVR; S3_CBN = SV_CBN; S3_CBF = SV_CBF; S3_FUC = SV_FUC
    X3_CB = SV_CB; X3_FUT = SV_FUT; X3_FREC = SV_FREC
    S3_NFREC = G6_NFREC; S3_NCB = G6_NCB; S3_NFU = G6_NFU; S3_VACCELLS = G6_VACCELLS
    S3_ADD(:,1) = G6_ADD_CHK; S3_ADD(:,2) = G6_ADD_OVL; S3_ADD(:,3) = G6_ADD_OK; S3_ADD(:,4) = G6_ADD_NG
    SVI = TI; SVR = TR; SV_CBN = TCN; SV_CBF = TCF; SV_FUC = TFC
    SV_CB = S3_CB; SV_FUT = S3_FUT; SV_FREC = S3_FREC
  end subroutine TD6_SAVE3

  subroutine TD6_REST3()
    integer :: TI(40), TCN(MAXCB), TCF(MAXCB), TFC(32)
    real(DP) :: TR(3)
    TI = SVI; TR = SVR; TCN = SV_CBN; TCF = SV_CBF; TFC = SV_FUC
    S3_CB = SV_CB; S3_FUT = SV_FUT; S3_FREC = SV_FREC
    SVI = S3I; SVR = S3R; SV_CBN = S3_CBN; SV_CBF = S3_CBF; SV_FUC = S3_FUC
    SV_CB = X3_CB; SV_FUT = X3_FUT; SV_FREC = X3_FREC
    call TD6_POP()
    G6_NFREC = S3_NFREC; G6_NCB = S3_NCB; G6_NFU = S3_NFU; G6_VACCELLS = S3_VACCELLS
    G6_ADD_CHK = S3_ADD(:,1); G6_ADD_OVL = S3_ADD(:,2); G6_ADD_OK = S3_ADD(:,3); G6_ADD_NG = S3_ADD(:,4)
    SVI = TI; SVR = TR; SV_CBN = TCN; SV_CBF = TCF; SV_FUC = TFC
    SV_CB = S3_CB; SV_FUT = S3_FUT; SV_FREC = S3_FREC
  end subroutine TD6_REST3

  !-- Makes a copy of the cell in which the separated Segs are closed.
  subroutine TD6_SQ_CELL(CELL, CELL4, NSQ, SQR, SQT, SQL)
    type(Celldata), intent(in)  :: CELL
    type(Celldata), intent(out) :: CELL4
    integer,        intent(out) :: NSQ, SQR(24), SQL(24)
    real(DP),       intent(out) :: SQT(2, 24)
    integer :: r, m, n, k, q, NLN, NODL(12)
    real(DP) :: LA, LB
    logical :: ATNODE
    CELL4 = CELL; NSQ = 0
    NLN = 0
    do r = 0, 5
      n = CELL%RN(r); if (n < 1) cycle
      NLN = NLN + 1; NODL(NLN) = CELL%RLN(r,1)
      NLN = NLN + 1; NODL(NLN) = CELL%RLN(r,n)
    end do
    do r = 0, 5
      m = 2
      do while (m < CELL4%RN(r))
        ATNODE = .false.
        do q = 1, NLN; if (NODL(q) == CELL4%RLN(r,m)) ATNODE = .true.; end do
        if (ATNODE .and. CELL4%RLN(r,m-1) /= CELL4%RLN(r,m+1) .and. CELL4%RTB(r,m) > CELL4%RTA(r,m) .and. NSQ < 24) then
          NSQ = NSQ + 1; SQR(NSQ) = r; SQL(NSQ) = CELL4%RLN(r,m); SQT(1,NSQ) = CELL4%RTA(r,m); SQT(2,NSQ) = CELL4%RTB(r,m)
          LA = CELL4%RTB(r,m-1) - CELL4%RTA(r,m-1); LB = CELL4%RTB(r,m+1) - CELL4%RTA(r,m+1)
          if (LA >= LB) then
            CELL4%RTB(r,m-1) = CELL4%RTB(r,m)
          else
            CELL4%RTA(r,m+1) = CELL4%RTA(r,m)
          end if
          n = CELL4%RN(r)
          do k = m, n - 1
            CELL4%RTA(r,k) = CELL4%RTA(r,k+1); CELL4%RTB(r,k) = CELL4%RTB(r,k+1); CELL4%RLN(r,k) = CELL4%RLN(r,k+1)
          end do
          CELL4%RTA(r,n) = 0.0_DP; CELL4%RTB(r,n) = 0.0_DP; CELL4%RLN(r,n) = 0
          CELL4%RN(r) = n - 1
        else
          m = m + 1
        end if
      end do
    end do
  end subroutine TD6_SQ_CELL

  !-- Makes a copy of the cell without the degenerate Segs in the middle of the ridge lines.
  subroutine TD6_STRIP_CELL(CELL, CELL3, NDG)
    type(Celldata), intent(in)  :: CELL
    type(Celldata), intent(out) :: CELL3
    integer,        intent(out) :: NDG
    integer :: r, m, n
    CELL3 = CELL; NDG = 0
    do r = 0, 5
      n = 0
      do m = 1, CELL%RN(r)
        if (m > 1 .and. m < CELL%RN(r) .and. CELL%RTB(r,m) <= CELL%RTA(r,m)) then
          NDG = NDG + 1; cycle
        end if
        if (n >= 1) then
          if (CELL3%RLN(r,n) == CELL%RLN(r,m)) then
            CELL3%RTB(r,n) = CELL%RTB(r,m); cycle
          end if
        end if
        n = n + 1
        CELL3%RTA(r,n) = CELL%RTA(r,m); CELL3%RTB(r,n) = CELL%RTB(r,m); CELL3%RLN(r,n) = CELL%RLN(r,m)
      end do
      do m = n + 1, CELL%RN(r)
        CELL3%RTA(r,m) = 0.0_DP; CELL3%RTB(r,m) = 0.0_DP; CELL3%RLN(r,m) = 0
      end do
      CELL3%RN(r) = n
    end do
  end subroutine TD6_STRIP_CELL

end module Td6_core
