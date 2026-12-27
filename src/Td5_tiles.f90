!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td5_tiles
  !-- Division of one cell into tetrahedra: polyhedra of the layers -> type -> rotation -> tetrahedra.
  use Kinds
  use Pre_topo,      only: RIDGE_NODES
  use Td5_cell,      only: Celldata, GET_ALL_LAYERS
  use Td5_layer,     only: Polystate, EXTRACT_POLYHEDRA, MAXPOLY
  use Td5_utype,     only: CLASSIFY_UTYPE
  use Td5_sr,        only: DETERMINE_CELL_FORMS, G_SRFORM_UNREG
  use Td5_orbit,     only: FIND_ORBIT_ROTATION
  use Td5_templates, only: GET_TEMPLATE
  use Td5_conform,   only: CONFORM_DIVIDE, FDB_LOOKUP
  use Td6_core,      only: G6_FIELD_ON, G6_KEEPVAC, TD6_CELL, TD6_MAXT, G6_MODE, G6_ADD_REQ, G6_ADD_TRY, G6_ADD_OFF, G6_ADD_BAD, &
                           G6_ADD_OK, G6_ADD_NG, TD6_ADD_CELL, TD6_SAVE2, TD6_REST2, &
                           G6_STRIP_TRY, G6_STRIP_BAD, G6_STRIP_OK, G6_STRIP_NG, TD6_STRIP_CELL, &
                           TD6_SAVE3, TD6_REST3, G6_ADD_CHK, G6_ADD_OVL, &
                           TD6_SQ_CELL, G6_SQ_ON, G6_SQ_N, G6_SQ_ID, G6_SQ_LN, G6_SQ_T, MAXSQ, &
                           G6_FLIP_REQ, G6_FLIP_TRY, G6_FLIP_BAD, G6_FLIP_OFF, G6_FLIP_N, G6_FLIP_C, G6_FLIP_D, G6_FLIP_OK, G6_FLIP_NG, &
                           MAXFLIP
  implicit none
  private
  public :: TETRA_DIVISION, CONFORM_REPORT

  integer, parameter :: MAXP = 32
  integer, parameter :: MAXTS = 48
  integer, save, public :: G_CONF_FALLBACK = 0
  integer, save, public :: G_CHECK_BAD = 0, G_VCHK_N = 0, G_VCHK_GAP = 0, G_VCHK_OVL = 0, G_CHECK_BAD3 = 0
  real(DP), save :: G_VCHK_GAPV = 0.0_DP, G_VCHK_OVLV = 0.0_DP, G_LASTD = 0.0_DP
  integer, save :: G_DUMPU = -1
  logical, save :: G_DUMPOPEN = .false.
  integer, save :: G_DUPK = 0
  integer, save :: G_NFB = 0, G_FBCNT(32) = 0
  character(len=12), save :: G_FBUT(32) = ' '

contains

  !-- Divides one cell into tetrahedra.
  recursive subroutine TETRA_DIVISION(CELL, TETV, TETL, NTET, MAXTET, IST, MSG, USEDR, VEPS, CEPS, IJKN)
    integer, intent(in), optional :: IJKN(4)
    type(Celldata),   intent(in)  :: CELL
    integer,          intent(in)  :: MAXTET
    real(DP),         intent(out) :: TETV(3,4,MAXTET)
    integer,          intent(out) :: TETL(MAXTET), NTET, IST
    character(len=*), intent(out) :: MSG
    logical, intent(inout), optional :: USEDR(0:5, 4)
    real(DP), intent(in),    optional :: VEPS
    real(DP), intent(in),    optional :: CEPS
    real(DP) :: QPT(0:5,0:5)
    integer  :: LNS(16), NL, li, L, r, k, p
    type(Polystate) :: POLYS(MAXPOLY), PS(MAXP)
    integer  :: NP, NPOLY, PLN(MAXP), PNN(0:3,MAXP)
    character(len=12) :: PUT(MAXP)
    character(len=1)  :: FORM(MAXP); logical :: HASF(MAXP)
    integer  :: TET(4,12), NT, SMAP(0:15), v, t, sym, nsym
    logical  :: FOUND, MARK, VCHK, okc, CONF
    real(DP) :: COORD(3), TV(3,4), VOL, E1(3), E2(3), E3(3)
    integer  :: SR(0:5,4), SJ(0:5,4), SN(4), v2, m1, m2, jj
    integer  :: TS(4,MAXTS), NTS, IDX, DEGACC(0:15), GKEY(3,0:15), a, b, q
    integer  :: ALLT(4,512), NALL, ALLL(512), ALLK(3,4,512)
    real(DP) :: ALLX(3,4,512)
    real(DP) :: X(3,0:15), TR(0:15)
    logical  :: HAS(0:15)
    character(len=256) :: CMSG
    integer :: CIST
    type(Polystate) :: PS6(MAXP)
    integer  :: N6, PLN6(MAXP), SMAP6(0:15, MAXP), NT6, TV6(4, TD6_MAXT), TL6(TD6_MAXT), NV6, VK6(3, 48)
    character(len=12) :: PUT6(MAXP)
    logical  :: FOUND6(MAXP), OK6, OKADD
    type(Celldata) :: CELL2
    type(Celldata) :: CELL3
    integer  :: NDG3, SOK3(0:1), SNG3(0:1), AD3(0:1,4)
    logical  :: STRIPC
    type(Celldata) :: CELL4
    integer  :: NSQ4, SQR4(24), SQL4(24), I4(4), q4
    real(DP) :: SQT4(2,24)
    logical  :: SQC
    integer  :: IST2, MD
    character(len=256) :: MSG2
    real(DP) :: VX6(3, 48), D6

    MARK = present(USEDR)
    VCHK = MARK .and. present(VEPS)
    CONF = present(CEPS) .and. (.not. MARK)

    IST = 0; MSG = ' '; NTET = 0

    QPT = 0.0_DP
    do r = 0, 5
      QPT(r,0) = CELL%RTA(r,1)
      do k = 1, CELL%RN(r); QPT(r,k) = CELL%RTB(r,k); end do
    end do

    NPOLY = 0
    call GET_ALL_LAYERS(CELL, LNS, NL)
    do li = 1, NL
      L = LNS(li)
      call EXTRACT_POLYHEDRA(CELL, L, POLYS, NP, IST, MSG)
      if (IST/=0) return
      do p = 1, NP
        NPOLY = NPOLY + 1
        if (NPOLY > MAXP) then
          IST=1
          MSG='tetra_division: too many polys (A)'
          return
        end if
        PS(NPOLY)  = POLYS(p)
        PLN(NPOLY) = L
        PNN(:,NPOLY) = POLYS(p)%NN
        PUT(NPOLY) = CLASSIFY_UTYPE(POLYS(p)%NN, POLYS(p)%MID, CELL%P)
      end do
    end do
    if (NPOLY == 0) return

    call DETERMINE_CELL_FORMS(NPOLY, PUT(1:NPOLY), PNN(:,1:NPOLY), &
                              FORM(1:NPOLY), HASF(1:NPOLY), IST, MSG)
    if (IST/=0) return

    if (CONF) then
      N6 = 0
      do p = 1, NPOLY
        select case (trim(PUT(p)))
        case ('U00','U01','U2X','U3X'); cycle
        end select
        N6 = N6 + 1; PS6(N6) = PS(p); PLN6(N6) = PLN(p); PUT6(N6) = PUT(p)
        call FIND_ORBIT_ROTATION(PS(p)%NN, PS(p)%MID, PUT(p), SMAP6(:,N6), FOUND6(N6))
      end do
      call EXTRACT_POLYHEDRA(CELL, 0, POLYS, NP, CIST, CMSG)
      if (CIST == 0) then
        do p = 1, NP
          if (N6 >= MAXP) exit
          PUT6(N6+1) = CLASSIFY_UTYPE(POLYS(p)%NN, POLYS(p)%MID, CELL%P)
          select case (trim(PUT6(N6+1)))
          case ('U00','U01','U2X','U3X'); cycle
          end select
          N6 = N6 + 1; PS6(N6) = POLYS(p); PLN6(N6) = 0
          call FIND_ORBIT_ROTATION(POLYS(p)%NN, POLYS(p)%MID, PUT6(N6), SMAP6(:,N6), FOUND6(N6))
        end do
        STRIPC = .false.; SQC = .false.
        if (.not. G6_ADD_TRY .and. .not. G6_STRIP_TRY) then
          call TD6_STRIP_CELL(CELL, CELL3, NDG3)
          if (G6_MODE == 1 .and. G6_SQ_ON .and. present(IJKN)) then
            call TD6_SQ_CELL(CELL3, CELL4, NSQ4, SQR4, SQT4, SQL4)
            SQC = (NSQ4 > 0)
          end if
          if (NDG3 > 0) STRIPC = .true.
          if (STRIPC .or. SQC) call TD6_SAVE3()
        end if
        G6_FLIP_REQ = .false.
        call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
        if (G6_ADD_TRY .and. .not. OK6) then
          G6_ADD_BAD = .true.; NTET = 0; return
        end if
        if (G6_ADD_REQ) then
          G6_ADD_REQ = .false.
          MD = min(max(G6_MODE, 0), 1)
          call TD6_ADD_CELL(CELL, CELL2, OKADD)
          if (OKADD) then
            call TD6_SAVE2()
            G6_ADD_TRY = .true.; G6_ADD_BAD = .false.
            call TETRA_DIVISION(CELL2, TETV, TETL, NTET, MAXTET, IST2, MSG2, CEPS=CEPS, IJKN=IJKN)
            G6_ADD_TRY = .false.
            if (IST2 == 0 .and. .not. G6_ADD_BAD) then
              G6_ADD_OK(MD) = G6_ADD_OK(MD) + 1
              IST = 0; return
            end if
            call TD6_REST2()
          end if
          G6_ADD_BAD = .false.; G6_ADD_NG(MD) = G6_ADD_NG(MD) + 1
          NTET = 0; IST = 0; MSG = ' '
          G6_ADD_OFF = .true.
          call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
          G6_ADD_OFF = .false.
        end if
        if (G6_FLIP_REQ) then
          block
            integer :: NFL, FLC(2, MAXFLIP), qf, MDF
            logical :: FDONE
            G6_FLIP_REQ = .false.
            MDF = min(max(G6_MODE, 0), 1)
            NFL = G6_FLIP_N; FLC = G6_FLIP_C; FDONE = .false.
            call TD6_SAVE3()
            do qf = 1, NFL
              G6_FLIP_TRY = .true.; G6_FLIP_BAD = .false.; G6_FLIP_D = FLC(:, qf)
              call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
              G6_FLIP_TRY = .false.
              if (G6_ADD_REQ) then; G6_ADD_REQ = .false.; G6_FLIP_BAD = .false.; cycle; end if
              if (OK6 .and. .not. G6_FLIP_BAD) then; FDONE = .true.; exit; end if
              G6_FLIP_BAD = .false.
              call TD6_REST3()
            end do
            if (FDONE) then
              G6_FLIP_OK(MDF) = G6_FLIP_OK(MDF) + 1
            else
              G6_FLIP_NG(MDF) = G6_FLIP_NG(MDF) + 1
              G6_FLIP_OFF = .true.
              call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
              G6_FLIP_OFF = .false.
            end if
          end block
        end if
        if (G6_STRIP_TRY .and. .not. OK6) then
          G6_STRIP_BAD = .true.; NTET = 0; return
        end if
        if (STRIPC .and. .not. OK6) then
          MD = min(max(G6_MODE, 0), 1)
          SOK3 = G6_STRIP_OK; SNG3 = G6_STRIP_NG
          call TD6_REST3()
          G6_STRIP_TRY = .true.; G6_STRIP_BAD = .false.
          call TETRA_DIVISION(CELL3, TETV, TETL, NTET, MAXTET, IST2, MSG2, CEPS=CEPS, IJKN=IJKN)
          G6_STRIP_TRY = .false.
          G6_STRIP_OK = SOK3; G6_STRIP_NG = SNG3
          if (IST2 == 0 .and. .not. G6_STRIP_BAD) then
            G6_STRIP_OK(MD) = G6_STRIP_OK(MD) + 1
            IST = 0; return
          end if
          G6_STRIP_BAD = .false.; G6_STRIP_NG(MD) = G6_STRIP_NG(MD) + 1
          call TD6_REST3()
          NTET = 0; IST = 0; MSG = ' '
          G6_ADD_OFF = .true.
          call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
          G6_ADD_OFF = .false.
        end if
        if (SQC .and. .not. OK6) then
          SOK3 = G6_STRIP_OK; SNG3 = G6_STRIP_NG
          call TD6_REST3()
          G6_STRIP_TRY = .true.; G6_STRIP_BAD = .false.
          call TETRA_DIVISION(CELL4, TETV, TETL, NTET, MAXTET, IST2, MSG2, CEPS=CEPS, IJKN=IJKN)
          G6_STRIP_TRY = .false.
          G6_STRIP_OK = SOK3; G6_STRIP_NG = SNG3
          if (IST2 == 0 .and. .not. G6_STRIP_BAD) then
            I4 = IJKN
            do q4 = 1, NSQ4
              if (G6_SQ_N >= MAXSQ) exit
              G6_SQ_N = G6_SQ_N + 1
              G6_SQ_ID(1:4, G6_SQ_N) = I4; G6_SQ_ID(5, G6_SQ_N) = SQR4(q4)
              G6_SQ_LN(G6_SQ_N) = SQL4(q4); G6_SQ_T(:, G6_SQ_N) = SQT4(:, q4)
            end do
            IST = 0; return
          end if
          G6_STRIP_BAD = .false.
          call TD6_REST3()
          NTET = 0; IST = 0; MSG = ' '
          G6_ADD_OFF = .true.
          call TD6_CELL(CELL, N6, PS6, PLN6, PUT6, SMAP6, FOUND6, CEPS, NT6, TV6, TL6, NV6, VX6, VK6, OK6, IJKN)
          G6_ADD_OFF = .false.
        end if
        if (G6_MODE == 1) return
        if (OK6) then
          do t = 1, NT6
            if (TL6(t) < 1 .and. .not. (G6_FIELD_ON .and. G6_KEEPVAC)) cycle
            NTET = NTET + 1
            if (NTET > MAXTET) then
              IST = 1; MSG = 'tetra_division(TD7): MAXTET exceeded (A)'; return
            end if
            do v = 1, 4; TETV(:,v,NTET) = VX6(:, TV6(v,t)); end do
            E1 = TETV(:,2,NTET) - TETV(:,1,NTET); E2 = TETV(:,3,NTET) - TETV(:,1,NTET); E3 = TETV(:,4,NTET) - TETV(:,1,NTET)
            D6 = E1(1)*(E2(2)*E3(3)-E2(3)*E3(2)) - E1(2)*(E2(1)*E3(3)-E2(3)*E3(1)) + E1(3)*(E2(1)*E3(2)-E2(2)*E3(1))
            if (D6 < 0.0_DP) then
              COORD = TETV(:,3,NTET); TETV(:,3,NTET) = TETV(:,4,NTET); TETV(:,4,NTET) = COORD
            end if
            TETL(NTET) = TL6(t)
          end do
          return
        end if
        NTET = 0
      end if
      if (G6_MODE == 1) return
    end if

    NALL = 0
    if (CONF) then
      DEGACC = 0
      HAS = .false.; TR = 0.0_DP; X = 0.0_DP; GKEY = 0
      do v = 0, 3
        HAS(v) = .true.; X(:,v) = CELL%P(:,v)
        GKEY(:,v) = (/ CELL%NID(v), CELL%NID(v), 0 /)
      end do
    end if

    do p = 1, NPOLY
      select case (trim(PUT(p)))
      case ('U01','U2X','U3X')
        cycle
      end select
      call FIND_ORBIT_ROTATION(PS(p)%NN, PS(p)%MID, PUT(p), SMAP, FOUND)
      NTS = 0
      if (CONF) then
        do q = 0, 11
          HAS(4+q) = .true.
          if (PS(p)%MQHAS(q)) then
            r = PS(p)%MQI(q); k = PS(p)%MQJ(q)
          else
            r = q/2; k = 0
          end if
          call RIDGE_NODES(r, a, b)
          TR(4+q) = QPT(r,k)
          X(:,4+q) = (1.0_DP - TR(4+q))*CELL%P(:,a) + TR(4+q)*CELL%P(:,b)
          if (CELL%NID(a) < CELL%NID(b)) then
            GKEY(:,4+q) = (/ CELL%NID(a), CELL%NID(b), k /)
          else
            GKEY(:,4+q) = (/ CELL%NID(b), CELL%NID(a), CELL%RN(r) - k /)
          end if
          if (.not. PS(p)%MQHAS(q)) GKEY(:,4+q) = (/ CELL%NID(a), CELL%NID(a), 0 /)
        end do
        IDX = 0
        if (HASF(p)) then
          IDX = FDB_LOOKUP(PUT(p), FORM(p))
        else
          IDX = FDB_LOOKUP(PUT(p), ' ')
        end if
        call CONFORM_DIVIDE(IDX, SMAP, FOUND, X, HAS, TR, GKEY, CEPS, DEGACC, TS, NTS, CIST, CMSG)
        if (CIST /= 0) then
          G_CONF_FALLBACK = G_CONF_FALLBACK + 1
          if (G_CONF_FALLBACK <= 10) write(*,'(A,A,A,A)') ' [conform] fallback to legacy: ', trim(PUT(p)), ' : ', trim(CMSG)
          call COUNT_FALLBACK(PUT(p))
          NTS = -1
        end if
      end if
      if (NTS < 0 .or. .not. CONF) then
        if (HASF(p)) then
          call GET_TEMPLATE(PUT(p), FORM(p), TET, NT, IST, MSG)
        else
          call GET_TEMPLATE(PUT(p), ' ', TET, NT, IST, MSG)
        end if
        if (IST/=0) return
        NTS = NT
        do t = 1, NT
          do v = 1, 4
            sym = TET(v,t)
            if (FOUND) then; TS(v,t) = SMAP(sym); else; TS(v,t) = sym; end if
          end do
        end do
      end if
      do t = 1, NTS
        if (.not. MARK .and. NALL < 512) then
          NALL = NALL + 1; ALLT(:,NALL) = TS(:,t); ALLL(NALL) = PLN(p)
          do v = 1, 4
            if (CONF) then
              ALLK(:,v,NALL) = GKEY(:,TS(v,t))
              if (TS(v,t) < 4) then; ALLX(:,v,NALL) = CELL%P(:,TS(v,t)); else; call QCOORD(TS(v,t)-4, CELL, PS(p), QPT, ALLX(:,v,NALL)); end if
            end if
          end do
        end if
        NTET = NTET + 1
        if (.not. MARK) then
          if (NTET > MAXTET) then
            IST=1
            MSG='tetra_division: MAXTET exceeded (A)'
            return
          end if
        end if
        okc = .true.
        do v = 1, 4
          nsym = TS(v,t)
          if (MARK) then
            SN(v) = 0
            if (nsym < 4) then
              do r = 0, 5
                call RIDGE_NODES(r, m1, m2)
                if (m1 == nsym) then; SN(v)=SN(v)+1; SR(SN(v)-1,v)=r; SJ(SN(v)-1,v)=0; end if
                if (m2 == nsym) then; SN(v)=SN(v)+1; SR(SN(v)-1,v)=r; SJ(SN(v)-1,v)=CELL%RN(r); end if
              end do
              if (VCHK) TV(:,v) = CELL%P(:, nsym)
            else
              if (PS(p)%MQHAS(nsym-4)) then
                SN(v)=1; SR(0,v)=PS(p)%MQI(nsym-4); SJ(0,v)=PS(p)%MQJ(nsym-4)
                if (VCHK) call QCOORD(nsym-4, CELL, PS(p), QPT, TV(:,v))
              else
                SN(v)=0
                if (VCHK) okc = .false.
              end if
            end if
          else
            if (nsym < 4) then
              COORD = CELL%P(:, nsym)
            else
              call QCOORD(nsym-4, CELL, PS(p), QPT, COORD)
            end if
            TETV(:,v,NTET) = COORD
          end if
        end do
        if (MARK) then
          if (VCHK .and. okc) then
            E1 = TV(:,2) - TV(:,1); E2 = TV(:,3) - TV(:,1); E3 = TV(:,4) - TV(:,1)
            VOL = abs( E1(1)*(E2(2)*E3(3)-E2(3)*E3(2)) &
                     - E1(2)*(E2(1)*E3(3)-E2(3)*E3(1)) &
                     + E1(3)*(E2(1)*E3(2)-E2(2)*E3(1)) ) / 6.0_DP
            if (VOL <= VEPS) cycle
          end if
          do v = 1, 3
            do v2 = v+1, 4
              do m1 = 0, SN(v)-1
                do m2 = 0, SN(v2)-1
                  if (SR(m1,v) /= SR(m2,v2)) cycle
                  if (abs(SJ(m1,v) - SJ(m2,v2)) /= 1) cycle
                  jj = min(SJ(m1,v), SJ(m2,v2)) + 1
                  if (jj >= 1 .and. jj <= 4) USEDR(SR(m1,v), jj) = .true.
                end do
              end do
            end do
          end do
        else
          TETL(NTET) = PLN(p)
        end if
      end do
    end do
  end subroutine TETRA_DIVISION

  subroutine COUNT_FALLBACK(UT)
    character(len=*), intent(in) :: UT
    integer :: i
    do i = 1, G_NFB
      if (trim(G_FBUT(i)) == trim(UT)) then; G_FBCNT(i) = G_FBCNT(i) + 1; return; end if
    end do
    if (G_NFB < 32) then; G_NFB = G_NFB + 1; G_FBUT(G_NFB) = UT; G_FBCNT(G_NFB) = 1; end if
  end subroutine COUNT_FALLBACK

  !-- Writes the summary of the division.
  subroutine CONFORM_REPORT(IU)
    use Td6_core,   only: TD6_END_REPORT
    integer, intent(in) :: IU
    if (G_DUMPOPEN) flush(G_DUMPU)
    call TD6_END_REPORT(IU, IU == 6)
  end subroutine CONFORM_REPORT

  subroutine QCOORD(Q, CELL, PST, QPT, COORD)
    integer,         intent(in)  :: Q
    type(Celldata),  intent(in)  :: CELL
    type(Polystate), intent(in)  :: PST
    real(DP),        intent(in)  :: QPT(0:5,0:5)
    real(DP),        intent(out) :: COORD(3)
    integer  :: r, j, a, b
    real(DP) :: t
    r = Q/2; j = PST%MQJ(Q); t = QPT(r,j)
    call RIDGE_NODES(r, a, b)
    COORD = (1.0_DP - t)*CELL%P(:,a) + t*CELL%P(:,b)
  end subroutine QCOORD

end module Td5_tiles
