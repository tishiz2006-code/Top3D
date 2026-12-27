!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_process
  !-- Parser of the process input file: [Title], [Mesh], [Substrate], [Depo], [Epi], [Etch], [CMP],
  !   [Coat], [Expose], [Develop], [Remove], [Pattern], [output].  Errors are returned as (IST, MSG).
  use Kinds
  use Const_topo
  use Pre_types,  only: Procin, Procrec, Meshax, Meshseg
  use Inp_common, only: PARSE_LINE, BLK_NAME, MAXTOK, LTOK
  use Inp_mattab, only: RESOLVE, ISVACM
  use Pre_types,  only: Mattab
  implicit none
  private
  public :: LOAD_PROC, PARSE_PROC, SPLIT_BLK, PARSE_OUTPUT_BLOCK

  integer, parameter :: MAXLN_  = 20000
  integer, parameter :: MAXBLK  = 256
  integer, parameter :: MAXKV   = 64
  integer, parameter :: MAXVT   = 20
  integer, parameter :: MAXSEG  = 256
  integer, parameter :: LLINE   = 512

  type Kvset
    integer             :: NKV = 0
    character(len=LTOK) :: KEY(MAXKV)
    integer             :: NV(MAXKV) = 0
    character(len=LTOK) :: VAL(MAXVT, MAXKV)
    integer             :: LN(MAXKV)
    logical             :: USED(MAXKV) = .false.
  end type Kvset

contains

  !-- Reads the process input file.
  subroutine LOAD_PROC(PATH, MT, PIN, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Mattab),     intent(in)  :: MT
    type(Procin),     intent(out) :: PIN
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG

    character(len=LLINE), allocatable :: TXT(:)
    integer              :: NLIN, IU, IOS, NBLK, IB, IPORD, ISTEP
    integer              :: BHDR(MAXBLK), BBEG(MAXBLK), BEND(MAXBLK)
    character(len=LTOK)  :: BNAME(MAXBLK), NM
    logical              :: EX, SEENT, SEENM, SEENS, PRVOK
    type(Procrec)        :: PRV
    integer              :: NPROC
    type(Procrec)        :: PR

    IST = 0; MSG = ' '
    SEENT = .false.; SEENM = .false.; SEENS = .false.
    NPROC = 0; IPORD = 1; ISTEP = 0
    PRVOK = .false.

    inquire(file=PATH, exist=EX)
    if (.not. EX) then
      IST = 1; MSG = 'process input not found: '//trim(PATH); return
    end if

    allocate(TXT(MAXLN_))
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then
      IST = 2; MSG = 'cannot open: '//trim(PATH); return
    end if
    NLIN = 0
    do
      read(IU, '(A)', iostat=IOS) TXT(min(NLIN+1,MAXLN_))
      if (IOS /= 0) exit
      NLIN = NLIN + 1
      if (NLIN >= MAXLN_) exit
    end do
    close(IU)

    call SPLIT_BLK(TXT, NLIN, NBLK, BNAME, BHDR, BBEG, BEND, IST, MSG)
    if (IST /= 0) return

    do IB = 1, NBLK
      NM = BNAME(IB)
      select case (trim(NM))
      case ('Substrate','Depo','Etch','Remove','Coat','Expose','Develop','Pattern','Epi','CMP','output')
        NPROC = NPROC + 1
      end select
    end do
    allocate(PIN%PROC(NPROC))
    NPROC = 0

    do IB = 1, NBLK
      NM = BNAME(IB)
      select case (trim(NM))

      case ('Title')
        if (SEENT) then; IST=10; MSG='duplicate [Title]'; return; end if
        call PARSE_TITLE(TXT, BBEG(IB), BEND(IB), PIN%TITLE)
        SEENT = .true.

      case ('Mesh')
        if (SEENM) then; IST=11; MSG='duplicate [Mesh]'; return; end if
        call PARSE_MESH(TXT, BBEG(IB), BEND(IB), PIN, IST, MSG)
        if (IST /= 0) return
        SEENM = .true.

      case ('Substrate')
        if (SEENS) then; IST=12; MSG='multiple [Substrate]'; return; end if
        call PARSE_PROC(NM, TXT, BBEG(IB), BEND(IB), MT, 0, PRV, .false., PR, IST, MSG)
        if (IST /= 0) return
        if (PR%OUTP) then
          call ADD_WARN(PIN, '[Substrate] per-process "output" is deprecated; use [output] block (ignored)')
          PR%OUTP = .false.
        end if
        if (PR%EXPON) then
          call ADD_WARN(PIN, '[Substrate] per-process "export" is deprecated; use [output] block (ignored)')
          PR%EXPON = .false.; PR%EXPF = ' '
        end if
        NPROC = NPROC + 1; PIN%PROC(NPROC) = PR
        PIN%PROC(NPROC)%ISTEP = 0
        ISTEP = 0
        SEENS = .true.
        PRVOK = .false.; PRV = PR

      case ('Depo','Etch','Remove','Coat','Expose','Develop','Pattern','Epi','CMP')
        call PARSE_PROC(NM, TXT, BBEG(IB), BEND(IB), MT, IPORD, PRV, PRVOK, PR, IST, MSG)
        if (IST /= 0) return
        if (PR%OUTP) then
          call ADD_WARN(PIN, '['//trim(NM)//'] per-process "output" is deprecated; use [output] block (ignored)')
          PR%OUTP = .false.
        end if
        if (PR%EXPON) then
          call ADD_WARN(PIN, '['//trim(NM)//'] per-process "export" is deprecated; use [output] block (ignored)')
          PR%EXPON = .false.; PR%EXPF = ' '
        end if
        NPROC = NPROC + 1; PIN%PROC(NPROC) = PR
        ISTEP = ISTEP + 1
        PIN%PROC(NPROC)%ISTEP = ISTEP
        IPORD = IPORD + 1
        PRVOK = (trim(NM)=='Depo' .or. trim(NM)=='Epi')
        PRV   = PIN%PROC(NPROC)

      case ('output')
        call PARSE_OUTPUT_BLOCK(TXT, BBEG(IB), BEND(IB), IPORD, PR, IST, MSG)
        if (IST /= 0) return
        NPROC = NPROC + 1; PIN%PROC(NPROC) = PR
        PIN%PROC(NPROC)%ISTEP = ISTEP
        IPORD = IPORD + 1

      case ('Anneal','Implant')

      case default
        IST = 13; MSG = 'unknown block ['//trim(NM)//']'; return
      end select
    end do

    if (.not. SEENM) then
      IST = 14; MSG = 'required [Mesh] block is missing'; return
    end if
    if (.not. allocated(PIN%TITLE)) PIN%TITLE = ''
  end subroutine LOAD_PROC

  !-- Splits the lines into blocks.
  subroutine SPLIT_BLK(TXT, NLIN, NBLK, BNAME, BHDR, BBEG, BEND, IST, MSG)
    character(len=*), intent(in)  :: TXT(:)
    integer,          intent(in)  :: NLIN
    integer,          intent(out) :: NBLK, BHDR(:), BBEG(:), BEND(:)
    character(len=*), intent(out) :: BNAME(:)
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer             :: I, NTOK, CUR
    character(len=LTOK) :: NM, TOK(MAXTOK)
    logical             :: OK

    IST = 0; MSG = ' '; NBLK = 0; CUR = 0
    do I = 1, NLIN
      call BLK_NAME(TXT(I), NM, OK)
      if (OK) then
        if (CUR > 0) BEND(CUR) = I - 1
        NBLK = NBLK + 1
        if (NBLK > size(BNAME)) then; IST=20; MSG='too many blocks'; return; end if
        BNAME(NBLK) = NM
        BHDR(NBLK)  = I
        BBEG(NBLK)  = I + 1
        CUR = NBLK
      else
        if (CUR == 0) then
          call PARSE_LINE(TXT(I), NTOK, TOK)
          if (NTOK > 0) then
            IST = 21; MSG = 'content before first [Block] header'; return
          end if
        end if
      end if
    end do
    if (CUR > 0) BEND(CUR) = NLIN
  end subroutine SPLIT_BLK

  subroutine PARSE_TITLE(TXT, IB, IE, TITLE)
    character(len=*), intent(in) :: TXT(:)
    integer,          intent(in) :: IB, IE
    character(len=:), allocatable, intent(out) :: TITLE
    integer             :: I, NTOK, IS
    character(len=LTOK) :: TOK(MAXTOK)
    character(len=LLINE):: S
    TITLE = ''
    do I = IB, IE
      call PARSE_LINE(TXT(I), NTOK, TOK)
      if (NTOK == 0) cycle
      S = TXT(I)
      IS = index(S, '*')
      if (IS > 0) S = S(:IS-1)
      TITLE = trim(adjustl(S))
      return
    end do
  end subroutine PARSE_TITLE

  subroutine ADD_WARN(PIN, TEXT)
    type(Procin),     intent(inout) :: PIN
    character(len=*), intent(in)    :: TEXT
    character(len=256), allocatable :: TMP(:)
    integer :: N
    if (.not. allocated(PIN%WARN)) allocate(PIN%WARN(8))
    N = PIN%NWARN
    if (N >= size(PIN%WARN)) then
      allocate(TMP(2*size(PIN%WARN))); TMP(1:N) = PIN%WARN(1:N)
      call move_alloc(TMP, PIN%WARN)
    end if
    N = N + 1; PIN%WARN(N) = TEXT; PIN%NWARN = N
  end subroutine ADD_WARN

  !-- Reads the flags of an [output] block.
  subroutine PARSE_OUTPUT_BLOCK(TXT, IB, IE, IPORD, PR, IST, MSG)
    character(len=*), intent(in)  :: TXT(:)
    integer,          intent(in)  :: IB, IE, IPORD
    type(Procrec),    intent(out) :: PR
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: I, K, NTOK
    character(len=LTOK) :: TOK(MAXTOK)
    IST = 0; MSG = ' '
    PR%KIND = KOUTPUT; PR%IPORD = IPORD
    do I = IB, IE
      call PARSE_LINE(TXT(I), NTOK, TOK)
      do K = 1, NTOK
        select case (trim(TOK(K)))
        case ('mesh');   PR%O_MESH   = .true.
        case ('input');  PR%O_INPUT  = .true.
        case ('tetra');  PR%O_TETRA  = .true.
        case ('inhibitor'); PR%O_INHIB = .true.
        case ('export'); PR%O_EXPORT = .true.
        case ('vtu');    PR%O_VTU    = .true.
        case ('vtk');    PR%O_VTU    = .false.
        case ('depofield'); PR%O_DEPOF = .true.
        case ('measure'); PR%O_MEAS  = .true.
        case default
          IST = 140
          MSG = '[output]: unknown keyword '//trim(TOK(K))// &
                ' (mesh/input/tetra/inhibitor/export/vtk/vtu/depofield/measure)'
          return
        end select
      end do
    end do
  end subroutine PARSE_OUTPUT_BLOCK

  subroutine PARSE_MESH(TXT, IB, IE, PIN, IST, MSG)
    character(len=*), intent(in)    :: TXT(:)
    integer,          intent(in)    :: IB, IE
    type(Procin),     intent(inout) :: PIN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer             :: I, NTOK, K, CURAX
    character(len=LTOK) :: TOK(MAXTOK)
    character(len=LTOK) :: AXTOK(MAXTOK*64, 3)
    integer             :: NAX(3)
    logical             :: SEEN(3)

    IST = 0; MSG = ' '; NAX = 0; SEEN = .false.; CURAX = 0
    do I = IB, IE
      call PARSE_LINE(TXT(I), NTOK, TOK)
      if (NTOK == 0) cycle
      if (NTOK == 1 .and. (trim(TOK(1))=='X' .or. trim(TOK(1))=='Y' .or. trim(TOK(1))=='Z')) then
        select case (trim(TOK(1)))
        case ('X'); CURAX = 1; case ('Y'); CURAX = 2; case ('Z'); CURAX = 3
        end select
        if (SEEN(CURAX)) then; IST=30; MSG='duplicate Mesh axis sub-header'; return; end if
        SEEN(CURAX) = .true.
        cycle
      end if
      if (CURAX == 0) then; IST=31; MSG='[Mesh] content before axis sub-header'; return; end if
      do K = 1, NTOK
        NAX(CURAX) = NAX(CURAX) + 1
        AXTOK(NAX(CURAX), CURAX) = TOK(K)
      end do
    end do
    if (.not. all(SEEN)) then; IST=32; MSG='[Mesh] missing axis sub-header'; return; end if

    call PARSE_AXIS('X', AXTOK(:,1), NAX(1), PIN%AXX, IST, MSG); if (IST/=0) return
    call PARSE_AXIS('Y', AXTOK(:,2), NAX(2), PIN%AXY, IST, MSG); if (IST/=0) return
    call PARSE_AXIS('Z', AXTOK(:,3), NAX(3), PIN%AXZ, IST, MSG); if (IST/=0) return
  end subroutine PARSE_MESH

  subroutine PARSE_AXIS(NAME, TOK, NT, AX, IST, MSG)
    character(len=1),   intent(in)  :: NAME
    character(len=*),   intent(in)  :: TOK(:)
    integer,            intent(in)  :: NT
    type(Meshax),       intent(out) :: AX
    integer,            intent(out) :: IST
    character(len=*),   intent(out) :: MSG
    real(DP) :: BRK(MAXSEG+1), T0, DX, L
    type(Meshseg) :: SG(MAXSEG)
    integer  :: NB, NS, I, N, REM, NU
    real(DP) :: TNX

    IST = 0; MSG = ' '; NB = 0; NS = 0
    AX%NAME = NAME
    if (NT < 3) then; IST=40; MSG='axis '//NAME//' needs >= 3 tokens'; return; end if

    if (.not. TOFLT(TOK(1), T0)) then; IST=41; MSG='axis '//NAME//': t0 not real'; return; end if
    NB = 1; BRK(1) = T0

    I = 2
    do while (I <= NT)
      REM = NT - I + 1
      if (REM < 2) then; IST=42; MSG='axis '//NAME//': trailing token'; return; end if
      NU = TRYPINT(TOK(I))
      if (NU > 0) then
        if (TOFLT(TOK(I+1), TNX)) then
          if (.not. (TNX > BRK(NB))) then; IST=43; MSG='axis '//NAME//': breakpoints not increasing'; return; end if
          NS = NS + 1; SG(NS)%N = NU; SG(NS)%DX = 0.0_DP; SG(NS)%HASDX = .false.
          NB = NB + 1; BRK(NB) = TNX
          I = I + 2; cycle
        end if
      end if
      if (REM < 3) then; IST=44; MSG='axis '//NAME//': incomplete segment (need dx n t)'; return; end if
      if (.not. TOFLT(TOK(I), DX)) then; IST=45; MSG='axis '//NAME//': dx not real'; return; end if
      N = TRYSINT(TOK(I+1))
      if (N == 0) then; IST=46; MSG='axis '//NAME//': n must be nonzero int'; return; end if
      if (.not. TOFLT(TOK(I+2), TNX)) then; IST=47; MSG='axis '//NAME//': t_next not real'; return; end if
      L = TNX - BRK(NB)
      if (L <= 0.0_DP) then; IST=48; MSG='axis '//NAME//': breakpoints not increasing'; return; end if
      if (DX == 0.0_DP) then; IST=49; MSG='axis '//NAME//': dx must be non-zero'; return; end if
      NS = NS + 1; SG(NS)%N = N; SG(NS)%DX = DX; SG(NS)%HASDX = .true.
      NB = NB + 1; BRK(NB) = TNX
      I = I + 3
    end do
    if (NB < 2) then; IST=51; MSG='axis '//NAME//': at least one segment'; return; end if

    allocate(AX%BRK(NB), AX%MSG(NS))
    AX%BRK = BRK(1:NB)
    AX%MSG = SG(1:NS)
  end subroutine PARSE_AXIS

  !-- Parses one process block.
  subroutine PARSE_PROC(NM, TXT, IB, IE, MT, IPORD, PRV, PRVOK, PR, IST, MSG)
    character(len=*), intent(in)  :: NM
    character(len=*), intent(in)  :: TXT(:)
    integer,          intent(in)  :: IB, IE, IPORD
    type(Mattab),     intent(in)  :: MT
    type(Procrec),    intent(in)  :: PRV
    logical,          intent(in)  :: PRVOK
    type(Procrec),    intent(out) :: PR
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    type(Kvset)         :: KV
    character(len=LTOK) :: S
    real(DP)            :: V
    integer             :: N
    logical             :: HASL, HASM

    IST = 0; MSG = ' '
    PR%IPORD = IPORD
    call KV_PARSE(TXT, IB, IE, NM, KV, IST, MSG); if (IST/=0) return
    call KV_OUTPUT(KV, NM, PR%OUTP, IST, MSG); if (IST/=0) return
    call KV_EXPORT(KV, NM, PR%EXPON, PR%EXPF, IST, MSG); if (IST/=0) return

    select case (trim(NM))

    case ('Substrate')
      PR%KIND = KSUBST
      call GET1F(KV, 'thickness', NM, V, IST, MSG); if (IST/=0) return
      if (.not. (V>0.0_DP)) then; IST=60; MSG='[Substrate] thickness must be > 0'; return; end if
      PR%THICK = V
      call GETMAT(KV, 'material', NM, MT, .false., PR%MATID, IST, MSG); if (IST/=0) return
      call CHKKEYS(KV, (/'thickness','material '/), NM, IST, MSG); if (IST/=0) return

    case ('Coat')
      PR%KIND = KCOAT
      call GET1F(KV, 'thickness', NM, V, IST, MSG); if (IST/=0) return
      if (.not. (V>0.0_DP)) then; IST=61; MSG='[Coat] thickness must be > 0'; return; end if
      PR%THICK = V
      if (KV_HAS(KV,'material')) then
        call GETMAT(KV, 'material', NM, MT, .true., PR%MATID, IST, MSG); if (IST/=0) return
      else
        call GETMAT(KV, 'resist',   NM, MT, .true., PR%MATID, IST, MSG); if (IST/=0) return
      end if
      call CHKKEYS(KV, (/'thickness','material ','resist   '/), NM, IST, MSG); if (IST/=0) return

    case ('Depo','Epi')
      call PARSE_DEPO_EPI(); if (IST/=0) return
    case ('Etch')
      call PARSE_ETCH(); if (IST/=0) return
    case ('CMP')
      PR%KIND = KCMP
      if (KV_HAS(KV,'ztop')) then
        call GET1F(KV,'ztop',NM,V,IST,MSG); if (IST/=0) return
        PR%ZTOP = V
      end if
      if (KV_HAS(KV,'thickness')) then
        call GET1F(KV,'thickness',NM,V,IST,MSG); if (IST/=0) return
        if (V <= 0.0_DP) then; IST=71; MSG='[CMP] thickness must be > 0'; return; end if
        PR%CMPTH = V
      end if
      if (PR%ZTOP < 0.0_DP .and. PR%CMPTH < 0.0_DP) then
        IST=72; MSG='[CMP] requires ztop or thickness'; return
      end if
      call CHKKEYS(KV, (/'ztop     ','thickness'/), NM, IST, MSG)
      if (IST/=0) return

    case ('Remove')
      PR%KIND = KREMOV
      HASL = KV_HAS(KV,'layer'); HASM = KV_HAS(KV,'material')
      if (HASL .and. HASM) then; IST=65; MSG='[Remove] specify layer or material, not both'; return; end if
      if (.not.HASL .and. .not.HASM) then; IST=66; MSG='[Remove] requires layer or material'; return; end if
      if (HASL) then
        call GET1I(KV,'layer',NM,N,IST,MSG); if (IST/=0) return
        if (N<=0) then; IST=67; MSG='[Remove] layer must be > 0'; return; end if
        PR%LAYR = N
      else
        call GETMAT(KV,'material',NM,MT,.true.,PR%MATID,IST,MSG); if (IST/=0) return
      end if
      if (KV_HAS(KV,'mask')) then
        call GETS(KV,'mask',NM,S,IST,MSG); if (IST/=0) return; PR%MASK = S
      end if
      call CHKKEYS(KV, (/'layer   ','material','mask    '/), NM, IST, MSG)
      if (IST/=0) return

    case ('Expose')
      call PARSE_EXPOSE(); if (IST/=0) return
    case ('Develop')
      call PARSE_DEVELOP(); if (IST/=0) return
    case ('Pattern')
      PR%KIND = KPATRN
      call GET1F(KV,'thickness',NM,V,IST,MSG); if (IST/=0) return
      if (.not.(V>0.0_DP)) then; IST=79; MSG='[Pattern] thickness must be > 0'; return; end if
      PR%THICK = V
      PR%RATE = V; PR%TIME = 1.0_DP
      call GETMAT(KV,'material',NM,MT,.true.,PR%MATID,IST,MSG); if (IST/=0) return
      call GETS(KV,'mask',NM,S,IST,MSG); if (IST/=0) return
      if (len_trim(S)==0) then; IST=80; MSG='[Pattern] mask filename empty'; return; end if
      PR%MASK = S
      call GETS(KV,'tone',NM,S,IST,MSG); if (IST/=0) return
      if (trim(S)=='posi') then; PR%ITONE=TPOSI
      else if (trim(S)=='nega') then; PR%ITONE=TNEGA
      else; IST=81; MSG='[Pattern] tone must be posi|nega'; return; end if
      call CHKKEYS(KV, (/'thickness','material ','mask     ','tone     '/), NM, IST, MSG)
      if (IST/=0) return

    case default
      IST = 90; MSG = 'internal: unhandled process block'; return
    end select
  contains
    subroutine PARSE_DEPO_EPI()
        PR%KIND = KDEPO; PR%IDELT = 1
        if (KV_HAS(KV,'same')) then
          block
            integer :: js
            js = KV_FIND(KV,'same')
            if (KV%NV(js) /= 0) then
              IST=170; MSG='['//trim(NM)//'] same is a bare flag'; return
            end if
            KV%USED(js) = .true.
          end block
          if (.not. PRVOK) then
            IST=171
            MSG='['//trim(NM)//'] same requires the previous block to be [Depo]/[Epi]'// &
                ' (only [output] may come between)'
            return
          end if
          if (KV_HAS(KV,'material')) then
            IST=172; MSG='['//trim(NM)//'] same and material cannot be used together'; return
          end if
          PR = PRV
          PR%SAME  = .true.
          PR%KIND  = KDEPO; PR%IDELT = 1
          PR%OUTP  = .false.; PR%EXPON = .false.; PR%EXPF = ' '
          call KV_OUTPUT(KV, NM, PR%OUTP, IST, MSG); if (IST/=0) return
        else
          call GETMAT(KV, 'material', NM, MT, .false., PR%MATID, IST, MSG); if (IST/=0) return
          call GET1F(KV,'rate',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=101; MSG='[Depo] rate must be > 0'; return; end if
          PR%RATE = V
        end if
        if (KV_HAS(KV,'rate') .and. PR%SAME) then
          call GET1F(KV,'rate',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=101; MSG='[Depo] rate must be > 0'; return; end if
          PR%RATE = V
        end if
        if (KV_HAS(KV,'time') .or. .not.PR%SAME) then
          call GET1F(KV,'time',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=102; MSG='[Depo] time must be > 0'; return; end if
          PR%TIME = V
        end if
        if (KV_HAS(KV,'mask'))      then; call GETS (KV,'mask',     NM,S,IST,MSG);      if (IST/=0) return; PR%MASK = S; end if
        PR%ETA = 0
        if (KV_HAS(KV,'growth')) then
          block
            integer :: jg, kg
            jg = KV_FIND(KV,'growth')
            if (KV%NV(jg) /= 3) then; IST=175; MSG='['//trim(NM)//'] growth expects 3 values (x y z)'; return; end if
            do kg=1,3
              if (.not. TOFLT(KV%VAL(kg,jg), V)) then; IST=176; MSG='['//trim(NM)//'] growth not real'; return; end if
              if (V < 0.0_DP) then; IST=177; MSG='['//trim(NM)//'] growth must be >= 0'; return; end if
              PR%GRW(kg) = V
            end do
            if (.not.(maxval(PR%GRW) > 0.0_DP)) then; IST=178; MSG='['//trim(NM)//'] growth: at least one value must be > 0'; return; end if
            KV%USED(jg) = .true.
          end block
        end if
        if (KV_HAS(KV,'shape')) then
          call GETS(KV,'shape',NM,S,IST,MSG); if (IST/=0) return
          if (trim(S)=='ellipsoid') then; PR%GSHP = 0
          else if (trim(S)=='octahedron') then; PR%GSHP = 1
          else; IST=179; MSG='['//trim(NM)//'] shape must be ellipsoid|octahedron'; return; end if
        end if
        if (KV_HAS(KV,'dt')) then
          call GET1F(KV,'dt', NM,V,IST,MSG); if (IST/=0) return; PR%DT = V
        else if (.not. PR%SAME) then
          PR%DT = PR%TIME / 10.0_DP
        end if
        if (KV_HAS(KV,'ztop'))      then; call GET1F(KV,'ztop',     NM,V,IST,MSG);      if (IST/=0) return; PR%ZTOP= V; end if
        if (KV_HAS(KV,'seed')) then
          block
            integer :: js, ks, mid
            js = KV_FIND(KV,'seed')
            PR%NSEED = min(KV%NV(js), 8)
            if (PR%NSEED < 1) then; IST=148; MSG='[Epi] seed needs >=1 material'; return; end if
            do ks=1,PR%NSEED
              mid = RESOLVE(MT, KV%VAL(ks,js))
              if (mid < 0) then; IST=131; MSG='[Epi] seed material lookup failed: '//trim(KV%VAL(ks,js)); return; end if
              PR%SEEDMAT(ks) = mid
            end do
            KV%USED(js) = .true.
          end block
        end if
        if (trim(NM)=='Epi' .and. .not.PR%SAME) then
          if (PR%NSEED < 1) then; IST=145; MSG='[Epi] requires seed <material...>'; return; end if
        end if
        call QEPSOPT(KV, NM, PR, IST, MSG); if (IST/=0) return
        call MPOPT(KV, NM, PR, IST, MSG); if (IST/=0) return       ! [v10] MP-method
        if (KV_HAS(KV,'field-interval')) then
          call GET1F(KV,'field-interval',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=157; MSG='['//trim(NM)//'] field-interval must be > 0'; return; end if
          PR%FLDINT = V
        end if
        call KV_FLUCT(KV, NM, .true., PR, IST, MSG); if (IST/=0) return
        call CHKKEYS(KV, (/'material      ','rate          ','time          ', &
                           'mask          ','dt            ','qeps          ', &
                           'ztop          ','seed          ','field-interval', &
                           'same          ','growth        ','shape         '/), NM, IST, MSG)
        if (IST/=0) return

    end subroutine PARSE_DEPO_EPI
    subroutine PARSE_ETCH()
        PR%KIND = KETCH; PR%IDELT = -1
        HASL = KV_HAS(KV,'layers'); HASM = KV_HAS(KV,'materials')
        if (HASL .and. HASM) then
          IST=154; MSG='[Etch] specify layers or materials, not both'; return
        end if
        if (.not.HASL .and. .not.HASM) then
          IST=150; MSG='[Etch] requires layers or materials'; return
        end if
        if (HASL) then
          call GETNI_RATE(KV, 'layers', NM, PR%LAYRS, PR%LRATE, PR%NLAYR, IST, MSG); if (IST/=0) return
          if (PR%NLAYR < 1) then; IST=150; MSG='[Etch] layers needs >=1 LN'; return; end if
          do N = 1, PR%NLAYR
            if (PR%LAYRS(N) <= 0) then; IST=151; MSG='[Etch] layer must be > 0'; return; end if
          end do
          PR%LAYR = PR%LAYRS(1)
          PR%RATE = maxval(PR%LRATE(1:PR%NLAYR))
        else
          call GETMATS(KV, 'materials', NM, MT, PR%MATIDS, PR%MRATE, PR%NMATID, IST, MSG); if (IST/=0) return
          PR%RATE = 1.0_DP
        end if
        call GET1F(KV,'time',NM,V,IST,MSG); if (IST/=0) return
        if (.not.(V>0.0_DP)) then; IST=102; MSG='[Etch] time must be > 0'; return; end if
        PR%TIME = V
        if (KV_HAS(KV,'mask'))      then; call GETS (KV,'mask',     NM,S,IST,MSG);      if (IST/=0) return; PR%MASK = S; end if
        PR%ETA = -1
        PR%DIR = (/ 0.0_DP, 0.0_DP, -1.0_DP /)
        if (KV_HAS(KV,'dt')) then
          call GET1F(KV,'dt', NM,V,IST,MSG); if (IST/=0) return; PR%DT = V
        else
          PR%DT = PR%TIME / 10.0_DP
        end if
        if (KV_HAS(KV,'eta'))       then
          call GET1F(KV,'eta',      NM,V,IST,MSG);      if (IST/=0) return
          if (V < 0.0_DP .or. V > 1.0_DP) then; IST=105; MSG='[Etch] eta must be in [0,1] (0=isotropic, 1=anisotropic, mixed otherwise)'; return; end if
          PR%ETA = V; end if
        call QEPSOPT(KV, NM, PR, IST, MSG); if (IST/=0) return
        call MPOPT(KV, NM, PR, IST, MSG); if (IST/=0) return       ! [v10] MP-method
        if (KV_HAS(KV,'field-interval')) then
          call GET1F(KV,'field-interval',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=157; MSG='[Etch] field-interval must be > 0'; return; end if
          PR%FLDINT = V
        end if
        if (KV_HAS(KV,'chk-time')) then
          call GET1F(KV,'chk-time',NM,V,IST,MSG); if (IST/=0) return
          if (V < 0.0_DP) then
            IST=174; MSG='[Etch] chk-time must be >= 0'; return
          end if
          PR%CHKTIME = nint(V)
        end if
        call KV_FLUCT(KV, NM, .false., PR, IST, MSG); if (IST/=0) return
        call CHKKEYS(KV, (/'layers        ','materials     ','time          ', &
                           'mask          ','dt            ','eta           ', &
                           'qeps          ','field-interval','chk-time      '/), NM, IST, MSG)
        if (IST/=0) return

    end subroutine PARSE_ETCH
    subroutine PARSE_EXPOSE()
        PR%KIND = KEXPOS
        call GETS(KV,'mask',NM,S,IST,MSG); if (IST/=0) return
        if (len_trim(S)==0) then; IST=68; MSG='[Expose] mask filename empty'; return; end if
        PR%MASK = S
        call GETS(KV,'tone',NM,S,IST,MSG); if (IST/=0) return
        if (trim(S)=='posi') then; PR%ITONE=TPOSI
        else if (trim(S)=='nega') then; PR%ITONE=TNEGA
        else; IST=69; MSG='[Expose] tone must be posi|nega'; return; end if
        block
          logical :: HR, HW, HN, HD
          integer :: NOPT
          HR = KV_HAS(KV,'rate')
          HW = KV_HAS(KV,'wavelength'); HN = KV_HAS(KV,'NA'); HD = KV_HAS(KV,'dose')
          NOPT = 0
          if (HW) NOPT = NOPT + 1
          if (HN) NOPT = NOPT + 1
          if (HD) NOPT = NOPT + 1
          if (HR .and. NOPT > 0) then
            IST=158; MSG='[Expose] specify rate or (wavelength NA dose), not both'; return
          end if
          if (.not.HR .and. NOPT == 0) then
            IST=159; MSG='[Expose] requires rate or (wavelength NA dose)'; return
          end if
          if (NOPT > 0 .and. NOPT < 3) then
            IST=160; MSG='[Expose] wavelength, NA and dose must be given together'; return
          end if
          if (HR) then
            call GET1F(KV,'rate',NM,V,IST,MSG); if (IST/=0) return
            if (.not.(V>0.0_DP)) then; IST=73; MSG='[Expose] rate must be > 0'; return; end if
            PR%RATE = V
          else
            call GET1F(KV,'wavelength',NM,V,IST,MSG); if (IST/=0) return
            if (.not.(V>0.0_DP)) then; IST=70; MSG='[Expose] wavelength must be > 0'; return; end if
            PR%WAVELN = V
            call GET1F(KV,'dose',NM,V,IST,MSG); if (IST/=0) return
            if (.not.(V>0.0_DP)) then; IST=71; MSG='[Expose] dose must be > 0'; return; end if
            PR%DOSE = V
            call GET1F(KV,'NA',NM,V,IST,MSG); if (IST/=0) return
            if (.not.(V>0.0_DP)) then; IST=72; MSG='[Expose] NA must be > 0'; return; end if
            PR%ANA = V
            PR%RATE = 1.0_DP
          end if
        end block
        if (KV_HAS(KV,'rate_min')) then
          call GET1F(KV,'rate_min',NM,PR%RATMN,IST,MSG); if (IST/=0) return
          if (.not.(PR%RATMN>0.0_DP)) then; IST=74; MSG='[Expose] rate_min must be > 0'; return; end if
        else
          PR%RATMN = 1.0d-3
        end if
        if (.not.(PR%RATMN < PR%RATE)) then; IST=75; MSG='[Expose] rate_min must be < rate'; return; end if
        call CHKKEYS(KV, (/'mask      ','tone      ','wavelength','dose      ', &
                           'NA        ','rate      ','rate_min  '/), NM, IST, MSG)
        if (IST/=0) return

    end subroutine PARSE_EXPOSE
    subroutine PARSE_DEVELOP()
        PR%KIND = KDEVEL
        call GET1F(KV,'time',NM,V,IST,MSG); if (IST/=0) return
        if (.not.(V>0.0_DP)) then; IST=76; MSG='[Develop] time must be > 0'; return; end if
        PR%TIME = V
        if (KV_HAS(KV,'dt')) then
          call GET1F(KV,'dt',NM,V,IST,MSG); if (IST/=0) return
          if (.not.(V>0.0_DP)) then; IST=77; MSG='[Develop] dt must be > 0'; return; end if
          if (V > PR%TIME) then; IST=78; MSG='[Develop] dt must be <= time'; return; end if
          PR%DT = V
        else
          PR%DT = PR%TIME / 10.0_DP
        end if
        call QEPSOPT(KV, NM, PR, IST, MSG); if (IST/=0) return
        call MPOPT(KV, NM, PR, IST, MSG); if (IST/=0) return       ! [v10] MP-method
        call ALEPSOPT(KV, NM, PR, IST, MSG); if (IST/=0) return
        call CHKKEYS(KV, (/'time ','dt   ','qeps ','aleps'/), NM, IST, MSG); if (IST/=0) return

    end subroutine PARSE_DEVELOP
  end subroutine PARSE_PROC

  subroutine MPOPT(KV, NM, PR, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    type(Procrec),    intent(inout) :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J, K, C, NF
    character(len=LTOK) :: KY
    IST = 0; MSG = ' '; NF = 0
    do J = 1, KV%NKV
      KY = KV%KEY(J)
      do K = 1, len_trim(KY)
        C = iachar(KY(K:K))
        if (C >= iachar('A') .and. C <= iachar('Z')) KY(K:K) = achar(C + 32)
      end do
      if (trim(KY) /= 'mp-method') cycle
      NF = NF + 1
      if (NF > 1) then
        IST = 110; MSG = '['//trim(NM)//'] duplicate key MP-method'; return
      end if
      if (KV%NV(J) /= 0) then
        IST = 173; MSG = '['//trim(NM)//'] MP-method is a bare flag'; return
      end if
      KV%USED(J) = .true.
      PR%MPMETH = .true.
    end do
  end subroutine MPOPT
  subroutine QEPSOPT(KV, NM, PR, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    type(Procrec),    intent(inout) :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    real(DP) :: V
    IST = 0; MSG = ' '
    if (.not. KV_HAS(KV,'qeps')) then; PR%QEPSD = -1.0_DP; return; end if
    call GET1F(KV,'qeps',NM,V,IST,MSG); if (IST/=0) return
    if (.not.(V>0.0_DP)) then; IST=107; MSG='['//trim(NM)//'] qeps must be > 0'; return; end if
    PR%QEPSD = V
  end subroutine QEPSOPT

  subroutine ALEPSOPT(KV, NM, PR, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    type(Procrec),    intent(inout) :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    real(DP) :: V
    IST = 0; MSG = ' '
    if (.not. KV_HAS(KV,'aleps')) then; PR%ALEPSD = -1.0_DP; return; end if
    call GET1F(KV,'aleps',NM,V,IST,MSG); if (IST/=0) return
    if (.not.(V>0.0_DP)) then; IST=108; MSG='['//trim(NM)//'] aleps must be > 0'; return; end if
    PR%ALEPSD = V
  end subroutine ALEPSOPT

  subroutine KV_PARSE(TXT, IB, IE, NM, KV, IST, MSG)
    character(len=*), intent(in)  :: TXT(:), NM
    integer,          intent(in)  :: IB, IE
    type(Kvset),      intent(out) :: KV
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer             :: I, NTOK, K, J
    character(len=LTOK) :: TOK(MAXTOK)
    IST = 0; MSG = ' '; KV%NKV = 0
    do I = IB, IE
      call PARSE_LINE(TXT(I), NTOK, TOK)
      if (NTOK == 0) cycle
      if (trim(TOK(1)) /= 'fluct') then
        do J = 1, KV%NKV
          if (trim(KV%KEY(J)) == trim(TOK(1))) then
            IST = 110; MSG = '['//trim(NM)//'] duplicate key '//trim(TOK(1)); return
          end if
        end do
      end if
      KV%NKV = KV%NKV + 1
      if (KV%NKV > MAXKV) then; IST=111; MSG='too many keys'; return; end if
      KV%KEY(KV%NKV) = TOK(1)
      KV%LN(KV%NKV)  = I
      KV%NV(KV%NKV)  = NTOK - 1
      do K = 2, NTOK
        if (K-1 <= MAXVT) KV%VAL(K-1, KV%NKV) = TOK(K)
      end do
    end do
  end subroutine KV_PARSE

  integer function KV_FIND(KV, KEY)
    type(Kvset),      intent(in) :: KV
    character(len=*), intent(in) :: KEY
    integer :: J
    KV_FIND = -1
    do J = 1, KV%NKV
      if (trim(KV%KEY(J)) == trim(KEY)) then; KV_FIND = J; return; end if
    end do
  end function KV_FIND

  logical function KV_HAS(KV, KEY)
    type(Kvset),      intent(in) :: KV
    character(len=*), intent(in) :: KEY
    KV_HAS = (KV_FIND(KV, KEY) > 0)
  end function KV_HAS

  subroutine KV_OUTPUT(KV, NM, OUTP, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    logical,          intent(out)   :: OUTP
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J
    IST = 0; MSG = ' '; OUTP = .false.
    J = KV_FIND(KV, 'output')
    if (J < 0) return
    if (KV%NV(J) /= 0) then; IST=112; MSG='['//trim(NM)//'] output is a bare flag'; return; end if
    OUTP = .true.
    KV%USED(J) = .true.
  end subroutine KV_OUTPUT

  subroutine KV_EXPORT(KV, NM, ON, FN, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    logical,          intent(out)   :: ON
    character(len=*), intent(out)   :: FN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J
    IST=0; MSG=' '; ON=.false.; FN=' '
    J = KV_FIND(KV, 'export')
    if (J < 0) return
    if (KV%NV(J) == 0) then
      FN = ' '
    else if (KV%NV(J) == 1) then
      FN = KV%VAL(1,J)
    else
      IST=131; MSG='['//trim(NM)//'] export expects 0 or 1 value'; return
    end if
    ON = .true.
    KV%USED(J) = .true.
  end subroutine KV_EXPORT

  subroutine GET1F(KV, KEY, NM, V, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    real(DP),         intent(out)   :: V
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J
    IST = 0; MSG = ' '; V = 0.0_DP
    J = KV_FIND(KV, KEY)
    if (J < 0) then; IST=120; MSG='['//trim(NM)//'] missing key '//trim(KEY); return; end if
    if (KV%NV(J) /= 1) then; IST=121; MSG='['//trim(NM)//'] '//trim(KEY)//' expects 1 value'; return; end if
    if (.not. TOFLT(KV%VAL(1,J), V)) then; IST=122; MSG='['//trim(NM)//'] '//trim(KEY)//' not real'; return; end if
    KV%USED(J) = .true.
  end subroutine GET1F

  subroutine GET1I(KV, KEY, NM, N, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    integer,          intent(out)   :: N
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J, IOS
    IST = 0; MSG = ' '; N = 0
    J = KV_FIND(KV, KEY)
    if (J < 0) then; IST=123; MSG='['//trim(NM)//'] missing key '//trim(KEY); return; end if
    if (KV%NV(J) /= 1) then; IST=124; MSG='['//trim(NM)//'] '//trim(KEY)//' expects 1 value'; return; end if
    read(KV%VAL(1,J), *, iostat=IOS) N
    if (IOS /= 0) then; IST=125; MSG='['//trim(NM)//'] '//trim(KEY)//' not integer'; return; end if
    KV%USED(J) = .true.
  end subroutine GET1I

  subroutine GETNI_RATE(KV, KEY, NM, V, R, NOUT, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    integer,          intent(out)   :: V(:)
    real(DP),         intent(out)   :: R(:)
    integer,          intent(out)   :: NOUT, IST
    character(len=*), intent(out)   :: MSG
    integer :: J, K, IOS, ip
    character(len=LTOK) :: TK
    IST = 0; MSG = ' '; NOUT = 0; V = -1; R = 1.0_DP
    J = KV_FIND(KV, KEY)
    if (J < 0) then; IST=126; MSG='['//trim(NM)//'] missing key '//trim(KEY); return; end if
    if (KV%NV(J) < 1) then; IST=127; MSG='['//trim(NM)//'] '//trim(KEY)//' needs >=1 value'; return; end if
    if (KV%NV(J) > size(V)) then; IST=127; MSG='['//trim(NM)//'] '//trim(KEY)//' too many values'; return; end if
    do K = 1, KV%NV(J)
      TK = adjustl(KV%VAL(K,J))
      ip = index(TK, '%')
      if (ip <= 0) then
        read(TK, *, iostat=IOS) V(K)
        if (IOS /= 0) then; IST=128; MSG='['//trim(NM)//'] '//trim(KEY)//' not integer'; return; end if
        R(K) = 1.0_DP
      else                                                ! LN%rate
        read(TK(1:ip-1), *, iostat=IOS) V(K)
        if (IOS /= 0) then; IST=128; MSG='['//trim(NM)//'] '//trim(KEY)//' LN not integer'; return; end if
        read(TK(ip+1:), *, iostat=IOS) R(K)
        if (IOS /= 0) then; IST=152; MSG='['//trim(NM)//'] '//trim(KEY)//' rate not real'; return; end if
        if (.not.(R(K) > 0.0_DP)) then; IST=153; MSG='['//trim(NM)//'] '//trim(KEY)//' rate must be > 0'; return; end if
      end if
    end do
    NOUT = KV%NV(J)
    KV%USED(J) = .true.
  end subroutine GETNI_RATE

  subroutine GETMATS(KV, KEY, NM, MT, MIDS, MRAT, NOUT, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    type(Mattab),     intent(in)    :: MT
    integer,          intent(out)   :: MIDS(:), NOUT, IST
    real(DP),         intent(out)   :: MRAT(:)
    character(len=*), intent(out)   :: MSG
    integer :: J, K, MID, ip, IOS
    character(len=LTOK) :: TK
    IST = 0; MSG = ' '; NOUT = 0; MIDS = -1; MRAT = 1.0_DP
    J = KV_FIND(KV, KEY)
    if (J < 0) then; IST=126; MSG='['//trim(NM)//'] missing key '//trim(KEY); return; end if
    if (KV%NV(J) < 1) then; IST=127; MSG='['//trim(NM)//'] '//trim(KEY)//' needs >=1 value'; return; end if
    if (KV%NV(J) > size(MIDS)) then; IST=127; MSG='['//trim(NM)//'] '//trim(KEY)//' too many values'; return; end if
    do K = 1, KV%NV(J)
      TK = adjustl(KV%VAL(K,J))
      ip = index(TK, '%')
      if (ip > 0) then
        read(TK(ip+1:), *, iostat=IOS) MRAT(K)
        if (IOS /= 0) then
          IST=152; MSG='['//trim(NM)//'] '//trim(KEY)//' rate not real'; return
        end if
        if (.not.(MRAT(K) > 0.0_DP)) then
          IST=153; MSG='['//trim(NM)//'] '//trim(KEY)//' rate must be > 0'; return
        end if
        TK = TK(1:ip-1)
      end if
      MID = RESOLVE(MT, TK)
      if (MID < 0) then
        IST=131; MSG='['//trim(NM)//'] material lookup failed: '//trim(TK); return
      end if
      if (ISVACM(MID)) then
        IST=132; MSG='['//trim(NM)//'] cannot target vacant material: '//trim(TK); return
      end if
      MIDS(K) = MID
    end do
    NOUT = KV%NV(J)
    KV%USED(J) = .true.
  end subroutine GETMATS

  subroutine GETS(KV, KEY, NM, S, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    character(len=*), intent(out)   :: S
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J
    IST = 0; MSG = ' '; S = ' '
    J = KV_FIND(KV, KEY)
    if (J < 0) then; IST=129; MSG='['//trim(NM)//'] missing key '//trim(KEY); return; end if
    if (KV%NV(J) /= 1) then; IST=130; MSG='['//trim(NM)//'] '//trim(KEY)//' expects 1 value'; return; end if
    S = KV%VAL(1,J)
    KV%USED(J) = .true.
  end subroutine GETS

  subroutine GETMAT(KV, KEY, NM, MT, VETO_VAC, MID, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: KEY, NM
    type(Mattab),     intent(in)    :: MT
    logical,          intent(in)    :: VETO_VAC
    integer,          intent(out)   :: MID
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    character(len=LTOK) :: S
    call GETS(KV, KEY, NM, S, IST, MSG); if (IST/=0) return
    MID = RESOLVE(MT, S)
    if (MID < 0) then; IST=131; MSG='['//trim(NM)//'] material lookup failed: '//trim(S); return; end if
    if (VETO_VAC .and. ISVACM(MID)) then
      IST = 132; MSG = '['//trim(NM)//'] cannot target vacant material'; return
    end if
  end subroutine GETMAT

  subroutine KV_FLUCT(KV, NM, ISDEPO, PR, IST, MSG)
    type(Kvset),      intent(inout) :: KV
    character(len=*), intent(in)    :: NM
    logical,          intent(in)    :: ISDEPO
    type(Procrec),    intent(inout) :: PR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: J, N, IOS, LNV, OF
    logical :: OKL
    IST = 0; MSG = ' '
    do J = 1, KV%NKV
      if (trim(KV%KEY(J)) /= 'fluct') cycle
      KV%USED(J) = .true.
      if (PR%NFLC >= size(PR%FLN)) then; IST=181; MSG='['//trim(NM)//'] too many fluct lines'; return; end if
      if (ISDEPO) then
        if (KV%NV(J) /= 4) then; IST=182; MSG='['//trim(NM)//'] fluct needs: file NAME rrms V'; return; end if
        OF = 0; LNV = 0
      else
        if (KV%NV(J) /= 5) then; IST=182; MSG='['//trim(NM)//'] fluct needs: LN file NAME rrms V'; return; end if
        OF = 1
        read(KV%VAL(1,J),*,iostat=IOS) LNV
        if (IOS/=0 .or. LNV < 1) then; IST=183; MSG='['//trim(NM)//'] fluct: bad LN'; return; end if
        if (PR%NLAYR > 0) then
          OKL = .false.
          do N = 1, PR%NLAYR
            if (PR%LAYRS(N) == LNV) OKL = .true.
          end do
          if (.not.OKL) then; IST=183; MSG='['//trim(NM)//'] fluct: LN not in layers'; return; end if
        end if
      end if
      if (trim(KV%VAL(OF+1,J)) /= 'file' .or. trim(KV%VAL(OF+3,J)) /= 'rrms') then
        IST=184; MSG='['//trim(NM)//'] fluct: expected ... file NAME rrms V'; return
      end if
      PR%NFLC = PR%NFLC + 1
      PR%FLN(PR%NFLC)   = LNV
      PR%FFILE(PR%NFLC) = KV%VAL(OF+2,J)
      read(KV%VAL(OF+4,J),*,iostat=IOS) PR%FRRMS(PR%NFLC)
      if (IOS/=0 .or. PR%FRRMS(PR%NFLC) < 0.0_DP) then; IST=185; MSG='['//trim(NM)//'] fluct: bad rrms'; return; end if
    end do
  end subroutine KV_FLUCT

  subroutine CHKKEYS(KV, ALLOWED, NM, IST, MSG)
    type(Kvset),      intent(in)  :: KV
    character(len=*), intent(in)  :: ALLOWED(:), NM
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: J, K
    logical :: OK
    IST = 0; MSG = ' '
    do J = 1, KV%NKV
      if (KV%USED(J)) cycle
      if (trim(KV%KEY(J)) == 'output') cycle
      OK = .false.
      do K = 1, size(ALLOWED)
        if (trim(ALLOWED(K)) == trim(KV%KEY(J))) then; OK = .true.; exit; end if
      end do
      if (.not. OK) then
        IST = 133; MSG = '['//trim(NM)//'] unknown key '//trim(KV%KEY(J)); return
      end if
    end do
  end subroutine CHKKEYS

  logical function TOFLT(TOK, V)
    character(len=*), intent(in)  :: TOK
    real(DP),         intent(out) :: V
    integer :: IOS
    TOFLT = .false.; V = 0.0_DP
    read(TOK, *, iostat=IOS) V
    if (IOS /= 0) return
    if (V /= V) return                 ! NaN
    if (V > huge(1.0_DP) .or. V < -huge(1.0_DP)) return  ! inf
    TOFLT = .true.
  end function TOFLT

  integer function TRYPINT(TOK)
    character(len=*), intent(in) :: TOK
    integer :: I, L, IC, N
    TRYPINT = -1
    L = len_trim(TOK)
    if (L == 0) return
    N = 0
    do I = 1, L
      IC = iachar(TOK(I:I))
      if (IC < 48 .or. IC > 57) return
      N = N*10 + (IC - 48)
    end do
    if (N >= 1) TRYPINT = N
  end function TRYPINT

  integer function TRYSINT(TOK)
    character(len=*), intent(in) :: TOK
    character(len=:), allocatable :: B
    integer :: P, S
    TRYSINT = 0
    B = trim(adjustl(TOK))
    if (len(B) == 0) return
    S = 1
    if (B(1:1) == '-') then
      S = -1
      if (len(B) == 1) return
      B = B(2:)
    end if
    P = TRYPINT(B)
    if (P >= 1) TRYSINT = S * P
  end function TRYSINT

end module Inp_process
