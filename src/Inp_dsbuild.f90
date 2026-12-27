!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_dsbuild
  !-- Input based on a *.ds file (field of the development rate): builds the mesh and the processes.
  use Kinds
  use Const_topo
  use Pre_types,   only: Procin, Procrec, Meshax, Meshseg, DSData, DSLayout, Mattab
  use Inp_common,  only: PARSE_LINE, MAXTOK, LTOK, LWR, RDF
  use Inp_mattab,  only: RESOLVE, HASNAM
  use Inp_dsfile,  only: LOAD_DS_FILE
  implicit none
  private
  public :: IS_DSFILE_INPUT, BUILD_DS_PROCESS_INPUT

  integer, parameter :: MAXLN_ = 20000
  integer, parameter :: LLINE  = 512
  integer, parameter :: NSUBL  = 2
  integer, parameter :: NVACL  = 2

  type DSInput
    character(len=:), allocatable :: TITLE, SUBMAT, DSFN
    real(DP) :: SUBTHK = 0.0_DP
    real(DP) :: DTIME  = 0.0_DP
    real(DP) :: DDT    = 0.0_DP
    real(DP) :: DQEPS  = -1.0_DP
    logical  :: DOUT   = .false.
  end type DSInput

contains

  !-- True if the input has a [DSFile] block.
  logical function IS_DSFILE_INPUT(PATH)
    character(len=*), intent(in) :: PATH
    integer  :: IU, IOS, IB, IE
    logical  :: EX
    character(len=LLINE) :: RAW, S
    IS_DSFILE_INPUT = .false.
    inquire(file=PATH, exist=EX); if (.not. EX) return
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) return
    do
      read(IU,'(A)',iostat=IOS) RAW
      if (IOS /= 0) exit
      S = adjustl(RAW)
      if (len_trim(S) == 0) cycle
      if (S(1:1) == '[') then
        IB = 2; IE = index(S, ']')
        if (IE > IB) then
          if (LWR(trim(adjustl(S(IB:IE-1)))) == 'dsfile') then
            IS_DSFILE_INPUT = .true.; close(IU); return
          end if
        end if
      end if
    end do
    close(IU)
  end function IS_DSFILE_INPUT

  !-- Builds the process input from an input based on a *.ds file.
  subroutine BUILD_DS_PROCESS_INPUT(PATH, MT, PIN, DS, LAY, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Mattab),     intent(in)  :: MT
    type(Procin),     intent(out) :: PIN
    type(DSData),     intent(out) :: DS
    type(DSLayout),   intent(out) :: LAY
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    type(DSInput)        :: DSIN
    character(len=LLINE) :: DSPATH
    integer  :: SUBID, RESID, NZ
    real(DP) :: RTHK
    logical  :: EX

    IST = 0; MSG = ' '

    call PARSE_DS_INPUT(PATH, DSIN, IST, MSG); if (IST /= 0) return

    DSPATH = trim(DIRPART(PATH))//trim(DSIN%DSFN)
    inquire(file=DSPATH, exist=EX)
    if (.not. EX) then
      inquire(file=trim(DSIN%DSFN), exist=EX)
      if (EX) then; DSPATH = DSIN%DSFN
      else; IST=20; MSG='.ds file not found: '//trim(DSIN%DSFN); return; end if
    end if
    call LOAD_DS_FILE(trim(DSPATH), DS, IST, MSG); if (IST /= 0) return
    NZ = DS%NZ

    !-- Mesh / layout
    call BUILD_MESH_FROM_DS(DS, DSIN%SUBTHK, PIN%AXX, PIN%AXY, PIN%AXZ)
    call DS_LAYER_LAYOUT(DS, LAY)

    SUBID = RESOLVE(MT, DSIN%SUBMAT)
    if (SUBID < 0) then; IST=21; MSG='[Substrate] material lookup failed'; return; end if
    if (HASNAM(MT, 'Photoresist')) then
      RESID = RESOLVE(MT, 'Photoresist')
    else
      RESID = SUBID
    end if
    RTHK = sum(DS%DZ)

    PIN%TITLE = DSIN%TITLE
    call BUILD_DS_PROC_LIST(PATH, MT, SUBID, RESID, DSIN%SUBTHK, RTHK, PIN, IST, MSG)
    if (IST /= 0) return
  end subroutine BUILD_DS_PROCESS_INPUT

  subroutine BUILD_DS_PROC_LIST(PATH, MT, SUBID, RESID, SUBTHK, RTHK, PIN, IST, MSG)
    use Inp_process, only: PARSE_PROC, SPLIT_BLK, PARSE_OUTPUT_BLOCK
    character(len=*), intent(in)    :: PATH
    type(Mattab),     intent(in)    :: MT
    integer,          intent(in)    :: SUBID, RESID
    real(DP),         intent(in)    :: SUBTHK, RTHK
    type(Procin),     intent(inout) :: PIN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer, parameter :: MAXBLK = 256
    character(len=LLINE), allocatable :: TXT(:)
    integer :: IU, IOS, NLIN, NBLK, IB, NPROC, IPORD, ISTEP, K
    logical :: PRVOK
    type(Procrec) :: PRV
    integer :: BHDR(MAXBLK), BBEG(MAXBLK), BEND(MAXBLK)
    character(len=64) :: BNAME(MAXBLK)
    type(Procrec) :: PR

    IST = 0; MSG = ' '

    allocate(TXT(MAXLN_))
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=22; MSG='cannot reopen: '//trim(PATH); return; end if
    NLIN = 0
    do
      read(IU,'(A)',iostat=IOS) TXT(min(NLIN+1,MAXLN_))
      if (IOS /= 0) exit
      NLIN = NLIN + 1
      if (NLIN >= MAXLN_) exit
    end do
    close(IU)
    call SPLIT_BLK(TXT, NLIN, NBLK, BNAME, BHDR, BBEG, BEND, IST, MSG); if (IST/=0) return

    NPROC = 0
    do IB = 1, NBLK
      select case (trim(BNAME(IB)))
      case ('Develop','Depo','Etch','Remove','Pattern','output'); NPROC = NPROC + 1
      case ('Title','Substrate','DSFile')
      case ('Coat','Expose','Mesh')
        IST=23; MSG='[' // trim(BNAME(IB)) // '] is not allowed in a .ds input '// &
                 '(Coat/Expose/Mesh are auto-generated from the .ds)'; return
      case default
        IST=24; MSG='unknown block ['//trim(BNAME(IB))//'] in .ds input'; return
      end select
    end do
    if (NPROC == 0) then; IST=25; MSG='no process block (Develop/Depo/Etch/Remove) in .ds input'; return; end if

    allocate(PIN%PROC(3 + NPROC))

    PIN%PROC(1)%KIND  = KSUBST; PIN%PROC(1)%IPORD = 0; PIN%PROC(1)%ISTEP = 0
    PIN%PROC(1)%THICK = SUBTHK; PIN%PROC(1)%MATID = SUBID
    PIN%PROC(2)%KIND  = KCOAT;  PIN%PROC(2)%IPORD = 1; PIN%PROC(2)%ISTEP = 1
    PIN%PROC(2)%THICK = RTHK;   PIN%PROC(2)%MATID = RESID
    PIN%PROC(3)%KIND  = KDSRAT; PIN%PROC(3)%IPORD = 2; PIN%PROC(3)%ISTEP = 2

    K = 3; IPORD = 3; ISTEP = 2
    PRVOK = .false.
    do IB = 1, NBLK
      select case (trim(BNAME(IB)))
      case ('Develop','Depo','Etch','Remove','Pattern')
        call PARSE_PROC(BNAME(IB), TXT, BBEG(IB), BEND(IB), MT, IPORD, PRV, PRVOK, PR, IST, MSG)
        if (IST /= 0) return
        K = K + 1; PIN%PROC(K) = PR; IPORD = IPORD + 1
        ISTEP = ISTEP + 1; PIN%PROC(K)%ISTEP = ISTEP
        PRVOK = (trim(BNAME(IB))=='Depo' .or. trim(BNAME(IB))=='Epi')
        PRV   = PIN%PROC(K)
      case ('output')
        call PARSE_OUTPUT_BLOCK(TXT, BBEG(IB), BEND(IB), IPORD, PR, IST, MSG)
        if (IST /= 0) return
        K = K + 1; PIN%PROC(K) = PR; IPORD = IPORD + 1
        PIN%PROC(K)%ISTEP = ISTEP
      end select
    end do
  end subroutine BUILD_DS_PROC_LIST

  subroutine PARSE_DS_INPUT(PATH, DSIN, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(DSInput),    intent(out) :: DSIN
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer  :: IU, IOS, K, NTOK, IH
    logical  :: EX, HASSUB, HASDSF, HASDEV, HASTIME
    character(len=LLINE) :: RAW, S
    character(len=LTOK)  :: TOK(MAXTOK), CUR, KEY
    real(DP) :: V

    IST = 0; MSG = ' '
    DSIN%TITLE = ''; CUR = ' '
    HASSUB=.false.; HASDSF=.false.; HASDEV=.false.; HASTIME=.false.

    inquire(file=PATH, exist=EX)
    if (.not. EX) then; IST=10; MSG='ds input not found: '//trim(PATH); return; end if
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=11; MSG='cannot open: '//trim(PATH); return; end if

    do
      read(IU,'(A)',iostat=IOS) RAW
      if (IOS /= 0) exit
      K = index(RAW, '#'); if (K > 0) RAW = RAW(:K-1)
      S = adjustl(RAW)
      if (len_trim(S) == 0) cycle
      if (S(1:1) == '[') then
        IH = index(S, ']')
        if (IH > 2) CUR = LWR(trim(adjustl(S(2:IH-1))))
        select case (trim(CUR))
        case ('substrate'); HASSUB=.true.
        case ('dsfile');    HASDSF=.true.
        case ('develop');   HASDEV=.true.
        end select
        cycle
      end if

      call PARSE_LINE(S, NTOK, TOK)
      if (NTOK == 0) cycle
      KEY = LWR(trim(TOK(1)))

      select case (trim(CUR))
      case ('title')
        if (len_trim(DSIN%TITLE) == 0) then
          DSIN%TITLE = trim(adjustl(S))
        else
          DSIN%TITLE = trim(DSIN%TITLE)//' '//trim(adjustl(S))
        end if
      case ('substrate')
        if (trim(KEY)=='thickness' .and. NTOK>=2) then
          if (RDF(TOK(2), V)) DSIN%SUBTHK = V
        else if (trim(KEY)=='material' .and. NTOK>=2) then
          DSIN%SUBMAT = trim(TOK(2))
        end if
      case ('dsfile')
        if (trim(KEY)=='file' .and. NTOK>=2) then
          DSIN%DSFN = trim(TOK(2))
        else if (NTOK==1) then
          DSIN%DSFN = trim(TOK(1))
        end if
      case ('develop')
        if (trim(KEY)=='time' .and. NTOK>=2) then
          if (RDF(TOK(2), V)) then; DSIN%DTIME = V; HASTIME=.true.; end if
        else if (trim(KEY)=='dt' .and. NTOK>=2) then
          if (RDF(TOK(2), V)) DSIN%DDT = V
        else if (trim(KEY)=='qeps' .and. NTOK>=2) then
          if (RDF(TOK(2), V)) DSIN%DQEPS = V
        else if (trim(KEY)=='output') then
          DSIN%DOUT = .true.
        end if
      end select
    end do
    close(IU)

    if (.not. HASSUB) then; IST=12; MSG='[Substrate] block required'; return; end if
    if (.not. (DSIN%SUBTHK > 0.0_DP)) then; IST=13; MSG='[Substrate] thickness invalid'; return; end if
    if (.not. allocated(DSIN%SUBMAT)) then; IST=14; MSG='[Substrate] material required'; return; end if
    if (.not. HASDSF .or. .not. allocated(DSIN%DSFN)) then; IST=15; MSG='[DSFile] file required'; return; end if
  end subroutine PARSE_DS_INPUT

  subroutine BUILD_MESH_FROM_DS(DS, SUBTHK, AXX, AXY, AXZ)
    type(DSData), intent(in)  :: DS
    real(DP),     intent(in)  :: SUBTHK
    type(Meshax), intent(out) :: AXX, AXY, AXZ
    real(DP), allocatable :: ZW(:)
    real(DP) :: SUBL, VACL
    integer  :: NZ, M, P

    call AXIS_FROM_WIDTHS('X', DS%DX, AXX)
    call AXIS_FROM_WIDTHS('Y', DS%DY, AXY)

    NZ = DS%NZ
    SUBL = SUBTHK / real(NSUBL, DP)
    VACL = DS%DZ(NZ)
    allocate(ZW(NSUBL + NZ + NVACL))
    P = 0
    do M = 1, NSUBL;  P=P+1; ZW(P) = SUBL;     end do
    do M = 1, NZ;     P=P+1; ZW(P) = DS%DZ(M); end do
    do M = 1, NVACL;  P=P+1; ZW(P) = VACL;     end do
    call AXIS_FROM_WIDTHS('Z', ZW, AXZ)
  end subroutine BUILD_MESH_FROM_DS

  subroutine AXIS_FROM_WIDTHS(NAME, W, AX)
    character(len=1), intent(in)  :: NAME
    real(DP),         intent(in)  :: W(:)
    type(Meshax),     intent(out) :: AX
    integer  :: N, I
    real(DP) :: ACC
    N = size(W)
    AX%NAME = NAME
    allocate(AX%BRK(N+1), AX%MSG(N))
    AX%BRK(1) = 0.0_DP; ACC = 0.0_DP
    do I = 1, N
      ACC = ACC + W(I)
      AX%BRK(I+1) = ACC
      AX%MSG(I)%N = 1; AX%MSG(I)%DX = 0.0_DP; AX%MSG(I)%HASDX = .false.
    end do
  end subroutine AXIS_FROM_WIDTHS

  subroutine DS_LAYER_LAYOUT(DS, LAY)
    type(DSData),   intent(in)  :: DS
    type(DSLayout), intent(out) :: LAY
    integer :: NZ, R0, V0, I
    NZ = DS%NZ
    allocate(LAY%SUBK(NSUBL+1), LAY%RESK(NZ+1), LAY%VACK(NVACL+1))
    do I = 1, NSUBL+1;  LAY%SUBK(I) = I;            end do   ! 1..3
    R0 = NSUBL + 1                                            ! 3
    do I = 1, NZ+1;     LAY%RESK(I) = R0 + (I-1);   end do   ! 3..3+NZ
    V0 = R0 + NZ                                              ! 3+NZ
    do I = 1, NVACL+1;  LAY%VACK(I) = V0 + (I-1);   end do   ! ..+2
  end subroutine DS_LAYER_LAYOUT

  function DIRPART(PATH) result(D)
    character(len=*), intent(in)  :: PATH
    character(len=:), allocatable :: D
    integer :: ISL
    ISL = max(index(PATH,'/',back=.true.), index(PATH,'\',back=.true.))
    if (ISL > 0) then; D = PATH(1:ISL); else; D = ''; end if
  end function DIRPART

end module Inp_dsbuild
