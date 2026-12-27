!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_restart
  !-- Binary checkpoint of the state: export ([output] export) and restart ([Restart]).
  use Kinds,       only: DP
  use Td6_rec,     only: TD6_REC_SAVE, TD6_REC_LOAD
  use Const_topo,  only: NEPU, MAXLN
  use Pre_types,   only: Meshgeo, Simstat, Mattab, Procin, Procrec, Lineseg
  use Inp_common,  only: PARSE_LINE, MAXTOK, LTOK, LWR
  use Inp_process, only: PARSE_PROC, SPLIT_BLK, PARSE_OUTPUT_BLOCK
  implicit none
  private
  public :: WRITE_CHECKPOINT, READ_CHECKPOINT, IS_RESTART_INPUT, &
            PARSE_RESTART_FILE, BUILD_RESTART_PROCESS_INPUT

  character(len=8), parameter :: MAGIC = 'TOP3DCKP'
  integer,          parameter :: CKVER = 2
  integer,          parameter :: MAXBLK = 256
  integer,          parameter :: LLINE  = 512

contains

  !-- Writes the state to a binary file.
  subroutine WRITE_CHECKPOINT(PATH, MGEO, ST, TXT, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Meshgeo),    intent(in)  :: MGEO
    type(Simstat),    intent(in)  :: ST
    character(len=*), intent(in)  :: TXT
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: IU, IOS, LT
    IST = 0; MSG = ' '
    open(newunit=IU, file=PATH, access='stream', form='unformatted', &
         status='replace', action='write', iostat=IOS)
    if (IOS /= 0) then; IST=400; MSG='checkpoint: cannot open for write: '//trim(PATH); return; end if
    write(IU, iostat=IOS) MAGIC;                 if (IOS/=0) goto 900
    write(IU, iostat=IOS) CKVER
    write(IU, iostat=IOS) MGEO%NX, MGEO%NY, MGEO%NZ
    write(IU, iostat=IOS) MGEO%X
    write(IU, iostat=IOS) MGEO%Y
    write(IU, iostat=IOS) MGEO%Z
    write(IU, iostat=IOS) ST%NLN, ST%IZV, ST%IPORD, ST%ISTEP
    write(IU, iostat=IOS) ST%TCUM, ST%DT, ST%EPSND, ST%EPSLM
    write(IU, iostat=IOS) ST%LSTK
    write(IU, iostat=IOS) ST%NDLAY
    write(IU, iostat=IOS) ST%SEG
    write(IU, iostat=IOS) ST%RNODE
    write(IU, iostat=IOS) ST%RQPT
    write(IU, iostat=IOS) ST%NTRACK
    write(IU, iostat=IOS) ST%QTRACK
    if (IOS/=0) goto 900
    LT = len(TXT)
    write(IU, iostat=IOS) LT
    if (LT > 0) write(IU, iostat=IOS) TXT
    if (IOS/=0) goto 900
    close(IU)
    call TD6_REC_SAVE(PATH)
    return
900 continue
    IST=401; MSG='checkpoint: write error'; close(IU)
  end subroutine WRITE_CHECKPOINT

  !-- Reads the state from a binary file and allocates the arrays.
  subroutine READ_CHECKPOINT(PATH, MGEO, ST, TXT, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(Meshgeo),    intent(out) :: MGEO
    type(Simstat),    intent(out) :: ST
    character(len=:), allocatable, intent(out) :: TXT
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: IU, IOS, NX, NY, NZ, VER, LT
    character(len=8) :: MG
    logical :: EX
    IST = 0; MSG = ' '
    inquire(file=PATH, exist=EX)
    if (.not. EX) then; IST=410; MSG='checkpoint not found: '//trim(PATH); return; end if
    open(newunit=IU, file=PATH, access='stream', form='unformatted', &
         status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=411; MSG='checkpoint: cannot open for read: '//trim(PATH); return; end if
    read(IU, iostat=IOS) MG;    if (IOS/=0) goto 910
    if (MG /= MAGIC) then; IST=412; MSG='checkpoint: bad magic (not a Top3D checkpoint)'; close(IU); return; end if
    read(IU, iostat=IOS) VER;   if (IOS/=0) goto 910
    if (VER /= 1 .and. VER /= CKVER) then
      IST=413; MSG='checkpoint: unsupported version'; close(IU); return
    end if
    read(IU, iostat=IOS) NX, NY, NZ; if (IOS/=0) goto 910
    MGEO%NX=NX; MGEO%NY=NY; MGEO%NZ=NZ
    allocate(MGEO%X(NX+2), MGEO%Y(NY+2), MGEO%Z(NZ+2))
    read(IU, iostat=IOS) MGEO%X; if (IOS/=0) goto 910
    read(IU, iostat=IOS) MGEO%Y; if (IOS/=0) goto 910
    read(IU, iostat=IOS) MGEO%Z; if (IOS/=0) goto 910
    allocate(ST%NDLAY (NX+2, NY+2, NZ+2))
    allocate(ST%SEG   (NX+1, NY+1, NZ+1, NEPU))
    allocate(ST%RNODE (NX+2, NY+2, NZ+2))
    allocate(ST%RQPT  (NX+1, NY+1, NZ+1, NEPU, 2))
    allocate(ST%NTRACK(NX+2, NY+2, NZ+2))
    allocate(ST%QTRACK(NX+1, NY+1, NZ+1, NEPU, 2))
    if (VER == 1) then
      read(IU, iostat=IOS) ST%NLN, ST%IZV, ST%IPORD;    if (IOS/=0) goto 910
      ST%ISTEP = ST%IPORD
    else
      read(IU, iostat=IOS) ST%NLN, ST%IZV, ST%IPORD, ST%ISTEP; if (IOS/=0) goto 910
    end if
    read(IU, iostat=IOS) ST%TCUM, ST%DT, ST%EPSND, ST%EPSLM; if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%LSTK;   if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%NDLAY;  if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%SEG;    if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%RNODE;  if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%RQPT;   if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%NTRACK; if (IOS/=0) goto 910
    read(IU, iostat=IOS) ST%QTRACK; if (IOS/=0) goto 910
    read(IU, iostat=IOS) LT
    if (IOS == 0 .and. LT > 0) then
      allocate(character(len=LT) :: TXT)
      read(IU, iostat=IOS) TXT
      if (IOS /= 0) then; deallocate(TXT); TXT = ''; end if
    else
      TXT = ''
    end if
    close(IU)
    call TD6_REC_LOAD(PATH)
    return
910 continue
    IST=414; MSG='checkpoint: read error (truncated or corrupt)'; close(IU)
  end subroutine READ_CHECKPOINT

  !-- True if the input has a [Restart] block.
  logical function IS_RESTART_INPUT(PATH)
    character(len=*), intent(in) :: PATH
    integer :: IU, IOS, IE
    logical :: EX
    character(len=LLINE) :: RAW, S
    IS_RESTART_INPUT = .false.
    inquire(file=PATH, exist=EX); if (.not. EX) return
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) return
    do
      read(IU,'(A)',iostat=IOS) RAW
      if (IOS /= 0) exit
      S = adjustl(RAW)
      if (len_trim(S) == 0) cycle
      if (S(1:1) == '[') then
        IE = index(S, ']')
        if (IE > 2) then
          if (LWR(trim(adjustl(S(2:IE-1)))) == 'restart') then
            IS_RESTART_INPUT = .true.; close(IU); return
          end if
        end if
      end if
    end do
    close(IU)
  end function IS_RESTART_INPUT

  !-- Name of the checkpoint file given in [Restart].
  subroutine PARSE_RESTART_FILE(PATH, FNAME, IST, MSG)
    character(len=*), intent(in)  :: PATH
    character(len=*), intent(out) :: FNAME
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: IU, IOS, IE, NTOK
    logical :: EX, INBLK
    character(len=LLINE) :: RAW, S, REST
    character(len=LTOK)  :: TOK(MAXTOK)
    IST=0; MSG=' '; FNAME=' '; INBLK=.false.
    inquire(file=PATH, exist=EX)
    if (.not. EX) then; IST=420; MSG='input not found: '//trim(PATH); return; end if
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=421; MSG='cannot open input: '//trim(PATH); return; end if
    do
      read(IU,'(A)',iostat=IOS) RAW
      if (IOS /= 0) exit
      S = adjustl(RAW)
      if (len_trim(S) == 0) cycle
      if (S(1:1) == '*') cycle
      if (.not. INBLK) then
        if (S(1:1) == '[') then
          IE = index(S, ']')
          if (IE > 2) then
            if (LWR(trim(adjustl(S(2:IE-1)))) == 'restart') then
              INBLK = .true.
              REST = adjustl(S(IE+1:))
              if (len_trim(REST) > 0) then
                call PARSE_LINE(REST, NTOK, TOK)
                if (NTOK >= 1) then
                  if (LWR(trim(TOK(1)))=='file' .and. NTOK>=2) then; FNAME=TOK(2)
                  else;                                              FNAME=TOK(1); end if
                  close(IU); return
                end if
              end if
            end if
          end if
        end if
      else
        if (S(1:1) == '[') exit
        call PARSE_LINE(S, NTOK, TOK)
        if (NTOK >= 1) then
          if (LWR(trim(TOK(1)))=='file' .and. NTOK>=2) then; FNAME=TOK(2)
          else;                                              FNAME=TOK(1); end if
          close(IU); return
        end if
      end if
    end do
    close(IU)
    if (len_trim(FNAME) == 0) then; IST=422; MSG='[Restart] checkpoint filename missing'; end if
  end subroutine PARSE_RESTART_FILE

  !-- Builds the processes that follow [Restart].
  subroutine BUILD_RESTART_PROCESS_INPUT(PATH, MT, BASE_IPORD, BASE_ISTEP, PIN, IST, MSG)
    character(len=*), intent(in)    :: PATH
    type(Mattab),     intent(in)    :: MT
    integer,          intent(in)    :: BASE_IPORD, BASE_ISTEP
    type(Procin),     intent(inout) :: PIN
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    character(len=LLINE), allocatable :: TXT(:)
    integer :: IU, IOS, NLIN, NBLK, IB, NPROC, IPORD, ISTEP, K, MAXLN_
    logical :: PRVOK
    type(Procrec) :: PRV
    integer :: BHDR(MAXBLK), BBEG(MAXBLK), BEND(MAXBLK)
    character(len=64) :: BNAME(MAXBLK)
    type(Procrec) :: PR
    IST=0; MSG=' '; MAXLN_=200000
    allocate(TXT(MAXLN_))
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=423; MSG='cannot open input: '//trim(PATH); return; end if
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
      case ('Develop','Depo','Etch','Remove','Pattern','Coat','Expose','Epi','CMP','output')
        NPROC = NPROC + 1
      case default
        if (LWR(trim(BNAME(IB)))=='restart' .or. LWR(trim(BNAME(IB)))=='title') then
        else
          IST=424; MSG='[' // trim(BNAME(IB)) // '] is not allowed after [Restart] '// &
                   '(state is loaded from the checkpoint)'; return
        end if
      end select
    end do
    if (NPROC == 0) then
      IST=425
      MSG='no process block (Coat/Expose/Develop/Depo/Epi/Etch/Remove) after [Restart]'
      return
    end if

    allocate(PIN%PROC(NPROC))
    K = 0; IPORD = BASE_IPORD + 1; ISTEP = BASE_ISTEP
    PRVOK = .false.
    do IB = 1, NBLK
      select case (trim(BNAME(IB)))
      case ('Develop','Depo','Etch','Remove','Pattern','Coat','Expose','Epi','CMP')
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
  end subroutine BUILD_RESTART_PROCESS_INPUT

end module Inp_restart
