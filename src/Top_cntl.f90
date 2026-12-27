!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Top_cntl
  !-- Preprocessing: loads the inputs, expands the mesh, builds the initial state and the context.
  use Kinds
  use Pre_types,   only: Prectx
  use Pre_loader,  only: LOAD_INPUTS
  use Pre_mesh,    only: EXPAND_MESH
  use Pre_state,   only: BUILD_INIT_STATE
  use Inp_mattab,  only: LOAD_MT
  use Inp_eps,     only: LOAD_EPS
  use Inp_dsbuild, only: IS_DSFILE_INPUT, BUILD_DS_PROCESS_INPUT
  use Inp_restart, only: IS_RESTART_INPUT, READ_CHECKPOINT, PARSE_RESTART_FILE, BUILD_RESTART_PROCESS_INPUT
  implicit none
  private
  public :: BUILD_PRE_CONTEXT

  character(len=512), save, public :: G_CKAUTO = ' '
  character(len=512), save, public :: G_CKFILE = ' '
  integer,            save, public :: G_CKSTEP = -1

contains

  subroutine RESOLVE_RESTART_STEM(CKPATH, IST, MSG)
    character(len=*), intent(inout) :: CKPATH
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: L, N, NBEST
    logical :: EX
    character(len=600) :: CAND, BEST
    IST=0; MSG=' '
    L = len_trim(CKPATH)
    if (L >= 4) then
      if (CKPATH(L-3:L) == '.exp') return
    end if
    NBEST = -1; BEST = ' '
    do N = 1, 999
      write(CAND,'(A,A,I0,A)') trim(CKPATH), '_step', N, '.exp'
      inquire(file=trim(CAND), exist=EX)
      if (EX) then; NBEST = N; BEST = CAND; end if
    end do
    if (NBEST < 0) then
      IST = 425
      MSG = '[Restart] no checkpoint found for stem: '//trim(CKPATH)//'_step<N>.exp'
      return
    end if
    CKPATH = trim(BEST)
    G_CKAUTO = trim(BEST)
  end subroutine RESOLVE_RESTART_STEM

  !-- Runs the preprocessing and builds the context.
  subroutine BUILD_PRE_CONTEXT(PROCPATH, MTPATH, EPSPATH, OUTDIR, CTX, IST, MSG)
    character(len=*), intent(in)  :: PROCPATH, MTPATH, EPSPATH, OUTDIR
    type(Prectx),     intent(out) :: CTX
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    character(len=:), allocatable :: STEM
    character(len=512) :: CKPATH
    character(len=:), allocatable :: CKTXT
    logical :: RESTART

    IST = 0; MSG = ' '
    RESTART = .false.
    CTX%INPATH = PROCPATH

    if (IS_RESTART_INPUT(PROCPATH)) then
      RESTART = .true.
      call LOAD_MT(MTPATH, CTX%MTAB, IST, MSG); if (IST /= 0) return
      if (len_trim(EPSPATH) /= 0) then
        call LOAD_EPS(EPSPATH, CTX%EPS, IST, MSG); if (IST /= 0) return
      end if
      call PARSE_RESTART_FILE(PROCPATH, CKPATH, IST, MSG); if (IST /= 0) return
      if (index(trim(CKPATH),'/') == 0 .and. len_trim(OUTDIR) /= 0) &
           CKPATH = trim(OUTDIR)//'/'//trim(CKPATH)
      call RESOLVE_RESTART_STEM(CKPATH, IST, MSG); if (IST /= 0) return
      call READ_CHECKPOINT(trim(CKPATH), CTX%MGEO, CTX%ST, CKTXT, IST, MSG); if (IST /= 0) return
      G_CKFILE = trim(CKPATH); G_CKSTEP = CTX%ST%ISTEP
      call BUILD_RESTART_PROCESS_INPUT(PROCPATH, CTX%MTAB, CTX%ST%IPORD, CTX%ST%ISTEP, &
                                       CTX%PIN, IST, MSG)
      if (IST /= 0) return
      CTX%PIN%PRIORTXT = CKTXT
    else if (IS_DSFILE_INPUT(PROCPATH)) then
      call LOAD_MT(MTPATH, CTX%MTAB, IST, MSG); if (IST /= 0) return
      if (len_trim(EPSPATH) /= 0) then
        call LOAD_EPS(EPSPATH, CTX%EPS, IST, MSG); if (IST /= 0) return
      end if
      call BUILD_DS_PROCESS_INPUT(PROCPATH, CTX%MTAB, CTX%PIN, &
                                  CTX%DSDAT, CTX%DSLAY, IST, MSG)
      if (IST /= 0) return
      CTX%HASDS = .true.
    else
      call LOAD_INPUTS(PROCPATH, MTPATH, EPSPATH, CTX%MTAB, CTX%EPS, CTX%PIN, IST, MSG)
      if (IST /= 0) return
    end if

    if (.not. RESTART) then
      call EXPAND_MESH(CTX%PIN, CTX%MGEO, IST, MSG); if (IST /= 0) return
      call BUILD_INIT_STATE(CTX%MGEO, CTX%ST)
    end if

    STEM = STEM_OF(PROCPATH)
    CTX%PIN%STEM = STEM
    CTX%VNM%STEM = STEM
    if (len_trim(OUTDIR) /= 0) then
      CTX%VNM%ODIR = trim(OUTDIR)
    else
      CTX%VNM%ODIR = trim(STEM)//'_vtk'
    end if

    CTX%LISUN = -1
  end subroutine BUILD_PRE_CONTEXT

  function STEM_OF(PATH) result(S)
    character(len=*), intent(in)  :: PATH
    character(len=:), allocatable :: S
    character(len=len(PATH)) :: B
    integer :: ISL, IDOT
    ISL = max(index(PATH, '/', back=.true.), index(PATH, '\', back=.true.))
    B = PATH(ISL+1:)
    IDOT = index(B, '.', back=.true.)
    if (IDOT > 1) then
      S = trim(B(1:IDOT-1))
    else
      S = trim(B)
    end if
  end function STEM_OF

end module Top_cntl
