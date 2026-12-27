!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Top_sim
  !-- Main control: executes the processes in the order of the input and writes the output.
  use Kinds
  use Const_topo, only: KSUBST, KCOAT, KEXPOS, KDEVEL, KDEPO, KETCH, KREMOV, KPATRN, KCMP, KDSRAT, KOUTPUT, TPOSI, TNEGA, PLINR
  use Pre_types,  only: Prectx, Procrec, Mattab, Meshgeo, Simstat
  use Inp_mattab, only: NAMEOF
  use Fluct_field, only: FLUCT_LOAD
  use Sim_substrate, only: EXECUTE_SUBSTRATE
  use Sim_coat,      only: EXECUTE_COAT
  use Sim_expose,    only: EXECUTE_EXPOSE
  use Sim_develop,   only: EXECUTE_DEVELOP, G_DEVSNPF
  use Sim_depo,      only: EXECUTE_DEPO, LAST_DEPO_LN, G_D4NDMAT, G_DOVSKIP, G_DNCWIDE
  use Sim_remove,    only: EXECUTE_REMOVE, REMOVE_TARGET_LN
  use Sim_etch_iso,  only: EXECUTE_ETCH_ISO, EXECUTE_ETCH_MASK, EXECUTE_CMP
  use Sim_etch_ani,  only: EXECUTE_ETCH_ANI
  use Sim_etch_core, only: G_R4WIDE, G_R4ZERO, G_SNPUNRES, G_SNPND1, G_SNPFC_CNT
  use Out_vtk,       only: OUTPUT_VTK, OUTPUT_VTK_EXPOSE, TD6_DECIDE, TD6_SQUEEZE_APPLY
  use Td6_core,      only: G6_PKIND, G6_PRATE, G6_DEPOLN, G6_SQ_ON, G6_SQ_N
  use Td5_tiles,     only: CONFORM_REPORT
  use Depo_field,    only: DEPO_BUILD_PSI, SWEEP_FIELD, BC_OPEN
  use Sim_segclean,  only: CLEAN_ISOLATED_SEGS
  use Sim_dseg,      only: DSEG_POSTPROCESS, DSEG_SNAPSHOT, Dsegstat, DSEG_CMP_RULE
  use Inp_restart,   only: WRITE_CHECKPOINT
  use Top_cntl,      only: G_CKAUTO, G_CKFILE, G_CKSTEP
  use Sim_common,    only: SET_EPS_QR, APPLY_DS_RATE_FIELD, SET_SFI_MESH
  use Pre_topo,      only: EDGE_ENDPTS, EDGE_REAL
  use Top_listing
  implicit none
  private
  public :: RUN_SIMULATION, VTK_FILENAME

contains

  !-- Executes the processes in order.
  subroutine RUN_SIMULATION(CTX, MASKDIR, IST, MSG)
    type(Prectx),     intent(inout) :: CTX
    character(len=*), intent(in)    :: MASKDIR
    integer,          intent(out)   :: IST
    character(len=*), intent(out)   :: MSG
    integer :: p, NP, NCELL, UN, ios, c, NC, NISO, NISOE, NZVSEG
    type(Simstat)  :: ST0
    type(Dsegstat) :: DS
    logical :: DSEG_ON
    integer :: REMLN, ist2
    character(len=256) :: msg2
    character(len=512) :: PATH, LISPATH
    character(len=16)  :: KND
    character(len=80)  :: COND(6)
    character(len=:), allocatable :: SERIESTXT, CURTXT
    logical :: NEEDTXT
    integer :: rn, RLN, ep
    type(Procrec) :: RPR
    IST = 0; MSG = ' '

    LISPATH = trim(CTX%VNM%ODIR)//'/'//trim(CTX%VNM%STEM)//'.lis'
    call LIS_OPEN(trim(LISPATH), UN, ios)
    CTX%LISUN = UN
    call SET_SFI_MESH(CTX%MGEO)
    if (UN >= 0) call LIS_HEADER(UN, CTX%MGEO%NX, CTX%MGEO%NY, CTX%MGEO%NZ)
    block
      character(len=600) :: rl; integer :: sl
      if (len_trim(G_CKFILE) > 0) then
        sl = index(trim(G_CKFILE), '/', back=.true.)
        write(rl,'(A,A,A,I0,A)') ' Restart run: from ', trim(G_CKFILE(sl+1:)), '  (step ', G_CKSTEP, ')'
        if (UN >= 0) then
          call LIS_RAW(UN, trim(rl))
          write(UN,'(A)') '   restart file: '//trim(G_CKFILE)
          call LIS_BLANK(UN)
        end if
        write(*,'(A)') trim(rl)
      else
        if (UN >= 0) then; call LIS_RAW(UN, ' New run (not a restart)'); call LIS_BLANK(UN); end if
        write(*,'(A)') ' New run (not a restart)'
      end if
    end block
    if (UN >= 0) then
      call LIS_COND(UN, 'EPS parameters (EPS-Parameters.txt; defaults if the file is absent):')
      call LIS_COND(UN, '  REPS='//trim(FMT_G(CTX%EPS%REPS))//'  QEPS='//trim(FMT_G(CTX%EPS%QEPS)) &
           //'  TEPS='//trim(FMT_E5(CTX%EPS%TEPS))//'  VEPS='//trim(FMT_E5(CTX%EPS%VEPS)))
      call LIS_COND(UN, '  LEPS='//trim(FMT_E5(CTX%EPS%EPSL))//'  PHI_EPS='//trim(FMT_G(CTX%EPS%CPEPS)) &
           //'  SEPS='//trim(FMT_G(CTX%EPS%SEPS))//'  TSEPS='//trim(FMT_G(CTX%EPS%TSEPS)))
    end if
    if (UN >= 0) call ECHO_INPUT_TO_LIS(UN, trim(CTX%INPATH))

    if (UN >= 0 .and. CTX%PIN%NWARN > 0) then
      block
        integer :: iw
        do iw = 1, CTX%PIN%NWARN
          call LIS_RAW(UN, 'WARNING: '//trim(CTX%PIN%WARN(iw)))
        end do
      end block
    end if

    call SET_EPS_QR(CTX%ST, CTX%EPS, CTX%MGEO, 'REPS', -1.0_DP, IST, MSG)
    if (RS_FAIL()) return

    NEEDTXT = .false.
    do p = 1, size(CTX%PIN%PROC)
      if (CTX%PIN%PROC(p)%KIND == KOUTPUT) then
        if (CTX%PIN%PROC(p)%O_INPUT .or. CTX%PIN%PROC(p)%O_EXPORT) NEEDTXT = .true.
      end if
    end do
    if (NEEDTXT) then
      call READ_TEXT_FILE(trim(CTX%INPATH), CURTXT, IST, MSG)
      if (RS_FAIL()) return
      if (allocated(CTX%PIN%PRIORTXT)) then
        if (len(CTX%PIN%PRIORTXT) > 0) then
          rn = COUNT_RESTART(CTX%PIN%PRIORTXT) + 1
          block
            character(len=40) :: SEPBUF
            write(SEPBUF,'(A,I0,A)') '* ===== restart ', rn, ' ====='
            SERIESTXT = CTX%PIN%PRIORTXT // char(10) // trim(SEPBUF) // char(10) // CURTXT
          end block
        else
          SERIESTXT = CURTXT
        end if
      else
        SERIESTXT = CURTXT
      end if
    end if

    NP = size(CTX%PIN%PROC)
    do p = 1, NP
      associate (PR => CTX%PIN%PROC(p))
        if (PR%KIND == KETCH .and. PR%NMATID > 0 .and. PR%NLAYR == 0) then
          block
            integer :: ln2, mm, nfound
            nfound = 0
            do ln2 = 1, CTX%ST%NLN
              do mm = 1, PR%NMATID
                if (int(CTX%ST%LSTK(2, ln2+1)) /= PR%MATIDS(mm)) cycle
                if (nfound >= size(PR%LAYRS)) then
                  IST = 155; MSG = '[Etch] materials expands to too many LN'
                  if (UN>=0) call LIS_FOOTER_ERR(UN, MSG); call LIS_CLOSE(UN); return
                end if
                nfound = nfound + 1
                PR%LAYRS(nfound) = ln2; PR%LRATE(nfound) = PR%MRATE(mm)
                exit
              end do
            end do
            if (nfound < 1) then
              IST = 156; MSG = '[Etch] materials matched no existing layer'
              if (UN>=0) call LIS_FOOTER_ERR(UN, MSG); call LIS_CLOSE(UN); return
            end if
            PR%NLAYR = nfound
            PR%LAYR  = PR%LAYRS(1)
            PR%RATE  = maxval(PR%LRATE(1:nfound))
          end block
        end if
        KND = KIND_NAME(PR%KIND)
        if (UN>=0 .and. PR%KIND == KOUTPUT) then
          block
            character(len=80) :: kw
            kw = ''
            if (PR%O_MESH)   kw = trim(kw)//' mesh'
            if (PR%O_INPUT)  kw = trim(kw)//' input'
            if (PR%O_VTU)    kw = trim(kw)//' vtu'
            if (PR%O_TETRA)  kw = trim(kw)//' tetra'
            if (PR%O_DEPOF)  kw = trim(kw)//' depofield'
            if (PR%O_INHIB)  kw = trim(kw)//' inhibitor'
            if (PR%O_EXPORT) kw = trim(kw)//' export'
            if (PR%O_MEAS)   kw = trim(kw)//' measure'
            call LIS_PROC(UN, 'output', trim(adjustl(kw)))
          end block
        else if (UN>=0) then
          block
            integer :: tln, tmid
            character(len=64) :: tnm, annot
            call PROC_LN_MAT(CTX, PR, tln, tmid)
            if (tln >= 1) then
              call NAMEOF(CTX%MTAB, tmid, tnm)
              write(annot,'(A,I0,A,A)') 'LN=', tln, '   Material=', trim(tnm)
              call LIS_PROC(UN, trim(KND), trim(annot))
            else
              call LIS_PROC(UN, trim(KND))
            end if
          end block
          if (PR%KIND == KDSRAT) then
            block
              character(len=80) :: dl; real(DP) :: rmax
              rmax = maxval(CTX%DSDAT%RATE)
              write(dl,'(A,I0,A,I0,A,I0,A,A)') 'ds NX=',CTX%DSDAT%NX,' NY=',CTX%DSDAT%NY, &
                   ' NZ=',CTX%DSDAT%NZ,'  rate-max=',trim(FMT_F5(rmax))
              call LIS_COND(UN, trim(dl))
            end block
          else
            call PROC_CONDITION_LINES(CTX%MTAB, PR, COND, NC)
            do c=1,NC; call LIS_COND(UN, trim(COND(c))); end do
          end if
        end if

        call FLUCT_LOAD(PR, MASKDIR, IST, MSG)
        if (IST /= 0) return
        DSEG_ON = (PR%KIND==KDEVEL .or. PR%KIND==KDEPO .or. PR%KIND==KETCH .or. PR%KIND==KREMOV .or. &
                   PR%KIND==KCMP .or. PR%KIND==KPATRN) .and. allocated(CTX%ST%SEG)
        REMLN = -1
        if (DSEG_ON) then
          call DSEG_SNAPSHOT(CTX%ST, ST0)
          if (PR%KIND == KREMOV) then
            call REMOVE_TARGET_LN(CTX%ST, PR, REMLN, ist2, msg2); if (ist2 /= 0) REMLN = -1
          end if
        end if
        call LIS_STEP_BEGIN(PR%TIME)
        select case (PR%KIND)
        case (KSUBST); call EXECUTE_SUBSTRATE(CTX, PR, IST, MSG)
        case (KCOAT);  call EXECUTE_COAT(CTX, PR, IST, MSG)
        case (KEXPOS); call EXECUTE_EXPOSE(CTX, p, MASKDIR, IST, MSG)
        case (KDEVEL); call EXECUTE_DEVELOP(CTX, p, IST, MSG)
        case (KDEPO);  call EXECUTE_DEPO(CTX, p, MASKDIR, IST, MSG)
        case (KETCH)
          if (len_trim(CTX%PIN%PROC(p)%MASK) > 0) then
            call EXECUTE_ETCH_MASK(CTX, p, MASKDIR, IST, MSG)
          else if (CTX%PIN%PROC(p)%ETA > 0.0_DP) then
            call EXECUTE_ETCH_ANI(CTX, p, IST, MSG)
          else
            call EXECUTE_ETCH_ISO(CTX, p, IST, MSG)
          end if
        case (KREMOV); call EXECUTE_REMOVE(CTX, PR, MASKDIR, IST, MSG)
        case (KCMP);   call EXECUTE_CMP(CTX, p, IST, MSG)
        case (KDSRAT); call APPLY_DS_RATE_FIELD(CTX%ST, CTX%DSDAT, CTX%DSLAY, CTX%MGEO, IST, MSG)
        case (KPATRN)
          if (PR%ITONE == TNEGA) then
            call EXECUTE_DEPO(CTX, p, MASKDIR, IST, MSG)
          else
            call EXECUTE_COAT(CTX, PR, IST, MSG, RLN)
            if (IST == 0) then
              RPR = PR; RPR%LAYR = RLN; RPR%MATID = -1
              call EXECUTE_REMOVE(CTX, RPR, MASKDIR, IST, MSG)
            end if
          end if
        case (KOUTPUT); IST = 0
        case default;  IST = 904; MSG = 'RUN_SIMULATION: unknown process kind'
        end select
        if (UN>=0) call LIS_STEP_END(UN)
        if (IST /= 0) then
          if (UN>=0) call LIS_FOOTER_ERR(UN, MSG); call LIS_CLOSE(UN); return
        end if

        if (PR%KIND /= KOUTPUT) then
          if (DSEG_ON) then
            if (PR%KIND == KPATRN .and. REMLN < 0) REMLN = RLN
            DSEG_CMP_RULE = (PR%KIND == KCMP)
            call DSEG_POSTPROCESS(CTX%ST, ST0, CTX%MGEO, CTX%EPS, REMLN, DS, IST, MSG)
            DSEG_CMP_RULE = .false.
            if (IST /= 0) then
              if (UN>=0) call LIS_FOOTER_ERR(UN, MSG); call LIS_CLOSE(UN); return
            end if
            if (UN>=0) then
              block
                character(len=160) :: l
                if (DS%ANODE+DS%ABOTH > 0) then
                  write(l,'(A,I0,A,I0)') 'D-seg anomaly: node-lost ', DS%ANODE, ', both-ends ', DS%ABOTH
                  call LIS_WARN(UN, trim(l))
                end if
              end block
            end if
          end if
          call CLEAN_ISOLATED_SEGS(CTX%ST, CTX%MGEO, NISO, NISOE, IST, MSG, NZERO=NZVSEG)
          if (IST /= 0) then
            if (UN>=0) call LIS_FOOTER_ERR(UN, MSG); call LIS_CLOSE(UN); return
          end if
          if (UN>=0 .and. PR%KIND == KETCH .and. G_SNPUNRES > 0) then
            block
              character(len=128) :: l
              write(l,'(A,I0,A,3(1x,I0),A)') 'SEVERE WARNING: ', G_SNPUNRES, &
                   ' deferred node-SNP(s) unresolved (etch left frozen fronts), first at node', &
                   G_SNPND1(1), G_SNPND1(2), G_SNPND1(3), ' : finer mesh recommended'
              call LIS_WARN(UN, trim(l))
            end block
          end if
          G_R4ZERO = 0
          if (UN>=0 .and. PR%KIND == KDEVEL .and. G_DEVSNPF > 0) then
            block
              character(len=112) :: l
              write(l,'(A,I0,A)') 'SEVERE WARNING: ', G_DEVSNPF, &
                   ' develop node-SNP(s) infeasible (resist left undissolved): finer mesh recommended'
              call LIS_WARN(UN, trim(l))
            end block
          end if
          if (UN>=0 .and. PR%KIND == KDEPO .and. G_DOVSKIP > 0) then
            block
              character(len=112) :: l
              write(l,'(A,I0,A)') 'WARNING: depo overlap: ', G_DOVSKIP, &
                   ' zero-length seed(s) skipped (edge capacity guard, 4-seg limit)'
              call LIS_WARN(UN, trim(l))
            end block
          end if
          if (UN>=0 .and. PR%KIND == KDEPO .and. G_D4NDMAT > 0) then
            block
              character(len=112) :: l
              write(l,'(A,I0,A)') 'WARNING: depo resolve-4seg: ', G_D4NDMAT, &
                   ' node-touching vacant(s) skipped (node holds other material)'
              call LIS_WARN(UN, trim(l))
            end block
          end if

          call LIS_LN_ZTOP(UN, CTX, .false.)
        end if

        if (allocated(CTX%ST%SEG)) then
          block
            integer :: g6
            character(len=40) :: LBL6
            G6_PKIND = 0; G6_PRATE = 0.0_DP; G6_DEPOLN = 0
            select case (PR%KIND)
            case (KSUBST, KCOAT); G6_PKIND = 1; G6_DEPOLN = CTX%ST%NLN - 1
            case (KDEPO);  G6_PKIND = 1; G6_DEPOLN = LAST_DEPO_LN()
            case (KETCH)
              G6_PKIND = 3
              do g6 = 1, PR%NLAYR
                if (PR%LAYRS(g6) >= 0 .and. PR%LAYRS(g6) <= 1023) G6_PRATE(PR%LAYRS(g6)) = PR%LRATE(g6)
              end do
            case (KCMP);   G6_PKIND = 3; G6_PRATE = 1.0_DP
            case (KREMOV, KDEVEL); G6_PKIND = 4
            case (KPATRN); G6_PKIND = 4
              if (PR%ITONE == TNEGA) then; G6_PKIND = 1; G6_DEPOLN = LAST_DEPO_LN(); end if
            end select
            if (G6_PKIND > 0) then
              write(LBL6,'(A,A,I0,A,I0,A,I0)') trim(KIND_NAME(PR%KIND)), ' #', p, ' kind=', G6_PKIND, ' LN=', G6_DEPOLN
              G6_SQ_N = 0; G6_SQ_ON = .true.
              call TD6_DECIDE(CTX%ST, CTX%MGEO, CTX%EPS, trim(LBL6))
              G6_SQ_ON = .false.
              if (G6_SQ_N > 0) then
                block
                  integer :: nvq, nsq
                  call TD6_SQUEEZE_APPLY(CTX%ST, nvq, nsq)
                  G6_SQ_N = 0
                  call TD6_DECIDE(CTX%ST, CTX%MGEO, CTX%EPS, trim(LBL6)//' (2)')
                end block
              end if
            end if
          end block
        end if

        if (PR%KIND == KOUTPUT) then
          call RS_OUTPUT(); if (IST/=0) return
        end if
        block
          character(len=40) :: pn
          write(pn,'(A,A,A,I0)') '<', trim(KIND_NAME(PR%KIND)), '> #', p
          if (PR%KIND == KOUTPUT) write(pn,'(A,I0)') '<output> #', p
          call LIS_TIME(UN, pn(1:16))
        end block
      end associate
    end do
    if (UN>=0) call CONFORM_REPORT(UN)
    call CONFORM_REPORT(6)
    if (UN>=0) call LIS_FOOTER_OK(UN)
    call LIS_CLOSE(UN)
  contains
    logical function RS_FAIL() result(bad)
      bad = (IST /= 0)
      if (.not. bad) return
      if (UN>=0) call LIS_FOOTER_ERR(UN, MSG)
      call LIS_CLOSE(UN)
    end function RS_FAIL
    subroutine RS_OUTPUT()
      associate (PR => CTX%PIN%PROC(p))
            if (PR%O_MEAS) call LIS_LN_ZTOP(UN, CTX, .true.)
            if (PR%O_MESH) then
              call WRITE_MESH_TXT(trim(CTX%VNM%ODIR), trim(CTX%VNM%STEM), CTX%MGEO)
              call LIS_WRITTEN(UN, trim(CTX%VNM%STEM)//'_mesh.txt')
            end if
            if (PR%O_TETRA) then
              call VTK_FILENAME(CTX%VNM%ODIR, CTX%VNM%STEM, PR%ISTEP, 'output', PATH)
              if (PR%O_VTU) then
                ep = index(PATH, '.vtk', back=.true.)
                if (ep > 0) PATH = PATH(1:ep-1)//'.vtu'
              end if
              block
                logical, allocatable :: LNUSED(:)
                integer, allocatable :: LN2M(:)
                integer :: lz
                allocate(LNUSED(0:CTX%ST%NLN-1)); LNUSED = .false.
                allocate(LN2M(0:CTX%ST%NLN-1))
                do lz = 0, CTX%ST%NLN-1
                  LN2M(lz) = CTX%ST%LSTK(2, lz+1)
                end do
                call OUTPUT_VTK(CTX%ST, CTX%MGEO, CTX%EPS, trim(PATH), PR%O_VTU, &
                                NCELL, IST, MSG, LNUSED, LN2M)
                if (IST == 0) call WRITE_LN_LEGEND(CTX, trim(PATH))
                if (IST == 0) call WRITE_LN_LEGEND_JSON(CTX, trim(PATH), LNUSED)
                if (IST == 0) call WRITE_LN_LEGEND_PY(CTX, trim(PATH), LNUSED)
                deallocate(LNUSED, LN2M)
              end block
              if (RS_FAIL()) return
              call LIS_WRITTEN(UN, trim(PATH))
            end if
            if (PR%O_DEPOF) then
              call VTK_FILENAME(CTX%VNM%ODIR, CTX%VNM%STEM, PR%ISTEP, 'depofield', PATH)
              call WRITE_DEPOFIELD(CTX, trim(PATH), IST, MSG)
              if (RS_FAIL()) return
              call LIS_WRITTEN(UN, trim(PATH))
            end if
            if (PR%O_INHIB) then
              call VTK_FILENAME(CTX%VNM%ODIR, CTX%VNM%STEM, PR%ISTEP, 'inhibitor', PATH)
              call OUTPUT_VTK_EXPOSE(CTX%ST, CTX%MGEO, CTX%EPS, trim(PATH), CTX%ST%NLN-1, NCELL, IST, MSG)
              if (RS_FAIL()) return
              call LIS_WRITTEN(UN, trim(PATH))
            end if
            if (PR%O_EXPORT) then
              CTX%ST%IPORD = PR%IPORD - 1
              CTX%ST%ISTEP = PR%ISTEP
              block
                character(len=16) :: sstr
                write(sstr,'(I0)') PR%ISTEP
                PATH = trim(CTX%VNM%ODIR)//'/'//trim(CTX%VNM%STEM)// &
                       '_step'//trim(sstr)//'.exp'
              end block
              call WRITE_CHECKPOINT(trim(PATH), CTX%MGEO, CTX%ST, SERIESTXT, IST, MSG)
              if (RS_FAIL()) return
              call LIS_WRITTEN(UN, trim(PATH))
            end if
            if (PR%O_INPUT) then
              PATH = trim(CTX%VNM%ODIR)//'/'//trim(CTX%VNM%STEM)//'_input.txt'
              call WRITE_TEXT_FILE(trim(PATH), SERIESTXT, IST, MSG)
              if (RS_FAIL()) return
              call LIS_WRITTEN(UN, trim(PATH))
            end if
      end associate
    end subroutine RS_OUTPUT
  end subroutine RUN_SIMULATION

  subroutine WRITE_LN_LEGEND(CTX, VTKPATH)
    type(Prectx),     intent(in) :: CTX
    character(len=*), intent(in) :: VTKPATH
    character(len=512) :: lpath
    character(len=64)  :: nm
    integer :: ln, mid, u, ios, p
    p = index(VTKPATH, '.vt', back=.true.)
    if (p > 0) then; lpath = VTKPATH(1:p-1)//'_legend.txt'
    else;            lpath = trim(VTKPATH)//'_legend.txt'; end if
    open(newunit=u, file=trim(lpath), status='replace', action='write', iostat=ios)
    if (ios /= 0) return
    write(u,'(A)') '# VTK scalar "layer" = LN.  The table gives the material of each LN.'
    write(u,'(A)') '# LN   Material'
    do ln = 0, CTX%ST%NLN - 1
      mid = CTX%ST%LSTK(2, ln+1)
      call NAMEOF(CTX%MTAB, mid, nm)
      write(u,'(I0,3X,A)') ln, trim(nm)
    end do
    close(u)
  end subroutine WRITE_LN_LEGEND

  subroutine MAT_LIST(CTX, USED, MIDS, NMAT)
    type(Prectx), intent(in)  :: CTX
    logical, optional, intent(in) :: USED(0:)
    integer,      intent(out) :: MIDS(:), NMAT
    integer :: ln, m, mid
    logical :: use_ln, dup
    NMAT = 0
    do ln = 0, CTX%ST%NLN - 1
      use_ln = .true.
      if (present(USED)) then
        if (ln <= ubound(USED,1)) use_ln = USED(ln)
      end if
      if (.not. use_ln) cycle
      mid = CTX%ST%LSTK(2, ln+1)
      dup = .false.
      do m = 1, NMAT
        if (MIDS(m) == mid) then; dup = .true.; exit; end if
      end do
      if (.not. dup) then
        NMAT = NMAT + 1; MIDS(NMAT) = mid
      end if
    end do
  end subroutine MAT_LIST

  subroutine WRITE_LN_LEGEND_JSON(CTX, VTKPATH, USED)
    type(Prectx),     intent(in) :: CTX
    character(len=*), intent(in) :: VTKPATH
    logical, optional, intent(in) :: USED(0:)
    character(len=512) :: jpath
    character(len=64)  :: nm
    character(len=1)   :: pre
    integer :: ln, mid, u, ios, p, ci, NMAT
    integer, allocatable :: MIDS(:)
    real(DP), parameter :: PAL(3,14) = reshape((/ &
      0.60_DP,0.64_DP,0.68_DP,  0.39_DP,0.60_DP,0.13_DP, &
      0.18_DP,0.44_DP,0.86_DP,  0.85_DP,0.58_DP,0.18_DP, &
      0.85_DP,0.55_DP,0.75_DP,  0.54_DP,0.37_DP,0.84_DP, &
      0.84_DP,0.27_DP,0.31_DP,  0.90_DP,0.72_DP,0.00_DP, &
      0.53_DP,0.75_DP,0.88_DP,  0.35_DP,0.70_DP,0.55_DP, &
      0.80_DP,0.40_DP,0.55_DP,  0.45_DP,0.45_DP,0.45_DP, &
      0.70_DP,0.60_DP,0.30_DP,  0.20_DP,0.60_DP,0.60_DP /), (/3,14/))
    allocate(MIDS(CTX%ST%NLN))
    call MAT_LIST(CTX, USED, MIDS, NMAT)
    p = index(VTKPATH, '.vt', back=.true.)
    if (p > 0) then; jpath = VTKPATH(1:p-1)//'_legend.json'
    else;            jpath = trim(VTKPATH)//'_legend.json'; end if
    open(newunit=u, file=trim(jpath), status='replace', action='write', iostat=ios)
    if (ios /= 0) then; deallocate(MIDS); return; end if
    write(u,'(A)') '['
    write(u,'(A)') '  {'
    write(u,'(A)') '    "Name" : "Top3D_materials",'
    write(u,'(A)') '    "IndexedColors" : ['
    do ln = 1, NMAT
      ci = mod(ln-1,14) + 1
      if (ln == 1) then; pre = ' '; else; pre = ','; end if
      write(u,'(6X,A,F5.3,A,F5.3,A,F5.3)') pre, &
        PAL(1,ci), ',', PAL(2,ci), ',', PAL(3,ci)
    end do
    write(u,'(A)') '    ],'
    write(u,'(A)') '    "Annotations" : ['
    do ln = 1, NMAT
      mid = MIDS(ln)
      call NAMEOF(CTX%MTAB, mid, nm)
      if (ln == 1) then; pre = ' '; else; pre = ','; end if
      write(u,'(6X,A,A,I0,A,A,A)') pre, '"', mid, '", "', trim(nm), '"'
    end do
    write(u,'(A)') '    ]'
    write(u,'(A)') '  }'
    write(u,'(A)') ']'
    close(u)
    deallocate(MIDS)
  end subroutine WRITE_LN_LEGEND_JSON

  subroutine WRITE_LN_LEGEND_PY(CTX, VTKPATH, USED)
    type(Prectx),     intent(in) :: CTX
    character(len=*), intent(in) :: VTKPATH
    logical, optional, intent(in) :: USED(0:)
    character(len=512) :: ppath
    character(len=64)  :: nm
    integer :: ln, mid, u, ios, p, ci, NMAT
    integer, allocatable :: MIDS(:)
    real(DP), parameter :: PAL(3,14) = reshape((/ &
      0.60_DP,0.64_DP,0.68_DP,  0.39_DP,0.60_DP,0.13_DP, &
      0.18_DP,0.44_DP,0.86_DP,  0.85_DP,0.58_DP,0.18_DP, &
      0.85_DP,0.55_DP,0.75_DP,  0.54_DP,0.37_DP,0.84_DP, &
      0.84_DP,0.27_DP,0.31_DP,  0.90_DP,0.72_DP,0.00_DP, &
      0.53_DP,0.75_DP,0.88_DP,  0.35_DP,0.70_DP,0.55_DP, &
      0.80_DP,0.40_DP,0.55_DP,  0.45_DP,0.45_DP,0.45_DP, &
      0.70_DP,0.60_DP,0.30_DP,  0.20_DP,0.60_DP,0.60_DP /), (/3,14/))
    allocate(MIDS(CTX%ST%NLN))
    call MAT_LIST(CTX, USED, MIDS, NMAT)
    p = index(VTKPATH, '.vt', back=.true.)
    if (p > 0) then; ppath = VTKPATH(1:p-1)//'_paraview.py'
    else;            ppath = trim(VTKPATH)//'_paraview.py'; end if
    open(newunit=u, file=trim(ppath), status='replace', action='write', iostat=ios)
    if (ios /= 0) then; deallocate(MIDS); return; end if
    write(u,'(A)') '# ParaView: paste into Tools -> Python Shell and press Enter.'
    write(u,'(A)') '# Shows the CellData "material" by the material names (categorical).'
    write(u,'(A)') 'from paraview.simple import *'
    write(u,'(A)') 'src=GetActiveSource(); disp=GetDisplayProperties(src)'
    write(u,'(A)') "ColorBy(disp,('CELLS','material'))"
    write(u,'(A)') "lut=GetColorTransferFunction('material'); lut.InterpretValuesAsCategories=1"
    write(u,'(A)',advance='no') 'lut.Annotations=['
    do ln = 1, NMAT
      mid = MIDS(ln)
      call NAMEOF(CTX%MTAB, mid, nm)
      write(u,'(A,I0,A,A,A)',advance='no') "'", mid, "','", trim(nm), "',"
    end do
    write(u,'(A)') ']'
    write(u,'(A)',advance='no') 'lut.IndexedColors=['
    do ln = 1, NMAT
      ci = mod(ln-1,14) + 1
      write(u,'(F5.3,A,F5.3,A,F5.3,A)',advance='no') &
        PAL(1,ci),',',PAL(2,ci),',',PAL(3,ci),','
    end do
    write(u,'(A)') ']'
    write(u,'(A)') 'disp.SetScalarBarVisibility(GetActiveView(),True)'
    write(u,'(A)') 'v=GetActiveView(); sb=GetScalarBar(lut,v)'
    write(u,'(A)') "sb.AutoOrient=0; sb.Orientation='Vertical'"
    write(u,'(A)') 'sb.WindowLocation="Any Location"'
    write(u,'(A)') 'sb.Position=[0.86,0.05]'
    write(u,'(A)') 'sb.ScalarBarLength=0.60'
    write(u,'(A)') 'sb.ScalarBarThickness=21'
    write(u,'(A)') "sb.TextPosition='Ticks left/bottom, annotations right/top'"
    write(u,'(A)') 'sb.LabelFontSize=16; sb.TitleFontSize=18'
    write(u,'(A)') 'sb.LabelBold=1; sb.TitleBold=1'
    write(u,'(A)') "sb.Title='Materials'; sb.ComponentTitle=''"
    write(u,'(A)') 'Render()'
    write(u,'(A)') '# To colour by LN (a colour for each deposition, even of the same material):'
    write(u,'(A)') "#   ColorBy(disp,('CELLS','layer')); Render()"
    close(u)
    deallocate(MIDS)
  end subroutine WRITE_LN_LEGEND_PY

  subroutine WRITE_DEPOFIELD(CTX, VTKPATH, IST, MSG)
    type(Prectx),     intent(in) :: CTX
    character(len=*), intent(in) :: VTKPATH
    integer,          intent(out):: IST
    character(len=*), intent(out):: MSG
    real(DP), allocatable :: psi(:), phi(:)
    logical,  allocatable :: sd(:), bar(:)
    integer,  allocatable :: gm(:)
    integer :: NXP,NYP,NZP,NN,ln,ng,u,ios,ix,iy,iz,nd
    NXP=CTX%MGEO%NX+1; NYP=CTX%MGEO%NY+1; NZP=CTX%MGEO%NZ+1; NN=NXP*NYP*NZP
    allocate(psi(NN),phi(NN),sd(NN),bar(NN),gm(max(CTX%ST%NLN,1)))
    ng=0
    do ln=1,CTX%ST%NLN; ng=ng+1; gm(ng)=ln; end do   ! seed from all material facets
    block
      logical, allocatable :: inm(:)
      allocate(inm(NN)); inm=.true.
      call DEPO_BUILD_PSI(CTX%ST, CTX%MGEO, gm, ng, inm, psi, sd, bar, IST, MSG)
      deallocate(inm)
    end block
    if (IST/=0) return
    call SWEEP_FIELD(CTX%MGEO, psi, sd, bar, phi, IST, MSG, BC_OPEN, BC_OPEN, BC_OPEN)
    if (IST/=0) return
    open(newunit=u, file=VTKPATH, status='replace', action='write', iostat=ios)
    if (ios/=0) then; IST=1; MSG='depofield: open failed'; return; end if
    write(u,'(A)') '# vtk DataFile Version 3.0'
    write(u,'(A)') 'depo distance field phi'
    write(u,'(A)') 'ASCII'
    write(u,'(A)') 'DATASET STRUCTURED_GRID'
    write(u,'(A,3(1x,I0))') 'DIMENSIONS', NXP,NYP,NZP
    write(u,'(A,1x,I0,1x,A)') 'POINTS', NN, 'float'
    do iz=1,NZP; do iy=1,NYP; do ix=1,NXP
       write(u,'(3(F10.4,1x))') CTX%MGEO%X(ix), CTX%MGEO%Y(iy), CTX%MGEO%Z(iz)
    end do; end do; end do
    write(u,'(A,1x,I0)') 'POINT_DATA', NN
    write(u,'(A)') 'SCALARS phi float 1'
    write(u,'(A)') 'LOOKUP_TABLE default'
    do nd=1,NN
       if (phi(nd)>1.0d29) then; write(u,'(F10.4)') -1.0_DP
       else; write(u,'(F10.4)') phi(nd); end if
    end do
    write(u,'(A)') 'SCALARS psi float 1'
    write(u,'(A)') 'LOOKUP_TABLE default'
    do nd=1,NN
       if (abs(psi(nd))>1.0d29) then; write(u,'(F10.4)') -99.0_DP
       else; write(u,'(F10.4)') psi(nd); end if
    end do
    close(u)
    deallocate(psi,phi,sd,bar,gm)
  end subroutine WRITE_DEPOFIELD

  !=========================================================================
  !-- Writes the name of a file that has been written (the folder is left out).
  subroutine LIS_WRITTEN(UN, PATH)
    integer,          intent(in) :: UN
    character(len=*), intent(in) :: PATH
    integer :: s
    if (UN < 0) return
    s = index(PATH, '/', back=.true.)
    call LIS_COND(UN, 'written: '//trim(PATH(s+1:)))
  end subroutine LIS_WRITTEN

  !-- Writes the top z of the layers.  EVERY = .true.: every layer.  EVERY = .false.: only the layers whose top z
  !-- differs from the value written last time (and the layers that are new or no longer present).
  subroutine LIS_LN_ZTOP(UN, CTX, EVERY)
    integer,       intent(in) :: UN
    type(Prectx),  intent(in) :: CTX
    logical,       intent(in) :: EVERY
    real(DP), allocatable, save :: ZPREV(:)
    real(DP), allocatable :: ZNEW(:)
    real(DP), parameter :: ZNONE = -huge(1.0_DP)*0.5_DP, ZTOL = 1.0e-9_DP
    logical  :: had, has, full
    integer  :: nout
    integer  :: NX, NY, NZ, NL, i, j, k, L, q, ln, nq
    integer  :: O1(3), O2(3)
    real(DP) :: z1, z2, ta, tb, za, zb, zm
    real(DP) :: TT(0:4)
    integer  :: LL(0:3)
    real(DP), allocatable :: ZTOP(:)
    character(len=64)  :: nm
    character(len=128) :: line
    if (UN < 0) return
    NX = CTX%MGEO%NX; NY = CTX%MGEO%NY; NZ = CTX%MGEO%NZ
    NL = CTX%ST%NLN - 1
    if (NL < 1) return
    allocate(ZTOP(NL))
    ZTOP = -huge(1.0_DP)

    do k = 1, NZ+1
      do j = 1, NY+1
        do i = 1, NX+1
          ln = int(CTX%ST%NDLAY(i,j,k))
          if (ln < 1 .or. ln > NL) cycle
          if (CTX%MGEO%Z(k) > ZTOP(ln)) then
            ZTOP(ln) = CTX%MGEO%Z(k)
          end if
        end do
      end do
    end do

    do L = 1, 7
      call EDGE_ENDPTS(L, O1, O2)
      do k = 1, NZ+1
        do j = 1, NY+1
          do i = 1, NX+1
            if (.not. EDGE_REAL(L, i, j, k, NX, NY, NZ)) cycle
            nq = int(CTX%ST%SEG(i,j,k,L)%NQ)
            if (nq <= 0) cycle
            z1 = CTX%MGEO%Z(k + O1(3))
            z2 = CTX%MGEO%Z(k + O2(3))
            TT(0) = 0.0_DP
            TT(1) = CTX%ST%SEG(i,j,k,L)%T0
            TT(2) = CTX%ST%SEG(i,j,k,L)%T1
            TT(3) = CTX%ST%SEG(i,j,k,L)%T2
            TT(nq+1) = 1.0_DP
            LL(0) = int(CTX%ST%SEG(i,j,k,L)%LNA)
            LL(1) = int(CTX%ST%SEG(i,j,k,L)%LNB)
            LL(2) = int(CTX%ST%SEG(i,j,k,L)%LNC)
            LL(3) = int(CTX%ST%SEG(i,j,k,L)%LND)
            do q = 0, nq
              ln = LL(q)
              if (ln < 1 .or. ln > NL) cycle
              ta = TT(q); tb = TT(q+1)
              za = z1 + ta*(z2 - z1)
              zb = z1 + tb*(z2 - z1)
              zm = max(za, zb)
              if (zm > ZTOP(ln)) then
                ZTOP(ln) = zm
              end if
            end do
          end do
        end do
      end do
    end do

    call LIS_ITEM(UN, 3)
    full = EVERY .or. .not. allocated(ZPREV)
    if (full) then
      call LIS_RAW(UN, '   Top z of each layer (a surface on a node plane lies REPS above it):')
    else
      call LIS_RAW(UN, '   Top z of the layers that changed:')
    end if
    nout = 0
    do ln = 1, NL
      has = ZTOP(ln) > ZNONE
      had = .false.
      if (allocated(ZPREV)) then
        if (ln <= size(ZPREV)) had = ZPREV(ln) > ZNONE
      end if
      if (.not. has .and. .not. had) cycle
      if (.not. full .and. has .and. had) then
        if (abs(ZTOP(ln) - ZPREV(ln)) < ZTOL) cycle
      end if
      if (.not. has .and. full) cycle
      call NAMEOF(CTX%MTAB, CTX%ST%LSTK(2, ln+1), nm)
      if (has) then
        write(line,'(A,I2,1X,A,A,F8.3)') '    LN=', ln, adjustl(nm(1:12)), ' z=', ZTOP(ln)
      else
        write(line,'(A,I2,1X,A,A)') '    LN=', ln, adjustl(nm(1:12)), ' no longer present'
      end if
      call LIS_RAW(UN, trim(line)); nout = nout + 1
    end do
    if (nout == 0) call LIS_RAW(UN, '    (no change)')
    allocate(ZNEW(NL)); ZNEW = ZTOP
    call move_alloc(ZNEW, ZPREV)
    deallocate(ZTOP)
  end subroutine LIS_LN_ZTOP

  subroutine WRITE_MESH_TXT(ODIR, STEM, MGEO)
    character(len=*), intent(in) :: ODIR, STEM
    type(Meshgeo),    intent(in) :: MGEO
    integer :: U, ios
    character(len=512) :: P
    P = trim(ODIR)//'/'//trim(STEM)//'_mesh.txt'
    open(newunit=U, file=trim(P), status='replace', action='write', iostat=ios)
    if (ios /= 0) return
    write(U,'(A)') '* Top3D mesh node coordinates'
    write(U,'(A)') '* format: <axis> <ncell> <node_0> <node_1> ... <node_ncell>'
    call WRITE_AXIS_LINE(U, 'X', MGEO%X, MGEO%NX)
    call WRITE_AXIS_LINE(U, 'Y', MGEO%Y, MGEO%NY)
    call WRITE_AXIS_LINE(U, 'Z', MGEO%Z, MGEO%NZ)
    close(U)
  end subroutine WRITE_MESH_TXT

  subroutine READ_TEXT_FILE(PATH, TXT, IST, MSG)
    character(len=*), intent(in)  :: PATH
    character(len=:), allocatable, intent(out) :: TXT
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: U, ios
    character(len=4096) :: LINE
    IST = 0; MSG = ' '; TXT = ''
    open(newunit=U, file=PATH, status='old', action='read', iostat=ios)
    if (ios /= 0) then; IST=420; MSG='cannot read input text: '//trim(PATH); return; end if
    do
      read(U,'(A)',iostat=ios) LINE
      if (ios /= 0) exit
      TXT = TXT // trim(LINE) // char(10)
    end do
    close(U)
  end subroutine READ_TEXT_FILE

  subroutine WRITE_TEXT_FILE(PATH, TXT, IST, MSG)
    character(len=*), intent(in)  :: PATH, TXT
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer :: U, ios
    IST = 0; MSG = ' '
    open(newunit=U, file=PATH, status='replace', action='write', &
         access='stream', form='unformatted', iostat=ios)
    if (ios /= 0) then; IST=421; MSG='cannot write: '//trim(PATH); return; end if
    write(U, iostat=ios) TXT
    close(U)
  end subroutine WRITE_TEXT_FILE

  integer function COUNT_RESTART(TXT) result(N)
    character(len=*), intent(in) :: TXT
    integer :: pos, k
    N = 0; pos = 1
    do
      if (pos > len(TXT)) exit
      k = index(TXT(pos:), '===== restart')
      if (k == 0) exit
      N = N + 1
      pos = pos + k + 12
    end do
  end function COUNT_RESTART

  subroutine WRITE_AXIS_LINE(U, NAME, C, NCELL)
    integer,          intent(in) :: U, NCELL
    character(len=1), intent(in) :: NAME
    real(DP),         intent(in) :: C(:)
    integer :: k
    character(len=24) :: tok
    write(U,'(A,1X,I0)',advance='no') NAME, NCELL
    do k = 1, NCELL+1
      write(tok,'(F15.4)') C(k)
      write(U,'(1X,A)',advance='no') trim(adjustl(tok))
    end do
    write(U,'(A)') ''
  end subroutine WRITE_AXIS_LINE

  subroutine PROC_CONDITION_LINES(MT, PR, COND, NC)
    type(Mattab),      intent(in)  :: MT
    type(Procrec),     intent(in)  :: PR
    character(len=80), intent(out) :: COND(6)
    integer,           intent(out) :: NC
    character(len=80) :: l1, l2
    character(len=64) :: NM
    NC = 0; COND = ' '; NM=' '
    if (PR%MATID >= 0) call NAMEOF(MT, PR%MATID, NM)
    select case (PR%KIND)
    case (KSUBST)
      write(l1,'(A,A,A,A)') 'thickness=',trim(FMT_F5(PR%THICK)),'  material=',trim(NM)
      NC=1; COND(1)=l1
    case (KCOAT)
      write(l1,'(A,A,A,A)') 'thickness=',trim(FMT_F5(PR%THICK)),'  resist=',trim(NM)
      NC=1; COND(1)=l1
    case (KEXPOS)
      write(l1,'(A,A)') 'tone=', trim(TONE_STR(PR%ITONE))
      if (PR%RATE > 0.0_DP) l1 = trim(l1)//'  rate='//trim(FMT_F5(PR%RATE))
      NC=1; COND(1)=l1
    case (KDEVEL)
      write(l1,'(A,A)') 'time=',trim(FMT_F5(PR%TIME))
      NC=1; COND(1)=l1
    case (KDEPO)
      write(l1,'(A,A,A,A,A,A)') 'material=',trim(NM),'  rate=',trim(FMT_F5(PR%RATE)),'  time=',trim(FMT_F5(PR%TIME))
      NC=1; COND(1)=l1
    case (KETCH)
      !-- the layers with their rates, in the notation of the input (layer%rate); a long list is continued on the next line
      block
        character(len=32) :: tok; integer :: kk
        NC = 1; l1 = 'layers='
        do kk = 1, PR%NLAYR
          write(tok,'(I0,A,A)') PR%LAYRS(kk), '%', trim(FMT_G(PR%LRATE(kk)))
          if (len_trim(l1) + 1 + len_trim(tok) > 74 .and. NC < 5) then
            COND(NC) = l1; NC = NC + 1; l1 = '       '//trim(tok)
          else if (kk == 1) then
            l1 = trim(l1)//trim(tok)
          else
            l1 = trim(l1)//' '//trim(tok)
          end if
        end do
        COND(NC) = l1
      end block
      write(l2,'(A,A,A,A)') 'time=',trim(FMT_F5(PR%TIME)),'  eta=',trim(FMT_G(PR%ETA))
      NC = NC + 1; COND(NC) = l2
    case (KREMOV)
      NC=0
    case (KDSRAT)
      NC=0
    end select
  end subroutine PROC_CONDITION_LINES

  character(len=8) function TONE_STR(IT) result(S)
    integer, intent(in) :: IT
    select case (IT); case (1); S='posi'; case (2); S='nega'; case default; S=''; end select
  end function TONE_STR

  subroutine VTK_FILENAME(ODIR, STEM, ORDER, KIND_STR, PATH)
    character(len=*), intent(in)  :: ODIR, STEM, KIND_STR
    integer,          intent(in)  :: ORDER
    character(len=*), intent(out) :: PATH
    character(len=8) :: O2
    write(O2,'(I0)') ORDER
    PATH = trim(ODIR)//'/'//trim(STEM)//'_step'//trim(O2)//'_'//trim(KIND_STR)//'.vtk'
  end subroutine VTK_FILENAME

  subroutine ECHO_INPUT_TO_LIS(UN, PATH)
    integer,          intent(in) :: UN
    character(len=*), intent(in) :: PATH
    integer :: IU, IOS
    character(len=1024) :: LINE
    logical :: EX
    if (UN < 0) return
    if (len_trim(PATH) == 0) return
    inquire(file=PATH, exist=EX); if (.not. EX) return
    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) return
    write(UN,'(A)') ''
    write(UN,'(A)') '----- INPUT DATA ('//trim(PATH)//') -----'
    do
      read(IU,'(A)',iostat=IOS) LINE
      if (IOS /= 0) exit
      write(UN,'(A)') trim(LINE)
    end do
    close(IU)
    write(UN,'(A)') '----- END INPUT -----'
    flush(UN)
  end subroutine ECHO_INPUT_TO_LIS

  subroutine PROC_LN_MAT(CTX, PR, LN, MID)
    type(Prectx),  intent(in)  :: CTX
    type(Procrec), intent(in)  :: PR
    integer,       intent(out) :: LN, MID
    integer :: ist2
    character(len=128) :: msg2
    LN = -1; MID = 0
    select case (PR%KIND)
    case (KSUBST, KCOAT, KDEPO)
      if (PR%SAME) then
        LN = LAST_DEPO_LN()
        if (LN >= 1) MID = CTX%ST%LSTK(2, LN+1)
      else
        LN = CTX%ST%NLN; MID = PR%MATID
      end if
    case (KDEVEL, KEXPOS, KDSRAT)
      LN = CTX%ST%NLN - 1
      if (LN >= 1) MID = CTX%ST%LSTK(2, LN+1)
    case (KREMOV)
      call REMOVE_TARGET_LN(CTX%ST, PR, LN, ist2, msg2)
      if (ist2 /= 0) then; LN = -1; MID = 0; return; end if
      if (LN >= 1) MID = CTX%ST%LSTK(2, LN+1)
    end select
  end subroutine PROC_LN_MAT

  character(len=16) function KIND_NAME(K) result(NM)
    integer, intent(in) :: K
    select case (K)
    case (KSUBST); NM = 'Substrate'
    case (KCOAT);  NM = 'Coat'
    case (KEXPOS); NM = 'Expose'
    case (KDEVEL); NM = 'Develop'
    case (KDEPO);  NM = 'Depo'
    case (KETCH);  NM = 'Etch'
    case (KREMOV); NM = 'Remove'
    case (KPATRN); NM = 'Pattern'
    case (KDSRAT); NM = 'DSRateField'
    case (KCMP);   NM = 'CMP'
    case (KOUTPUT); NM = 'output'
    case default;  NM = 'Unknown'
    end select
  end function KIND_NAME

end module Top_sim
