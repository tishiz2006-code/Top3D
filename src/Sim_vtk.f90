!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Sim_vtk
  !-- Writers of the mesh files: legacy VTK (ASCII) and VTU (XML, appended binary).
  use Kinds
  implicit none
  private
  public :: WRITE_VTK_MIXED, WRITE_VTU_MIXED, TET_VOL

contains

  !-- Volume of a tetrahedron.
  real(DP) function TET_VOL(P0, P1, P2, P3) result(V)
    real(DP), intent(in) :: P0(3), P1(3), P2(3), P3(3)
    real(DP) :: A(3), B(3), C(3), D
    A = P1 - P0; B = P2 - P0; C = P3 - P0
    D = A(1)*(B(2)*C(3) - B(3)*C(2)) &
      - A(2)*(B(1)*C(3) - B(3)*C(1)) &
      + A(3)*(B(1)*C(2) - B(2)*C(1))
    V = abs(D) / 6.0_DP
  end function TET_VOL

  !-- Writes tetrahedra and hexahedra to a legacy VTK file.
  subroutine WRITE_VTK_MIXED(PATH, NT, TV, TL, NH, HV, HL, VTOL, NFILT, IST, MSG, USED, LN2MAT)
    character(len=*), intent(in)  :: PATH
    integer,          intent(in)  :: NT, NH
    real(DP),         intent(in)  :: TV(3,4,*), HV(3,8,*)
    integer,          intent(in)  :: TL(*), HL(*)
    real(DP),         intent(in)  :: VTOL
    integer,          intent(out) :: NFILT, IST
    character(len=*), intent(out) :: MSG
    logical, optional, intent(inout) :: USED(0:)
    integer, optional, intent(in)    :: LN2MAT(0:)
    integer :: IU, IOS, T, H, V, IDX, NKEEP
    integer :: KEEP(max(NT,1))
    integer :: NPTS, NCELLS, CSIZE
    character(len=512) :: LINE

    IST = 0; MSG = ' '; NFILT = 0

    NKEEP = 0
    do T = 1, NT
      if (TET_VOL(TV(:,1,T), TV(:,2,T), TV(:,3,T), TV(:,4,T)) > VTOL) then
        NKEEP = NKEEP + 1; KEEP(NKEEP) = T
      else
        NFILT = NFILT + 1
      end if
    end do

    NPTS   = NKEEP*4 + NH*8
    NCELLS = NKEEP + NH
    CSIZE  = NKEEP*5 + NH*9

    open(newunit=IU, file=PATH, status='replace', action='write', iostat=IOS)
    if (IOS /= 0) then; IST=1; MSG='cannot open for write: '//trim(PATH); return; end if

    write(IU,'(A)') '# vtk DataFile Version 3.0'
    write(IU,'(A)') 'TOP3D V5-ML Cell-wise output (tetra+hexa)'
    write(IU,'(A)') 'ASCII'
    write(IU,'(A)') 'DATASET UNSTRUCTURED_GRID'

    !-- POINTS
    write(IU,'(A)') ''
    write(LINE,'(A,I0,A)') 'POINTS ', NPTS, ' float'
    write(IU,'(A)') trim(LINE)
    do T = 1, NKEEP
      do V = 1, 4
        write(IU,'(A)') trim(XYZ(TV(:,V,KEEP(T))))
      end do
    end do
    do H = 1, NH
      do V = 1, 8
        write(IU,'(A)') trim(XYZ(HV(:,V,H)))
      end do
    end do

    !-- CELLS
    write(IU,'(A)') ''
    write(LINE,'(A,I0,1X,I0)') 'CELLS ', NCELLS, CSIZE
    write(IU,'(A)') trim(LINE)
    IDX = 0
    do T = 1, NKEEP
      write(LINE,'(A,4(1X,I0))') '4', IDX, IDX+1, IDX+2, IDX+3
      write(IU,'(A)') trim(LINE); IDX = IDX + 4
    end do
    do H = 1, NH
      write(LINE,'(A,8(1X,I0))') '8', IDX, IDX+1, IDX+2, IDX+3, IDX+4, IDX+5, IDX+6, IDX+7
      write(IU,'(A)') trim(LINE); IDX = IDX + 8
    end do

    !-- CELL_TYPES
    write(IU,'(A)') ''
    write(LINE,'(A,I0)') 'CELL_TYPES ', NCELLS
    write(IU,'(A)') trim(LINE)
    do T = 1, NKEEP; write(IU,'(A)') '10'; end do
    do H = 1, NH;    write(IU,'(A)') '12'; end do

    !-- CELL_DATA
    write(IU,'(A)') ''
    write(LINE,'(A,I0)') 'CELL_DATA ', NCELLS
    write(IU,'(A)') trim(LINE)
    write(IU,'(A)') 'SCALARS layer int 1'
    write(IU,'(A)') 'LOOKUP_TABLE default'
    do T = 1, NKEEP
      write(LINE,'(I0)') TL(KEEP(T)); write(IU,'(A)') trim(LINE)
      if (present(USED)) then
        if (TL(KEEP(T)) >= lbound(USED,1) .and. TL(KEEP(T)) <= ubound(USED,1)) &
          USED(TL(KEEP(T))) = .true.
      end if
    end do
    do H = 1, NH
      write(LINE,'(I0)') HL(H); write(IU,'(A)') trim(LINE)
      if (present(USED)) then
        if (HL(H) >= lbound(USED,1) .and. HL(H) <= ubound(USED,1)) USED(HL(H)) = .true.
      end if
    end do

    write(IU,'(A)') 'SCALARS material int 1'
    write(IU,'(A)') 'LOOKUP_TABLE default'
    do T = 1, NKEEP
      write(LINE,'(I0)') MAT_OF(TL(KEEP(T)), LN2MAT); write(IU,'(A)') trim(LINE)
    end do
    do H = 1, NH
      write(LINE,'(I0)') MAT_OF(HL(H), LN2MAT); write(IU,'(A)') trim(LINE)
    end do

    close(IU)
  end subroutine WRITE_VTK_MIXED

  pure integer function MAT_OF(LN, LN2MAT) result(M)
    integer, intent(in) :: LN
    integer, optional, intent(in) :: LN2MAT(0:)
    M = LN
    if (present(LN2MAT)) then
      if (LN >= lbound(LN2MAT,1) .and. LN <= ubound(LN2MAT,1)) M = LN2MAT(LN)
    end if
  end function MAT_OF

  !-- Writes tetrahedra and hexahedra to a VTU file.
  subroutine WRITE_VTU_MIXED(PATH, NT, TV, TL, NH, HV, HL, VTOL, NFILT, IST, MSG, USED, LN2MAT)
    character(len=*), intent(in)  :: PATH
    integer,          intent(in)  :: NT, NH
    real(DP),         intent(in)  :: TV(3,4,*), HV(3,8,*)
    integer,          intent(in)  :: TL(*), HL(*)
    real(DP),         intent(in)  :: VTOL
    integer,          intent(out) :: NFILT, IST
    character(len=*), intent(out) :: MSG
    logical, optional, intent(inout) :: USED(0:)
    integer, optional, intent(in)    :: LN2MAT(0:)
    integer :: IU, IOS, T, H, V, NKEEP, NPTS, NCELLS, NCONN, i
    integer :: KEEP(max(NT,1))
    real(kind=4),    allocatable :: PXYZ(:)
    integer(kind=4), allocatable :: CONN(:), OFFS(:), LAYR(:), MATA(:)
    integer(kind=1), allocatable :: TYP1(:)
    integer(kind=4) :: o0,o1,o2,o3,o4,o5, bp,bc,bo,bt,bl
    character(len=32) :: sp0,sp1,sp2,sp3,sp4,sp5, snp, snc
    character(len=1), parameter :: NL = char(10)
    IST=0; MSG=' '; NFILT=0

    NKEEP=0
    do T=1,NT
      if (TET_VOL(TV(:,1,T),TV(:,2,T),TV(:,3,T),TV(:,4,T)) > VTOL) then
        NKEEP=NKEEP+1; KEEP(NKEEP)=T
      else; NFILT=NFILT+1; end if
    end do
    NPTS=NKEEP*4+NH*8; NCELLS=NKEEP+NH; NCONN=NPTS
    allocate(PXYZ(max(3*NPTS,1)), CONN(max(NCONN,1)), OFFS(max(NCELLS,1)), &
             LAYR(max(NCELLS,1)), TYP1(max(NCELLS,1)))
    i=0
    do T=1,NKEEP
      do V=1,4
        PXYZ(3*i+1)=real(TV(1,V,KEEP(T)),4); PXYZ(3*i+2)=real(TV(2,V,KEEP(T)),4)
        PXYZ(3*i+3)=real(TV(3,V,KEEP(T)),4); i=i+1
      end do
    end do
    do H=1,NH
      do V=1,8
        PXYZ(3*i+1)=real(HV(1,V,H),4); PXYZ(3*i+2)=real(HV(2,V,H),4)
        PXYZ(3*i+3)=real(HV(3,V,H),4); i=i+1
      end do
    end do
    do i=1,NCONN; CONN(i)=int(i-1,4); end do
    do T=1,NKEEP; OFFS(T)=int(4*T,4); TYP1(T)=10_1; LAYR(T)=int(TL(KEEP(T)),4); end do
    do H=1,NH
      OFFS(NKEEP+H)=int(4*NKEEP+8*H,4); TYP1(NKEEP+H)=12_1; LAYR(NKEEP+H)=int(HL(H),4)
    end do
    bp=int(NPTS*3*4,4); bc=int(NCONN*4,4); bo=int(NCELLS*4,4)
    bt=int(NCELLS,4);   bl=int(NCELLS*4,4)
    o0=0; o1=o0+4+bp; o2=o1+4+bc; o3=o2+4+bo; o4=o3+4+bt
    o5=o4+4+bl
    write(sp0,'(I0)') o0; write(sp1,'(I0)') o1; write(sp2,'(I0)') o2
    write(sp3,'(I0)') o3; write(sp4,'(I0)') o4; write(sp5,'(I0)') o5
    allocate(MATA(max(NCELLS,1)))
    do i = 1, NCELLS
      if (present(LN2MAT)) then
        if (LAYR(i) >= lbound(LN2MAT,1) .and. LAYR(i) <= ubound(LN2MAT,1)) then
          MATA(i) = int(LN2MAT(LAYR(i)),4)
        else
          MATA(i) = LAYR(i)
        end if
      else
        MATA(i) = LAYR(i)
      end if
    end do
    write(snp,'(I0)') NPTS; write(snc,'(I0)') NCELLS

    open(newunit=IU, file=PATH, access='stream', form='unformatted', &
         status='replace', iostat=IOS)
    if (IOS/=0) then; IST=1; MSG='cannot open for write: '//trim(PATH); return; end if
    write(IU) '<?xml version="1.0"?>'//NL
    write(IU) '<VTKFile type="UnstructuredGrid" version="1.0" '// &
              'byte_order="LittleEndian" header_type="UInt32">'//NL
    write(IU) '  <UnstructuredGrid>'//NL
    write(IU) '    <Piece NumberOfPoints="'//trim(snp)// &
              '" NumberOfCells="'//trim(snc)//'">'//NL
    write(IU) '      <Points>'//NL
    write(IU) '        <DataArray type="Float32" NumberOfComponents="3" '// &
              'format="appended" offset="'//trim(sp0)//'"/>'//NL
    write(IU) '      </Points>'//NL
    write(IU) '      <Cells>'//NL
    write(IU) '        <DataArray type="Int32" Name="connectivity" '// &
              'format="appended" offset="'//trim(sp1)//'"/>'//NL
    write(IU) '        <DataArray type="Int32" Name="offsets" '// &
              'format="appended" offset="'//trim(sp2)//'"/>'//NL
    write(IU) '        <DataArray type="UInt8" Name="types" '// &
              'format="appended" offset="'//trim(sp3)//'"/>'//NL
    write(IU) '      </Cells>'//NL
    write(IU) '      <CellData Scalars="material">'//NL
    write(IU) '        <DataArray type="Int32" Name="layer" '// &
              'format="appended" offset="'//trim(sp4)//'"/>'//NL
    write(IU) '        <DataArray type="Int32" Name="material" '// &
              'format="appended" offset="'//trim(sp5)//'"/>'//NL
    write(IU) '      </CellData>'//NL
    write(IU) '    </Piece>'//NL//'  </UnstructuredGrid>'//NL
    write(IU) '  <AppendedData encoding="raw">'//NL//'    _'
    write(IU) bp; if (NPTS>0)   write(IU) PXYZ(1:3*NPTS)
    write(IU) bc; if (NCONN>0)  write(IU) CONN(1:NCONN)
    write(IU) bo; if (NCELLS>0) write(IU) OFFS(1:NCELLS)
    write(IU) bt; if (NCELLS>0) write(IU) TYP1(1:NCELLS)
    if (present(USED)) then
      do i = 1, NCELLS
        if (LAYR(i) >= lbound(USED,1) .and. LAYR(i) <= ubound(USED,1)) USED(LAYR(i)) = .true.
      end do
    end if
    write(IU) bl; if (NCELLS>0) write(IU) LAYR(1:NCELLS)
    write(IU) bl; if (NCELLS>0) write(IU) MATA(1:NCELLS)
    write(IU) NL//'  </AppendedData>'//NL//'</VTKFile>'//NL
    close(IU)
    deallocate(PXYZ, CONN, OFFS, LAYR, TYP1, MATA)
  end subroutine WRITE_VTU_MIXED

  function XYZ(P) result(S)
    real(DP), intent(in) :: P(3)
    character(len=64)    :: S
    character(len=32)    :: A, B, C
    write(A,'(F30.6)') P(1)
    write(B,'(F30.6)') P(2)
    write(C,'(F30.6)') P(3)
    S = trim(adjustl(A))//' '//trim(adjustl(B))//' '//trim(adjustl(C))
  end function XYZ

end module Sim_vtk
