!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Pre_types
  !-- Definitions of all derived types of the simulator (no procedures).
  use Kinds
  use Const_topo, only: MAXLN, LMNAM, LMASK, FLD_INTERVAL, CHKTIME_DEF
  implicit none

  !-- One interval of an axis of [Mesh].
  type Meshseg
    integer  :: N     = 0                            ! number of parts
    real(DP) :: DX    = 0.0_DP                       ! spacing at the end (> 0: at the start, < 0: at the end of the interval)
    logical  :: HASDX = .false.                      ! .false. = equal spacing
  end type Meshseg

  !-- One axis (X, Y or Z) of [Mesh].
  type Meshax
    character(len=1)              :: NAME = ' '
    real(DP),       allocatable   :: BRK(:)          ! ends of the intervals (increasing)
    type(Meshseg),  allocatable   :: MSG(:)          ! the intervals
  end type Meshax

  !-- Segs of one cell edge: up to three points Q (t in [0,1]) and the layers of the intervals between them.
  type Lineseg
    sequence
    real(DP)   :: T0  = -1.0_DP                      ! t of the points Q (-1 = not used)
    real(DP)   :: T1  = -1.0_DP
    real(DP)   :: T2  = -1.0_DP
    integer(2) :: LNA = -1                           ! layers of the intervals, from t = 0 to t = 1
    integer(2) :: LNB = -1
    integer(2) :: LNC = -1
    integer(2) :: LND = -1
    integer(1) :: NQ  = 0                            ! number of points Q, 0..3 (0: one layer on the whole cell edge)
  end type Lineseg

  !-- Node coordinates of the mesh.
  type Meshgeo
    integer               :: NX = 0, NY = 0, NZ = 0  ! numbers of cells
    real(DP), allocatable :: X(:), Y(:), Z(:)        ! node coordinates (length NX+2 etc.; the last one is a dummy)
  end type Meshgeo

  !-- Material table.
  type Mattab
    integer                          :: NMAT = 0     ! number of materials
    integer,            allocatable  :: MTID(:)    ! Material ID
    character(len=LMNAM), allocatable :: MTNAM(:)    ! material name
    integer,            allocatable  :: MTPRP(:)     ! code of the class (Const_topo)
    real(DP),           allocatable  :: MTLRT(:)     ! relative etch rate of a liner
  end type Mattab

  !-- Tolerances (tolerance file).
  type Epsset
    real(DP) :: REPS   = 1.0d-3                      ! minimum offset of a point Q from a node (relative)
    real(DP) :: QEPS   = 0.05d0                      ! Q-epsilon: snap threshold (relative)
    real(DP) :: TEPS   = 1.0d-9                      ! tolerance for two values of t to be the same point
    real(DP) :: VEPS   = 1.0d-9                      ! volume of a degenerate tetrahedron
    real(DP) :: EPSL   = 1.0d-8                      ! tolerance for two points to be the same (distance; keyword LEPS)
    real(DP) :: CPEPS  = 0.3d0                       ! lower bound of cos(phi) (keyword PHI_EPS)
    real(DP) :: SEPS   = 0.1d0                       ! normalized penetration depth for inheriting the normal across a node
    real(DP) :: TSEPS  = 0.3d0                       ! coefficient of the time step (dt <= TSEPS*e_min/rate)
    real(DP) :: DVEPS  = 1.0d-4                      ! lower limit of the development rate (relative to the largest rate)
    real(DP) :: ALEPS  = 0.8d0                       ! coefficient of the upper bound of the rate of the field
    real(DP) :: VLAMDA = 0.1d0                       ! threshold of the treatment of perforations (distance)
    real(DP) :: CEPS   = 1.0d-4                      ! threshold for merging zero-length Segs in the division into tetrahedra
  end type Epsset

  !-- Names of the output files.
  type Vtknm
    character(len=:), allocatable :: ODIR            ! output directory
    character(len=:), allocatable :: STEM            ! name of the input file without extension
  end type Vtknm

  !-- One process block of the input (the fields used depend on the kind of the block).
  type Procrec
    integer    :: KIND  = 0                          ! kind of the block (Const_topo K*)
    integer    :: IPORD = -1                         ! serial number of the block ([output] included)
    integer    :: ISTEP = 0                          ! step number (processes only)
    logical    :: SAME  = .false.                    ! [Depo]/[Epi] same: added to the layer of the preceding deposition
    logical    :: OUTP  = .false.                    ! output requested
    real(DP)   :: THICK = 0.0_DP                     ! thickness ([Substrate], [Coat], [Pattern])
    real(DP)   :: DIR(3) = 0.0_DP                    ! direction
    real(DP)   :: RATE  = 0.0_DP   ! rate_nm_per_sec
    real(DP)   :: GRW(3) = 1.0_DP                    ! growth: ratio of the growth rate in x, y, z
    integer    :: GSHP  = 0                          ! shape: 0 = ellipsoid, 1 = octahedron
    real(DP)   :: TIME  = 0.0_DP   ! time_sec
    real(DP)   :: DT    = 0.0_DP   ! dt
    real(DP)   :: ETA   = -1.0_DP                    ! eta: 0 (isotropic) to 1 (directional); -1 = not given
    integer    :: SEEDMAT(8) = -1                    ! [Epi] seed: material IDs
    integer    :: NSEED   = 0                        ! number of seed materials
    real(DP)   :: QEPSD = -1.0_DP                    ! qeps (< 0 = not given)
    logical    :: MPMETH = .false.                   ! MP-method: .true. = MP method, .false. = direct method
    real(DP)   :: ALEPSD= -1.0_DP                    ! aleps of the block (< 0 = not given)
    real(DP)   :: ZTOP  = -1.0_DP                    ! ztop (< 0 = not given)
    real(DP)   :: CMPTH = -1.0_DP                    ! [CMP] thickness (< 0 = not given)
    integer    :: IDELT = 0                          ! +1 or -1
    integer    :: MATID = -1                         ! material ID (< 0 = not given)
    integer    :: LAYR  = -1                         ! layer ([Remove]; < 0 = not given)
    integer    :: LAYRS(20) = -1                     ! [Etch] layers: layer numbers
    real(DP)   :: LRATE(20) = 1.0_DP                 ! [Etch] rate of each layer (default 1.0)
    integer    :: NLAYR = 0                          ! [Etch] number of layers
    integer    :: MATIDS(20) = -1                    ! materials: material IDs (changed to layer numbers just before the process)
    real(DP)   :: MRATE(20) = 1.0_DP                 ! materials: rate of each material (default 1.0)
    integer    :: NMATID = 0                         ! number of materials
    real(DP)   :: FLDINT = FLD_INTERVAL              ! field-interval
    integer    :: CHKTIME = CHKTIME_DEF              ! chk-time
    !-- Expose / Pattern --------------------------------------------------
    character(len=LMASK) :: MASK = ' '               ! name of the mask file
    logical              :: EXPON = .false.          ! export requested
    character(len=LMASK) :: EXPF  = ' '              ! name of the export file
    integer    :: ITONE = 0        ! tone: 1=posi(TPOSI), 2=nega(TNEGA)
    integer              :: NFLC = 0                 ! number of fluct lines
    integer              :: FLN(8)   = -999          ! fluct: layer number ([Depo]: 0)
    real(DP)             :: FRRMS(8) = 0.0_DP        ! fluct: rrms
    character(len=LMASK) :: FFILE(8) = ' '           ! fluct: name of the file of the field
    real(DP)   :: WAVELN = 0.0_DP                    ! wavelength ([Expose])
    real(DP)   :: DOSE   = 0.0_DP                    ! dose ([Expose])
    real(DP)   :: ANA    = 0.0_DP                    ! NA ([Expose])
    real(DP)   :: RATMN  = 0.0_DP                    ! rate_min ([Expose])
    logical    :: O_MESH   = .false.                 ! [output] mesh
    logical    :: O_INPUT  = .false.                 ! [output] input
    logical    :: O_TETRA  = .false.                 ! [output] tetra
    logical    :: O_INHIB  = .false.                 ! [output] inhibitor
    logical    :: O_EXPORT = .false.                 ! [output] export
    logical    :: O_VTU    = .false.                 ! [output] vtu
    logical    :: O_DEPOF  = .false.                 ! [output] depofield
    logical    :: O_MEAS   = .false.                 ! [output] measure
    logical    :: DFIELD   = .true.                  ! always .true.
  end type Procrec

  !-- Process input: title, mesh axes and the list of the processes.
  type Procin
    character(len=:), allocatable :: TITLE           ! title
    character(len=:), allocatable :: STEM    ! source_stem
    type(Meshax)                  :: AXX, AXY, AXZ   ! the three axes of [Mesh]
    type(Procrec),    allocatable :: PROC(:)         ! the processes
    character(len=256), allocatable :: WARN(:)       ! warnings of the parser (written to the .lis file)
    integer                         :: NWARN = 0
    character(len=:),   allocatable :: PRIORTXT      ! text of the inputs before the restart
  end type Procin

  !-- State of the simulation (the only data that change with time).
  type Simstat
    type(Lineseg), allocatable :: SEG(:,:,:,:)       ! Segs of the cell edges (I,J,K,L=1:7)
    integer(2),    allocatable :: NDLAY(:,:,:)       ! layer number of each node (I,J,K)
    real(DP),      allocatable :: RNODE(:,:,:)      ! dissolution_rate_node
    real(DP),      allocatable :: RQPT(:,:,:,:,:)    ! development rate at the points Q (I,J,K,L,Q=1:2)
    logical,       allocatable :: NTRACK(:,:,:)      ! the node has a development rate
    logical,       allocatable :: QTRACK(:,:,:,:,:)  ! the point Q has a development rate
    integer    :: LSTK(2, MAXLN) = 0                 ! layer stack: (order, material ID) of each layer
    integer    :: NLN   = 1                          ! number of layers
    integer    :: IZV   = -1                         ! upper limit of the loops over z
    integer    :: IPORD = -1                        ! current_process_order
    integer    :: ISTEP = 0                          ! current step number
    real(DP)   :: TCUM  = 0.0_DP                    ! cumulative_time_sec
    real(DP)   :: DT    = 0.0_DP                    ! current_time_step_sec
    real(DP)   :: EPSND(0:1) = 0.0_DP                ! tolerances relative to the cell edge (0: QEPS, 1: REPS)
    real(DP)   :: EPSLM = 0.0_DP                     ! smallest mesh spacing
  end type Simstat

  !-- Data of a *.ds file (field of the development rate).
  type DSData
    integer  :: NX = 0, NY = 0, NZ = 0               ! numbers of parts of the resist
    real(DP), allocatable :: DX(:), DY(:)            ! mesh spacing in x and y
    real(DP), allocatable :: DZ(:)                   ! mesh spacing in z
    real(DP) :: ORG(3) = 0.0_DP                      ! origin
    real(DP), allocatable :: RATE(:,:,:)             ! development rate (NX+1,NY+1,NZ+1)
  end type DSData

  !-- Node layers of an input based on a *.ds file.
  type DSLayout
    integer, allocatable :: SUBK(:)                  ! node layers K of the substrate
    integer, allocatable :: RESK(:)                  ! node layers K of the resist
    integer, allocatable :: VACK(:)                  ! node layers K of vacant
  end type DSLayout

  !-- Context of a run: inputs, mesh and state.
  type Prectx
    type(Mattab)  :: MTAB                            ! material table
    type(Epsset)  :: EPS                             ! tolerances
    type(Procin)  :: PIN                             ! process input
    type(Meshgeo) :: MGEO                            ! node coordinates
    type(Simstat) :: ST                              ! state
    type(Vtknm)   :: VNM                             ! names of the output files
    integer       :: LISUN = -1                      ! unit number of the .lis file
    character(len=512) :: INPATH = ' '               ! path of the input file
    logical        :: HASDS = .false.                ! input based on a *.ds file
    type(DSData)   :: DSDAT
    type(DSLayout) :: DSLAY
  end type Prectx

end module Pre_types
