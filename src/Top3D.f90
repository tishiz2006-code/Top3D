!=======================================================================
!  Top3D -- three-dimensional topography simulator
!  Copyright (C) 2026 Tatsumi Ishizuka
!
!  This program is free software: you can redistribute it and/or modify
!  it under the terms of the GNU General Public License as published by
!  the Free Software Foundation, version 3.
!
!  This program is distributed in the hope that it will be useful, but
!  WITHOUT ANY WARRANTY; without even the implied warranty of
!  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
!  General Public License (file LICENSE) for more details.
!=======================================================================
program Top3D
  !-- Main program of Top3D.
  !   Usage: Top3D <input file> <material table> <output directory> <mask directory> <tolerance file>
  use Kinds; use Pre_types; use Top_cntl; use Top_sim
  use Const_topo, only: ALEPS_CAP
  use Top_listing, only: TOP3D_PROGVER, TOP3D_SRCVER, TOP_START, STAMP_NOW
  implicit none
  type(Prectx) :: CTX; integer :: IST, nargs
  character(len=512) :: INP, MT, OUTD, MASKD, EPSF
  character(len=256) :: MSG
  call TOP_START()
  print '(A)', ' '//TOP3D_PROGVER//' <'//TOP3D_SRCVER//'>'
  print '(A)', ' Started at '//trim(STAMP_NOW())
  nargs = command_argument_count()
  call get_command_argument(1, INP)
  call get_command_argument(2, MT)
  call get_command_argument(3, OUTD)
  call get_command_argument(4, MASKD)
  call get_command_argument(5, EPSF)
  call BUILD_PRE_CONTEXT(trim(INP), trim(MT), trim(EPSF), trim(OUTD), CTX, IST, MSG)
  if (IST/=0) then
    call REPORT_ERR(trim(OUTD), 'BUILD_ERR', IST, trim(MSG), trim(INP))
    print *,'BUILD_ERR',IST,trim(MSG); stop 2
  end if
  call SET_PARAM(CTX)
  call RUN_SIMULATION(CTX, trim(MASKD), IST, MSG)
  if (IST/=0) then
    call REPORT_ERR(trim(OUTD), 'RUN_ERR', IST, trim(MSG), trim(INP))
    print *,'RUN_ERR',IST,trim(MSG); stop 3
  end if
  call CLEAR_ERR(trim(OUTD))

contains

  subroutine SET_PARAM(CTX)
    type(Prectx), intent(inout) :: CTX
    integer  :: i, j, k
    real(DP) :: dx, dy, dz, dxy, dxz, dyz, dxyz, amax, ac
    amax = 0.0_DP
    do k = 1, CTX%MGEO%NZ
       dz = CTX%MGEO%Z(k+1) - CTX%MGEO%Z(k)
       if (dz <= 0.0_DP) cycle
       do j = 1, CTX%MGEO%NY
          dy = CTX%MGEO%Y(j+1) - CTX%MGEO%Y(j)
          if (dy <= 0.0_DP) cycle
          do i = 1, CTX%MGEO%NX
             dx = CTX%MGEO%X(i+1) - CTX%MGEO%X(i)
             if (dx <= 0.0_DP) cycle
             dxy  = sqrt(dx*dx + dy*dy)
             dxz  = sqrt(dx*dx + dz*dz)
             dyz  = sqrt(dy*dy + dz*dz)
             dxyz = sqrt(dx*dx + dy*dy + dz*dz)
             ac = max( dxy/dx, dxy/dy, dxz/dx, dxz/dz, dyz/dy, dyz/dz, &
                       dxyz/dx, dxyz/dy, dxyz/dz )
             if (ac > amax) amax = ac
          end do
       end do
    end do
    if (amax > 0.0_DP) then
       CTX%EPS%ALEPS = min(amax, ALEPS_CAP)
    end if
  end subroutine SET_PARAM

  subroutine REPORT_ERR(OUTD, STAGE, IST, MSG, INP)
    character(len=*), intent(in) :: OUTD, STAGE, MSG, INP
    integer,          intent(in) :: IST
    integer :: U, IOS
    character(len=:), allocatable :: PATH
    if (len_trim(OUTD) > 0) then; PATH = trim(OUTD)//'/ERROR.txt'; else; PATH = 'ERROR.txt'; end if
    open(newunit=U, file=PATH, status='replace', action='write', iostat=IOS)
    if (IOS /= 0) return
    write(U,'(A)')      '*** Top3D ERROR ***'
    write(U,'(A)')      'input  : '//trim(INP)
    write(U,'(2A)')     'stage  : ', trim(STAGE)
    write(U,'(A,I0)')   'code   : ', IST
    write(U,'(A)')      'message: '//trim(MSG)
    close(U)
  end subroutine REPORT_ERR

  subroutine CLEAR_ERR(OUTD)
    character(len=*), intent(in) :: OUTD
    integer :: U, IOS
    logical :: EX
    character(len=:), allocatable :: PATH
    if (len_trim(OUTD) > 0) then; PATH = trim(OUTD)//'/ERROR.txt'; else; PATH = 'ERROR.txt'; end if
    inquire(file=PATH, exist=EX); if (.not. EX) return
    open(newunit=U, file=PATH, status='old', iostat=IOS)
    if (IOS == 0) close(U, status='delete')
  end subroutine CLEAR_ERR

end program Top3D
