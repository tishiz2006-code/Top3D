!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Td6_rec
  !-- Record, for each cell, of the layer given to a region that the polyhedra do not cover.
  !   Saved beside the restart file as <exp>.td6rec.
  implicit none
  private
  public :: G6_NBF
  public :: G6_REC, TD6_REC_ENSURE, TD6_REC_SAVE, TD6_REC_LOAD
  integer(2), allocatable, save :: G6_REC(:,:,:,:)
  integer(1), allocatable, save :: G6_NBF(:,:,:,:)
contains
  !-- Allocates the record.
  subroutine TD6_REC_ENSURE(NX, NY, NZ)
    integer, intent(in) :: NX, NY, NZ
    integer(2), allocatable :: T(:,:,:,:)
    integer :: a, b, c
    if (allocated(G6_REC)) then
      if (size(G6_REC,1) == NX .and. size(G6_REC,2) == NY .and. size(G6_REC,3) == NZ) return
      allocate(T(NX,NY,NZ,6)); T = 0_2
      a = min(NX, size(G6_REC,1)); b = min(NY, size(G6_REC,2)); c = min(NZ, size(G6_REC,3))
      T(1:a,1:b,1:c,:) = G6_REC(1:a,1:b,1:c,:)
      call move_alloc(T, G6_REC)
    else
      allocate(G6_REC(NX,NY,NZ,6)); G6_REC = 0_2
    end if
  end subroutine TD6_REC_ENSURE

  !-- Saves the record beside the restart file.
  subroutine TD6_REC_SAVE(PATH)
    character(len=*), intent(in) :: PATH
    integer :: U, IOS
    if (.not. allocated(G6_REC)) return
    open(newunit=U, file=trim(PATH)//'.td6rec', access='stream', form='unformatted', status='replace', iostat=IOS)
    if (IOS /= 0) return
    write(U) size(G6_REC,1), size(G6_REC,2), size(G6_REC,3)
    write(U) G6_REC
    close(U)
    if (allocated(G6_NBF)) then
      open(newunit=U, file=trim(PATH)//'.td6nbf', access='stream', form='unformatted', status='replace', iostat=IOS)
      if (IOS /= 0) return
      write(U) size(G6_NBF,1), size(G6_NBF,2), size(G6_NBF,3)
      write(U) G6_NBF
      close(U)
    end if
  end subroutine TD6_REC_SAVE

  !-- Loads the record.
  subroutine TD6_REC_LOAD(PATH)
    character(len=*), intent(in) :: PATH
    integer :: U, IOS, D(3)
    if (allocated(G6_REC)) deallocate(G6_REC)
    open(newunit=U, file=trim(PATH)//'.td6rec', access='stream', form='unformatted', status='old', iostat=IOS)
    if (IOS /= 0) return
    read(U, iostat=IOS) D
    if (IOS == 0) then
      allocate(G6_REC(D(1),D(2),D(3),6))
      read(U, iostat=IOS) G6_REC
      if (IOS /= 0) deallocate(G6_REC)
    end if
    close(U)
    if (allocated(G6_NBF)) deallocate(G6_NBF)
    open(newunit=U, file=trim(PATH)//'.td6nbf', access='stream', form='unformatted', status='old', iostat=IOS)
    if (IOS == 0) then
      read(U, iostat=IOS) D
      if (IOS == 0) then
        allocate(G6_NBF(D(1),D(2),D(3),6))
        read(U, iostat=IOS) G6_NBF
        if (IOS /= 0) deallocate(G6_NBF)
      end if
      close(U)
    end if
  end subroutine TD6_REC_LOAD

end module Td6_rec
