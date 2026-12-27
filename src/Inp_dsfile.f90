!  Top3D -- Copyright (C) 2026 Tatsumi Ishizuka
!  SPDX-License-Identifier: GPL-3.0-only
module Inp_dsfile
  !-- Reads a *.ds file (field of the development rate).
  use Kinds
  use Pre_types, only: DSData
  implicit none
  private
  public :: LOAD_DS_FILE

contains

  !-- Reads a *.ds file.
  subroutine LOAD_DS_FILE(PATH, DS, IST, MSG)
    character(len=*), intent(in)  :: PATH
    type(DSData),     intent(out) :: DS
    integer,          intent(out) :: IST
    character(len=*), intent(out) :: MSG
    integer  :: IU, IOS, NX, NY, NZ, NX1, NY1, NZ1, I, J, K, M
    integer  :: NTOT, NB, P, Q, LL
    real(DP) :: X0, Y0, Z0, RVAL
    real(DP), allocatable :: DXR(:), DYR(:), DZR(:), RR(:,:,:), BUF(:)
    character(len=4096) :: LINE
    character(len=1) :: C, PC
    logical  :: EX

    IST = 0; MSG = ' '
    inquire(file=PATH, exist=EX)
    if (.not. EX) then; IST=1; MSG='.ds not found: '//trim(PATH); return; end if

    open(newunit=IU, file=PATH, status='old', action='read', iostat=IOS)
    if (IOS /= 0) then; IST=2; MSG='cannot open: '//trim(PATH); return; end if

    read(IU, *, iostat=IOS) NX, NY, NZ
    if (IOS /= 0) then; IST=3; MSG='.ds line1 must be "NX NY NZ"'; close(IU); return; end if
    if (NX<=0 .or. NY<=0 .or. NZ<=0) then
      IST=4; MSG='.ds NX,NY,NZ must be positive'; close(IU); return
    end if
    NX1 = NX+1; NY1 = NY+1; NZ1 = NZ+1

    allocate(DXR(NX), DYR(NY), DZR(NZ), RR(NX1,NY1,NZ1))
    NTOT = NX + NY + NZ + 3 + NX1*NY1*NZ1
    allocate(BUF(NTOT)); NB = 0
    do
      if (NB >= NTOT) exit
      read(IU, '(A)', iostat=IOS) LINE
      if (IOS /= 0) then
        IST=5; write(MSG,'(A,I0,A,I0,A)') '.ds numeric data insufficient (need ', &
             NTOT, ', got ', NB, ')'; close(IU); deallocate(BUF); return
      end if
      LL = len_trim(LINE); P = 1
      do while (P <= LL .and. NB < NTOT)
        do while (P <= LL .and. LINE(P:P) == ' ');  P = P + 1;  end do
        if (P > LL) exit
        Q = P
        do
          if (Q+1 > LL) exit
          C = LINE(Q+1:Q+1)
          if (C == ' ') exit
          if (C == '-' .or. C == '+') then
            PC = LINE(Q:Q)
            if (PC /= 'E' .and. PC /= 'e' .and. PC /= 'D' .and. PC /= 'd') exit
          end if
          Q = Q + 1
        end do
        read(LINE(P:Q), *, iostat=IOS) RVAL
        if (IOS /= 0) then
          IST=5; MSG='.ds numeric parse error near: '//trim(LINE(P:min(Q,P+30)))
          close(IU); deallocate(BUF); return
        end if
        NB = NB + 1; BUF(NB) = RVAL; P = Q + 1
      end do
    end do
    close(IU)
    DXR = BUF(1:NX); DYR = BUF(NX+1:NX+NY); DZR = BUF(NX+NY+1:NX+NY+NZ)
    X0 = BUF(NX+NY+NZ+1); Y0 = BUF(NX+NY+NZ+2); Z0 = BUF(NX+NY+NZ+3)
    M = NX + NY + NZ + 3
    do K = 1, NZ1
      do J = 1, NY1
        do I = 1, NX1
          M = M + 1; RR(I,J,K) = BUF(M)
        end do
      end do
    end do
    deallocate(BUF)

    DS%NX = NX; DS%NY = NY; DS%NZ = NZ
    DS%ORG = (/X0, Y0, Z0/)
    allocate(DS%DX(NX), DS%DY(NY), DS%DZ(NZ), DS%RATE(NX1,NY1,NZ1))
    DS%DX = DXR
    DS%DY = DYR
    do M = 1, NZ
      DS%DZ(M) = DZR(NZ - M + 1)
    end do
    do K = 1, NZ1
      DS%RATE(:,:,K) = RR(:,:, NZ1 - K + 1)
    end do
  end subroutine LOAD_DS_FILE

end module Inp_dsfile
