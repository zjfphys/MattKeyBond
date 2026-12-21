subroutine calcohp(my_id,num_p,ierr)
use mpi
use para
use qe_symmetry
implicit none

integer,intent(in)::my_id,num_p
integer,intent(inout)::ierr
integer::k_mpi   ! k number of this proceed
integer::ik_mpi,nk_mpi,ip

!!!!!!!!!!!!!!!! read CWF related !!!!!!!!!!!!!!!!!
character(len=20)::filename
real(8)::ReBnk_CWF,ImBnk_CWF

complex(8),allocatable::Bnk_CWF(:,:)
real(8),allocatable::Enk_CWF(:,:)
real(8),allocatable::hamiltoR_CWF(:,:,:,:,:)
integer,allocatable::index_bond(:,:)

real(8),allocatable::CWF_cohp(:,:,:)
real(8),allocatable::cohp_total(:,:)
complex(8)::cohp

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

integer::i2atom,n2atom
integer::iatom1,iatom2,R1,R2,R3
integer::iorb1,iorb2,iorb,ik,iedos
real(8)::k(3),R(3),kR
complex(8)::ikR
real(8),allocatable::k_full(:,:)
integer,allocatable::k_source_map(:,:)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

allocate(Enk_CWF(natomorb,nk1*nk2*nk3))
allocate(Bnk_CWF(natomorb,   natomorb))
allocate(hamiltoR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
Enk_CWF = 0.0d0
Bnk_CWF = (0.0d0,0.0d0)
hamiltoR_CWF = 0.0d0

call build_full_k_map(k_full,k_source_map)

open(unit = 2005, file = "CWF_HR.dat")
    do iorb1 = 1,natomorb
    do iorb2 = 1,natomorb
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)
        read(2005,"(20X,f24.16)")&
        hamiltoR_CWF(iorb1,R1,R2,R3,iorb2)
    end do
    end do
    end do
    end do
    end do
close(2005)

open(unit = 3002, file = "icohp.dat")
read(3002,*)n2atom
allocate(index_bond(n2atom,5))
allocate(cohp_total(n2atom,nedos))
allocate(CWF_cohp(n2atom,natomorb,nk1*nk2*nk3))
index_bond = 0
CWF_cohp = 0.0d0
cohp_total = 0.0d0
do i2atom = 1 , n2atom
read(3002,*)index_bond(i2atom,1:5)
end do
close(3002)

write(filename,*)my_id
open(unit = 2100+my_id,file ="./MKBtmp/CWF_"//trim(adjustl(filename))//".dat")
read(2100+my_id,*)k_mpi

if (k_mpi .gt. 0) then
do ik_mpi = 1 , k_mpi
read(2100+my_id,*)ik
k(1:3) = 2.0d0*pi/alat*k_full(ik,1:3)

do iorb = 1 , natomorb

    !!!!!!!!!!!!!!!!!!! read E/Bnk_CWF !!!!!!!!!!!!!!!!!!!!!!!!!
    do iorb1 = 1 , natomorb
    read(2100+my_id,"(3f24.16)")&
    Enk_CWF(iorb,ik),ReBnk_CWF,ImBnk_CWF
    Bnk_CWF(iorb,iorb1) = cmplx(ReBnk_CWF,ImBnk_CWF,kind =8)
    end do

        !!!!!!!!!!!!!!! bond cohp !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        do i2atom = 1 , n2atom
        iatom1 = index_bond(i2atom,1)
        R1     = index_bond(i2atom,2)
        R2     = index_bond(i2atom,3)
        R3     = index_bond(i2atom,4)
        iatom2 = index_bond(i2atom,5)

        R(1:3) = dble(R1)*a1(1:3) + dble(R2)*a2(1:3) + dble(R3)*a3(1:3)
        kR     = k(1)*R(1) + k(2)*R(2) + k(3)*R(3)
        ikR    = cmplx( 0.0d0 , kR , kind=8)

            cohp = (0.0d0,0.0d0)
            do iorb1 = 1 , n1atomorb(iatom1)
            do iorb2 = 1 , n1atomorb(iatom2)
            cohp = cohp + exp(-ikR) * &
                 (Bnk_CWF(iorb,iorb1-1+ao1(iatom1))) * &
            conjg(Bnk_CWF(iorb,iorb2-1+ao1(iatom2))) * &
            hamiltoR_CWF(iorb1-1+ao1(iatom1),R1,R2,R3,iorb2-1+ao1(iatom2))
            end do
            end do
            CWF_cohp(i2atom,iorb,ik) = real(cohp,kind=8)
        end do ! i2atom

end do
end do
end if  !k_mpi .gt. 0

close(2100+my_id)

deallocate(hamiltoR_CWF)
deallocate(index_bond)
deallocate(Bnk_CWF)
deallocate(k_full)
deallocate(k_source_map)

call mpi_barrier(mpi_comm_world,ierr)

!!!!!!!!!!!!!!! OUTPUT !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    if (my_id == 0)write(*,"(A)")" Calculate COHP......"
    do ip = 0 , num_p-1
    nk_mpi = ((nk1*nk2*nk3-1)/num_p)+1
    k_mpi = nk_mpi
    if (ip .gt. mod(nk1*nk2*nk3-1,num_p)) k_mpi = nk_mpi-1
        if (k_mpi .gt. 0) then
        do ik_mpi = 1 , k_mpi
        ik = (ik_mpi-1)*num_p+ip+1
        call mpi_bcast  (Enk_CWF (:,ik), size(Enk_CWF(:,ik)), &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        call mpi_bcast  (CWF_cohp(:,:,ik), size(CWF_cohp(:,:,ik)), &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        end do
        end if
    end do
    call mpi_barrier(mpi_comm_world,ierr)

    nk_mpi = ((nedos-1)/num_p)+1
    k_mpi = nk_mpi
    if (my_id .gt. mod(nedos-1,num_p)) k_mpi = nk_mpi-1

    do ik_mpi = 1 , k_mpi
    iedos = (ik_mpi-1)*num_p+my_id+1
        call tetra_weighted_dos(ene(iedos), natomorb, n2atom, Enk_CWF, CWF_cohp, cohp_total(:,iedos), 2.0d0)
    end do
    call mpi_barrier(mpi_comm_world,ierr)

    do ip = 0 , num_p-1
    nk_mpi = ((nedos-1)/num_p)+1
    k_mpi = nk_mpi
    if (ip .gt. mod(nedos-1,num_p)) k_mpi = nk_mpi-1
        do ik_mpi = 1 , k_mpi
        iedos = (ik_mpi-1)*num_p+ip+1
        call mpi_bcast  (cohp_total(:,iedos), size( cohp_total(:,iedos)), &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        end do
    end do
    call mpi_barrier(mpi_comm_world,ierr)
    deallocate(Enk_CWF)
    deallocate(CWF_cohp)

    if (my_id == 0) then
        write(*,"(A)")"  Output cohp.dat"
        open(unit = 4002,file="cohp.dat")
        do iedos = 1 , nedos
        if (abs(ene(iedos)-Ef) .lt. 1.0d-3 ) then
        write(4002,"(*(f16.8))",advance="no")ene(iedos)-Ef,cohp_total(:,iedos)
        write(4002,"(A)")"  E_Fermi"
        else
        write(4002,"(*(f16.8))")ene(iedos)-Ef,cohp_total(:,iedos)
        end if
        end do
        close(4002)
        write(*,*)
        write(*,*)
    end if
deallocate(cohp_total)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

return
end subroutine calcohp
