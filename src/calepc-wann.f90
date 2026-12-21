subroutine calepc_wann(my_id,num_p,ierr,k_multiple)
use mpi
use para
implicit none

integer,intent(in)::my_id,num_p,k_multiple
integer,intent(inout)::ierr
integer::nk_mpi  ! max k number among all proceed
integer::k_mpi   ! k number of this proceed
integer::icpu_mpi,ik_mpi ! for read
character(len=20)::filename

real(8),allocatable::hamiltoR(:,:,:,:,:)
real(8),allocatable::atomic_dR(:,:,:,:,:,:)
real(8),allocatable::deltaHR(:,:,:,:,:)

complex(8),allocatable::deltaHk(:,:)
complex(8),allocatable::hamiltok(:,:)

real(8),allocatable::Enk(:)
real(8),allocatable::Dnk(:)
complex(8),allocatable::Bnk(:,:)
real(8)::ReBnk,ImBnk

complex(8),allocatable::Mk_total(:,:)
complex(8),allocatable::HMHk_total(:,:)
complex(8),allocatable::MHk_total(:,:)
complex(8),allocatable::Mk(:,:)
complex(8),allocatable::HMHk(:,:)
complex(8),allocatable::MHk(:,:)
complex(8),allocatable::M1(:,:)
complex(8),allocatable::M2(:,:)

complex(8),allocatable::Mk_total_mpi(:,:)
complex(8),allocatable::HMHk_total_mpi(:,:)
complex(8),allocatable::MHk_total_mpi(:,:)
real(8)::NEf_mpi

integer::iph,idir
integer::ik,ik1,ik2,ik3
integer::R1,R2,R3,iorb1,iorb2,iorb3,iorb4,iorb,iatom1,iatom2
real(8)::k(3),R(3),kR
complex(8)::ikR
integer,allocatable::ph_base(:,:)
integer,allocatable::integer_k(:,:)

integer::nkpointf,nk1f,nk2f,nk3f
real(8)::degauss0

real(8),allocatable::Gam(:),Gam0(:)

nk1f = nk1 * k_multiple
nk2f = nk2 * k_multiple
nk3f = nk3 * k_multiple
nkpointf = nk1f*nk2f*nk3f
degauss0 = degauss_epc / dble(k_multiple)

allocate(integer_k(nkpointf,3))
allocate(ph_base(natom*3,2))
allocate(atomic_dR(natom,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natom,4))
allocate(hamiltoR(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
allocate(Dnk(natomorb))
allocate(Enk(natomorb))
allocate(Bnk(natomorb,natomorb))
allocate(Gam(natom*3))
allocate(Gam0(natom*3))

call caldR(atomic_dR)


if (my_id == 0) then
write(*,*)
write(*,*)
write(*,*)
write(*,"(A)")"###################################################################################"
write(*,"(A)")"##   Now we calculate the phonon Gamma(Im) within the exponential approximation. ##"
write(*,"(A)")"## Here we only focus on the total phonon linewidth: \Sum_q\nu gamma_q\nu. Ther- ##"
write(*,"(A)")"## -efore we can take a simplified calculation to avoid the double delta functi- ##"
write(*,"(A)")"## -on summation. The electronic state information on a finer k-mesh was got by  ##"
write(*,"(A)")"## using the Closest Wannier Functional interpolation method.                    ##"
write(*,"(A)")"###################################################################################"
write(*,*)
write(*,"(A)")"     Reading CWF_HR.dat file. "
end if

open(unit = 2005, file = "CWF_HR.dat")
    do iorb1 = 1,natomorb
    do iorb2 = 1,natomorb
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)
        read(2005,"(20X,f24.16)")&
        hamiltoR(iorb1,R1,R2,R3,iorb2)
    end do
    end do
    end do
    end do
    end do
close(2005)

    do iatom1 = 1 , natom
    do iatom2 = 1 , natom
    do iorb1 = ao1(iatom1),ao2(iatom1)
    do iorb2 = ao1(iatom2),ao2(iatom2)
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)
!    if (atomic_dR(iatom1,R1,R2,R3,iatom2,4) .gt. 15.0d0) then
!    hamiltoR(iorb1,R1,R2,R3,iorb2) = 0.d00
!    end if
    end do
    end do
    end do
    end do
    end do
    end do
    end do

iph = 0
do iatom1 = 1 , natom
do idir = 1 , 3
iph = iph + 1
ph_base(iph,1) = iatom1
ph_base(iph,2) = idir
end do
end do

ik = 0
do ik1 = 0 , nk1f-1
do ik2 = 0 , nk2f-1
do ik3 = 0 , nk3f-1
ik = ik +1
integer_k(ik,1) = ik1
integer_k(ik,2) = ik2
integer_k(ik,3) = ik3
end do
end do
end do

nk_mpi = ((nkpointf-1)/num_p)+1
k_mpi = nk_mpi
if (my_id .gt. mod(nkpointf-1,num_p)) then
k_mpi = nk_mpi-1
end if

if (my_id == 0) then
call cpu_time(time1)
write(*,"(A)")"     Setup complete."
write(*,"(A,3I5)")"     The new finer k-mesh was ",nk1f,nk2f,nk3f
write(*,'("     Total CPU time spent is: ",f8.2," secs.")')time1
write(*,*)
end if

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
call mpi_barrier(mpi_comm_world,ierr)

if (my_id == 0) then
write(*,"(A)")"     Now we calculate \gamma_{A\alpha A\alpha}."
end if

allocate(deltaHk(natomorb,natomorb))
allocate(hamiltok(natomorb,natomorb))
allocate(deltaHR(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
allocate(Mk_total(natomorb,natomorb))
allocate(HMHk_total(natomorb,natomorb))
allocate(MHk_total(natomorb,natomorb))
allocate(Mk(natomorb,natomorb))
allocate(HMHk(natomorb,natomorb))
allocate(MHk(natomorb,natomorb))


Gam = 0.0d0
Gam0 = 0.0d0

do iph = 1 , natom*3
iatom1 = ph_base(iph,1)
idir = ph_base(iph,2)
deltaHR = 0.0d0

    do iatom2 = 1 , natom
    do iorb1 = ao1(iatom1),ao2(iatom1)
    do iorb2 = ao1(iatom2),ao2(iatom2)
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)

    if (atomic_dR(iatom1,R1,R2,R3,iatom2,4) .gt. 0.1d0) then
    deltaHR(iorb1,R1,R2,R3,iorb2) = &
    hamiltoR(iorb1,R1,R2,R3,iorb2) * &
    atomic_dR(iatom1,R1,R2,R3,iatom2,idir) / &
    atomic_dR(iatom1,R1,R2,R3,iatom2,4)
    end if

    end do
    end do
    end do
    end do
    end do
    end do

    Mk_total    = (0.0d0,0.0d0)
    HMHk_total  = (0.0d0,0.0d0)
    MHk_total   = (0.0d0,0.0d0)
    NEf = 0.0d0


    if (k_mpi .gt. 0) then
    do ik = 1 , k_mpi
    deltaHk  = (0.0d0,0.0d0)
    hamiltok = (0.0d0,0.0d0)
    k(1:3) =  dble(integer_k((ik-1)*num_p+my_id+1,1))/dble(nk1f)*b1(1:3) + &
              dble(integer_k((ik-1)*num_p+my_id+1,2))/dble(nk2f)*b2(1:3) + &
              dble(integer_k((ik-1)*num_p+my_id+1,3))/dble(nk3f)*b3(1:3)

        do R1 = -BVK_size(1),BVK_size(1)
        do R2 = -BVK_size(2),BVK_size(2)
        do R3 = -BVK_size(3),BVK_size(3)

        R(1:3) = dble(R1)*a1(1:3) + dble(R2)*a2(1:3) + dble(R3)*a3(1:3)
        kR     = k(1)*R(1)        + k(2)*R(2)        + k(3)*R(3)
        ikR    = cmplx( 0.0d0 , kR , kind=8 )

            do iorb1 = ao1(iatom1),ao2(iatom1)
            do iorb2 = 1 , natomorb
            deltaHk(iorb1,iorb2) = & 
            deltaHk(iorb1,iorb2) + &
            exp(-ikR) * deltaHR(iorb1,R1,R2,R3,iorb2)
            end do
            end do

            do iorb1 = 1 , natomorb
            do iorb2 = 1 , natomorb
            hamiltok(iorb1,iorb2) = &
            hamiltok(iorb1,iorb2) + &
            exp(-ikR) * hamiltoR(iorb1,R1,R2,R3,iorb2)
            end do
            end do

        end do
        end do
        end do

        Enk = 0.0d0
        Bnk = (0.0d0,0.0d0)
        call cal_Enk_o(natomorb,hamiltok,Enk,Bnk)
        do iorb = 1 , natomorb
        Dnk(iorb) = exp(-(Enk(iorb)-Ef)**2.0d0/(2.0d0*degauss0**2.0d0)) / &
        ((2.0d0*pi)**0.5d0) / degauss0
        end do
        NEf = NEf + sum(Dnk)/dble(nkpointf)


    Mk = (0.0d0,0.0d0)
    MHk = (0.0d0,0.0d0)
    HMHk = (0.0d0,0.0d0)

    do iorb1 = 1 , natomorb
    do iorb2 = 1 , natomorb
    do iorb3 = 1 , natomorb
    Mk(iorb1,iorb3) = Mk(iorb1,iorb3) + &
    conjg(Bnk(iorb2,iorb1)) * Dnk(iorb2) * Bnk(iorb2,iorb3)
    end do
    end do
    end do

    call MMM_multi_c (natomorb,HMHk,deltaHk,Mk,deltaHk,0,0,1)
    call MM_multi_c  (natomorb,MHk,Mk,deltaHk,0,1)

    Mk_total    = Mk_total   + Mk   / dble(nkpointf)
    HMHk_total  = HMHk_total + HMHk / dble(nkpointf)
    MHk_total   = MHk_total  + MHk  / dble(nkpointf)

    end do ! ik
    end if

call mpi_barrier(mpi_comm_world,ierr)
if (my_id == 0) then
allocate(  Mk_total_mpi(natomorb,natomorb))
allocate(HMHk_total_mpi(natomorb,natomorb))
allocate( MHk_total_mpi(natomorb,natomorb))
allocate(M1(natomorb,natomorb))
allocate(M2(natomorb,natomorb))

Mk_total_mpi   = (0.0d0,0.0d0)
HMHk_total_mpi = (0.0d0,0.0d0)
MHk_total_mpi  = (0.0d0,0.0d0)
M1 = (0.0d0,0.0d0)
M2 = (0.0d0,0.0d0)
NEf_mpi = 0.0d0

end if


call MPI_REDUCE(Mk_total, Mk_total_mpi, size(Mk_total), &
     MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
call MPI_REDUCE(HMHk_total, HMHk_total_mpi, size(HMHk_total), &
     MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
call MPI_REDUCE(MHk_total, MHk_total_mpi, size(MHk_total), &
     MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
call MPI_REDUCE(NEf, NEf_mpi, 1, &
     MPI_DOUBLE, MPI_SUM ,0, mpi_comm_world,ierr)
NEf_mpi = NEf_mpi * 2.0d0 ! spin * 2


if (my_id == 0) then

call MM_multi_c  (natomorb,M1,HMHk_total_mpi,Mk_total_mpi,0,0)
call MM_multi_c  (natomorb,M2,MHk_total_mpi,MHk_total_mpi,0,0)

deallocate(  Mk_total_mpi)
deallocate(HMHk_total_mpi)
deallocate( MHk_total_mpi)

do iorb1 = 1 , natomorb
Gam(iph) = Gam(iph) + &
real(M1(iorb1,iorb1),kind=8)*2.0d0 + real(M2(iorb1,iorb1),kind=8)*2.0d0
end do
Gam(iph) = Gam(iph) * 4.1796225d0 * 4.0d0 / 1.44d0 / NEf_mpi * 1000.0d0! meV^2 * u
Gam0(iph) = Gam(iph)/amass(iatom1) ! meV^2
deallocate(M1)
deallocate(M2)

write(*,"(A,I3,A,I3,A)")"     Vibration mode ",iph," / ",natom*3," complete."
call cpu_time(time1)
write(*,'("     Total CPU time spent is: ",f8.2," secs.")')time1
write(*,*)
end if

end do ! iph mod

call mpi_barrier(mpi_comm_world,ierr)


deallocate(deltaHR)
deallocate(atomic_dR)
deallocate(hamiltoR)

if (my_id == 0) then
write(*,"(A)")"     Calculation complete. "
write(*,"(A,f7.4,A)")"     In gauss broaden of ",degauss0," eV."
write(*,"(A,f12.6,A)")"     N(Ef) = ",NEf_mpi," states/eV/unitcell. "
write(*,*)
write(*,"(A)")"     \Xi_{A\alpha} (meV): "
write(*,"(A)")"     No. | Atom |    x    |    y    |    z    |  Total  |"
do iatom1 = 1 , natom
write(*,"(A,I3,A6,f12.2,3f10.2)")"     ",iatom1,aname(iatom1),(Gam0(iatom1*3-2:iatom1*3))**0.5d0,(sum(Gam0(iatom1*3-2:iatom1*3)))**0.5d0
end do
write(*,"(A,f12.2)")"     Total is: ",(sum(Gam0(:)))**0.5d0!/NEf_mpi
write(*,*)
write(*,"(A)")"     \chi_{A\alpha} (meV*u^1/2): "
write(*,"(A)")"     No. | Atom |    x    |    y    |    z    |  Total  |"
do iatom1 = 1 , natom
write(*,"(A,I3,A6,f12.2,3f10.2)")"     ",iatom1,aname(iatom1),(Gam(iatom1*3-2:iatom1*3))**0.5d0,(sum(Gam(iatom1*3-2:iatom1*3)))**0.5d0
end do
write(*,"(A,f12.2)")"     Total is: ",sum(Gam(:))**0.5d0!/NEf_mpi
write(*,*)

open(unit = 2202, file = "Xi_chi.dat")
write(2202,"(2f12.2)")(sum(Gam0(:)))**0.5d0,(sum(Gam(:)))**0.5d0!/NEf_mpi
do iph = 1 , natom*3
iatom1 = ph_base(iph,1)
idir = ph_base(iph,2)
write(2202,"(2I5,2f12.2)")iatom1,idir,(Gam(iph))**0.5d0,(Gam0(iph))**0.5d0
end do
close(2202)

call system('basename "$(pwd)" > workdir')
open(unit = 2201, file = "workdir")
read(2201,"(A)")filename
close(2201)
open(unit = 2200, file = "Gam_Gam0.dat")
write(2200,"(2f12.2,A)")sum(Gam(:))**0.5d0,sum(Gam0(:))**0.5d0,"    "//adjustl(trim(filename))
close(2200)
call system('rm -rf workdir')

end if

call mpi_barrier(mpi_comm_world,ierr)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
return
end subroutine calepc_wann
