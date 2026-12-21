subroutine calbond(my_id,num_p,ierr)
use mpi
use para
implicit none

integer,intent(in)::my_id,num_p
integer,intent(inout)::ierr
integer::nk_mpi  ! max k number around all proceed
integer::k_mpi   ! k number of this proceed
integer::k_index

integer::iorb1,iorb2,iorb3,iorb4,iorb,ik
real(8)::k(3),R(3),kR
complex(8)::ikR
character(len=20)::filename

real(8)::deltaEnk

!!!!!!!!!!!!!!!!!CWF related!!!!!!!!!!!!!!!!!!!!!!!
complex(8)::Bnk_CWF(natomorb,natomorb)
real(8)::Enk_CWF(natomorb,nkpoint)

integer::norb_atom1,norb_atom2,ibond,ibond2,nbond,i2atom,n2atom,nbond_tot
integer::iatom1_den,iatom2_den,R1_den,R2_den,R3_den
integer,allocatable::index_bond(:,:)
real(8),allocatable::bond_SVD(:)
real(8),allocatable::hopp_SVD(:)
real(8),allocatable::atom1_SVD(:,:)
real(8),allocatable::atom2_SVD(:,:)
complex(8)::cohp
real(8),allocatable::anti_EF(:)
real(8),allocatable::bond_EF(:)
real(8)::dostot,ReBnk_CWF,ImBnk_CWF
real(8),allocatable::CWF_bond(:,:,:),CWF_anti(:,:,:)
real(8)::bond_EF_bar(700),anti_EF_bar(700)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

nk_mpi = ((nkpoint-1)/num_p)+1
k_mpi = nk_mpi
if (my_id .gt. mod(nkpoint-1,num_p)) k_mpi = nk_mpi-1

open(unit = 4001, file = "2atombond.dat")
read(4001,*)n2atom
read(4001,*)nbond_tot

allocate(index_bond(nbond_tot,8))
allocate(bond_SVD(nbond_tot))
allocate(hopp_SVD(nbond_tot))
allocate(atom1_SVD(nbond_tot,maxval(n1atomorb)))
allocate(atom2_SVD(nbond_tot,maxval(n1atomorb)))
allocate(CWF_anti(nbond_tot,natomorb,nkpoint))
allocate(CWF_bond(nbond_tot,natomorb,nkpoint))


ibond2 = 0
do i2atom = 1 , n2atom
read(4001,"(5I5)")iatom1_den,R1_den,R2_den,R3_den,iatom2_den
read(4001,"(3I5)")nbond,norb_atom1,norb_atom2
    do ibond = 1 , nbond
    ibond2 = ibond2 + 1
    index_bond(ibond2,1) = iatom1_den
    index_bond(ibond2,2) = R1_den
    index_bond(ibond2,3) = R2_den
    index_bond(ibond2,4) = R3_den
    index_bond(ibond2,5) = iatom2_den
    index_bond(ibond2,6) = nbond
    index_bond(ibond2,7) = norb_atom1
    index_bond(ibond2,8) = norb_atom2
    read(4001,"(2f16.10)")bond_SVD(ibond2),hopp_SVD(ibond2)
    read(4001,"(*(f16.10))")atom1_SVD(ibond2,1:index_bond(ibond2,7))
    read(4001,"(*(f16.10))")atom2_SVD(ibond2,1:index_bond(ibond2,8))
    end do

end do

close(4001)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

write(filename,*)my_id
open(unit = 2100+my_id,file ="./MKBtmp/CWF_"//trim(adjustl(filename))//".dat")
read(2100+my_id,*)
do ik = 1 , k_mpi
do iorb = 1 , natomorb

    !!!!!!!!!!!!!!!!!!!read E/Bnk_CWF!!!!!!!!!!!!!!!!!!!!!!!!!
    do iorb1 = 1 , natomorb
    read(2100+my_id,"(3I8,3f24.16)")k_index,iorb2,iorb3,&
    Enk_CWF(iorb,k_index),ReBnk_CWF,ImBnk_CWF
    Bnk_CWF(iorb,iorb1) = cmplx(ReBnk_CWF,ImBnk_CWF,kind =8)
    end do

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if (abs(Enk_CWF(iorb,k_index)-Ef) .lt. 2.0d0) then
        do ibond = 1 , nbond_tot
        iatom1_den = index_bond(ibond,1)
        R1_den     = index_bond(ibond,2)
        R2_den     = index_bond(ibond,3)
        R3_den     = index_bond(ibond,4)
        iatom2_den = index_bond(ibond,5)
        nbond      = index_bond(ibond,6)
        norb_atom1 = index_bond(ibond,7)
        norb_atom2 = index_bond(ibond,8)

        R(1:3) = dble(R1_den)*a1(1:3) + dble(R2_den)*a2(1:3) + dble(R3_den)*a3(1:3)
        k(1:3) = 2.0d0*pi/alat*k_read(k_index,1:3)
        kR     = k(1)*R(1)        + k(2)*R(2)        + k(3)*R(3)
        ikR    = cmplx( 0.0d0 , kR , kind=8)

            cohp = (0.0d0,0.0d0)
            do iorb1 = 1 , norb_atom1
            do iorb2 = 1 , norb_atom2
            cohp = cohp + exp(-ikR) * &
                 (Bnk_CWF(iorb,iorb1-1+atomblo(1,iatom1_den))) * &
            conjg(Bnk_CWF(iorb,iorb2-1+atomblo(1,iatom2_den))) * &
            atom1_SVD(ibond,iorb1) * &
            atom2_SVD(ibond,iorb2) !* &
!            hopp_SVD(ibond)
            end do
            end do

            if (dble(cohp) .gt. 0.0d0) then
            CWF_bond(ibond,iorb,k_index) = dble(cohp)
            else
            CWF_anti(ibond,iorb,k_index) = dble(cohp)
            end if

        end do ! ibond
        end if

end do
end do

close(2100+my_id)
deallocate(index_bond)
deallocate(atom1_SVD)
deallocate(atom2_SVD)

call mpi_barrier(mpi_comm_world,ierr)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

do ik = 1 , nkpoint
iorb = mod(ik-1,num_p)
call mpi_bcast  (Enk_CWF(:,ik), natomorb, &
                 MPI_DOUBLE_PRECISION, &
                 iorb, mpi_comm_world,ierr)
call mpi_bcast  (CWF_bond(:,:,ik), natomorb*nbond_tot, &
                 MPI_DOUBLE_PRECISION, &
                 iorb, mpi_comm_world,ierr)
call mpi_bcast  (CWF_anti(:,:,ik), natomorb*nbond_tot, &
                 MPI_DOUBLE_PRECISION, &
                 iorb, mpi_comm_world,ierr)
end do

if (my_id ==0)then    
allocate(bond_EF(nbond_tot))
allocate(anti_EF(nbond_tot))
!call opt_tetra_partialdos(Ef, nbond_tot, Enk_CWF, CWF_bond, bond_EF, dostot )
!call opt_tetra_partialdos(Ef, nbond_tot, Enk_CWF, CWF_anti, anti_EF, dostot )
deallocate(CWF_anti)
deallocate(CWF_bond)

    open(unit=2009,file="Metallized_Bond.dat")
    write(2009,*)"          ICOHP         Bonding    Anti-bonding  @E-F (states/eV/nm^3)"
    anti_EF_bar = 0.0d0
    bond_EF_bar = 0.0d0

    do ibond = 1 , nbond_tot
    iorb = nint(-bond_SVD(ibond)*hopp_SVD(ibond)/0.01d0)
        if ((iorb .gt. 0) .and. (iorb .le. 700)) then
        bond_EF_bar(iorb) = bond_EF_bar(iorb) + &
        bond_EF(ibond)/volume_uc*1000.0d0
        anti_EF_bar(iorb) = anti_EF_bar(iorb) + &
        anti_EF(ibond)/volume_uc*1000.0d0
        else if (iorb .gt. 700) then
        write(*,"('there are bonds with ICOHP greater then 7.0: ',f5.2)")dble(iorb)*0.01d0
        end if
    end do

    do iorb = 1 , 700
    if ( (abs(bond_EF_bar(iorb)) .gt. 0.1d0) .or. &
         (abs(anti_EF_bar(iorb)) .gt. 0.1d0) ) then
    write(2009,"(*(f16.8))")-dble(iorb)*0.01d0,bond_EF_bar(iorb),anti_EF_bar(iorb)
    end if
    end do
    close(2009)

    write(*,*)"Printing Metallized_Bond.dat"

deallocate(hopp_SVD)
deallocate(bond_SVD)
deallocate(bond_EF)
deallocate(anti_EF)

else 
deallocate(hopp_SVD)
deallocate(bond_SVD)
deallocate(CWF_anti)
deallocate(CWF_bond)
end if

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

return
end subroutine calbond
