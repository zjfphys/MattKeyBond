subroutine calfreq(ifc)
use para
implicit none

real(8),intent(in)::ifc(natom*3,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natom*3)
integer::ik,iorb1,iorb2,iatom1,iatom2,idir1,idir2,R1,R2,R3,ib
real(8)::k(3),R(3),kR
complex(8)::ikR
complex(8),allocatable::hamiltok(:,:)
complex(8),allocatable::Bnk(:,:)
real(8),allocatable::kpath (:,:)
real(8),allocatable::xkpath(:)
real(8),allocatable::Enk(:,:)
real(8),allocatable::wei(:,:)

allocate(kpath (nkpath*kpath_mesh,3))
allocate(xkpath (nkpath*kpath_mesh))
allocate(hamiltok(natom*3,natom*3))
allocate(Bnk(natom*3,natom*3))
allocate(Enk(nkpath*kpath_mesh,natom*3))
allocate(wei(nkpath*kpath_mesh,natom*3))

call produce_kpath(kpath,xkpath)



do ik = 1 , nkpath*kpath_mesh

k(1:3) =  kpath(ik,1)*b1(1:3)+kpath(ik,2)*b2(1:3)+kpath(ik,3)*b3(1:3)

hamiltok = (0.0d0,0.0d0)

    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)

    R(1:3) = dble(R1)*a1(1:3) + dble(R2)*a2(1:3) + dble(R3)*a3(1:3)
    kR     = k(1)*R(1)        + k(2)*R(2)        + k(3)*R(3)
    ikR    = cmplx( 0.0d0 , kR , kind=8 )

        do iorb1 = 1 , natom*3
        do iorb2 = 1 , natom*3

        hamiltok(iorb1,iorb2) = hamiltok(iorb1,iorb2) + &
        exp(-ikR) * ifc(iorb1,R1,R2,R3,iorb2)

        end do
        end do

    end do
    end do
    end do

do iatom1 = 1,natom
do iatom2 = 1,natom
do idir1 = 1,3
do idir2 = 1,3
hamiltok(iatom1*3-3+idir1,iatom2*3-3+idir2) = &
hamiltok(iatom1*3-3+idir1,iatom2*3-3+idir2) / &
(amass(iatom1)*amass(iatom2))**0.5d0
end do
end do
end do
end do

call cal_Enk_o(natom*3,hamiltok,Enk(ik,1:natom*3),Bnk)

do ib = 1 , natom*3
wei(ik,ib) = abs(Bnk(ib,4))**2.0d0+abs(Bnk(ib,5))**2.0d0+abs(Bnk(ib,7))**2.0d0+abs(Bnk(ib,8))**2.0d0
end do

end do

open(unit = 3030,file = "freq.dat")
do ib = 1 , natom*3
do ik = 1 , nkpath*kpath_mesh
write(3030,"(*(f12.6))")xkpath(ik),sign(abs(Enk(ik,ib))**0.5d0,Enk(ik,ib))!,wei(ik,ib)
end do
write(3030,*)
end do
close(3030)

deallocate(hamiltok)
deallocate(Bnk)
deallocate(Enk)
deallocate(wei)
deallocate(kpath)
deallocate(xkpath)

return

end subroutine calfreq

