subroutine calband(nbase,hamiltoR)
use para
implicit none

integer,intent(in)::nbase
real(8),intent(in)::hamiltoR(nbase,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),nbase)
integer::ik,iorb1,iorb2,R1,R2,R3,ib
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
allocate(hamiltok(nbase,nbase))
allocate(Bnk(nbase,nbase))
allocate(Enk(nkpath*kpath_mesh,nbase))
allocate(wei(nkpath*kpath_mesh,nbase))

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

                do iorb1 = 1 , nbase
                do iorb2 = 1 , nbase

                hamiltok(iorb1,iorb2) = hamiltok(iorb1,iorb2) + &
                exp(-ikR) * hamiltoR(iorb1,R1,R2,R3,iorb2)

                end do
                end do

        end do
        end do
        end do

call cal_Enk_o(nbase,hamiltok,Enk(ik,1:nbase),Bnk)

do ib = 1 , nbase
wei(ik,ib) = abs(Bnk(ib,4))**2.0d0+abs(Bnk(ib,5))**2.0d0+abs(Bnk(ib,7))**2.0d0+abs(Bnk(ib,8))**2.0d0
end do

end do

open(unit = 3020,file = "band.dat")
do ib = 1 , nbase
do ik = 1 , nkpath*kpath_mesh
write(3020,"(*(f24.8))")xkpath(ik),Enk(ik,ib)!abs(Enk(ik,ib))**0.5d0,wei(ik,ib)
end do
write(3020,*)
end do
close(3020)

deallocate(hamiltok)
deallocate(Bnk)
deallocate(Enk)
deallocate(wei)
deallocate(kpath)
deallocate(xkpath)

return

end subroutine calband


subroutine produce_kpath(kpath,xkpath)
use para
implicit none


real(8),intent(out)::kpath (nkpath*kpath_mesh,3)
real(8),intent(out)::xkpath(nkpath*kpath_mesh)

integer::i,j
real(8)::dx,x
real(8)::k1(3),k2(3)

x = 0.0d0

do i = 1 , nkpath

k1(1:3) = kpath_point(i  ,1)*b1(1:3) + kpath_point(i  ,2)*b2(1:3) + kpath_point(i  ,3)*b3(1:3)
k2(1:3) = kpath_point(i+1,1)*b1(1:3) + kpath_point(i+1,2)*b2(1:3) + kpath_point(i+1,3)*b3(1:3)
dx      = ((k1(1)-k2(1))**2.0d0 + (k1(2)-k2(2))**2.0d0 + (k1(3)-k2(3))**2.0d0)**0.5d0/dble(kpath_mesh-1)


        xkpath(1+(i-1)*kpath_mesh) = x
        kpath (1+(i-1)*kpath_mesh,1:3) = kpath_point(i,1:3)

        do j = 2 , kpath_mesh

        x = x +dx
        xkpath(j+(i-1)*kpath_mesh)     =  x
        kpath (j+(i-1)*kpath_mesh,1:3) = (kpath_point(i+1,1:3)-kpath_point(i,1:3))/dble(kpath_mesh-1)*dble(j-1) + kpath_point(i,1:3)

        end do


end do

return

end subroutine produce_kpath
