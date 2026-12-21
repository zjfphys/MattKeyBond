subroutine caldR(atomic_dR)
use para
implicit none

real(8),intent(out)::atomic_dR(natom,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natom,4)
! 1:3 xyz , 4 length , unit: \AA
integer::R1,R2,R3
integer::iatom1,iatom2
real(8)::Ratom1(3),Ratom2(3),dR12(3)

atomic_dR = 0.0d0

do R1 = -BVK_size(1),BVK_size(1)
do R2 = -BVK_size(2),BVK_size(2)
do R3 = -BVK_size(3),BVK_size(3)

        do iatom1 = 1, natom
        do iatom2 = 1, natom

        Ratom1(1:3) = fatom(iatom1,1)*a1(1:3)+fatom(iatom1,2)*a2(1:3)+fatom(iatom1,3)*a3(1:3)
        Ratom2(1:3) = (fatom(iatom2,1)+dble(R1))*a1(1:3)+(fatom(iatom2,2)+dble(R2))*a2(1:3)+(fatom(iatom2,3)+dble(R3))*a3(1:3)
!        Ratom1(1:3) = catom(iatom1,1:3)
!        Ratom2(1:3) = catom(iatom2,1:3) + dble(R1)*a1(1:3)&
!                                        + dble(R2)*a2(1:3)&
!                                        + dble(R3)*a3(1:3)
        dR12(1:3)   = Ratom2(1:3) - Ratom1(1:3)

        atomic_dR(iatom1,R1,R2,R3,iatom2,1:3)  = dR12(1:3)
        atomic_dR(iatom1,R1,R2,R3,iatom2,4)    = (dR12(1)**2.0d0+dR12(2)**2.0d0+dR12(3)**2.0d0)**0.5d0


        end do
        end do

end do
end do
end do

return
end subroutine
