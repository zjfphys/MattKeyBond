subroutine readcwf(id)
use para
implicit none

integer::id

real(8)::hamiltoR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb)
real(8)::densityR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb)
real(8)::atomic_dR(natom,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natom,4)
real(8)::icohp(natom,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natom)

real(8)::eorb(natomorb),nocc(natomorb),avalence(natom)

real(8)::kx(nkpath*kpath_mesh,3),xkpath(nkpath*kpath_mesh)
integer::ik,R1,R2,R3
integer::iorb1,iorb2,iorb3,iorb4,iorb,iatom1,iatom2,iatom
real(8)::k(3),R(3),kR
complex(8)::ikR

!!!!!!!!!!!!!!!CWF band check!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
complex(8)::hamiltok_CWF(natomorb,natomorb)
complex(8)::Bnk_CWF(natomorb,natomorb)
real(8)::Enk_CWF(nkpath*kpath_mesh,natomorb)


!!!!!!!!!!!!!!!local matrix!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
integer::i2atom,n2atom,ibond,nbond
real(8)::density_2atom(20,20)=0.0d0
real(8)::hamilto_2atom(20,20)=0.0d0
real(8)::atom1_SVD(20,20),atom2_SVD(20,20)
real(8)::hopp_SVD(20),bond_SVD(20),icohp_SVD(20)
integer::index_bond(10000,5)
logical::samepair


if (id == 0) then
!!!!!!!!!!!!!!!!!!!!!!!read!!!!!!!!!!!!!!!!!!!!!!!!!!!!
open(unit = 2005, file = "CWF_HR.dat")
    do iorb1 = 1,natomorb
    do iorb2 = 1,natomorb
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)
        read(2005,"(20X,2f24.16)")&
        hamiltoR_CWF(iorb1,R1,R2,R3,iorb2), &
        densityR_CWF(iorb1,R1,R2,R3,iorb2)
    end do
    end do
    end do
    end do
    end do
close(2005)

open(unit=3001,file = "valence.dat")
    do iorb = 1 , natomorb
    hamiltoR_CWF(iorb,0,0,0,iorb) = &
    hamiltoR_CWF(iorb,0,0,0,iorb) - Ef
    eorb(iorb) = hamiltoR_CWF(iorb,0,0,0,iorb)
    nocc(iorb) = densityR_CWF(iorb,0,0,0,iorb)
    end do
    avalence = 0.0d0
    do iatom = 1 , natom
    avalence(iatom) = sum(nocc(ao1(iatom):ao2(iatom))) * 2.0d0 - azval(iatom) + ncore(iatom)*2.0d0
        write(3001,"(I5,A5,f16.8)")iatom,aname(iatom),avalence(iatom)
        write(3001,"(*(A16))")wfcname(atomblo(iatom,1:n1atomorb(iatom)))
        write(3001,"(*(f16.8))")nocc(ao1(iatom):ao2(iatom))
        write(3001,"(*(f16.8))")eorb(ao1(iatom):ao2(iatom))
    end do
close(3001)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
open(unit=3002,file = "icohp.dat")
call caldR(atomic_dR)
    n2atom = 0
    do R1 = -BVK_size(1),BVK_size(1)
    do R2 = -BVK_size(2),BVK_size(2)
    do R3 = -BVK_size(3),BVK_size(3)
    do iatom1 = 1 , natom
    do iatom2 = 1 , natom
        if ( (atomic_dR(iatom1,R1,R2,R3,iatom2,4) .gt. 0.5d0) .and. &
        (atomic_dR(iatom1,R1,R2,R3,iatom2,4) .lt. cutoff_bond) ) then

            samepair = .false.
            if ( n2atom .gt. 0) then
            do i2atom = 1 , n2atom
            if &
           ((iatom1 ==  index_bond(i2atom,5)) .and. &
            (iatom2 ==  index_bond(i2atom,1)) .and. &
            (R1     == -index_bond(i2atom,2)) .and. &
            (R2     == -index_bond(i2atom,3)) .and. &
            (R3     == -index_bond(i2atom,4))) then
            samepair = .true.
            end if
            end do 
            end if

            if (.not. samepair) then
            n2atom  = n2atom  +  1
            index_bond(n2atom,1) = iatom1
            index_bond(n2atom,2) = R1
            index_bond(n2atom,3) = R2
            index_bond(n2atom,4) = R3
            index_bond(n2atom,5) = iatom2
            end if
        end if
    end do
    end do
    end do
    end do
    end do

    write(*,"(A)")" Bond analysis......"
    write(*,'("  There are ",(I4)," atomic pairs within ",(f3.1),"\AA.")')n2atom,cutoff_bond
    write(*,"(A)")"  Output inter-atomic icohp.dat"
    write(3002,"(I10)")n2atom
    icohp = 0.0d0
    do i2atom = 1,n2atom
    iatom1 = index_bond(i2atom,1)
    R1     = index_bond(i2atom,2)
    R2     = index_bond(i2atom,3)
    R3     = index_bond(i2atom,4)
    iatom2 = index_bond(i2atom,5)
        do iorb1 = ao1(iatom1) , ao2(iatom1)
        do iorb2 = ao1(iatom2) , ao2(iatom2)
        icohp(iatom1,R1,R2,R3,iatom2) = &
        icohp(iatom1,R1,R2,R3,iatom2) + &
        hamiltoR_CWF(iorb1,R1,R2,R3,iorb2) * &
        densityR_CWF(iorb1,R1,R2,R3,iorb2) * 2.0d0
        end do
        end do
        write(3002,"(5I5,f16.8)")iatom1,R1,R2,R3,iatom2,icohp(iatom1,R1,R2,R3,iatom2)
    end do
close(3002)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
write(*,"(A)")"  Output inter-atomic H and D matrix"
open(unit = 3003, file = "2atomHD.dat")
open(unit = 3002, file = "icohp.dat")
    read(3002,*)
    do i2atom = 1 , n2atom
    read(3002,"(5I5)")iatom1,R1,R2,R3,iatom2
        write(3003,"(5I5)")iatom1,R1,R2,R3,iatom2
        write(3003,"(A,f7.3,A)")&
        aname(iatom1)//"   <-",&
        atomic_dR(iatom1,R1,R2,R3,iatom2,4),&
        "  ->"//aname(iatom2)
        write(3003,*)"Hamiltonian (eV):"
        write(3003,"(4A)")"  ",repeat("-",8*n1atomorb(iatom1)+1)," ",repeat("-",8*n1atomorb(iatom2)+1)
        do iorb1 = ao1(iatom1) , ao2(iatom1)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")hamiltoR_CWF(iorb1,0,0,0,ao1(iatom1):ao2(iatom1))
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")hamiltoR_CWF(iorb1,R1,R2,R3,ao1(iatom2):ao2(iatom2))
        write(3003,"(A)")" |"
        end do
        write(3003,"(5A)")"  ",repeat("-",8*n1atomorb(iatom1)+1),"*",repeat("-",8*n1atomorb(iatom2)+1)," "
        do iorb1 = ao1(iatom2) , ao2(iatom2)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")hamiltoR_CWF(ao1(iatom1):ao2(iatom1),R1,R2,R3,iorb1)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")hamiltoR_CWF(iorb1,0,0,0,ao1(iatom2):ao2(iatom2))
        write(3003,"(A)")" |"
        end do
        write(3003,"(4A)")"  ",repeat("-",8*n1atomorb(iatom1)+1)," ",repeat("-",8*n1atomorb(iatom2)+1)
        write(3003,*)

        write(3003,*)"Reduced Density Matrix:"
        write(3003,"(4A)")"  ",repeat("-",8*n1atomorb(iatom1)+1)," ",repeat("-",8*n1atomorb(iatom2)+1)
        do iorb1 = ao1(iatom1) , ao2(iatom1)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")densityR_CWF(iorb1,0,0,0,ao1(iatom1):ao2(iatom1))
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")densityR_CWF(iorb1,R1,R2,R3,ao1(iatom2):ao2(iatom2))
        write(3003,"(A)")" |"
        end do
        write(3003,"(5A)")"  ",repeat("-",8*n1atomorb(iatom1)+1),"*",repeat("-",8*n1atomorb(iatom2)+1)," "
        do iorb1 = ao1(iatom2) , ao2(iatom2)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")densityR_CWF(ao1(iatom1):ao2(iatom1),R1,R2,R3,iorb1)
        write(3003,"(A)",advance="no")" |"
        write(3003,"(*(f8.3))",advance="no")densityR_CWF(iorb1,0,0,0,ao1(iatom2):ao2(iatom2))
        write(3003,"(A)")" |"
        end do
        write(3003,"(4A)")"  ",repeat("-",8*n1atomorb(iatom1)+1)," ",repeat("-",8*n1atomorb(iatom2)+1)
        write(3003,*)
    end do
close(3002)
close(3003)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
write(*,"(A)")"  Output inter-atomic SVD bond analysis"
open(unit = 3004, file = "2atombond.dat")
open(unit = 3002, file = "icohp.dat")
    read(3002,*)
    do i2atom = 1 , n2atom
    read(3002,"(5I5)")iatom1,R1,R2,R3,iatom2
        write(3004,"(5I5)")iatom1,R1,R2,R3,iatom2
        write(3004,"(A,f7.3,A)")&
        aname(iatom1)//"   <-",&
        atomic_dR(iatom1,R1,R2,R3,iatom2,4),&
        "  ->"//aname(iatom2)

        hamilto_2atom = 0.0d0
        density_2atom = 0.0d0
        do iorb1 = 1 , n1atomorb(iatom1)
        do iorb2 = 1 , n1atomorb(iatom2)
        density_2atom(iorb1,iorb2) = &
        densityR_CWF(ao1(iatom1)-1+iorb1,R1,R2,R3,ao1(iatom2)-1+iorb2)
        hamilto_2atom(iorb1,iorb2) = &
        hamiltoR_CWF(ao1(iatom1)-1+iorb1,R1,R2,R3,ao1(iatom2)-1+iorb2)
        end do
        end do
        call svd_real(20, density_2atom, atom1_SVD, bond_SVD, atom2_SVD)

        if (n1atomorb(iatom1) .gt. n1atomorb(iatom2)) then
        nbond = n1atomorb(iatom2)
        else
        nbond = n1atomorb(iatom1)
        end if

        hopp_SVD = 0.0d0
        do ibond = 1 , nbond
        do iorb1 = 1 , 20
        do iorb2 = 1 , 20
        hopp_SVD(ibond) = hopp_SVD(ibond) + &
        atom1_SVD(ibond,iorb1) * &
        hamilto_2atom(iorb1,iorb2) * &
        atom2_SVD(ibond,iorb2)
        end do
        end do
        icohp_SVD(ibond) = hopp_SVD(ibond) * bond_SVD(ibond) * 2.0d0
        end do

        write(3004,"((A),f8.4,(A),I3,(A))")&
        " Total ICOHP: ",sum(icohp_SVD(1:nbond)),"eV on",nbond," bond(s)."
        write(3004,"(A)")"   No.  Bond order      Hopping_eV     ICOHP_eV"
        do ibond = 1 , nbond
        write(3004,"(I5,3f13.5)")ibond, bond_SVD(ibond),hopp_SVD(ibond),icohp_SVD(ibond)
        write(3004,*)"Atom1:"
        write(3004,"(*(f12.6))")atom1_SVD(ibond,1:n1atomorb(iatom1))
        write(3004,*)"Atom2:"
        write(3004,"(*(f12.6))")atom2_SVD(ibond,1:n1atomorb(iatom2))
        end do
        write(3004,*)
    end do
close(3002)
close(3004)
write(*,*)
write(*,*)
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (CWF_check) then
    call produce_kpath(kx,xkpath)
    open(unit = 3105 , file = "band_CWF.dat")
    write(*,"(A)")"  Start calculating BAND of CWF"

    do ik = 1 , nkpath * kpath_mesh
    k(1:3) =  kx(ik,1)*b1(1:3)  +  kx(ik,2)*b2(1:3)  +  kx(ik,3)*b3(1:3)
    hamiltok_CWF  = (0.0d0,0.0d0)
    Bnk_CWF        = (0.0d0,0.0d0)
        do R1 = -BVK_size(1),BVK_size(1)
        do R2 = -BVK_size(2),BVK_size(2)
        do R3 = -BVK_size(3),BVK_size(3)
        R(1:3) = dble(R1)*a1(1:3) + dble(R2)*a2(1:3) + dble(R3)*a3(1:3)
        kR     = k(1)*R(1)        + k(2)*R(2)        + k(3)*R(3)
        ikR    = cmplx( 0.0d0 , kR , kind=8)
                do iorb1 = 1 , natomorb
                do iorb2 = 1 , natomorb
                hamiltok_CWF(iorb1,iorb2) = hamiltok_CWF(iorb1,iorb2) + &
                exp(-ikR) * hamiltoR_CWF(iorb1,R1,R2,R3,iorb2)
                end do
                end do
        end do
        end do
        end do
    call cal_Enk_o(natomorb,hamiltok_CWF,Enk_CWF(ik,1:natomorb),Bnk_CWF)
    write(3105,"(*(f16.6))")xkpath(ik),Enk_CWF(ik,1:natomorb)
    write(*,"(A,I4,A,I4,A)")"  CWF: calculating ",ik,"/",nkpath * kpath_mesh," completed"
    end do
close(3105)
end if

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
end if 
return
end subroutine readcwf
