subroutine caldos(my_id,num_p,ierr)
use mpi
use para
use qe_symmetry
implicit none

!!!!!!!!!!!!!!!! system !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
character(len=20)::filename
integer::iorb1,iorb2,iorb3,iorb4,iorb
integer::ip,ik,iedos
integer::iatom1,iatom2,iatom
real(8)::k_crystal(3)
integer::ik1,ik2,ik3
real(8)::fnk,dnk

!!!!!!!!!!!!!!!! mpi !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
integer,intent(in)::my_id,num_p
integer,intent(inout)::ierr
integer::nk_mpi  ! max k number around all proceed
integer::k_mpi   ! k number of this proceed
integer::ik_mpi  ! k_th point of this proceed

!!!!!!!!!!!!!!!! F transfer !!!!!!!!!!!!!!!!!!!!!!!!!!!!
integer::R1,R2,R3
real(8)::k(3),R(3),kR
complex(8)::ikR

!!!!!!!!!!!!!!!! symmetry !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
real(8),allocatable::k_full(:,:)
integer,allocatable::k_source_map(:,:)
complex(8)::C_equiv(nband,natomwfc)
complex(8)::A_equiv(nband,natomwfc)
complex(8)::S_equiv(natomwfc,natomwfc)
integer::ik_source ! k_th k star
integer::ik_sym    ! k_th equiv point of star

!!!!!!!!!!!!!!!! natomwfc -> natomorb !!!!!!!!!!!!!!!!!!
complex(8)::Cnk_CWF0(nband2,natomorb)
complex(8)::Snk_CWF0(natomorb,natomorb)
complex(8)::Ank_CWF0(nband2,natomorb)
complex(8)::S_sqrt(natomwfc,natomwfc)
real(8)::Enk_CWF0(nband2)
real(8)::val_wei

!!!!!!!!!!!!!!!! CWF related !!!!!!!!!!!!!!!!!!!!!!!!!!!
complex(8)::hamiltok_CWF(natomorb,natomorb)
complex(8)::Bnk_CWF(natomorb,natomorb)
real(8)::Enk_CWF(natomorb)
real(8)::dE_max(natomorb)

!!!!!!!!!!!!!!!! CWF matrix print !!!!!!!!!!!!!!!!!!!!!!
complex(8),allocatable::hamiltoR_CWF(:,:,:,:,:)
complex(8),allocatable::densityR_CWF(:,:,:,:,:)
complex(8),allocatable::densiefR_CWF(:,:,:,:,:)

!!!!!!!!!!!!!!!! CWF parameter examine !!!!!!!!!!!!!!!!!
real(8)::E_CWF(nk1*nk2*nk3)
real(8)::degauss_CWF,sub_CWF ! Delta and o

!!!!!!!!!!!!!!!! CWF pdos !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
real(8),allocatable::Enk_dos(:,:)
real(8),allocatable::Proj_dos(:,:,:)
real(8),allocatable::pdos(:,:),tdos(:)


!!!!!!!!!!!!!!!!! Begin !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!! produce symmetry !!!!!!!!!!!!!!!!!!!!!!
call read_qe_symmetry("QE-SYM")
call build_full_k_map(k_full,k_source_map)

!!!!!!!!!!!!!!!!! distribute k_mpi !!!!!!!!!!!!!!!!!!!!!
nk_mpi = ((nk1*nk2*nk3-1)/num_p)+1
k_mpi = nk_mpi
if (my_id+1 .gt. mod(nk1*nk2*nk3-1,num_p)+1) k_mpi = nk_mpi-1

!!!!!!!!!!!!!!!!! allocate !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
if (CWFdownfolding) then
    if (Print_CWFHR) then
    allocate(hamiltoR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
    allocate(densityR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
    allocate(densiefR_CWF(natomorb,-BVK_size(1):BVK_size(1),-BVK_size(2):BVK_size(2),-BVK_size(3):BVK_size(3),natomorb))
    hamiltoR_CWF = (0.0d0,0.0d0)
    densityR_CWF = (0.0d0,0.0d0)
    densiefR_CWF = (0.0d0,0.0d0)
    end if

    if (CWFpdos) then
    allocate(Enk_dos(natomorb,nk1*nk2*nk3))
    allocate(Proj_dos(natomorb,natomorb,nk1*nk2*nk3))
    allocate(pdos(natomorb,nedos))
    allocate(tdos(nedos))
    Enk_dos = 0.0d0
    Proj_dos = 0.0d0
    pdos = 0.0d0
    tdos = 0.0d0
    end if

    if (CWFcohp) then
    write(filename,*)my_id
    open(unit = 2100+my_id,file ="./MKBtmp/CWF_"//trim(adjustl(filename))//".dat")
    write(2100+my_id,*)k_mpi
    end if
end if

!!!!!!!!!!!!!!!!! k-point loop !!!!!!!!!!!!!!!!!!!!!!!!!
E_CWF = 0.0d0
if (my_id == 0) write(*,"(A)")" Full BZ k-space calculation."
if (k_mpi .gt. 0) then
do ik_mpi = 1 , k_mpi
    ik = (ik_mpi-1)*num_p+my_id+1
    ik_source = k_source_map(ik,1)
    ik_sym = k_source_map(ik,2)
    if (CWFcohp) write(2100+my_id,*)ik

    call expand_k(ik_source,ik_sym,&
                  Cnk_read(ik_source,1:   nband,1:natomwfc),&
                  Snk_read(ik_source,1:natomwfc,1:natomwfc),&
                  C_equiv,S_equiv)
    k(1:3) = 2.0d0*pi/alat*k_full(ik,1:3)

    !!!!!!!!!!!!! natomwfc > natomorb !!!!!!!!!!!!!!!!!!
    call matrix_root (natomwfc,S_equiv,S_sqrt)
    A_equiv = matmul(C_equiv,S_sqrt)

    iorb3 = 0
    do iatom1 = 1 , natom
    do iorb1 = 1 , n1atomorb(iatom1)
    iorb3 = iorb3 + 1
    iorb4 = 0
    do iatom2 = 1 , natom
    do iorb2 = 1 , n1atomorb(iatom2)
    iorb4 = iorb4 + 1
        Snk_CWF0(iorb3,iorb4) = &
        S_equiv(atomblo(iatom1,iorb1),atomblo(iatom2,iorb2))
    end do
    end do
    end do
    end do

    iorb4 = 0
    do iorb = 1 , nband
    if (Enk_read(ik_source,iorb) .lt. (Ef-4.0d0)) then
        val_wei = 0.0d0
        do iatom1 = 1 , natom
        do iorb1 = 1 ,n1atomorb(iatom1)
        val_wei = val_wei + &
        abs(C_equiv(iorb,atomblo(iatom1,iorb1)))**2.0d0
        end do
        end do
        if (val_wei .gt. 0.2d0 ) then
        iorb4 = iorb4 + 1
        iorb3 = 0
        do iatom1 = 1 , natom
        do iorb1 = 1 ,n1atomorb(iatom1)
        iorb3 = iorb3 + 1
            Ank_CWF0(iorb4,iorb3) = &
            A_equiv(iorb,atomblo(iatom1,iorb1))
            Enk_CWF0(iorb4) = Enk_read(ik_source,iorb)
        end do
        end do
        end if
    else
        iorb4 = iorb4 + 1
        iorb3 = 0
        do iatom1 = 1 , natom
        do iorb1 = 1 ,n1atomorb(iatom1)
        iorb3 = iorb3 + 1
            Ank_CWF0(iorb4,iorb3) = &
            A_equiv(iorb,atomblo(iatom1,iorb1))
            Enk_CWF0(iorb4) = Enk_read(ik_source,iorb)
        end do
        end do
    end if
    end do
    if (iorb4 .ne. nband2) write(*,*)iorb4,nband2,"iorb4 .ne. nband2"
    if (iorb4 .ne. nband2) call MPI_Abort(mpi_comm_world, 1, ierr)

    !!!!!!!!!!!!! CWF !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    if (CWFdownfolding) then
        do iorb  = 1 , ND_CWF
        do iorb1 = 1 , NC_CWF
        degauss_CWF = dble(iorb) * D_CWF
        sub_CWF = dble(iorb1) * C_CWF 

        call calcwf_qe(Enk_CWF0,Ank_CWF0,Snk_CWF0,hamiltok_CWF,&
                       degauss_CWF,sub_CWF)

        end do
        end do
        
        call cal_Enk_o(natomorb,hamiltok_CWF,Enk_CWF,Bnk_CWF)

        dE_max = 0.0d0
        do iorb = 1 , natomorb
        fnk = 1.0d0 / ( exp((Enk_CWF(iorb)-Ef)/degauss) + 1.0d0 )
        dE_max(iorb) =  fnk * abs(Enk_CWF(iorb)-Enk_CWF0(iorb))
        end do
        E_CWF(ik) = maxval(dE_max)

        !!!!!!!!! ouput !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        if (CWFcohp) then
        do iorb  = 1 , natomorb
        do iorb1 = 1 , natomorb
        write(2100+my_id,"(3f24.16)")&
        Enk_CWF(iorb),real(Bnk_CWF(iorb,iorb1),kind=8),aimag(Bnk_CWF(iorb,iorb1))
        end do
        end do
        end if

        if (CWFpdos) then
        Enk_dos(:,ik) = Enk_CWF
        do iorb = 1 , natomorb
        Proj_dos(:,iorb,ik) = abs(Bnk_CWF(iorb,:))**2.0d0
        end do
        end if

        if (Print_CWFHR) then

           do R1 = -BVK_size(1),BVK_size(1)
           do R2 = -BVK_size(2),BVK_size(2)
           do R3 = -BVK_size(3),BVK_size(3)

           R(1:3) = dble(R1)*a1(1:3) + dble(R2)*a2(1:3) + dble(R3)*a3(1:3)
           kR     = k(1)*R(1)        + k(2)*R(2)        + k(3)*R(3)
           ikR    = cmplx( 0.0d0 , kR , kind=8)

               do iorb1 = 1 , natomorb
               do iorb2 = 1 , natomorb

               hamiltoR_CWF(iorb1,R1,R2,R3,iorb2) = & 
               hamiltoR_CWF(iorb1,R1,R2,R3,iorb2) + &
               hamiltok_CWF(iorb1,iorb2) * exp(ikR) / &
               dble(nk1*nk2*nk3)

               do iorb = 1 , natomorb
               fnk = 1.0d0 / ( exp((Enk_CWF(iorb)-Ef)/degauss) + 1.0d0 )
               fnk = fnk / dble(nk1*nk2*nk3)
               dnk = exp(-(Enk_CWF(iorb)-Ef)**2.0d0/(2.0d0*degauss**2.0d0)) / ((2.0d0*pi)**0.5d0) / degauss
               dnk = dnk / dble(nk1*nk2*nk3)

               densityR_CWF(iorb1,R1,R2,R3,iorb2) = &
               densityR_CWF(iorb1,R1,R2,R3,iorb2) + &
               Bnk_CWF(iorb,iorb2) * conjg(Bnk_CWF(iorb,iorb1)) * &
               exp(ikR) * fnk

               densiefR_CWF(iorb1,R1,R2,R3,iorb2) = &
               densiefR_CWF(iorb1,R1,R2,R3,iorb2) + &
               Bnk_CWF(iorb,iorb2) * conjg(Bnk_CWF(iorb,iorb1)) * &
               exp(ikR) * dnk
               end do

               end do
               end do

           end do
           end do
           end do

        end if !Print_CWFHR

    end if ! CWFdownfolding

if (my_id == 0) &
write(*,"(A,I4,A,I4,A)")"  k-point: (",ik_mpi,"/",nk_mpi," ) calculation completed"

end do ! ik_mpi
end if ! k_mpi .gt. 0

deallocate(k_full)
deallocate(k_source_map)

if (my_id == 0) write(*,*)
if (my_id == 0) write(*,*)

call mpi_barrier(mpi_comm_world,ierr)

!!!!!!!!!!!!!!!!! all k-point done !!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!!!!!!!!!!!!!!!!!!!!!!! output !!!!!!!!!!!!!!!!!!!!!!!!!!
if (CWFdownfolding) then

    !!!!!!!!!!!!!!!!! CD vs E !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    if (my_id == 0) then
        call MPI_REDUCE(MPI_IN_PLACE, E_CWF, size(E_CWF), &
             MPI_DOUBLE_PRECISION, MPI_SUM ,0, mpi_comm_world,ierr)
    open(unit = 2006 , file = "degauss_EF.dat")
    write(2006,*)"  Delta_CWF    o_CWF      dE_CWF"
    do iorb1 = 1 , NC_CWF
    do iorb = 1 , ND_CWF
    write(2006,"(*(f12.6))")iorb*D_CWF,(iorb1)*C_CWF , &
    maxval(E_CWF)
    end do
    write(2006,*)
    end do
    close(2006)
    else
        call MPI_REDUCE(E_CWF, E_CWF, size(E_CWF), &
             MPI_DOUBLE_PRECISION, MPI_SUM ,0, mpi_comm_world,ierr)
    end if

    !!!!!!!!!!!!!!!!! output CWF file !!!!!!!!!!!!!!!!!!!!!!!
    if (CWFcohp) then
        close(2100+my_id)
    end if

    !!!!!!!!!!!!!!!!! output pdos !!!!!!!!!!!!!!!!!!!!!!!!!!!
    if (CWFpdos) then

    if (my_id == 0)write(*,"(A)")" Calculate pdos......"
    do ip = 0 , num_p-1
    nk_mpi = ((nk1*nk2*nk3-1)/num_p)+1
    k_mpi = nk_mpi
    if (ip .gt. mod(nk1*nk2*nk3-1,num_p)) k_mpi = nk_mpi-1
        if (k_mpi .gt. 0) then
        do ik_mpi = 1 , k_mpi
        ik = (ik_mpi-1)*num_p+ip+1
        call mpi_bcast  (Enk_dos(:,ik), size( Enk_dos(:,ik)), &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        call mpi_bcast  (Proj_dos(:,:,ik), size( Proj_dos(:,:,ik)), &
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
        call tetra_total_dos(ene(iedos), natomorb, Enk_dos, tdos(iedos), 2.0d0)
        call tetra_weighted_dos(ene(iedos), natomorb, natomorb, Enk_dos, Proj_dos, pdos(:,iedos), 2.0d0)
    end do
    call mpi_barrier(mpi_comm_world,ierr)


    do ip = 0 , num_p-1
    nk_mpi = ((nedos-1)/num_p)+1
    k_mpi = nk_mpi
    if (ip .gt. mod(nedos-1,num_p)) k_mpi = nk_mpi-1
        do ik_mpi = 1 , k_mpi
        iedos = (ik_mpi-1)*num_p+ip+1
        call mpi_bcast  (tdos(iedos), 1, &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        call mpi_bcast  (pdos(:,iedos), size( pdos(:,iedos)), &
                         MPI_DOUBLE_PRECISION, &
                         ip, mpi_comm_world,ierr)
        end do
    end do
    call mpi_barrier(mpi_comm_world,ierr)
    deallocate(Enk_dos)
    deallocate(Proj_dos)

    if (my_id == 0) then
        write(*,"(A)")"  Output dos/pdos_CWF.dat"
        open(unit = 2007,file="pdos_CWF.dat")
        open(unit = 2008,file="dos_CWF.dat")
        do iedos = 1 , nedos
        if (abs(ene(iedos)-Ef) .lt. 1.0d-3 ) then
        write(2007,"(*(f16.8))",advance="no")ene(iedos)-Ef,tdos(iedos),pdos(:,iedos)
        write(2007,"(A)")"  E_Fermi"
        write(2008,"(*(f16.8))",advance="no")ene(iedos)-Ef,tdos(iedos)
        write(2008,"(A)")"  E_Fermi"
        NEf = tdos(iedos)
        write(*,"(A)")"  In tetrahedra method, "
        write(*,"(A,f6.3,A)")"  N(Ef) = ",NEf," states/eV/u.c."
        else
        write(2007,"(*(f16.8))")ene(iedos)-Ef,tdos(iedos),pdos(:,iedos)
        write(2008,"(*(f16.8))")ene(iedos)-Ef,tdos(iedos)
        end if
        end do
        close(2008)
        close(2007)
        write(*,*)
        write(*,*)
    end if
    deallocate(pdos)
    deallocate(tdos)

    call mpi_bcast  (NEf, 1, MPI_DOUBLE_PRECISION, &
                    0, mpi_comm_world,ierr)
    end if

    !!!!!!!!!!!!!! output CWF matrix !!!!!!!!!!!!!!!!!!!!!!!!!!
    if (Print_CWFHR) then
    if (my_id == 0) then
        call MPI_REDUCE(MPI_IN_PLACE, hamiltoR_CWF, size(hamiltoR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
        call MPI_REDUCE(MPI_IN_PLACE, densityR_CWF, size(densityR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
        call MPI_REDUCE(MPI_IN_PLACE, densiefR_CWF, size(densiefR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
        open(unit = 2005 , file = "CWF_HR.dat")
        do iorb1 = 1,natomorb
        do iorb2 = 1,natomorb
        do R1 = -BVK_size(1),BVK_size(1)
        do R2 = -BVK_size(2),BVK_size(2)
        do R3 = -BVK_size(3),BVK_size(3)
        write(2005,"(5I4,3f24.16)")iorb1,R1,R2,R3,iorb2, &
        real(hamiltoR_CWF(iorb1,R1,R2,R3,iorb2),kind=8), &
        real(densityR_CWF(iorb1,R1,R2,R3,iorb2),kind=8), &
        real(densiefR_CWF(iorb1,R1,R2,R3,iorb2),kind=8)
        end do
        end do
        end do
        end do
        end do
        close(2005)
        call readcwf
    else
        call MPI_REDUCE(hamiltoR_CWF, hamiltoR_CWF, size(hamiltoR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
        call MPI_REDUCE(densityR_CWF, densityR_CWF, size(densityR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
        call MPI_REDUCE(densiefR_CWF, densiefR_CWF, size(densiefR_CWF), &
             MPI_DOUBLE_COMPLEX, MPI_SUM ,0, mpi_comm_world,ierr)
    end if
    call mpi_barrier(mpi_comm_world,ierr)
    deallocate(hamiltoR_CWF)
    deallocate(densityR_CWF)
    deallocate(densiefR_CWF)
    end if 

end if

!!!!!!!!!!!! finish !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

return
end subroutine caldos
