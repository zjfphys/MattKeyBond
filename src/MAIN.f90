module para
implicit none

logical,parameter:: readQE   = .true.
logical,parameter:: QEband   = .false.

!!!!!!!!!!!!!!!!!!!!CWF!!!!!!!!!!!!!!!!!!!!!!!!!!
logical,parameter:: CWFdownfolding = .true.
logical,parameter:: Print_CWFHR    = .true.
logical,parameter:: CWFpdos        = .true.
logical,parameter:: CWFcohp        = .true.
logical,parameter:: CWFSEPR        = .true.
logical,parameter:: CWF_check      = .false.

integer,parameter:: ND_CWF = 1
integer,parameter:: NC_CWF = 1
real(8),parameter:: D_CWF = 2.0d0   ! eV
real(8),parameter:: C_CWF = 0.01d0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
integer,parameter:: nkpath       = 5
integer,parameter:: kpath_mesh   = 31
integer,parameter:: nedos        = 501
real(8)::degauss  = 0.2d0  !eV
real(8)::degauss_epc = 1.0d0  !eV
real(8)::Emax =  10.0d0   !eV
real(8)::Emin = -10.0d0   !eV
real(8)::cutoff_bond = 3.0d0 !\AA


!!!!!!!!!!!!!!!!!! system !!!!!!!!!!!!!!!!!!!!!!!
integer::BVK_size(3)
integer::nband,nband2
integer::nkpoint
integer::natomorb
integer::natomwfc
integer::natom
integer::ntype
integer::nspin
integer::nk1,nk2,nk3
real(8)::nzval


!!!!!!!!!!!!!!!!!! structure and atom !!!!!!!!!!!
real(8)::alat
real(8)::a1(3),a2(3),a3(3)
real(8)::b1(3),b2(3),b3(3)
real(8)::volume_uc
real(8)::Ef,NEf
real(8),allocatable::catom(:,:)    ! atomic coordinates / Cartesian
real(8),allocatable::fatom(:,:)    ! atomic coordinates / fractional
real(8),allocatable::amass(:)      ! atomic mass on unit of u.
real(8),allocatable::azval(:)      ! atomic valence electronic Num.
character(len=5),allocatable::aname(:)    ! atomic element species
character(len=10),allocatable::wfcname(:) ! atomic orbital species
integer,allocatable::atomblo(:,:)  ! selected orbitals on every atom
integer,allocatable::n1atomorb(:)  ! orbital Num. on every atom
integer,allocatable::ao1(:),ao2(:) ! orbital index on every atom
integer,allocatable::ncore(:)      ! core orbital Num. on every atom


!!!!!!!!!!!!!!!!!! read file !!!!!!!!!!!!!!!!!!!!
complex(8),allocatable::Cnk_read(:,:,:)
complex(8),allocatable::Snk_read(:,:,:)
real(8),allocatable::nocc_read(:)
real(8),allocatable::Enk_read(:,:)
real(8),allocatable::k_read(:,:)
real(8)::Reread,Imread


real(8)::ene(nedos)
real(8)::kpath_point(nkpath+1,3)
real(8),allocatable::renorm(:)

integer::imod,imod1,imod2,imod3
real(4)::time1,time2

!!!!!!!!!!!!!!!!!! constant !!!!!!!!!!!!!!!!!!!!!

real(8)::pi = 3.1415926535897932384626433832795d0



end module para


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

program main
use para
use mpi
implicit none
integer::my_id,num_p,ierr

call mpi_init(ierr)
call mpi_comm_rank(mpi_comm_world,my_id,ierr)
call mpi_comm_size(mpi_comm_world,num_p,ierr)

if (my_id == 0) write(*,"(A)")" Welcome to MattKeyBond package. "
if (my_id == 0) write(*,"(A)")" If you encounter any issues, please contact me:"
if (my_id == 0) write(*,"(A)")" jianfeng.zhang@hpstar.ac.cn"
if (my_id == 0) write(*,*)
if (my_id == 0) write(*,*)
if (my_id == 0) call system("mkdir ./MKBtmp ")

!!!!!!!!!!!!!!!!! START !!!!!!!!!!!!!!!!!!!!!!!!!!
if (readQE) then
    call readqeproj
    call readstrc
    call set_structure
    call printinfo(my_id)
!    call estimate_task_memory(my_id,num_p)
    call caldos (my_id,num_p,ierr)
        deallocate(Cnk_read)
        deallocate(Enk_read)
        deallocate(Snk_read)
        deallocate(nocc_read)
    call readcwf(my_id)
    call mpi_barrier(mpi_comm_world,ierr)

    if (CWFSEPR) then
        if (NEf .gt. 0.001d0) then
!        if (my_id == 0) call calepc_tetra (my_id,num_p,ierr)
!        if (my_id == 0) call calepc_gauss (my_id,num_p,ierr)
!        call calepc_wann (my_id,num_p,ierr,1)
        call calepc_wann (my_id,num_p,ierr,4)
!        call calepc_q (my_id,num_p,ierr)
        else
        if (my_id == 0) write(*,"(A)")" Semi-metal or insulator."
        end if
    call mpi_barrier(mpi_comm_world,ierr)
    end if
end if

!!!!!!!!!!!!!!!!!!!!BOND!!!!!!!!!!!!!!!!!!!!!!!!!

if (CWFcohp) then
    call calcohp (my_id,num_p,ierr)
    call mpi_barrier(mpi_comm_world,ierr)
end if



!!!!!!!!!!!!!!!!!!END!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

if (my_id == 0) then
!    call system("rm -rf ./CWF_HR.dat ")
    call system("rm -rf ./MKBtmp ")
    call cpu_time(time1)
    write(*,'(" Total CPU time spent is: ",f8.2," secs.")')time1
    write(*,"(A)")" Program will exterminate."
end if

call mpi_finalize(ierr)

end
