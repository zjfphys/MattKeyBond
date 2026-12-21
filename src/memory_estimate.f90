! Array-based estimate for the current src-sym implementation.
! Update these formulas when array dimensions/lifetimes change.
! This is NOT measured RSS and is NOT a guaranteed upper bound.
subroutine estimate_task_memory(my_id,num_p)
use para
implicit none
integer,intent(in) :: my_id,num_p
integer :: i,j,r1,r2,r3
integer(kind=8) :: directed_pairs
real(8) :: nk,nr,nw,no,nb,nb2,na,npair,rb,cb,ib,gib
real(8) :: input_mem,small_mem,hr_mem,pdos_mem,local_mem,work_mem,tetra_mem
real(8) :: stage(5),peak,reference,dr(3),pos1(3),pos2(3),dist

if (my_id /= 0) return
! Floating-point products avoid default-integer overflow in size estimates.
nk=dble(nk1)*dble(nk2)*dble(nk3)
nr=(2d0*dble(BVK_size(1))+1d0)*(2d0*dble(BVK_size(2))+1d0)* &
   (2d0*dble(BVK_size(3))+1d0)
nw=dble(natomwfc); no=dble(natomorb)
nb=dble(nband); nb2=dble(nband2); na=dble(natom)
rb=dble(storage_size(0d0)/8)
cb=dble(storage_size(cmplx(0d0,0d0,8))/8)
ib=dble(storage_size(0)/8)
gib=1024d0**3

! Count exactly the geometric pairs used by readcwf, without a large array.
! Its reverse-pair deduplication divides the directed count by two.
directed_pairs=0_8
if (CWFcohp) then
 do r1=-BVK_size(1),BVK_size(1)
 do r2=-BVK_size(2),BVK_size(2)
 do r3=-BVK_size(3),BVK_size(3)
 do i=1,natom
  pos1=fatom(i,1)*a1+fatom(i,2)*a2+fatom(i,3)*a3
  do j=1,natom
   pos2=(fatom(j,1)+dble(r1))*a1+(fatom(j,2)+dble(r2))*a2+ &
        (fatom(j,3)+dble(r3))*a3
   dr=pos2-pos1; dist=sqrt(sum(dr*dr))
   if (dist>0.5d0.and.dist<cutoff_bond) directed_pairs=directed_pairs+1_8
  enddo
 enddo
 enddo
 enddo
 enddo
endif
npair=dble(directed_pairs)/2d0

! Replicated XML arrays: Cnk_read, Snk_read, Enk_read, k_read, nocc_read.
input_mem=dble(nkpoint)*(cb*(nb*nw+nw*nw)+rb*(nb+3d0))+rb*nw
! Geometry, symmetry metadata (reserve for 48 operations), small buffers.
small_mem=rb*(8d0*na+5d0*nw)+ib*(25d0*na+5d0*nw)+ &
          48d0*(rb*(9d0+9d0+3d0+9d0+25d0+49d0)+ib*(na+11d0))+1048576d0
hr_mem=0d0; pdos_mem=0d0
if (CWFdownfolding.and.Print_CWFHR) hr_mem=3d0*cb*no*no*nr
if (CWFdownfolding.and.CWFpdos) &
 pdos_mem=rb*(no*nk+no*no*nk+(no+1d0)*dble(nedos))
! caldos automatic arrays and full-k mapping arrays.
local_mem=cb*(2d0*nb*nw+2d0*nw*nw+2d0*nb2*no+3d0*no*no)+ &
          rb*(nb2+no)+nk*(3d0*rb+2d0*ib)+2d0*cb*dble(ND_CWF)*dble(NC_CWF)
! Conservative allowance for calcwf, nested SVD/eigensolver and temporaries.
work_mem=cb*(8d0*nb2*no+4d0*nb2*nb2+16d0*no*no+6d0*nw*nw+2d0*nb*nw)
! tetra(20,6*Nk), plus interpolation weights and small scratch space.
tetra_mem=ib*120d0*nk+rb*80d0+1048576d0
stage(1)=small_mem+input_mem+hr_mem+pdos_mem+local_mem+work_mem
stage(2)=0d0
if (CWFdownfolding.and.CWFpdos) &
 stage(2)=small_mem+input_mem+hr_mem+pdos_mem+local_mem+tetra_mem
! main deallocates the large XML arrays before calling readcwf.
! Count automatic arrays on all ranks conservatively, even if only rank 0 touches them.
stage(3)=small_mem+rb*dble(nkpoint)*3d0+ &
 rb*(2d0*no*no*nr+5d0*na*na*nr+dble(nkpath*kpath_mesh)*(no+4d0))+ &
 cb*8d0*no*no+ib*50000d0
stage(4)=0d0
if (CWFcohp) stage(4)=small_mem+rb*dble(nkpoint)*3d0+ &
 rb*(no*no*nr+no*nk+npair*no*nk+npair*dble(nedos))+ &
 cb*no*no+ib*5d0*npair+nk*(3d0*rb+2d0*ib)+tetra_mem
stage(5)=0d0
! Current main calls calepc_wann with k_multiple=4; includes a safety workspace.
if (CWFSEPR) stage(5)=small_mem+rb*dble(nkpoint)*3d0+ &
 rb*(2d0*no*no*nr+4d0*na*na*nr)+ib*3d0*64d0*nk+cb*24d0*no*no
peak=maxval(stage)
! Explicit heuristic, not a scheduler guarantee: 30% + 256 MiB per rank.
reference=1.3d0*peak+256d0*1024d0**2
write(*,'(/,A)') ' Memory estimate (GiB = 1024^3 bytes; not measured RSS):'
write(*,'(A,I0)') '  MPI processes: ',num_p
write(*,'(A,F14.3)') '  Replicated XML arrays / process: ',input_mem/gib
write(*,'(A,F14.3)') '  Three real-space complex arrays / process: ',hr_mem/gib
write(*,'(A,F14.3)') '  DOS arrays / process: ',pdos_mem/gib
if(CWFcohp) write(*,'(A,F12.0)') '  Estimated unique COHP pairs: ',npair
write(*,'(A)') '  Stage                           GiB/process       GiB/all processes'
call show_stage('CWF calculation',stage(1))
if(stage(2)>0d0) call show_stage('DOS integration',stage(2))
call show_stage('Bond analysis',stage(3))
if(stage(4)>0d0) call show_stage('COHP analysis',stage(4))
if(stage(5)>0d0) call show_stage('EPC (if executed)',stage(5))
call show_stage('Estimated peak',peak)
call show_stage('With planning margin',reference)
write(*,'(A)') '  Per-node reference = processes on that node * per-process reference.'
write(*,'(A)') '  More MPI processes do NOT divide these replicated arrays.'
write(*,'(A)') '  Margin: 30% + 256 MiB/process; MPI/BLAS/allocator overhead may exceed it.'
write(*,'(A)') '  Does not check RAM/Slurm limits; input arrays have already been read.'
if(npair>10000d0) write(*,'(A)') '  WARNING: pair count exceeds readcwf index_bond(10000,5) capacity!'
write(*,*)
contains
subroutine show_stage(label,bytes)
 character(len=*),intent(in)::label
 real(8),intent(in)::bytes
 write(*,'(2X,A30,2F20.3)') label,bytes/gib,bytes*dble(num_p)/gib
end subroutine show_stage
end subroutine estimate_task_memory
