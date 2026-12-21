module qe_symmetry
use para, only : k_read, nband, natomwfc, nk1, nk2, nk3, pi
implicit none
private
public :: read_qe_symmetry, build_full_k_map, expand_k

logical, public :: qe_symmetry_is_loaded = .false.
integer, public :: qe_sym_natom=0, qe_sym_nwfc=0, qe_sym_nsym=0
logical, public :: qe_has_time_reversal=.false.
real(8), public :: qe_sym_alat_bohr=0.0d0, qe_sym_cell(3,3)=0.0d0
real(8), allocatable, public :: qe_sym_tau(:,:)
integer, allocatable, public :: qe_wfc_atom(:),qe_wfc_n(:),qe_wfc_l(:),qe_wfc_m(:),qe_wfc_ind(:)
real(8), allocatable, public :: qe_wfc_jj(:)
character(len=16), allocatable, public :: qe_wfc_label(:)
integer, allocatable, public :: qe_sym_s(:,:,:),qe_sym_atom_map(:,:),qe_sym_inverse(:),qe_sym_trev(:)
real(8), allocatable, public :: qe_sym_s_cart(:,:,:),qe_sym_translation(:,:)
real(8), allocatable, public :: qe_sym_d_l1(:,:,:),qe_sym_d_l2(:,:,:),qe_sym_d_l3(:,:,:)

contains

subroutine read_qe_symmetry(filename)
 character(len=*),intent(in),optional :: filename
 character(len=512)::fname,line,tag
 integer::iu,ios,i,isym,idum
 if(qe_symmetry_is_loaded)return
 fname='QE-SYM'; if(present(filename))fname=filename
 open(newunit=iu,file=trim(fname),status='old',action='read',iostat=ios)
 if(ios/=0)error stop 'Cannot open QE-SYM file'
 read(iu,'(A)',iostat=ios)line
 read(iu,*,iostat=ios)tag,qe_sym_natom
 read(iu,*,iostat=ios)tag,qe_sym_nwfc
 read(iu,*,iostat=ios)tag,qe_sym_nsym
 read(iu,*,iostat=ios)tag,qe_has_time_reversal
 read(iu,*,iostat=ios)tag,qe_sym_alat_bohr
 if(ios/=0)error stop 'Bad header in QE-SYM'
 allocate(qe_sym_tau(3,qe_sym_natom))
 allocate(qe_wfc_atom(qe_sym_nwfc),qe_wfc_n(qe_sym_nwfc),qe_wfc_l(qe_sym_nwfc),qe_wfc_m(qe_sym_nwfc),qe_wfc_ind(qe_sym_nwfc))
 allocate(qe_wfc_jj(qe_sym_nwfc),qe_wfc_label(qe_sym_nwfc))
 allocate(qe_sym_s(3,3,qe_sym_nsym),qe_sym_s_cart(3,3,qe_sym_nsym),qe_sym_translation(3,qe_sym_nsym))
 allocate(qe_sym_atom_map(qe_sym_natom,qe_sym_nsym),qe_sym_inverse(qe_sym_nsym),qe_sym_trev(qe_sym_nsym))
 allocate(qe_sym_d_l1(3,3,qe_sym_nsym),qe_sym_d_l2(5,5,qe_sym_nsym),qe_sym_d_l3(7,7,qe_sym_nsym))
 read(iu,'(A)')line
 do i=1,3; read(iu,*)qe_sym_cell(i,1:3); enddo
 read(iu,'(A)')line; read(iu,'(A)')line
 do i=1,qe_sym_natom; read(iu,*)idum,qe_sym_tau(1:3,i); enddo
 read(iu,'(A)')line; read(iu,'(A)')line; read(iu,'(A)')line
 do i=1,qe_sym_nwfc
  read(iu,*)idum,qe_wfc_atom(i),qe_wfc_n(i),qe_wfc_l(i),qe_wfc_m(i),qe_wfc_ind(i),qe_wfc_jj(i),qe_wfc_label(i)
 enddo
 read(iu,'(A)')line
 do isym=1,qe_sym_nsym
  read(iu,*,iostat=ios)tag,idum; if(ios/=0)error stop 'Missing symmetry block'
  read(iu,'(A)')line
  read(iu,*)tag,qe_sym_inverse(isym); read(iu,*)tag,qe_sym_trev(isym)
  read(iu,'(A)')line
  do i=1,3; read(iu,*)qe_sym_s(i,1:3,isym); enddo
  read(iu,'(A)')line
  do i=1,3; read(iu,*)qe_sym_s_cart(i,1:3,isym); enddo
  read(iu,'(A)')line; read(iu,*)qe_sym_translation(1:3,isym)
  read(iu,'(A)')line; read(iu,*)qe_sym_atom_map(1:qe_sym_natom,isym)
  read(iu,'(A)')line
  do i=1,3; read(iu,*)qe_sym_d_l1(i,1:3,isym); enddo
  read(iu,'(A)')line
  do i=1,5; read(iu,*)qe_sym_d_l2(i,1:5,isym); enddo
  read(iu,'(A)')line
  do i=1,7; read(iu,*)qe_sym_d_l3(i,1:7,isym); enddo
  read(iu,*,iostat=ios)tag,idum; if(ios/=0)error stop 'Bad symmetry block'
 enddo
 close(iu)
 if(qe_sym_nwfc/=natomwfc)error stop 'NATOMWFC differs between QE-SYM and QE-STRC'
 call check_atom_maps
 qe_symmetry_is_loaded=.true.
end subroutine

subroutine build_full_k_map(k_full,k_source)
 real(8),allocatable,intent(out)::k_full(:,:)
 integer,allocatable,intent(out)::k_source(:,:)
 integer::ik,iequiv,n_equiv,ik_full,nfull
 real(8)::qcrystal(3)
 real(8),allocatable::k_star(:,:)
 integer,allocatable::sym_star(:)
 logical,allocatable::anti_star(:)
 if(.not.qe_symmetry_is_loaded)call read_qe_symmetry('QE-SYM')
 if(min(nk1,nk2,nk3)<=0)error stop 'The k mesh dimensions must be positive'
 nfull=nk1*nk2*nk3
 allocate(k_full(nfull,3),k_source(nfull,2))
 k_full=0.0d0; k_source=0
 do ik=1,size(k_read,1)
  call get_k_star(ik,n_equiv,k_star,sym_star,anti_star)
  do iequiv=1,n_equiv
   qcrystal=matmul(transpose(qe_sym_cell),k_star(iequiv,:))
   ik_full=k_mesh_index(qcrystal)
   if(ik_full==0)error stop 'Internal error: a retained k-point is off the mesh'
   if(k_source(ik_full,1)/=0)error stop 'Two irreducible k-points map to the same full-BZ point'
   k_full(ik_full,:)=k_star(iequiv,:)
   k_source(ik_full,:)=(/ik,iequiv/)
  enddo
  deallocate(k_star,sym_star,anti_star)
 enddo
 if(any(k_source(:,1)==0))error stop 'The irreducible k-point stars do not cover the full k mesh'
end subroutine build_full_k_map

! Return only symmetry images that belong to the specified zero-offset mesh.
! Both public routines use this list, so iequiv always selects the same image.
subroutine get_k_star(ik,n_equiv,k_star,sym_star,anti_star)
 integer,intent(in)::ik
 integer,intent(out)::n_equiv
 real(8),allocatable,intent(out)::k_star(:,:)
 integer,allocatable,intent(out)::sym_star(:)
 logical,allocatable,intent(out)::anti_star(:)
 integer::isym,itr,maxstar
 real(8)::invcell(3,3),sinv(3,3),q0(3),qspace(3),qnew(3)
 real(8),allocatable::qtmp(:,:),ktmp(:,:)
 integer,allocatable::stmp(:)
 logical,allocatable::atmp(:)
 logical::anti
 if(ik<1.or.ik>size(k_read,1))error stop 'Bad irreducible k-point index'
 maxstar=qe_sym_nsym; if(qe_has_time_reversal)maxstar=2*maxstar
 allocate(qtmp(maxstar,3),ktmp(maxstar,3),stmp(maxstar),atmp(maxstar))
 call inverse3(qe_sym_cell,invcell)
 q0=matmul(transpose(qe_sym_cell),k_read(ik,1:3)); n_equiv=0
! if(k_mesh_index(q0)==0)then
!  write(*,'(A,I0,A,3F18.10)')'Input k-point ',ik,' is off the zero-offset mesh: ',q0
!  error stop 'Check QE-STRC mesh, k-point units, and use zero offsets'
! endif
 do isym=1,qe_sym_nsym
  call inverse3(dble(qe_sym_s(:,:,isym)),sinv)
  qspace=matmul(sinv,q0)
  do itr=0,merge(1,0,qe_has_time_reversal)
   anti=(itr==1).neqv.(qe_sym_trev(isym)/=0)
   qnew=qspace; if(anti)qnew=-qnew
   qnew=qnew-floor(qnew+0.5d0)
   if(k_mesh_index(qnew)==0)cycle
   if(already_present(qnew,qtmp,n_equiv))cycle
   n_equiv=n_equiv+1
   qtmp(n_equiv,:)=qnew
   ktmp(n_equiv,:)=matmul(transpose(invcell),qnew)
   stmp(n_equiv)=isym
   atmp(n_equiv)=anti
  enddo
 enddo
 if(n_equiv==0)error stop 'No symmetry image belongs to the specified k mesh'
 allocate(k_star(n_equiv,3),sym_star(n_equiv),anti_star(n_equiv))
 k_star=ktmp(1:n_equiv,:)
 sym_star=stmp(1:n_equiv)
 anti_star=atmp(1:n_equiv)
end subroutine get_k_star

! Linear index on a Gamma-centred mesh; zero means not a mesh point.
! Do not round an off-mesh symmetry image onto a different point.
integer function k_mesh_index(q) result(index)
 use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
 real(8),intent(in)::q(3)
 real(8)::scaled(3)
 integer::mesh(3),grid(3)
 mesh=(/nk1,nk2,nk3/)
 if(any(mesh<=0))error stop 'The k mesh dimensions must be positive'
 index=0
 if(.not.all(ieee_is_finite(q)))error stop 'Nonfinite k-point coordinate'
 scaled=(q-dnint(q))*dble(mesh)
 if(any(abs(scaled-dnint(scaled))>1d-5))return
 grid=modulo(nint(scaled),mesh)
 index=grid(3)+nk3*(grid(2)+nk2*grid(1))+1
end function k_mesh_index

subroutine expand_k(ik,iequiv,c_in,overlap_in,c_out,overlap_out)
 integer,intent(in)::ik,iequiv
 complex(8),intent(in)::c_in(nband,natomwfc),overlap_in(natomwfc,natomwfc)
 complex(8),intent(out)::c_out(nband,natomwfc),overlap_out(natomwfc,natomwfc)
 integer::isym,n_equiv
 real(8)::sinv(3,3),q0(3),qspace(3)
 complex(8),allocatable::dorb(:,:)
 real(8),allocatable::k_star(:,:)
 integer,allocatable::sym_star(:)
 logical,allocatable::anti_star(:)
 logical::anti
 if(.not.qe_symmetry_is_loaded)call read_qe_symmetry('QE-SYM')
 if(ik<1.or.ik>size(k_read,1))error stop 'Bad irreducible k-point index'
 if(iequiv<1)error stop 'Bad equivalent k-point index'
 call get_k_star(ik,n_equiv,k_star,sym_star,anti_star)
 if(iequiv>n_equiv)error stop 'Equivalent k-point index exceeds the size of this k-point star'
 isym=sym_star(iequiv); anti=anti_star(iequiv)
 q0=matmul(transpose(qe_sym_cell),k_read(ik,1:3))
 call inverse3(dble(qe_sym_s(:,:,isym)),sinv)
 qspace=matmul(sinv,q0)
 allocate(dorb(natomwfc,natomwfc))
 call make_orbital_matrix(isym,qspace,dorb)
 c_out=matmul(c_in,conjg(transpose(dorb)))
 overlap_out=matmul(dorb,matmul(overlap_in,conjg(transpose(dorb))))
 if(anti)then
  c_out=conjg(c_out)
  overlap_out=conjg(overlap_out)
 endif
end subroutine expand_k

subroutine make_orbital_matrix(isym,qtarget,dorb)
 integer,intent(in)::isym
 real(8),intent(in)::qtarget(3)
 complex(8),intent(out)::dorb(natomwfc,natomwfc)
 integer::mu,nu,afrom,ato,mfrom,mto,l,shift(3)
 real(8)::invcell(3,3),xfrom(3),xto(3),raw(3),angle,dval
 complex(8)::phase
 call inverse3(qe_sym_cell,invcell); dorb=cmplx(0d0,0d0,8)
 do mu=1,natomwfc
  afrom=qe_wfc_atom(mu); ato=qe_sym_atom_map(afrom,isym); l=qe_wfc_l(mu); mfrom=qe_wfc_m(mu)
  xfrom=matmul(invcell,qe_sym_tau(:,afrom)); xto=matmul(invcell,qe_sym_tau(:,ato))
  raw = matmul(transpose(dble(qe_sym_s(:,:,isym))),xfrom) &
      - qe_sym_translation(:,isym) - xto
  shift=nint(raw); if(maxval(abs(raw-dble(shift)))>1d-5)error stop 'Noninteger atom-cell shift'
  ! QE's Bloch-sum convention gives exp(+i k.L) for an orbital whose
  ! symmetry image crosses the unit-cell boundary.
  angle=2d0*pi*dot_product(qtarget,dble(shift)); phase=cmplx(cos(angle),sin(angle),8)
  do nu=1,natomwfc
   if(qe_wfc_atom(nu)/=ato.or.qe_wfc_n(nu)/=qe_wfc_n(mu).or.qe_wfc_l(nu)/=l)cycle
   mto=qe_wfc_m(nu)
   select case(l)
   case(0); dval=merge(1d0,0d0,mto==mfrom)
   case(1); dval=qe_sym_d_l1(mto,mfrom,isym)
   case(2); dval=qe_sym_d_l2(mto,mfrom,isym)
   case(3); dval=qe_sym_d_l3(mto,mfrom,isym)
   case default; error stop 'Only s, p, d and f orbitals are supported'
   end select
   dorb(nu,mu)=phase*dval
  enddo
 enddo
end subroutine

logical function already_present(q,qlist,nq)
 real(8),intent(in)::q(3),qlist(:,:); integer,intent(in)::nq
 integer::i; real(8)::dq(3)
 already_present=.false.
 do i=1,nq
  dq=q-qlist(i,:); dq=dq-dnint(dq)
  if(maxval(abs(dq))<1d-8)then; already_present=.true.; return; endif
 enddo
end function

subroutine check_atom_maps
 integer::isym,ia,ib,shift(3); real(8)::invcell(3,3),xa(3),xb(3),r(3)
 call inverse3(qe_sym_cell,invcell)
 do isym=1,qe_sym_nsym; do ia=1,qe_sym_natom
  ib=qe_sym_atom_map(ia,isym); if(ib<1.or.ib>qe_sym_natom)error stop 'Bad equivalent-atom index'
  xa=matmul(invcell,qe_sym_tau(:,ia)); xb=matmul(invcell,qe_sym_tau(:,ib))
  r = matmul(transpose(dble(qe_sym_s(:,:,isym))),xa) &
    - qe_sym_translation(:,isym) - xb
  shift = nint(r)
  if(maxval(abs(r-dble(shift)))>1d-5)error stop 'S_CRYSTAL and EQUIVALENT_ATOMS are inconsistent'
 enddo; enddo
end subroutine

subroutine inverse3(a,b)
 real(8),intent(in)::a(3,3); real(8),intent(out)::b(3,3); real(8)::d
 d=a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2))-a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1))+a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
 if(abs(d)<1d-12)error stop 'Singular 3x3 matrix'
 b(1,1)=(a(2,2)*a(3,3)-a(2,3)*a(3,2))/d; b(1,2)=(a(1,3)*a(3,2)-a(1,2)*a(3,3))/d; b(1,3)=(a(1,2)*a(2,3)-a(1,3)*a(2,2))/d
 b(2,1)=(a(2,3)*a(3,1)-a(2,1)*a(3,3))/d; b(2,2)=(a(1,1)*a(3,3)-a(1,3)*a(3,1))/d; b(2,3)=(a(1,3)*a(2,1)-a(1,1)*a(2,3))/d
 b(3,1)=(a(2,1)*a(3,2)-a(2,2)*a(3,1))/d; b(3,2)=(a(1,2)*a(3,1)-a(1,1)*a(3,2))/d; b(3,3)=(a(1,1)*a(2,2)-a(1,2)*a(2,1))/d
end subroutine
end module qe_symmetry
