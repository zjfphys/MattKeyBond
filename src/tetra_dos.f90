
! Total DOS at one energy.
! energy(iband,ik), with ik = ik3 + nk3*(ik2 + nk2*ik1) + 1.
subroutine tetra_total_dos(e0, nbnd, energy, dos, spin_factor)
use para, only : nk1, nk2, nk3
 real(8),intent(in) :: e0
 integer,intent(in) :: nbnd
 real(8),intent(in) :: energy(nbnd,nk1*nk2*nk3)
 real(8),intent(out) :: dos
 real(8),intent(in),optional :: spin_factor
 integer :: ntetra,nntetra,nt,ibnd,ii
 integer,allocatable :: tetra(:,:)
 real(8),allocatable :: wlsm(:,:)
 real(8) :: et(4),vertex_weight(4),g,spin
 integer :: order(4)

 spin=2.0d0; if(present(spin_factor))spin=spin_factor
 ntetra=6*nk1*nk2*nk3; nntetra=20
 allocate(tetra(nntetra,ntetra),wlsm(4,nntetra))
 call opt_tetra_init(ntetra,nntetra,tetra,wlsm)
 dos=0.0d0
 do nt=1,ntetra
  do ibnd=1,nbnd
   et=0.0d0
   do ii=1,nntetra
    et=et+wlsm(:,ii)*energy(ibnd,tetra(ii,nt))
   enddo
   call tetra_surface_weight(e0,et,order,vertex_weight,g)
   dos=dos+g
  enddo
 enddo
 dos=dos*spin/dble(ntetra)
end subroutine tetra_total_dos


! Weighted/projected DOS at one energy.
! weight(iproj,iband,ik) must be a real state weight, for example |C|^2.
subroutine tetra_weighted_dos(e0, nbnd, nproj, energy, weight, projected_dos, spin_factor)
use para, only : nk1, nk2, nk3
 real(8),intent(in) :: e0
 integer,intent(in) :: nbnd,nproj
 real(8),intent(in) :: energy(nbnd,nk1*nk2*nk3)
 real(8),intent(in) :: weight(nproj,nbnd,nk1*nk2*nk3)
 real(8),intent(out) :: projected_dos(nproj)
 real(8),intent(in),optional :: spin_factor
 integer :: ntetra,nntetra,nt,ibnd,ii,iproj,ik
 integer,allocatable :: tetra(:,:)
 real(8),allocatable :: wlsm(:,:)
 real(8) :: et(4),vertex_weight(4),g,spin,coeff
 integer :: order(4)

 spin=2.0d0; if(present(spin_factor))spin=spin_factor
 ntetra=6*nk1*nk2*nk3; nntetra=20
 allocate(tetra(nntetra,ntetra),wlsm(4,nntetra))
 call opt_tetra_init(ntetra,nntetra,tetra,wlsm)
 projected_dos=0.0d0
 do nt=1,ntetra
  do ibnd=1,nbnd
   et=0.0d0
   do ii=1,nntetra
    et=et+wlsm(:,ii)*energy(ibnd,tetra(ii,nt))
   enddo
   call tetra_surface_weight(e0,et,order,vertex_weight,g)
   if(g==0.0d0)cycle
   do ii=1,nntetra
    ik=tetra(ii,nt)
    coeff=dot_product(wlsm(order,ii),vertex_weight)*g
    do iproj=1,nproj
     projected_dos(iproj)=projected_dos(iproj)+weight(iproj,ibnd,ik)*coeff
    enddo
   enddo
  enddo
 enddo
 projected_dos=projected_dos*spin/dble(ntetra)
end subroutine tetra_weighted_dos


! DOS surface factor and the four interpolation weights of one tetrahedron.
subroutine tetra_surface_weight(e0, ein, order, w, g)
 real(8),intent(in) :: e0,ein(4)
 integer,intent(out) :: order(4)
 real(8),intent(out) :: w(4),g
 real(8) :: e(4),e1,e2,e3,e4
 real(8) :: f12,f13,f14,f21,f23,f24,f31,f32,f34,f41,f42
 real(8) :: scale,eps
 integer :: i

 e=ein; order=0; call hpsort(4,e,order)
 scale=max(1.0d0,maxval(abs(e)))
 eps=1.0d-12*scale
 ! Avoid zero denominators for exactly degenerate vertices. A perfectly flat
 ! band is a delta peak and cannot have a finite pointwise DOS.
 do i=2,4
  if(e(i)-e(i-1)<eps)e(i)=e(i-1)+eps
 enddo
 e1=e(1); e2=e(2); e3=e(3); e4=e(4)
 w=0.0d0; g=0.0d0
 if(e0<=e1.or.e0>=e4)return

 if(e0>e3)then
  f14=(e0-e4)/(e1-e4); f24=(e0-e4)/(e2-e4); f34=(e0-e4)/(e3-e4)
  g=3.0d0*f14*f24*f34/(e4-e0)
  w(1)=f14/3.0d0; w(2)=f24/3.0d0; w(3)=f34/3.0d0
  w(4)=(3.0d0-f14-f24-f34)/3.0d0
 elseif(e0>e2)then
  f13=(e0-e3)/(e1-e3); f31=1.0d0-f13
  f14=(e0-e4)/(e1-e4); f41=1.0d0-f14
  f23=(e0-e3)/(e2-e3); f32=1.0d0-f23
  f24=(e0-e4)/(e2-e4); f42=1.0d0-f24
  g=3.0d0*(f23*f31+f32*f24)
  w(1)=f14/3.0d0+f13*f31*f23/g
  w(2)=f23/3.0d0+f24*f24*f32/g
  w(3)=f32/3.0d0+f31*f31*f23/g
  w(4)=f41/3.0d0+f42*f24*f32/g
  g=g/(e4-e1)
 else
  f12=(e0-e2)/(e1-e2); f21=1.0d0-f12
  f13=(e0-e3)/(e1-e3); f31=1.0d0-f13
  f14=(e0-e4)/(e1-e4); f41=1.0d0-f14
  g=3.0d0*f21*f31*f41/(e0-e1)
  w(1)=(f12+f13+f14)/3.0d0
  w(2)=f21/3.0d0; w(3)=f31/3.0d0; w(4)=f41/3.0d0
 endif
end subroutine tetra_surface_weight

  SUBROUTINE opt_tetra_init(ntetra,nntetra,tetra,wlsm)
  USE para
    use para, only : nk1, nk2, nk3, b1, b2 ,b3  
  !-----------------------------------------------------------------------------
  !! This rouotine sets the corners and additional points for each tetrahedron.
  !
  !
  IMPLICIT NONE
  !
  integer,parameter::DP = 8

  INTEGER, intent(in):: ntetra  !=   6*nk1*nk2*nk3
  !! number of tetrahedra
  INTEGER, intent(in):: nntetra !=   20
  !! k-points per tetrahedron used to compute weights.  
  !! 4 for linear / 20 for optimized tetrahedron method
  INTEGER, intent(out) :: tetra(nntetra,ntetra)
  !! index of k-points in a given tetrahedron shape (nntetra,ntetra)
  REAL(DP),intent(out) :: wlsm(4,nntetra)

  real(dp)::bg(3,3)
  !! k points [2 pi / a]
  !
  !
  INTEGER :: i1, i2, i3, itet, itettot, ii, ik, jk,   &
             ivvec(3,20,6), divvec(4,4), ivvec0(4), ikv(3), &
             equiv(nk1*nk2*nk3) ! index equivalent k in irr-BZ
  !
  REAL(DP) :: l(4), bvec2(3,3), bvec3(3,4)

        bg(1:3,1) = b1(1:3)!/2.0d0/pi*alat
        bg(1:3,2) = b2(1:3)!/2.0d0/pi*alat
        bg(1:3,3) = b3(1:3)!/2.0d0/pi*alat
  !
  ! Take the shortest diagonal line as the "shaft" of tetrahedral devision
  !
  bvec2(1:3,1) = bg(1:3,1) / REAL(nk1, dp)
  bvec2(1:3,2) = bg(1:3,2) / REAL(nk2, dp)
  bvec2(1:3,3) = bg(1:3,3) / REAL(nk3, dp)
  !
  bvec3(1:3,1) = -bvec2(1:3,1) + bvec2(1:3,2) + bvec2(1:3,3)
  bvec3(1:3,2) =  bvec2(1:3,1) - bvec2(1:3,2) + bvec2(1:3,3)
  bvec3(1:3,3) =  bvec2(1:3,1) + bvec2(1:3,2) - bvec2(1:3,3)
  bvec3(1:3,4) =  bvec2(1:3,1) + bvec2(1:3,2) + bvec2(1:3,3)
  !
  DO ii = 1, 4
     l(ii) = DOT_PRODUCT(bvec3(1:3, ii), bvec3(1:3, ii))
  ENDDO
  !
  ii = MINLOC(l(1:4),1)
  !
  ivvec0(1:4) = (/ 0, 0, 0, 0 /)
  !
  divvec(1:4,1) = (/ 1, 0, 0, 0 /)
  divvec(1:4,2) = (/ 0, 1, 0, 0 /)
  divvec(1:4,3) = (/ 0, 0, 1, 0 /)
  divvec(1:4,4) = (/ 0, 0, 0, 1 /)
  !
  ivvec0(ii) = 1
  divvec(ii, ii) = - 1
  !
  ! Divide a subcell into 6 tetrahedra
  !
  itet = 0
  DO i1 = 1, 3
     DO i2 = 1, 3
        IF(i2 == i1) CYCLE
        DO i3 = 1, 3
           IF(i3 == i1 .OR. i3 == i2) CYCLE
           !
           itet = itet + 1
           !
           ivvec(1:3,1,itet) = ivvec0(1:3)
           ivvec(1:3,2,itet) = ivvec(1:3,1,itet) + divvec(1:3,i1)
           ivvec(1:3,3,itet) = ivvec(1:3,2,itet) + divvec(1:3,i2)
           ivvec(1:3,4,itet) = ivvec(1:3,3,itet) + divvec(1:3,i3)
           !
        ENDDO
     ENDDO
  ENDDO
  !
  ! Additional points surrounding the tetrahedron
  !
  ivvec(1:3, 5,1:6) = 2 * ivvec(1:3,1,1:6) - ivvec(1:3,2,1:6)
  ivvec(1:3, 6,1:6) = 2 * ivvec(1:3,2,1:6) - ivvec(1:3,3,1:6)
  ivvec(1:3, 7,1:6) = 2 * ivvec(1:3,3,1:6) - ivvec(1:3,4,1:6)
  ivvec(1:3, 8,1:6) = 2 * ivvec(1:3,4,1:6) - ivvec(1:3,1,1:6)
  !
  ivvec(1:3, 9,1:6) = 2 * ivvec(1:3,1,1:6) - ivvec(1:3,3,1:6)
  ivvec(1:3,10,1:6) = 2 * ivvec(1:3,2,1:6) - ivvec(1:3,4,1:6)
  ivvec(1:3,11,1:6) = 2 * ivvec(1:3,3,1:6) - ivvec(1:3,1,1:6)
  ivvec(1:3,12,1:6) = 2 * ivvec(1:3,4,1:6) - ivvec(1:3,2,1:6)
  !
  ivvec(1:3,13,1:6) = 2 * ivvec(1:3,1,1:6) - ivvec(1:3,4,1:6)
  ivvec(1:3,14,1:6) = 2 * ivvec(1:3,2,1:6) - ivvec(1:3,1,1:6)
  ivvec(1:3,15,1:6) = 2 * ivvec(1:3,3,1:6) - ivvec(1:3,2,1:6)
  ivvec(1:3,16,1:6) = 2 * ivvec(1:3,4,1:6) - ivvec(1:3,3,1:6)
  !
  ivvec(1:3,17,1:6) =  ivvec(1:3,4,1:6) - ivvec(1:3,1,1:6) + ivvec(1:3,2,1:6)
  ivvec(1:3,18,1:6) =  ivvec(1:3,1,1:6) - ivvec(1:3,2,1:6) + ivvec(1:3,3,1:6)
  ivvec(1:3,19,1:6) =  ivvec(1:3,2,1:6) - ivvec(1:3,3,1:6) + ivvec(1:3,4,1:6)
  ivvec(1:3,20,1:6) =  ivvec(1:3,3,1:6) - ivvec(1:3,4,1:6) + ivvec(1:3,1,1:6)
  !
  ! Set the weight for the each tetrahedron method
  !
  !
     !
     wlsm(1, 1: 4) = REAL((/1440,    0,   30,    0/), dp)
     wlsm(2, 1: 4) = REAL((/   0, 1440,    0,   30/), dp)
     wlsm(3, 1: 4) = REAL((/  30,    0, 1440,    0/), dp)
     wlsm(4, 1: 4) = REAL((/   0,   30,    0, 1440/), dp)
     !
     wlsm(1, 5: 8) = REAL((/ -38,    7,   17,  -28/), dp)
     wlsm(2, 5: 8) = REAL((/ -28,  -38,    7,   17/), dp)
     wlsm(3, 5: 8) = REAL((/  17,  -28,  -38,    7/), dp)
     wlsm(4, 5: 8) = REAL((/   7,   17,  -28,  -38/), dp)
     !
     wlsm(1, 9:12) = REAL((/ -56,    9,  -46,    9/), dp)
     wlsm(2, 9:12) = REAL((/   9,  -56,    9,  -46/), dp)
     wlsm(3, 9:12) = REAL((/ -46,    9,  -56,    9/), dp)
     wlsm(4, 9:12) = REAL((/   9,  -46,    9,  -56/), dp)
     !
     wlsm(1,13:16) = REAL((/ -38,  -28,   17,    7/), dp)
     wlsm(2,13:16) = REAL((/   7,  -38,  -28,   17/), dp)
     wlsm(3,13:16) = REAL((/  17,    7,  -38,  -28/), dp)
     wlsm(4,13:16) = REAL((/ -28,   17,    7,  -38/), dp)
     !
     wlsm(1,17:20) = REAL((/ -18,  -18,   12,  -18/), dp)
     wlsm(2,17:20) = REAL((/ -18,  -18,  -18,   12/), dp)
     wlsm(3,17:20) = REAL((/  12,  -18,  -18,  -18/), dp)
     wlsm(4,17:20) = REAL((/ -18,   12,  -18,  -18/), dp)
     !
     wlsm(1:4,1:20) = wlsm(1:4,1:20) / 1260.0_dp
     !
     !
  !
  !  bring irreducible k-points to crystal axis
  ! Construct tetrahedra
  !
  itettot = 0
  DO i1 = 1, nk1
     DO i2 = 1, nk2
        DO i3 = 1, nk3
           !
           DO itet = 1, 6
              !
              itettot = itettot + 1
              !
              DO ii = 1, nntetra
                 !
                 ikv(1:3) = (/i1, i2, i3/) - 1
                 ikv(1:3) = ikv(1:3) + ivvec(1:3,ii,itet)
                 ikv(1:3) = MODULO(ikv(1:3), (/nk1, nk2, nk3/))
                 !
                 ik = ikv(3) + nk3 * (ikv(2) + nk2 * ikv(1)) + 1
                 !
                 tetra(ii, itettot) = ik
                 !
              ENDDO ! ii
              !
           ENDDO ! itet
           !
        ENDDO ! i3
     ENDDO ! i2
  ENDDO ! i1
  !
return
END SUBROUTINE opt_tetra_init
!
!-----------------------------------------------------------
subroutine hpsort (n, ra, ind)  
  !---------------------------------------------------------------------
  !! Sort an array ra(1:n) into ascending order using heapsort algorithm.
  !! As hpsort_eps, without the "eps" trick (or equivalently, eps=0)
  !
  implicit none  
  !-input/output variables
  integer :: n  
  integer :: ind (*)  
  real(8) :: ra (*)  
  !-local variables
  integer :: i, ir, j, l, iind  
  real(8) :: rra  
  ! initialize index array
  if (ind (1) .eq.0) then  
     do i = 1, n  
        ind (i) = i  
     enddo
  endif
  ! nothing to order
  if (n.lt.2) return  
  ! initialize indices for hiring and retirement-promotion phase
  l = n / 2 + 1  
  ir = n  
10 continue  
  ! still in hiring phase
  if (l.gt.1) then  
     l = l - 1  
     rra = ra (l)  
     iind = ind (l)  
     ! in retirement-promotion phase.
  else  
     ! clear a space at the end of the array
     rra = ra (ir)  
     !
     iind = ind (ir)  
     ! retire the top of the heap into it
     ra (ir) = ra (1)  
     !
     ind (ir) = ind (1)  
     ! decrease the size of the corporation
     ir = ir - 1  
     ! done with the last promotion
     if (ir.eq.1) then  
        ! the least competent worker at all !
        ra (1) = rra  
        !
        ind (1) = iind  
        return  
     endif
  endif
  ! wheter in hiring or promotion phase, we
  i = l  
  ! set up to place rra in its proper level
  j = l + l  
  !
  do while (j.le.ir)  
     if (j.lt.ir) then  
        ! compare to better underling
        if (ra (j) .lt.ra (j + 1) ) then  
           j = j + 1  
        elseif (ra (j) .eq.ra (j + 1) ) then  
           if (ind (j) .lt.ind (j + 1) ) j = j + 1  
        endif
     endif
     ! demote rra
     if (rra.lt.ra (j) ) then  
        ra (i) = ra (j)  
        ind (i) = ind (j)  
        i = j  
        j = j + j  
     elseif (rra.eq.ra (j) ) then  
        ! demote rra
        if (iind.lt.ind (j) ) then  
           ra (i) = ra (j)  
           ind (i) = ind (j)  
           i = j  
           j = j + j  
        else  
           ! set j to terminate do-while loop
           j = ir + 1  
        endif
        ! this is the right place for rra
     else  
        ! set j to terminate do-while loop
        j = ir + 1  
     endif
  enddo
  ra (i) = rra  
  ind (i) = iind  
  goto 10  
  !
end subroutine hpsort
