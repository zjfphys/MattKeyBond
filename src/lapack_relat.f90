subroutine matrix_inv(nband,S_nk,S_inv)
implicit none

integer   , intent(in)  :: nband
complex(8), intent(in)  :: S_nk(nband,nband)
complex(8), intent(out) :: S_inv(nband,nband)

S_inv = S_nk
call inv(nband,S_inv)

return
end subroutine matrix_inv

subroutine matrix_neroot(nband,S_nk,S_neroot)
implicit none

integer   , intent(in)  :: nband
complex(8), intent(in)  :: S_nk(nband,nband)
complex(8), intent(out) :: S_neroot(nband,nband)

integer   :: iorb1,iorb2,iorb3,iorb4
complex(8):: S_new   (nband,nband)
real(8)   :: S_eig   (nband)


S_new    = S_nk
S_neroot = (0.0d0,0.0d0)

call eigensystem_c("V","U",nband,S_new,S_eig)

        do iorb1 = 1 , nband
        do iorb2 = 1 , nband
        do iorb3 = 1 , nband

        S_neroot(iorb1,iorb3) = S_neroot(iorb1,iorb3) + &
        conjg(S_new(iorb3,iorb2))*(S_eig(iorb2)**(-0.5d0))*S_new(iorb1,iorb2)

        end do
        end do
        end do

return
end subroutine matrix_neroot


subroutine matrix_root(nband,S_nk,S_root)
implicit none

integer   , intent(in)  :: nband
complex(8), intent(in)  :: S_nk(nband,nband)
complex(8), intent(out) :: S_root(nband,nband)

integer   :: iorb1,iorb2,iorb3,iorb4
complex(8):: S_new   (nband,nband)
real(8)   :: S_eig   (nband)


S_new    = S_nk
S_root = (0.0d0,0.0d0)

call eigensystem_c("V","U",nband,S_new,S_eig)

        do iorb1 = 1 , nband
        do iorb2 = 1 , nband
        do iorb3 = 1 , nband

        S_root(iorb1,iorb3) = S_root(iorb1,iorb3) + &
        conjg(S_new(iorb3,iorb2))*(S_eig(iorb2)**(0.5d0))*S_new(iorb1,iorb2)

        end do
        end do
        end do

return
end subroutine matrix_root


subroutine cal_Enk(nband,S_nk,H_nk,E_nk,A_nk,B_nk,C_nk)
implicit none

integer   , intent(in)  :: nband
complex(8), intent(in)  :: S_nk(nband,nband)
complex(8), intent(in)  :: H_nk(nband,nband)
complex(8), intent(out) :: A_nk(nband,nband) !1st band , 2nd orbit
complex(8), intent(out) :: B_nk(nband,nband)
complex(8), intent(out) :: C_nk(nband,nband)
real(8)   , intent(out) :: E_nk(nband)


integer   :: iorb1,iorb2,iorb3,iorb4
complex(8):: H_new   (nband,nband)
complex(8):: S_new   (nband,nband)
complex(8):: S_neroot(nband,nband)
complex(8):: S_root  (nband,nband)
real(8)   :: S_eig   (nband)

S_new    = S_nk
H_new    = (0.0d0,0.0d0)
S_neroot = (0.0d0,0.0d0)
S_root   = (0.0d0,0.0d0)
A_nk     = (0.0d0,0.0d0)
B_nk     = (0.0d0,0.0d0)
C_nk     = (0.0d0,0.0d0)


call eigensystem_c("V","U",nband,S_new,S_eig)


        do iorb1 = 1 , nband
        do iorb2 = 1 , nband
        do iorb3 = 1 , nband

        S_neroot(iorb1,iorb3) = S_neroot(iorb1,iorb3) + &
        conjg(S_new(iorb3,iorb2))*(S_eig(iorb2)**(-0.5d0))*S_new(iorb1,iorb2)

        S_root(iorb1,iorb3) = S_root(iorb1,iorb3) + &
        conjg(S_new(iorb3,iorb2))*(S_eig(iorb2)**(0.5d0))*S_new(iorb1,iorb2)

        end do
        end do
        end do


        do iorb1 = 1 , nband
        do iorb2 = 1 , nband
        do iorb3 = 1 , nband
        do iorb4 = 1 , nband

        H_new(iorb1,iorb4) = H_new(iorb1,iorb4) + &
        S_neroot(iorb1,iorb2)*H_nk(iorb2,iorb3)*S_neroot(iorb3,iorb4)

        end do
        end do
        end do
        end do


call eigensystem_c("V","U",nband,H_new,E_nk)


        do iorb1 = 1 , nband
        do iorb2 = 1 , nband
        do iorb3 = 1 , nband

        A_nk(iorb3,iorb1) = A_nk(iorb3,iorb1) + &
        S_neroot(iorb2,iorb1) * conjg(H_new(iorb2,iorb3))

        C_nk(iorb3,iorb1) = C_nk(iorb3,iorb1) + &
        S_root(iorb2,iorb1) * conjg(H_new(iorb2,iorb3))


        end do
        B_nk(iorb2,iorb1) = conjg(H_new(iorb1,iorb2))
        end do
        end do




return
end subroutine cal_Enk

subroutine cal_Enk_o(nband,H_nk,E_nk,B_nk)
implicit none

integer   , intent(in)  :: nband
complex(8), intent(in)  :: H_nk(nband,nband)
complex(8), intent(out) :: B_nk(nband,nband)
real(8)   , intent(out) :: E_nk(nband)

complex(8):: H_new   (nband,nband)
integer   :: iorb1,iorb2

H_new = H_nk

call eigensystem_c("V","U",nband,H_new,E_nk)

do iorb1 = 1 , nband
do iorb2 = 1 , nband
        B_nk(iorb2,iorb1) = conjg(H_new(iorb1,iorb2))
end do
end do

return
end subroutine cal_Enk_o


  subroutine inv(ndim,Amat)


     implicit none

     integer,parameter :: dp=8

     integer           :: i
     integer           :: info

     integer,intent(in):: ndim

!    IPIV   : INTEGER. Array, DIMENSION at least max(1, n). The pivot indices that define
!    the permutation matrix P; row i of the matrix was interchanged with
!    row ipiv(i). Corresponds to the single precision factorization (if info=
!    0 and iter ≥ 0) or the double precision factorization (if info= 0 and
!    iter < 0).
     integer,allocatable   :: ipiv(:)


     complex(dp),parameter :: zone=(1.0d0,0.0d0)



!    Amat  :
!    Overwritten by the factors L and U from the factorization of A = P*L*U;
!    the unit diagonal elements of L are not stored.
!    If iterative refinement has been successfully used (info= 0 and iter≥
!    0), then A is unchanged.
!    If double precision factorization has been used (info= 0 and iter <
!    0), then the array A contains the factors L and U from the factorization
!    A = P*L*U; the unit diagonal elements of L are not stored.
     complex(dp),intent(inout):: Amat(ndim,ndim)

!    Bmat  :
!    Overwritten by the solution matrix X for dgesv, sgesv,zgesv,zgesv.
     complex(dp),allocatable :: Bmat(:,:)


     allocate(ipiv(ndim))
     allocate(Bmat(ndim,ndim))

     ipiv=0

     ! unit matrix
     Bmat= (0d0, 0d0)
     do i=1,ndim
        Bmat(i,i)= zone
     enddo

     call zgesv(ndim,ndim,Amat,ndim,ipiv,Bmat,ndim,info)

     if(info.ne.0)print *,'something wrong with zgesv'

     Amat=Bmat
     
     return
  end subroutine inv 

  !> get the inverse of a real matrix
  subroutine inv_r(ndim,Amat)

     implicit none

     integer,parameter :: dp=8

     integer           :: i
     integer           :: info

     integer,intent(in):: ndim

!    IPIV   : INTEGER. Array, DIMENSION at least max(1, n). The pivot indices that define
!    the permutation matrix P; row i of the matrix was interchanged with
!    row ipiv(i). Corresponds to the single precision factorization (if info=
!    0 and iter ≥ 0) or the double precision factorization (if info= 0 and
!    iter < 0).
     integer,allocatable   :: ipiv(:)


!    Amat  :
!    Overwritten by the factors L and U from the factorization of A = P*L*U;
!    the unit diagonal elements of L are not stored.
!    If iterative refinement has been successfully used (info= 0 and iter≥
!    0), then A is unchanged.
!    If double precision factorization has been used (info= 0 and iter <
!    0), then the array A contains the factors L and U from the factorization
!    A = P*L*U; the unit diagonal elements of L are not stored.
     real(dp),intent(inout):: Amat(ndim,ndim)

!    Bmat  :
!    Overwritten by the solution matrix X for dgesv, sgesv,zgesv,zgesv.
     real(dp),allocatable :: Bmat(:,:)


     allocate(ipiv(ndim))
     allocate(Bmat(ndim,ndim))

     ipiv=0

     ! unit matrix
     Bmat= 0d0 
     do i=1,ndim
        Bmat(i,i)= 1d0
     enddo

     call dgesv(ndim,ndim,Amat,ndim,ipiv,Bmat,ndim,info)

     if(info.ne.0)print *,'something wrong with dgesv'

     Amat=Bmat
     
     return
  end subroutine inv_r
 subroutine eigensystem_c(JOBZ,UPLO,N,A,W)
     ! A pack of Lapack subroutine zheev, which is 
     ! a subroutine to calculate eigenvector and eigenvalue for a 
     ! complex hermite matrix

     implicit none

!  JOBZ    (input) CHARACTER*1
!          = 'N':  Compute eigenvalues only;
!          = 'V':  Compute eigenvalues and eigenvectors.
!
     character*1, intent(in) :: JOBZ

!  UPLO    (input) CHARACTER*1
!          = 'U':  Upper triangle of A is stored;
!          = 'L':  Lower triangle of A is stored.
     character*1, intent(in) :: UPLO

!  N       (input) INTEGER
!          The order of the matrix A.  N >= 0.
     integer,   intent(in) :: N

!  A       (input/output) COMPLEX*16 array, dimension (LDA, N)
!          On entry, the Hermitian matrix A.  If UPLO = 'U', the
!          leading N-by-N upper triangular part of A contains the
!          upper triangular part of the matrix A.  If UPLO = 'L',
!          the leading N-by-N lower triangular part of A contains
!          the lower triangular part of the matrix A.
!          On exit, if JOBZ = 'V', then if INFO = 0, A contains the
!          orthonormal eigenvectors of the matrix A.
!          If JOBZ = 'N', then on exit the lower triangle (if UPLO='L')
!          or the upper triangle (if UPLO='U') of A, including the
!          diagonal, is destroyed.

     complex(8),intent(inout) :: A(N,N)

!  W       (output) DOUBLE PRECISION array, dimension (N)
!          If INFO = 0, the eigenvalues in ascending order.

     real(8), intent(inout) :: W(N)

     integer :: info
     integer :: lwork

     real(8),allocatable ::  rwork(:)

     complex(8),allocatable :: work(:)

     lwork=16*N
     allocate(rwork(lwork))
     allocate( work(lwork))
     rwork= 0d0
     work= (0d0, 0d0)

     info=0
     W=0.0d0

     !> if N==1, you don't have to do the diagonalization
     if (N==1) then
        W=A(1, 1)
        A(1, 1)= 1d0
        return
     endif

     call zheev( JOBZ, UPLO, N, A, N, W, work, lwork, rwork, info )

     if (info.ne.0) then
        write(*, *) 'ERROR : something wrong with zheev'
        stop
     endif

     deallocate(rwork, work)
     return
  end subroutine eigensystem_c


  subroutine zgesvd_pack(M, A, U, S, VT)

     implicit none

     integer, intent(in) :: M
     complex(8), intent(inout) :: A(M, M)
     complex(8), intent(out) :: U(M, M)
     real(8)   , intent(out) :: S(M, M)
     complex(8), intent(out) :: VT(M, M)

     character :: JOBU
     character :: JOBVT
     integer :: N
     integer :: LDA
     integer :: LDU
     integer :: LDVT
     integer :: LWORK
     real(8), allocatable :: RWORK(:)
     complex(8), allocatable :: WORK(:)
     integer :: INFO

     N= M
     LDA= M
     LDU= M
     LDVT= M
     allocate(RWORK(5*M))

     allocate(work(5*M))

     JOBU= 'A'
     JOBVT= 'A'

     LWORK = -1
     call zgesvd (JOBU, JOBVT, M, N, A, LDA, S, U, LDU, &
        VT, LDVT, WORK, LWORK, RWORK, INFO)
     if (INFO==0 .and. real(WORK(1))>0 )then
        LWORK= WORK(1)
        deallocate(work)
        allocate(WORK(LWORK))
     else
        write(*, *)'something wrong with zgesvd'
     endif


     call zgesvd (JOBU, JOBVT, M, N, A, LDA, S, U, LDU, &
        VT, LDVT, WORK, LWORK, RWORK, INFO)
     if (INFO /= 0) write(*, *)'something wrong with zgesvd'

     return
  end subroutine zgesvd_pack

 subroutine CWF_SVD(M,N,A,U,LAM,VT)
  implicit none
   integer,intent(in)::M,N
   complex(8),intent(in)::A(M,N)
   complex(8),intent(out)::U(M,M),VT(N,N)
   real(8),intent(out)::LAM(N)

   complex(8)::USUT(M,M),VSVT(N,N)
   real(8)::UlamU(M),VlamV(N)
   integer::i,j,k

! M .gt. N  

if (M .lt. N) then
write(*,*)"error: in CWF_SVD, M cannot .lt. N !!"
return
end if

        U  = (0.0d0,0.0d0)
        VT = (0.0d0,0.0d0)
        USUT = (0.0d0,0.0d0)
        VSVT = (0.0d0,0.0d0)
        LAM = 0.0d0

        do i = 1 , M
        do j = 1 , M
        do k = 1 , N
        USUT(i,j) = USUT(i,j) + &
        A(i,k)*conjg(A(j,k))
        end do
        end do
        end do

        call eigensystem_c("V","U",M,USUT,UlamU)

        do i = 1 , M
        do j = 1 , M
        U(i,j) = USUT(i,M+1-j)
        end do
        end do

        do i = 1 , N
        if (UlamU(M+1-i) .gt. 1.0d-20) then
        LAM(i) = UlamU(M+1-i)**0.5d0
        else
        LAM(i) = 0.0d0
        write(*,*)"there are zero singular value in CWF_SVD"
        end if
        end do

        do i = 1 , M
        do j = 1 , N
        do k = 1 , N

        if (UlamU(M+1-k) .gt. 1.0d-20) then
        VT(k,j) = VT(k,j) + &
        UlamU(M+1-k)**(-0.5d0) * conjg(U(i,k)) * A(i,j)
        else
        VT(k,j) = VT(k,j) + 0.0d0
        end if

        end do
        end do
        end do

   return
 end subroutine CWF_SVD

subroutine svd_real(n, A, V, L, U)
    implicit none

    integer, intent(in) :: n
    double precision, intent(in)  :: A(n,n)
    double precision, intent(out) :: V(n,n), L(n), U(n,n)

    double precision, allocatable :: temp(:,:), work(:)
    integer :: info

    external :: dgesvd

    if (n < 1) error stop "svd_real: n must be positive"

    allocate(temp(n,n), work(5*n))
    temp = A

    call dgesvd('A', 'A', n, n, temp, n, L, V, n, U, n, &
                work, size(work), info)

    if (info /= 0) then
        print *, "DGESVD failed, info =", info
        error stop
    end if

    V = transpose(V)

    deallocate(temp, work)
end subroutine svd_real
