program QEinit
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
real(8) :: cell(3,3), reciprocal(3,3), scale(3), volume, xyz(3), shift(3)
integer :: nk
integer :: ntype, nband, nat, mesh(3), iatom, i, j, io, nf, offset
character(len=2048) :: line
character(len=200) :: elename(100), tokens(101)
character(len=200), allocatable :: atomele(:), ppfile(:)
integer, allocatable :: natom(:), atomorb(:), n1atomorb(:), inatomorb(:,:)
real(8), allocatable :: fatom(:,:), zval(:), mass(:), ecutrho(:), ecutwfc(:)
logical :: cartesian, mp_grid
character(len=12) :: input_name = "POSCAR"
real(8) :: nzval
integer :: natomorb

! Read a VASP 5/6 POSCAR. Each column of cell is a real-space lattice vector.
open(555, file="POSCAR", status="old", action="read", iostat=io)
if (io /= 0) error stop "Cannot open POSCAR"
read(555,'(A)') line
call next_line()
call split_line()
if (nf /= 1 .and. nf /= 3) error stop "Expected one or three POSCAR scale factors"
read(line,*,iostat=io) scale(1:nf)
if (io /= 0) error stop "Invalid POSCAR scale"
if (nf == 1) scale = scale(1)
if (.not. all(ieee_is_finite(scale))) error stop "Invalid POSCAR scale"
do i = 1,3
    call next_line()
    read(line,*,iostat=io) cell(:,i)
    if (io /= 0) error stop "Invalid POSCAR lattice vector"
end do
volume = dot_product(cell(:,1), cross(cell(:,2), cell(:,3)))
if (.not. ieee_is_finite(volume) .or. abs(volume) < 1d-12) error stop "Singular POSCAR lattice"
if (nf == 1 .and. scale(1) < 0d0) scale = (-scale(1)/abs(volume))**(1d0/3d0)
if (any(scale <= 0d0)) error stop "Invalid POSCAR scale factors"
do i = 1,3
    cell(:,i) = cell(:,i) * scale
end do
! Reciprocal vectors in cycles per angstrom, without the factor 2 pi.
volume = dot_product(cell(:,1), cross(cell(:,2), cell(:,3)))
if (.not. ieee_is_finite(volume) .or. abs(volume) < 1d-12) error stop "Invalid scaled cell volume"
reciprocal(:,1) = cross(cell(:,2),cell(:,3))/volume
reciprocal(:,2) = cross(cell(:,3),cell(:,1))/volume
reciprocal(:,3) = cross(cell(:,1),cell(:,2))/volume

call next_line()
call split_line()
ntype = nf
if (ntype < 1 .or. ntype > size(elename)) error stop "Invalid species line in POSCAR"
elename(1:ntype) = tokens(1:ntype)
allocate(natom(ntype), mass(ntype), zval(ntype), atomorb(ntype), ecutwfc(ntype), ecutrho(ntype))
allocate(ppfile(ntype), n1atomorb(ntype), inatomorb(30,ntype))
call next_line()
call split_line()
if (nf /= ntype) error stop "POSCAR needs one count per element (include a line of element symbols)"
read(line,*,iostat=io) natom
if (io /= 0) error stop "Invalid POSCAR atom counts"
if (any(natom <= 0) .or. any(natom > 99999)) error stop "Invalid POSCAR atom counts"
nat = sum(natom)
if (nat > 99999) error stop "Atom count exceeds QE-STRC field width"
allocate(atomele(nat), fatom(nat,3))
call next_line()
! These are single-point calculations, so selective dynamics flags are immaterial.
if (index('Ss',line(1:1)) > 0) call next_line()
cartesian = index('CcKk',line(1:1)) > 0
if (.not. cartesian .and. index('Dd',line(1:1)) == 0) error stop "Expected Direct or Cartesian positions"
iatom = 0
do i = 1,ntype
    if (any(elename(:i-1) == elename(i))) error stop "Repeated element in POSCAR species list"
    call findele(elename(i), ppfile(i), mass(i), zval(i), ecutwfc(i), ecutrho(i), &
                 atomorb(i), n1atomorb(i), inatomorb(:,i))
    if (n1atomorb(i) < 1 .or. n1atomorb(i) > 20) error stop "Invalid selected orbital count"
    if (any(inatomorb(:n1atomorb(i),i) < 1) .or. any(inatomorb(:n1atomorb(i),i) > atomorb(i))) &
        error stop "Invalid selected orbital index"
    do j = 1,natom(i)
        iatom = iatom+1
        atomele(iatom) = elename(i)
        call next_line()
        read(line,*,iostat=io) xyz
        if (io /= 0) error stop "Invalid atomic position"
        if (.not. all(ieee_is_finite(xyz))) error stop "Non-finite atomic position"
        if (cartesian) xyz = matmul(transpose(reciprocal), xyz * scale)
        fatom(iatom,:) = xyz
    end do
end do
close(555)

input_name = "KPOINTS"
! Read automatic VASP KPOINTS. MattKeyBond expands a zero-offset full grid.
open(555, file="KPOINTS", status="old", action="read", iostat=io)
if (io /= 0) error stop "Cannot open KPOINTS"
read(555,'(A)') line
call next_line()
read(line,*,iostat=io) nk
if (io /= 0 .or. nk /= 0) error stop "KPOINTS line 2 must be 0 (automatic regular grid)"
call next_line()
mp_grid = index('Mm',line(1:1)) > 0
if (.not. mp_grid .and. index('Gg',line(1:1)) == 0) error stop "Use a Gamma-centered regular KPOINTS grid"
call next_line()
call split_line()
if (nf /= 3) error stop "KPOINTS line 4 needs three mesh dimensions"
read(line,*,iostat=io) mesh
if (io /= 0) error stop "Invalid mesh in KPOINTS"
if (any(mesh < 1) .or. any(mesh > 99999)) error stop "Invalid k-point mesh"
if (mp_grid .and. any(mod(mesh,2) == 0)) &
    error stop "Even Monkhorst-Pack grids are shifted. Use Gamma in KPOINTS for MattKeyBond."
read(555,'(A)',iostat=io) line
if (io == 0 .and. len_trim(line) > 0) then
    read(line,*,iostat=io) shift
    if (io /= 0) error stop "Expected three shifts on KPOINTS line 5"
    if (.not. all(ieee_is_finite(shift)) .or. any(abs(shift) > 1d-12)) &
        error stop "MattKeyBond requires a zero-offset KPOINTS grid"
end if
close(555)
nzval = sum(zval*natom)
natomorb = sum(atomorb*natom)
nband = natomorb + 10*nat
if (nband > 99999) error stop "Band count exceeds QE-STRC field width"

open(666, file="QE-STRC", status="replace")
write(666,"(3f16.8)") cell
write(666,"(6I5)") mesh,0,0,0
write(666,"(I5)") nat,ntype,nband
do i = 1,ntype
    write(666,'(A,f7.3,A)') trim(elename(i))//"  ",mass(i),"  "//trim(ppfile(i))
end do
do iatom = 1,nat
    write(666,"(A5,3f16.8)") trim(atomele(iatom)),fatom(iatom,:)
end do
write(666,"(f8.1)") maxval(ecutwfc)*1.3d0, maxval(ecutrho)*1.3d0
write(666,"(f16.5)") nzval
write(666,"(I5)") natomorb
offset = 0
do i = 1,ntype
    do j = 1,natom(i)
        ! ncore, number of selected orbitals, global QE wavefunction indices.
        ! Unselected projectors do not necessarily represent filled core bands.
        write(666,"(*(I5))") 0,n1atomorb(i),inatomorb(1:n1atomorb(i),i)+offset
        offset = offset + atomorb(i)
    end do
end do
close(666)

! Both pw.x stages use the same structure, k mesh and pseudopotentials.
! pw.x reads the pseudopotential directory from ESPRESSO_PSEUDO.
call write_pw('scf')
call write_pw('nscf')
open(777, file='proj.in', status='replace')
write(777,'(A)') '&PROJWFC', "  prefix = 'bond', outdir = './tmp/',", &
                 '  lwrite_overlaps = .true., lsym = .false.,', '/'
close(777)

contains
    subroutine write_pw(job)
        character(len=*), intent(in) :: job
        integer :: u, k
        open(newunit=u, file=job//'.in', status='replace')
        write(u,'(A)') '&CONTROL', "  calculation = '"//job//"', prefix = 'bond', outdir = './tmp/',", '/'
        write(u,'(A)') '&SYSTEM'
        write(u,'(A,I0,A,I0,A)') '  ibrav = 0, nat = ',nat,', ntyp = ',ntype,','
        write(u,'(A)') "  occupations = 'smearing', smearing = 'gaussian', degauss = 0.004,"
        write(u,'(A,F8.1,A,F8.1,A)') '  ecutwfc = ',maxval(ecutwfc)*1.3d0,', ecutrho = ',maxval(ecutrho)*1.3d0,','
        if (job == 'nscf') write(u,'(A,I0,A)') '  nbnd = ',nband,','
        write(u,'(A)') '/', '&ELECTRONS', '  mixing_beta = 0.7,'
        if (job == 'scf') then
            write(u,'(A)') "  electron_maxstep = 300, conv_thr = 1.0d-12, diagonalization = 'david',"
        else
            write(u,'(A)') "  diagonalization = 'cg',"
        end if
        write(u,'(A)') '/', 'CELL_PARAMETERS angstrom'
        write(u,'(3F16.8)') cell
        write(u,'(A)') 'ATOMIC_SPECIES'
        do k = 1,ntype
            write(u,'(A,1X,F7.3,1X,A)') trim(elename(k)),mass(k),trim(ppfile(k))
        end do
        write(u,'(A)') 'ATOMIC_POSITIONS crystal'
        do k = 1,nat
            write(u,'(A5,3F16.8)') trim(atomele(k)),fatom(k,:)
        end do
        write(u,'(A)') 'K_POINTS automatic'
        write(u,'(6I5)') mesh,0,0,0
        close(u)
    end subroutine

    pure function cross(a,b) result(c)
        real(8), intent(in) :: a(3),b(3)
        real(8) :: c(3)
        c = [a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1)]
    end function

    subroutine next_line()
        integer :: p
        read(555,'(A)',iostat=io) line
        if (io /= 0) then
            write(*,'(A)') 'Incomplete '//trim(input_name)
            error stop 1
        end if
        p = scan(line,'!#')
        if (p > 0) line(p:) = ' '
        do p = 1,len_trim(line)
            if (line(p:p) == achar(9)) line(p:p) = ' '
        end do
        line = adjustl(line)
        if (len_trim(line) == 0) error stop "Unexpected empty input line"
    end subroutine

    subroutine split_line()
        integer :: p, q
        p = 1
        nf = 0
        do while (p <= len_trim(line))
            q = verify(line(p:),' '//achar(9))
            if (q == 0) exit
            p = p+q-1
            q = scan(line(p:),' '//achar(9))
            if (q == 0) error stop "Input line too long"
            nf = nf+1
            if (nf > size(tokens)) error stop "Too many fields"
            tokens(nf) = line(p:p+q-2)
            p = p+q
        end do
    end subroutine
end program QEinit

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine findele(ele,ppfile,mass,zval,ecutwfc,ecutrho,atomorb,n1atomorb,inatomorb)
implicit none

character(len=200),intent(in)::ele
character(len=200),intent(out)::ppfile
real(8),intent(out)::mass
real(8),intent(out)::zval
real(8),intent(out)::ecutwfc,ecutrho
integer,intent(out)::atomorb
integer,intent(out)::n1atomorb
integer,intent(out)::inatomorb(30)


mass = 0.0d0
zval = 0.0d0
atomorb = 0
n1atomorb = 0
inatomorb = -1

if (adjustl(trim(ele)) == "H") then
mass = 1.008d0 
zval = 1.0d0
ppfile = "H.pbe-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 221.0d0
atomorb = 1
n1atomorb = 1
inatomorb(1) = 1

else if (adjustl(trim(ele)) == "He") then
mass = 4.003d0
zval = 2.0d0
ppfile = "He.pbe-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 203.0d0
atomorb = 1
n1atomorb = 1
inatomorb(1) = 1

else if (adjustl(trim(ele)) == "Li") then ! zjf
mass = 6.941d0
zval = 3.0d0
ppfile = "Li.pbe-sl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 325.0d0
atomorb = 5
n1atomorb = 5
inatomorb(1:5) = (/ 1 , 2 , 3 , 4 , 5/)

else if (adjustl(trim(ele)) == "Be") then ! zjf!
mass = 9.012d0
zval = 2.0d0
ppfile = "Be.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 33.0d0
ecutrho = 132.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "B") then
mass = 10.81d0
zval = 3.0d0
ppfile = "B.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 325.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "C") then
mass = 12.01d0
zval = 4.0d0
ppfile = "C.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 40.0d0
ecutrho = 326.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "N") then
mass = 14.01d0
zval = 5.0d0
ppfile = "N.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 320.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "O") then ! zjf
mass = 16.00d0
zval = 6.0d0
ppfile = "O.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 316.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "F") then
mass = 19.00d0
zval = 7.0d0
ppfile = "F.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 316.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "Ne") then
mass = 20.18d0
zval = 8.0d0
ppfile = "Ne.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 264.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/ 1 , 2 , 3 , 4/)

else if (adjustl(trim(ele)) == "Na") then !zjf
mass = 22.99d0
zval = 9.0d0
ppfile = "Na.pbe-spnl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 66.0d0
ecutrho = 323.0d0
atomorb = 5
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Mg") then !zjf!
mass = 24.31d0
zval = 10.0d0
ppfile = "Mg.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 97.0d0
ecutrho = 398.0d0
atomorb = 8
n1atomorb = 8
inatomorb(1:8) = (/1,2,3,4,5,6,7,8/)

else if (adjustl(trim(ele)) == "Al") then !zjf
mass = 26.98d0
zval = 3.0d0
ppfile = "Al.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 29.0d0
ecutrho = 121.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Si") then !zjf
mass = 28.09d0
zval = 4.0d0
ppfile = "Si.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 175.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "P") then !zjf
mass = 30.97d0
zval = 5.0d0
ppfile = "P.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 138.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "S") then !zjf
mass = 32.06d0
zval = 6.0d0
ppfile = "S.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 157.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Cl") then !zjf
mass = 35.45d0
zval = 7.0d0
ppfile = "Cl.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 181.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Ar") then !zjf
mass = 39.95d0
zval = 8.0d0
ppfile = "Ar.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 189.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "K") then 
mass = 39.10d0
zval = 9.0d0
ppfile = "K.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 277.0d0
atomorb = 8
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Ca") then  
mass = 40.08d0
zval = 10.0d0
ppfile = "Ca.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 274.0d0
atomorb = 8
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Sc") then
mass = 44.96d0
zval = 11.0d0
ppfile = "Sc.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 402.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Ti") then
mass = 47.87d0
zval = 12.0d0
ppfile = "Ti.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 52.0d0
ecutrho = 575.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "V") then ! zjf
mass = 50.94d0
zval = 13.0d0
ppfile = "V.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 641.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Cr") then
mass = 52.00d0
zval = 14.0d0
ppfile = "Cr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 48.0d0
ecutrho = 457.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Mn") then
mass = 54.94d0
zval = 15.0d0
ppfile = "Mn.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 702.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Fe") then ! zjf!
mass = 55.85d0
zval = 8.0d0
ppfile = "Fe.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 237.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Co") then ! zjf!
mass = 58.93d0
zval = 9.0d0
ppfile = "Co.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 238.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Ni") then ! zjf!
mass = 58.69d0
zval = 10.0d0
ppfile = "Ni.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 236.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Cu") then ! zjf!
mass = 63.55d0
zval = 11.0d0
ppfile = "Cu.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 236.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Zn") then ! zjf!
mass = 65.41d0
zval = 12.0d0
ppfile = "Zn.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 276.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Ga") then ! zjf
mass = 69.72d0
zval = 13.0d0
ppfile = "Ga.pbe-dnl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 240.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Ge") then ! zjf!
mass = 72.64d0
zval = 4.0d0
ppfile = "Ge.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 20.0d0
ecutrho = 116.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "As") then ! zjf!
mass = 74.92d0
zval = 5.0d0
ppfile = "As.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 20.0d0
ecutrho = 103.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Se") then ! zjf!
mass = 78.96d0
zval = 6.0d0
ppfile = "Se.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 22.0d0
ecutrho = 117.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Br") then ! zjf!
mass = 78.96d0
zval = 7.0d0
ppfile = "Br.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 196.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Kr") then
mass = 83.80d0
zval = 18.0d0
ppfile = "Kr.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 252.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Rb") then
mass = 85.47d0
zval = 9.0d0
ppfile = "Rb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 259.0d0
atomorb = 8
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Sr") then
mass = 87.62d0
zval = 10.0d0
ppfile = "Sr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 262.0d0
atomorb = 8
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Y") then
mass = 88.91d0
zval = 11.0d0
ppfile = "Y.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 257.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Zr") then
mass = 91.22d0
zval = 12.0d0
ppfile = "Zr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 267.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Nb") then
mass = 92.91d0
zval = 13.0d0
ppfile = "Nb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 47.0d0
ecutrho = 266.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Mo") then
mass = 95.94d0
zval = 14.0d0
ppfile = "Mo.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 306.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Tc") then
mass = 98.00d0
zval = 15.0d0
ppfile = "Tc.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 424.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Ru") then
mass = 101.10d0
zval = 16.0d0
ppfile = "Ru.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 52.0d0
ecutrho = 353.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Rh") then
mass = 102.90d0
zval = 17.0d0
ppfile = "Rh.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 53.0d0
ecutrho = 361.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Pd") then
mass = 106.40d0
zval = 10.0d0
ppfile = "Pd.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 448.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Ag") then
mass = 107.90d0
zval = 11.0d0
ppfile = "Ag.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 181.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Cd") then
mass = 112.40d0
zval = 12.0d0
ppfile = "Cd.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 638.0d0
atomorb = 9
n1atomorb = 6
inatomorb(1:6) = (/1,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "In") then
mass = 114.8d0
zval = 13.0d0
ppfile = "In.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 212.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Sn") then 
mass = 118.7d0
zval = 14.0d0
ppfile = "Sn.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 47.0d0
ecutrho = 250.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Sb") then ! zjf!
mass = 121.8d0
zval = 5.0d0
ppfile = "Sb.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 27.0d0
ecutrho = 136.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Te") then ! zjf!
mass = 127.6d0
zval = 6.0d0
ppfile = "Te.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 32.0d0
ecutrho = 151.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "I") then ! zjf!
mass = 126.9d0
zval = 7.0d0
ppfile = "I.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 154.0d0
atomorb = 4
n1atomorb = 4
inatomorb(1:4) = (/1,2,3,4/)

else if (adjustl(trim(ele)) == "Xe") then
mass = 131.3d0
zval = 18.0d0
ppfile = "Xe.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 212.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Cs") then ! zjf!
mass = 132.9d0
zval = 9.0d0
ppfile = "Cs.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 258.0d0
atomorb = 5
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "Ba") then
mass = 137.3d0
zval = 10.0d0
ppfile = "Ba.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 176.0d0
atomorb = 5
n1atomorb = 5
inatomorb(1:5) = (/1,2,3,4,5/)

else if (adjustl(trim(ele)) == "La") then ! zjf!
mass = 138.9d0
zval = 11.0d0
ppfile = "La.pbe-spfn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 75.0d0
ecutrho = 537.0d0
atomorb = 20
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Ce") then
mass = 140.1d0
zval = 22.0d0
ppfile = "Ce.pbe-spdfn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 173.0d0
ecutrho = 692.0d0
atomorb = 22
n1atomorb = 15
inatomorb(1:15) = (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15/)

else if (adjustl(trim(ele)) == "Pr") then 
mass = 140.9d0
zval = 23.0d0
ppfile = "Pr.pbe-spdfn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 120.0d0
ecutrho = 621.0d0
atomorb = 17
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Nd") then
mass = 144.2d0
zval = 11.0d0
ppfile = "Nd.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 202.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Pm") then
mass = 145.0d0
zval = 11.0d0
ppfile = "Pm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 198.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Sm") then
mass = 150.4d0
zval = 11.0d0
ppfile = "Sm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 195.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Eu") then ! zjf!
mass = 152.0d0
zval = 10.0d0
ppfile = "Eu.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 258.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Gd") then
mass = 157.3d0
zval = 11.0d0
ppfile = "Gd.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 227.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Tb") then 
mass = 158.9d0
zval = 11.0d0
ppfile = "Tb.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 229.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Dy") then
mass = 162.5d0
zval = 11.0d0
ppfile = "Dy.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 265.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Ho") then
mass = 164.9d0
zval = 11.0d0
ppfile = "Ho.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 268.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Er") then
mass = 167.3d0
zval = 11.0d0
ppfile = "Er.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 265.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Tm") then
mass = 168.9d0
zval = 11.0d0
ppfile = "Tm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 316.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Yb") then ! zjf !
mass = 173.0d0
zval = 10.0d0
ppfile = "Yb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 283.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Lu") then ! zjf !
mass = 175.0d0
zval = 11.0d0
ppfile = "Lu.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 42.0d0
ecutrho = 331.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,9,10,11,12,13/)

else if (adjustl(trim(ele)) == "Hf") then ! zjf!
mass = 178.5d0
zval = 12.0d0
ppfile = "Hf.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 264.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Ta") then ! zjf!
mass = 180.9d0
zval = 13.0d0
ppfile = "Ta.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 264.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "W") then ! zjf!
mass = 183.8d0
zval = 14.0d0
ppfile = "W.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 475.0d0
atomorb = 13
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Re") then
mass = 186.2d0
zval = 15.0d0
ppfile = "Re.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 51.0d0
ecutrho = 274.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Os") then
mass = 190.2d0
zval = 16.0d0
ppfile = "Os.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 268.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Ir") then
mass = 192.2d0
zval = 17.0d0
ppfile = "Ir.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 317.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Pt") then
mass = 195.1d0
zval = 18.0d0
ppfile = "Pt.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 58.0d0
ecutrho = 322.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Au") then
mass = 197.0d0
zval = 19.0d0
ppfile = "Au.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 56.0d0
ecutrho = 398.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Hg") then
mass = 200.6d0
zval = 20.0d0
ppfile = "Hg.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 75.0d0
ecutrho = 424.0d0
atomorb = 10
n1atomorb = 10
inatomorb(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

else if (adjustl(trim(ele)) == "Tl") then
mass = 204.4d0
zval = 13.0d0
ppfile = "Tl.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 210.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Pb") then
mass = 207.2d0
zval = 14.0d0
ppfile = "Pb.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 211.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else if (adjustl(trim(ele)) == "Bi") then
mass = 209.0d0
zval = 15.0d0
ppfile = "Bi.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 455.0d0
atomorb = 9
n1atomorb = 9
inatomorb(1:9) = (/1,2,3,4,5,6,7,8,9/)

else
write(*,'(A)') "No pseudopotential entry for element "//trim(ele)//". Check POSCAR species."
error stop 1
end if


return
end subroutine findele

