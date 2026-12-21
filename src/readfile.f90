subroutine set_structure
use mpi
use para
implicit none

kpath_point(1,:)=(/ 0.0d0 , 0.0d0 , 0.0d0 /)
kpath_point(2,:)=(/ 0.5d0    , 0.5d0    , 0.5d0  /)
kpath_point(3,:)=(/ 0.5d0    , 0.0d0    , 0.0d0   /)
kpath_point(4,:)=(/ 0.0d0    , 0.0d0    , 0.0d0  /)
kpath_point(5,:)=(/ 0.25d0    , -0.25d0   , 0.25d0  /)
kpath_point(6,:)=(/ 0.5d0 , 0.5d0 , 0.0d0  /)

!kpath_point(1,1:3) = (/  0.3333333d0  ,  0.3333333d0  , 0.0d0  /)
!kpath_point(2,1:3) = (/ -0.3333333d0  ,  0.6666667d0  , 0.0d0  /)
!kpath_point(3,1:3) = (/ -0.6666667d0  ,  0.3333333d0  , 0.0d0  /)
!kpath_point(4,1:3) = (/ -0.3333333d0  , -0.3333333d0  , 0.0d0  /)
!kpath_point(5,1:3) = (/  0.3333333d0  , -0.6666667d0  , 0.0d0  /)
!kpath_point(6,1:3) = (/  0.6666667d0  , -0.3333333d0  , 0.0d0  /)
!kpath_point(7,1:3) = (/  0.3333333d0  ,  0.3333333d0  , 0.0d0  /)


volume_uc = &
a1(1)*a2(2)*a3(3) - a1(1)*a2(3)*a3(2) + &
a1(2)*a2(3)*a3(1) - a1(2)*a2(1)*a3(3) + &
a1(3)*a2(1)*a3(2) - a1(3)*a2(2)*a3(1)

b1(1) = 2.0d0*pi/volume_uc * (a2(2)*a3(3)-a2(3)*a3(2))
b1(2) = 2.0d0*pi/volume_uc * (a2(3)*a3(1)-a2(1)*a3(3))
b1(3) = 2.0d0*pi/volume_uc * (a2(1)*a3(2)-a2(2)*a3(1))
b2(1) = 2.0d0*pi/volume_uc * (a3(2)*a1(3)-a3(3)*a1(2))
b2(2) = 2.0d0*pi/volume_uc * (a3(3)*a1(1)-a3(1)*a1(3))
b2(3) = 2.0d0*pi/volume_uc * (a3(1)*a1(2)-a3(2)*a1(1))
b3(1) = 2.0d0*pi/volume_uc * (a1(2)*a2(3)-a1(3)*a2(2))
b3(2) = 2.0d0*pi/volume_uc * (a1(3)*a2(1)-a1(1)*a2(3))
b3(3) = 2.0d0*pi/volume_uc * (a1(1)*a2(2)-a1(2)*a2(1))

do imod = 1 , nedos
ene(imod) = (Emax-Emin)/dble(nedos-1)*dble(imod-1) + Emin +Ef
end do

return
end subroutine set_structure

subroutine readqeproj
use para
implicit none

real(8)::fnk
character(len=512) :: header_line
character(len=50)  :: val

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
open(unit = 2222,file="atomic_proj.xml")
read(2222,*)
read(2222,'(A)') header_line

call get_xml_value(header_line,'NUMBER_OF_BANDS',val)
read(val,*) nband
call get_xml_value(header_line,'NUMBER_OF_K-POINTS',val)
read(val,*) nkpoint
call get_xml_value(header_line,'NUMBER_OF_SPIN_COMPONENTS',val)
read(val,*) nspin
call get_xml_value(header_line,'NUMBER_OF_ATOMIC_WFC',val)
read(val,*) natomwfc
call get_xml_value(header_line,'NUMBER_OF_ELECTRONS',val)
read(val,*) nzval
call get_xml_value(header_line,'FERMI_ENERGY',val)
read(val,*) Ef
Ef=Ef*13.6056981d0

allocate(Cnk_read(nkpoint,nband,natomwfc))
allocate(Snk_read(nkpoint,natomwfc,natomwfc))
allocate(Enk_read(nkpoint,nband))
allocate(nocc_read(natomwfc))
allocate(k_read(nkpoint,3))

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
read(2222,*)!<EIGENSTATES>
do imod  = 1 , nkpoint
read(2222,*)!<K-POINT Weight
read(2222,*)k_read(imod,1:3)
read(2222,*)!</K-POINT>
    read(2222,*)!<E>
    do imod1 = 1 , (nband-1)/3
    read(2222,*)Enk_read(imod,imod1*3-2:imod1*3)
    end do
    read(2222,*)Enk_read(imod,nband-mod(nband-1,3):nband)
    read(2222,*)!</E>

    read(2222,*)!<PROJS>
    do imod2 = 1 , natomwfc
    read(2222,*)!<ATOMIC_WFC
        do imod1 = 1 , nband
        read(2222,*)Reread,Imread
        Cnk_read(imod,imod1,imod2) = cmplx(Reread,Imread,kind=8)
        end do
    read(2222,*)!</ATOMIC_WFC
    end do
    read(2222,*)!</PROJS>
end do
Enk_read = Enk_read * 13.6056981d0
read(2222,*)!</EIGENSTATES>

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
nocc_read = 0.0d0
do imod = 1 , nkpoint
do imod1 = 1 , nband
fnk = 1.0d0 / ( exp((Enk_read(imod,imod1)-Ef)/degauss) + 1.0d0 ) / dble(nkpoint)
do imod2 = 1 , natomwfc
nocc_read(imod2) = nocc_read(imod2) + fnk * abs(Cnk_read(imod,imod1,imod2))**2.0d0
end do
end do
end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
read(2222,*)!<OVERLAPS>
do imod = 1 , nkpoint
    read(2222,*)!<OVPS
    do imod1 = 1 , natomwfc
    do imod2 = 1 , natomwfc
    read(2222,*)Reread,Imread
    Snk_read(imod,imod1,imod2) = cmplx(Reread,Imread,kind=8)
    end do
    end do
    read(2222,*)!<\OVPS
end do
read(2222,*)!<\OVERLAPS>

close(2222)

return
end subroutine readqeproj

subroutine readstrc
use para
implicit none

open(unit = 1111 , file = "QE-STRC")
read(1111,*)a1(1:3)
alat = (a1(1)**2.0d0+a1(2)**2.0d0+a1(3)**2.0d0)**0.5d0
read(1111,*)a2(1:3)
read(1111,*)a3(1:3)
read(1111,"(3I5)")nk1,nk2,nk3
BVK_size(1) = nk1/2
BVK_size(2) = nk2/2
BVK_size(3) = nk3/2
read(1111,*)natom
read(1111,*)ntype
read(1111,*)nband
allocate(catom(natom,3))
allocate(fatom(natom,3))
allocate(amass(natom))
allocate(aname(natom))
allocate(azval(natom))
allocate(atomblo(natom,20))
allocate(n1atomorb(natom))
allocate(ao1(natom))
allocate(ao2(natom))
allocate(ncore(natom))

do imod = 1 , ntype
read(1111,*)
end do
do imod = 1 , natom
read(1111,"(A5,3f16.8)")aname(imod),fatom(imod,1:3)
call findele(aname(imod),amass(imod),azval(imod))
end do
read(1111,*)!ecutwfc
read(1111,*)!ecutrho
read(1111,*)nzval
read(1111,*)natomwfc
imod1 = 0
do imod = 1 , natom
read(1111,*)ncore(imod),n1atomorb(imod),atomblo(imod,1:n1atomorb(imod))
ao1(imod) = imod1 + 1
imod1 = imod1 + n1atomorb(imod)
ao2(imod) = imod1
end do
natomorb = sum(n1atomorb(:))
nband2 = nband - sum(ncore(:))
close(1111)

allocate(wfcname(natomwfc))
open(unit = 3333 , file = "QE-SYM")
do imod = 1 , 15+natom
read(3333,*)
end do
do imod = 1 , natomwfc
read(3333,"(24X,2I8,34X,A)")imod1,imod2,wfcname(imod)
if ((imod1==1).and.(imod2==1)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"z"
if ((imod1==1).and.(imod2==2)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"x"
if ((imod1==1).and.(imod2==3)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"y"
if ((imod1==2).and.(imod2==1)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"z2"
if ((imod1==2).and.(imod2==2)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"zx"
if ((imod1==2).and.(imod2==3)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"zy"
if ((imod1==2).and.(imod2==4)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"x2-y2"
if ((imod1==2).and.(imod2==5)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"xy"
if ((imod1==3).and.(imod2==1)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"z3"
if ((imod1==3).and.(imod2==2)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"xz2"
if ((imod1==3).and.(imod2==3)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"yz2"
if ((imod1==3).and.(imod2==4)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"zx2-zy2"
if ((imod1==3).and.(imod2==5)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"xyz"
if ((imod1==3).and.(imod2==6)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"x3-3xy2"
if ((imod1==3).and.(imod2==7)) wfcname(imod) = trim(adjustl(wfcname(imod)))//"3yx2-y3"
end do
close(3333)

return
end subroutine readstrc

subroutine printBA(iele,ele_BA)
implicit none

integer,intent(in)::iele
real(8),intent(out)::ele_BA(3)
real(8)::BA(83,3) = 0.0d0

BA(1,1:3)= (/2.230401d0,0.710854d0,1.037758d0 /)
BA(2,1:3)= (/0.000688d0,0.998879d0,0.0d0 /)
BA(3,1:3)= (/0.548759d0,0.508151d0,0.762702d0 /)
BA(4,1:3)= (/0.913551d0,1.051729d0,-0.323574d0 /)
BA(5,1:3)= (/1.610055d0,0.887372d0,-0.214138d0 /)
BA(6,1:3)= (/1.979884d0,0.731661d0,-0.087358d0 /)
BA(7,1:3)= (/2.117931d0,0.654581d0,0.066598d0 /)
BA(8,1:3)= (/2.005908d0,0.632717d0,-0.019868d0 /)
BA(9,1:3)= (/2.079098d0,0.613221d0,0.075798d0 /)
BA(10,1:3)= (/0.000688d0,0.998581d0,0.0d0 /)
BA(11,1:3)= (/0.066278d0,0.435149d0,0.723516d0 /)
BA(12,1:3)= (/0.663073d0,1.067926d0,-0.068866d0 /)
BA(13,1:3)= (/0.939347d0,1.35516d0,-0.1654d0 /)
BA(14,1:3)= (/1.348532d0,1.07472d0,0.1938d0 /)
BA(15,1:3)= (/1.354346d0,0.818493d0,0.112357d0 /)
BA(16,1:3)= (/1.419462d0,0.853096d0,0.021046d0 /)
BA(17,1:3)= (/1.428161d0,0.711502d0,0.220172d0 /)
BA(18,1:3)= (/0.076958d0,0.506604d0,-16.235426d0 /)
BA(19,1:3)= (/0.138078d0,0.660571d0,0.503872d0 /)
BA(20,1:3)= (/0.177276d0,0.66591d0,-0.004256d0 /)
BA(21,1:3)= (/0.232354d0,0.791426d0,-0.138337d0 /)
BA(22,1:3)= (/0.273175d0,0.699503d0,0.0343d0 /)
BA(23,1:3)= (/0.224019d0,0.590297d0,-0.021492d0 /)
BA(24,1:3)= (/0.419231d0,0.701546d0,-0.020378d0 /)
BA(25,1:3)= (/0.46209d0,0.850644d0,-0.074392d0 /)
BA(26,1:3)= (/0.858989d0,1.010711d0,0.018991d0 /)
BA(27,1:3)= (/1.11325d0,1.37205d0,0.13485d0 /)
BA(28,1:3)= (/1.239178d0,1.313286d0,0.186566d0 /)
BA(29,1:3)= (/0.876527d0,0.922766d0,0.099913d0 /)
BA(30,1:3)= (/1.07748d0,0.99703d0,-0.168137d0 /)
BA(31,1:3)= (/1.184414d0,0.875827d0,-0.082691d0 /)
BA(32,1:3)= (/1.309745d0,0.883288d0,-0.000658d0 /)
BA(33,1:3)= (/1.240723d0,0.806855d0,-0.000022d0 /)
BA(34,1:3)= (/1.277801d0,0.818368d0,0.074381d0 /)
BA(35,1:3)= (/1.201261d0,0.72469d0,0.21385d0 /)
BA(36,1:3)= (/0.993218d0,0.495838d0,-0.036043d0 /)
BA(37,1:3)= (/0.104899d0,0.717221d0,0.340567d0 /)
BA(38,1:3)= (/0.101533d0,0.563567d0,-0.167257d0 /)
BA(39,1:3)= (/0.333022d0,0.723442d0,0.12921d0 /)
BA(40,1:3)= (/0.551329d0,0.890429d0,-0.031986d0 /)
BA(41,1:3)= (/0.588003d0,0.78611d0,-0.055776d0 /)
BA(42,1:3)= (/0.455672d0,0.681753d0,0.003184d0 /)
BA(43,1:3)= (/0.946018d0,0.857161d0,0.1174d0 /)
BA(44,1:3)= (/0.615853d0,0.921507d0,-0.089376d0 /)
BA(45,1:3)= (/0.711255d0,1.210391d0,0.020634d0 /)
BA(46,1:3)= (/0.623767d0,1.262783d0,-0.123709d0 /)
BA(47,1:3)= (/0.432065d0,0.880272d0,0.146297d0 /)
BA(48,1:3)= (/0.422062d0,0.763923d0,0.262192d0 /)
BA(49,1:3)= (/1.083705d0,0.968231d0,0.047742d0 /)
BA(50,1:3)= (/1.074788d0,0.986765d0,-0.104747d0 /)
BA(51,1:3)= (/1.031128d0,0.915573d0,-0.094754d0 /)
BA(52,1:3)= (/1.079628d0,0.865568d0,-0.01596d0 /)
BA(53,1:3)= (/1.028959d0,0.849755d0,0.040389d0 /)
BA(54,1:3)= (/0.835082d0,0.677056d0,-0.063009d0 /)
BA(55,1:3)= (/0.009771d0,0.545049d0,-0.359904d0 /)
BA(56,1:3)= (/0.030674d0,0.545267d0,0.36093d0 /)
BA(57,1:3)= (/0.213815d0,0.652501d0,0.028686d0 /)
BA(58,1:3)= (/0.303554d0,0.859899d0,-0.002985d0 /)
BA(59,1:3)= (/0.247857d0,0.690714d0,0.029765d0 /)
BA(60,1:3)= (/0.244567d0,0.666578d0,0.084727d0 /)
BA(61,1:3)= (/0.216926d0,0.649047d0,-0.802222d0 /)
BA(62,1:3)= (/0.264709d0,0.684819d0,0.07653d0 /)
BA(63,1:3)= (/0.222405d0,0.733192d0,-0.071507d0 /)
BA(64,1:3)= (/0.230471d0,0.647491d0,0.03981d0 /)
BA(65,1:3)= (/0.311715d0,0.753855d0,0.010641d0 /)
BA(66,1:3)= (/0.316612d0,0.741932d0,0.038449d0 /)
BA(67,1:3)= (/0.306457d0,0.734633d0,0.023961d0 /)
BA(68,1:3)= (/0.351721d0,0.761748d0,0.079811d0 /)
BA(69,1:3)= (/0.337211d0,0.750414d0,0.134689d0 /)
BA(70,1:3)= (/0.34144d0,0.885992d0,0.122768d0 /)
BA(71,1:3)= (/0.370256d0,0.789842d0,0.08591d0 /)
BA(72,1:3)= (/0.416524d0,0.865407d0,0.028593d0 /)
BA(73,1:3)= (/0.420901d0,0.737166d0,0.133595d0 /)
BA(74,1:3)= (/0.622827d0,0.755176d0,-0.029345d0 /)
BA(75,1:3)= (/0.573844d0,0.738094d0,-0.096737d0 /)
BA(76,1:3)= (/0.66502d0,0.802589d0,-0.163289d0 /)
BA(77,1:3)= (/0.763681d0,0.811899d0,-0.018449d0 /)
BA(78,1:3)= (/0.826073d0,0.861441d0,0.016719d0 /)
BA(79,1:3)= (/0.626829d0,0.65256d0,0.074643d0 /)
BA(80,1:3)= (/0.621566d0,0.601029d0,-0.038839d0 /)
BA(81,1:3)= (/0.962144d0,0.784526d0,-0.020879d0 /)
BA(82,1:3)= (/0.912265d0,0.786944d0,-0.067801d0 /)
BA(83,1:3)= (/0.997125d0,0.810552d0,0.058815d0 /)

ele_BA(1:3) = BA(iele,1:3)

return
end subroutine printBA

subroutine printinfo(id)
use para
implicit none

integer,intent(in)::id

if (id == 0) then
write(*,"(A)")" Basic information:"
write(*,"(A, I5)  ")"  ntype     = ",ntype
write(*,"(A, I5)  ")"  natom     = ",natom
write(*,"(A, I5)  ")"  natomwfc  = ",natomwfc
write(*,"(A, I5)  ")"  natomorb  = ",natomorb
write(*,"(A, I5)  ")"  nkpoint   = ",nkpoint
write(*,"(A, I5)  ")"  nband     = ",nband
write(*,"(A,3I5)  ")"  k-mesh    = ",nk1,nk2,nk3
write(*,"(A,3I5)  ")"  BVK-size  = ",BVK_size(1:3)
write(*,"(A,f10.5)")"  Ef(eV)    = ",Ef
write(*,*)
write(*,*)
end if
return
end subroutine printinfo


subroutine get_xml_value(line,name,val)
implicit none
character(len=*),intent(in) :: line,name
character(len=*),intent(out) :: val
integer :: i,j

i=index(line,trim(name)//'="')+len_trim(name)+2
j=index(line(i:),'"')+i-2
val=line(i:j)
end subroutine
