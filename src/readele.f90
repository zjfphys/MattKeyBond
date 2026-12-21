!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine findele(ele,mass,zval)
implicit none

character(len=5),intent(in)::ele
character(len=200)::ppfile
real(8),intent(out)::mass
real(8),intent(out)::zval
real(8)::ecutwfc,ecutrho
integer::atomorb


integer::ielement

mass = 0.0d0
zval = 0.0d0
atomorb = 0

if (adjustl(trim(ele)) == "H") then
mass = 1.008d0 
zval = 1.0d0
ppfile = "H.pbe-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 221.0d0
atomorb = 1
else if (adjustl(trim(ele)) == "He") then
mass = 4.003d0
zval = 2.0d0
ppfile = "He.pbe-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 203.0d0
atomorb = 1
else if (adjustl(trim(ele)) == "Li") then ! zjf
mass = 6.941d0
zval = 3.0d0
ppfile = "Li.pbe-sl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 325.0d0
atomorb = 5
else if (adjustl(trim(ele)) == "Be") then ! zjf!
mass = 9.012d0
zval = 2.0d0
ppfile = "Be.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 33.0d0
ecutrho = 132.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "B") then
mass = 10.81d0
zval = 3.0d0
ppfile = "B.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 325.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "C") then
mass = 12.01d0
zval = 4.0d0
ppfile = "C.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 40.0d0
ecutrho = 326.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "N") then
mass = 14.01d0
zval = 5.0d0
ppfile = "N.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 320.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "O") then ! zjf
mass = 16.00d0
zval = 6.0d0
ppfile = "O.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 316.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "F") then
mass = 19.00d0
zval = 7.0d0
ppfile = "F.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 316.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Ne") then
mass = 20.18d0
zval = 8.0d0
ppfile = "Ne.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 264.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Na") then !zjf
mass = 22.99d0
zval = 9.0d0
ppfile = "Na.pbe-spnl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 66.0d0
ecutrho = 323.0d0
atomorb = 5
else if (adjustl(trim(ele)) == "Mg") then !zjf!
mass = 24.31d0
zval = 10.0d0
ppfile = "Mg.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 97.0d0
ecutrho = 398.0d0
atomorb = 8
else if (adjustl(trim(ele)) == "Al") then !zjf
mass = 26.98d0
zval = 3.0d0
ppfile = "Al.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 29.0d0
ecutrho = 121.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Si") then !zjf
mass = 28.09d0
zval = 4.0d0
ppfile = "Si.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 175.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "P") then !zjf
mass = 30.97d0
zval = 5.0d0
ppfile = "P.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 138.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "S") then !zjf
mass = 32.06d0
zval = 6.0d0
ppfile = "S.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 157.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Cl") then !zjf
mass = 35.45d0
zval = 7.0d0
ppfile = "Cl.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 181.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Ar") then !zjf
mass = 39.95d0
zval = 8.0d0
ppfile = "Ar.pbe-nl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 189.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "K") then 
mass = 39.10d0
zval = 9.0d0
ppfile = "K.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 277.0d0
atomorb = 8
else if (adjustl(trim(ele)) == "Ca") then  
mass = 40.08d0
zval = 10.0d0
ppfile = "Ca.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 274.0d0
atomorb = 8
else if (adjustl(trim(ele)) == "Sc") then
mass = 44.96d0
zval = 11.0d0
ppfile = "Sc.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 402.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Ti") then
mass = 47.87d0
zval = 12.0d0
ppfile = "Ti.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 52.0d0
ecutrho = 575.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "V") then ! zjf
mass = 50.94d0
zval = 13.0d0
ppfile = "V.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 641.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Cr") then
mass = 52.00d0
zval = 14.0d0
ppfile = "Cr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 48.0d0
ecutrho = 457.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Mn") then
mass = 54.94d0
zval = 15.0d0
ppfile = "Mn.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 702.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Fe") then ! zjf!
mass = 55.85d0
zval = 8.0d0
ppfile = "Fe.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 237.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Co") then ! zjf!
mass = 58.93d0
zval = 9.0d0
ppfile = "Co.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 238.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Ni") then ! zjf!
mass = 58.69d0
zval = 10.0d0
ppfile = "Ni.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 236.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Cu") then ! zjf!
mass = 63.55d0
zval = 11.0d0
ppfile = "Cu.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 236.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Zn") then ! zjf!
mass = 65.41d0
zval = 12.0d0
ppfile = "Zn.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 44.0d0
ecutrho = 276.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Ga") then ! zjf
mass = 69.72d0
zval = 13.0d0
ppfile = "Ga.pbe-dnl-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 240.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Ge") then ! zjf!
mass = 72.64d0
zval = 4.0d0
ppfile = "Ge.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 20.0d0
ecutrho = 116.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "As") then ! zjf!
mass = 74.92d0
zval = 5.0d0
ppfile = "As.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 20.0d0
ecutrho = 103.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Se") then ! zjf!
mass = 78.96d0
zval = 6.0d0
ppfile = "Se.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 22.0d0
ecutrho = 117.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Br") then ! zjf!
mass = 78.96d0
zval = 7.0d0
ppfile = "Br.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 196.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Kr") then
mass = 83.80d0
zval = 18.0d0
ppfile = "Kr.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 252.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Rb") then
mass = 85.47d0
zval = 9.0d0
ppfile = "Rb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 259.0d0
atomorb = 8
else if (adjustl(trim(ele)) == "Sr") then
mass = 87.62d0
zval = 10.0d0
ppfile = "Sr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 262.0d0
atomorb = 8
else if (adjustl(trim(ele)) == "Y") then
mass = 88.91d0
zval = 11.0d0
ppfile = "Y.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 257.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Zr") then
mass = 91.22d0
zval = 12.0d0
ppfile = "Zr.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 267.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Nb") then
mass = 92.91d0
zval = 13.0d0
ppfile = "Nb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 47.0d0
ecutrho = 266.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Mo") then
mass = 95.94d0
zval = 14.0d0
ppfile = "Mo.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 49.0d0
ecutrho = 306.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Tc") then
mass = 98.00d0
zval = 15.0d0
ppfile = "Tc.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 424.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Ru") then
mass = 101.10d0
zval = 16.0d0
ppfile = "Ru.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 52.0d0
ecutrho = 353.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Rh") then
mass = 102.90d0
zval = 17.0d0
ppfile = "Rh.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 53.0d0
ecutrho = 361.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Pd") then
mass = 106.40d0
zval = 18.0d0
ppfile = "Pd.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 56.0d0
ecutrho = 539.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Ag") then
mass = 107.90d0
zval = 19.0d0
ppfile = "Ag.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 63.0d0
ecutrho = 408.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Cd") then
mass = 112.40d0
zval = 20.0d0
ppfile = "Cd.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 65.0d0
ecutrho = 532.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "In") then
mass = 114.8d0
zval = 13.0d0
ppfile = "In.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 212.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Sn") then 
mass = 118.7d0
zval = 14.0d0
ppfile = "Sn.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 47.0d0
ecutrho = 250.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Sb") then ! zjf!
mass = 121.8d0
zval = 5.0d0
ppfile = "Sb.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 27.0d0
ecutrho = 136.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Te") then ! zjf!
mass = 127.6d0
zval = 6.0d0
ppfile = "Te.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 32.0d0
ecutrho = 151.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "I") then ! zjf!
mass = 126.9d0
zval = 7.0d0
ppfile = "I.pbe-n-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 154.0d0
atomorb = 4
else if (adjustl(trim(ele)) == "Xe") then
mass = 131.3d0
zval = 18.0d0
ppfile = "Xe.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 212.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Cs") then ! zjf!
mass = 132.9d0
zval = 9.0d0
ppfile = "Cs.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 258.0d0
atomorb = 5
else if (adjustl(trim(ele)) == "Ba") then
mass = 137.3d0
zval = 10.0d0
ppfile = "Ba.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 176.0d0
atomorb = 5
else if (adjustl(trim(ele)) == "La") then ! zjf!
mass = 138.9d0
zval = 11.0d0
ppfile = "La.pbe-spfn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 75.0d0
ecutrho = 537.0d0
atomorb = 20
else if (adjustl(trim(ele)) == "Ce") then
mass = 140.1d0
zval = 11.0d0
ppfile = "Ce.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 179.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Pr") then 
mass = 140.9d0
zval = 11.0d0
ppfile = "Pr.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 41.0d0
ecutrho = 309.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Nd") then
mass = 144.2d0
zval = 11.0d0
ppfile = "Nd.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 202.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Pm") then
mass = 145.0d0
zval = 11.0d0
ppfile = "Pm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 198.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Sm") then
mass = 150.4d0
zval = 11.0d0
ppfile = "Sm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 195.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Eu") then ! zjf!
mass = 152.0d0
zval = 10.0d0
ppfile = "Eu.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 34.0d0
ecutrho = 258.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Gd") then
mass = 157.3d0
zval = 11.0d0
ppfile = "Gd.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 227.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Tb") then 
mass = 158.9d0
zval = 11.0d0
ppfile = "Tb.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 35.0d0
ecutrho = 229.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Dy") then
mass = 162.5d0
zval = 11.0d0
ppfile = "Dy.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 265.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Ho") then
mass = 164.9d0
zval = 11.0d0
ppfile = "Ho.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 36.0d0
ecutrho = 268.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Er") then
mass = 167.3d0
zval = 11.0d0
ppfile = "Er.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 37.0d0
ecutrho = 265.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Tm") then
mass = 168.9d0
zval = 11.0d0
ppfile = "Tm.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 38.0d0
ecutrho = 316.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Yb") then ! zjf !
mass = 173.0d0
zval = 10.0d0
ppfile = "Yb.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 39.0d0
ecutrho = 283.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Lu") then ! zjf !
mass = 175.0d0
zval = 11.0d0
ppfile = "Lu.pbe-spdn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 42.0d0
ecutrho = 331.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Hf") then ! zjf!
mass = 178.5d0
zval = 12.0d0
ppfile = "Hf.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 264.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Ta") then ! zjf!
mass = 180.9d0
zval = 13.0d0
ppfile = "Ta.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 43.0d0
ecutrho = 264.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "W") then ! zjf!
mass = 183.8d0
zval = 14.0d0
ppfile = "W.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 50.0d0
ecutrho = 475.0d0
atomorb = 13
else if (adjustl(trim(ele)) == "Re") then
mass = 186.2d0
zval = 15.0d0
ppfile = "Re.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 51.0d0
ecutrho = 274.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Os") then
mass = 190.2d0
zval = 16.0d0
ppfile = "Os.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 54.0d0
ecutrho = 268.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Ir") then
mass = 192.2d0
zval = 17.0d0
ppfile = "Ir.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 57.0d0
ecutrho = 317.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Pt") then
mass = 195.1d0
zval = 18.0d0
ppfile = "Pt.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 58.0d0
ecutrho = 322.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Au") then
mass = 197.0d0
zval = 19.0d0
ppfile = "Au.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 56.0d0
ecutrho = 398.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Hg") then
mass = 200.6d0
zval = 20.0d0
ppfile = "Hg.pbe-spn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 75.0d0
ecutrho = 424.0d0
atomorb = 10
else if (adjustl(trim(ele)) == "Tl") then
mass = 204.4d0
zval = 13.0d0
ppfile = "Tl.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 210.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Pb") then
mass = 207.2d0
zval = 14.0d0
ppfile = "Pb.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 46.0d0
ecutrho = 211.0d0
atomorb = 9
else if (adjustl(trim(ele)) == "Bi") then
mass = 209.0d0
zval = 15.0d0
ppfile = "Bi.pbe-dn-rrkjus_psl.1.0.0.UPF"
ecutwfc = 45.0d0
ecutrho = 455.0d0
atomorb = 9



else
write(*,*)"There isn't "//adjustl(trim(ele))//"'s PP file!"
end if


return
end subroutine findele










