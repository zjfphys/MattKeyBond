subroutine calcwf_qe(Enk_fine,Ank_CWF,Snk_CWF,hamiltok_CWF,degauss_CWF,sub_CWF)
use para
implicit none


real(8),intent(in)::Enk_fine(nband2)
complex(8),intent(in)::Ank_CWF(nband2,natomorb)
complex(8),intent(in)::Snk_CWF(natomorb,natomorb)
real(8),intent(in)::degauss_CWF,sub_CWF

complex(8),intent(out)::hamiltok_CWF(natomorb,natomorb)

complex(8)::Dnk_CWF(nband2,natomorb) 
complex(8)::Snk_inv(natomorb,natomorb)
complex(8)::Snk_sqrt(natomorb,natomorb)
complex(8)::Snk_invsqrt(natomorb,natomorb) 
real(8)::Enk_CWF(natomorb),fnk
real(8)::wei_CWF
complex(8)::Bnk_CWF(natomorb,natomorb)
real(8)::dE_max(natomorb)

complex(8)::A_CWF(nband2,natomorb)
complex(8)::A0_CWF(nband2,natomorb)
complex(8)::B_CWF(nband2,natomorb)
complex(8)::B0_CWF(nband2,natomorb)
complex(8)::U_CWF(nband2,nband2),VT_CWF(natomorb,natomorb)
real(8)::lam_CWF(natomorb)

integer::iorb,iorb1,iorb2,iorb3,iorb4,iter


call matrix_inv   (natomorb,Snk_CWF,Snk_inv)

!!!!!!!!!!!!!dual basis!!!!!!!!!!!!!!!!!!!!
Dnk_CWF = (0.0d0,0.0d0)
do iorb  = 1 , nband2
do iorb3 = 1 , natomorb
do iorb2 = 1 , natomorb
Dnk_CWF(iorb,iorb3) = Dnk_CWF(iorb,iorb3) + &
Ank_CWF(iorb,iorb2) * Snk_inv(iorb2,iorb3) 
end do
end do
end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! Dnk_fine is dual(normal) proj,
! Cnk_fine is lowdin proj
! Ank_fine is primitive proj

do iorb = 1 , nband2
fnk = 1.0d0 / ( exp((Enk_fine(iorb)-Ef)/degauss) + 1.0d0 )
do iorb1 = 1 , natomorb
B_CWF(iorb,iorb1) = fnk*Dnk_CWF(iorb,iorb1) + (1.0d0-fnk)*Ank_CWF(iorb,iorb1)
end do
end do


do iter = 1 , 1
    B0_CWF = B_CWF
    do iorb2 = 1 , nband2
    wei_CWF = (2.0d0-2.0d0*sub_CWF)/ &
    (exp((Enk_fine(iorb2)-Ef-degauss_CWF)/degauss_CWF)+1.0d0) + &
    sub_CWF + 1.0d-12
    do iorb = 1 , natomorb
    A_CWF(iorb2,iorb) = B_CWF(iorb2,iorb) * wei_CWF !* nocc_read(iorb)
    end do
    end do

    call CWF_SVD(nband2,natomorb,A_CWF,U_CWF,lam_CWF,VT_CWF)

    B_CWF = (0.0d0,0.0d0)
    do iorb = 1 , nband2
    do iorb1 = 1 , natomorb
    do iorb2 = 1 , natomorb
    B_CWF(iorb,iorb1) = B_CWF(iorb,iorb1) + &
    U_CWF(iorb,iorb2) * VT_CWF(iorb2,iorb1)
    end do
    end do
    end do
end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

hamiltok_CWF = (0.0d0,0.0d0)

    do iorb1 = 1 , natomorb
    do iorb2 = 1 , natomorb
    do iorb = 1 , nband2

        hamiltok_CWF(iorb1,iorb2) = hamiltok_CWF(iorb1,iorb2) + &
        B_CWF (iorb,iorb2) * conjg(B_CWF (iorb,iorb1))  * &
        Enk_fine(iorb)

    end do
    end do
    end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


return

end subroutine calcwf_qe
