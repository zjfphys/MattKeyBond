subroutine MMM_multi_c (N_M,M_D,M_A,M_B,M_C,AT,BT,CT)
implicit none

integer   , intent(in)  :: N_M
complex(8), intent(in)  :: M_A(N_M,N_M)
complex(8), intent(in)  :: M_B(N_M,N_M)
complex(8), intent(in)  :: M_C(N_M,N_M)
complex(8), intent(out) :: M_D(N_M,N_M)
integer   , intent(in)  :: AT,BT,CT

integer::iorb1,iorb2,iorb3,iorb4

complex(8):: M_A2(N_M,N_M)
complex(8):: M_B2(N_M,N_M)
complex(8):: M_C2(N_M,N_M)

M_D = (0.0d0,0.0d0)

M_A2 = M_A
M_B2 = M_B
M_C2 = M_C

if (AT == 1) then
do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
M_A2(iorb1,iorb2) = conjg(M_A(iorb2,iorb1))
end do
end do
end if

if (BT == 1) then
do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
M_B2(iorb1,iorb2) = conjg(M_B(iorb2,iorb1))
end do
end do
end if

if (CT == 1) then
do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
M_C2(iorb1,iorb2) = conjg(M_C(iorb2,iorb1))
end do
end do
end if

do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
do iorb3 = 1 , N_M
do iorb4 = 1 , N_M

M_D(iorb1,iorb2)     = M_D(iorb1,iorb2)     + &
M_A2(iorb1,iorb3) * M_B2(iorb3,iorb4) * M_C2(iorb4,iorb2)

end do
end do
end do
end do

return
end subroutine MMM_multi_c

subroutine MM_multi_c (N_M,M_D,M_A,M_B,AT,BT)
implicit none

integer   , intent(in)  :: N_M
complex(8), intent(in)  :: M_A(N_M,N_M)
complex(8), intent(in)  :: M_B(N_M,N_M)
complex(8), intent(out) :: M_D(N_M,N_M)
integer   , intent(in)  :: AT,BT

integer::iorb1,iorb2,iorb3,iorb4

complex(8):: M_A2(N_M,N_M)
complex(8):: M_B2(N_M,N_M)

M_D = (0.0d0,0.0d0)

M_A2 = M_A
M_B2 = M_B

if (AT == 1) then
do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
M_A2(iorb1,iorb2) = conjg(M_A(iorb2,iorb1))
end do
end do
end if

if (BT == 1) then
do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
M_B2(iorb1,iorb2) = conjg(M_B(iorb2,iorb1))
end do
end do
end if

do iorb1 = 1 , N_M
do iorb2 = 1 , N_M
do iorb3 = 1 , N_M

M_D(iorb1,iorb2)     = M_D(iorb1,iorb2)     + &
M_A2(iorb1,iorb3) * M_B2(iorb3,iorb2)

end do
end do
end do

return
end subroutine MM_multi_c
