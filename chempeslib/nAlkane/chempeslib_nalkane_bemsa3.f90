! Generated from released model source in szquchen/alkane_PES.
module chempeslib_nalkane_bemsa3
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: emsav3

    contains

    !> @brief Evaluate the released n-alkane invariant-basis procedure emsav3.
    function emsav3( x, c ) result(v)
        real(wp), intent(in) :: x(1:3), c(1:32)
        real(wp)             :: p(1:32)
        real(wp)             :: v
        call bemsav3(x, p)
        v = dot_product(p, c)
    end function emsav3

    !> @brief Evaluate the released n-alkane invariant-basis procedure bemsav3.
    subroutine bemsav3( x, p )
        real(wp), intent(in)  :: x(1:3)
        real(wp), intent(out) :: p(1:32)
        real(wp)              :: m(1:7), q(1:6)
        call evmono3(x, m)
        call evpoly3(m, q, p)
    end subroutine bemsav3

    !> @brief Evaluate the released n-alkane invariant-basis procedure evmono3.
    subroutine evmono3( x, m )
        real(wp), intent(in)  :: x(1:3)
        real(wp), intent(out) :: m(1:7)
        m(1) = x(3)
        m(2) = x(2)
        m(3) = x(1)
        m(4) = m(1)*m(2)
        m(5) = m(1)*m(3)
        m(6) = m(2)*m(3)
        m(7) = m(1)*m(6)
    end subroutine evmono3

    !> @brief Evaluate the released n-alkane invariant-basis procedure evpoly3.
    subroutine evpoly3( m, q, p )
        real(wp), intent(in)  :: m(1:7)
        real(wp), intent(out) :: p(1:32), q(1:6)
        q(1)  = m(1) + m(2) + m(3)
        p(1)  = m(4) + m(5) + m(6)
        q(2)  = q(1)*q(1) - p(1) - p(1)
        p(2)  = m(7)
        p(3)  = q(1)*p(1) - p(2) - p(2) - p(2)
        q(3)  = q(1)*q(2) - p(3)
        p(4)  = p(2)*q(1)
        p(5)  = p(1)*p(1) - p(4) - p(4)
        p(6)  = p(1)*q(2) - p(4)
        q(4)  = q(1)*q(3) - p(6)
        p(7)  = p(2)*p(1)
        p(8)  = p(2)*q(2)
        p(9)  = q(1)*p(5) - p(7)
        p(10) = p(1)*q(3) - p(8)
        q(5)  = q(1)*q(4) - p(10)
        p(11) = p(2)*p(2)
        p(12) = p(2)*p(3)
        p(13) = p(2)*q(3)
        p(14) = p(1)*p(5) - p(12)
        p(15) = q(1)*p(9) - p(12) - p(14) - p(14)
        p(16) = p(1)*q(4) - p(13)
        q(6)  = q(1)*q(5) - p(16)
        p(17) = p(2)*p(4)
        p(18) = p(2)*p(5)
        p(19) = p(2)*p(6)
        p(20) = p(2)*q(4)
        p(21) = q(1)*p(14) - p(18)
        p(22) = q(3)*p(5) - p(17)
        p(23) = p(1)*q(5) - p(20)
        p(24) = p(2)*p(7)
        p(25) = p(2)*p(8)
        p(26) = p(2)*p(9)
        p(27) = p(2)*p(10)
        p(28) = p(2)*q(5)
        p(29) = p(1)*p(14) - p(26)
        p(30) = q(2)*p(14) - p(24)
        p(31) = p(5)*q(4) - p(25)
        p(32) = p(1)*q(6) - p(28)
    end subroutine evpoly3
end module chempeslib_nalkane_bemsa3
