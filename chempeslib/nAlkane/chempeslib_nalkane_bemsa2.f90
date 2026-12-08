! Generated from released model source in szquchen/alkane_PES.
!> @brief Evaluate two-body invariant terms for the transferable n-alkane surface.
module chempeslib_nalkane_bemsa2
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: pot2b

    contains

    !> @brief Evaluate the released n-alkane two-body procedure evp2.
    subroutine evp2( r, lambda, p )
        real(wp), intent(out) :: p(:)
        real(wp), intent(in)  :: r, lambda
        integer               :: i, np
        np   = size(p) ! max. power
        p(1) = exp(-r / lambda)
        do i=2, np
            p(i) = p(i-1)*p(1)
        enddo
    end subroutine evp2

    !> @brief Evaluate the released n-alkane two-body procedure pot2b.
    function pot2b( r, lambda, coef )
        real(wp), intent(in) :: coef(:)
        real(wp), intent(in) :: r, lambda
        real(wp)             :: pot2b
        real(wp)             :: p(size(coef))
        call evp2(r, lambda, p)
        pot2b = dot_product(coef, p)
    end function pot2b
end module chempeslib_nalkane_bemsa2
