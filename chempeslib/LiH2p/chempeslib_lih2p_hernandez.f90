! Shared radial basis and Cartesian adapter for the six Hernández et al. LiH2+ states.
module chempeslib_lih2p_hernandez
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_state

    contains

    !> @brief Evaluate one LiH2+ adiabat from its pair curves and H-exchange-symmetric three-body terms.
    subroutine evaluate_state( x, igrad, p, g, d, status, lih, hh, pair_decay, tri, decay, a, b, h, multiplicity )
        use chempeslib_geometry,             only: ordered_pair_distances, ordered_pair_distance_jacobian
        use chempeslib_internal_coordinates, only: finalize_legacy_triatomic_surface
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use chempeslib_units,                only: bohr_to_angstrom
        use, intrinsic :: ieee_arithmetic,   only: ieee_is_finite, ieee_value, ieee_quiet_nan
        real(wp), intent(in)  :: x(3,3), lih(:), hh(:), pair_decay(2,2), tri(:), decay(3)
        integer, intent(in)   :: igrad, a(:), b(:), h(:), multiplicity(:)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter :: first(3) = [3, 3, 1], second(3) = [1, 2, 2]
        type(chempeslib_status_t) :: result
        real(wp) :: r(3), jac(3,9), pair(3), dr(3), three_body, gradient(3)
        call ordered_pair_distances(x, first, second, r)
        if( .not.all(ieee_is_finite(r)) .or. minval(r) <= tiny(1.0_wp) )then
            call result%set(status_invalid_input, 'LiH2+ requires three distinct finite atomic positions')
        elseif( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'LiH2+ supplies energy and first derivatives')
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = 0.0_wp
        else
            call ordered_pair_distance_jacobian(x, first, second, r, jac)
            r = r/bohr_to_angstrom
            call pair_curve(r(1), lih, pair_decay(:,1), pair(1), dr(1))
            call pair_curve(r(2), lih, pair_decay(:,1), pair(2), dr(2))
            call pair_curve(r(3), hh, pair_decay(:,2), pair(3), dr(3))
            call three_body_polynomial(r, decay, tri, a, b, h, multiplicity, three_body, gradient)
            call finalize_legacy_triatomic_surface(igrad, sum(pair)+three_body, dr+gradient, jac, p, g, d)
        endif
        if( present(status) ) status = result
    end subroutine evaluate_state

    !> @brief Evaluate a screened repulsive pair term and the polynomial in r exp(-beta r), in atomic units.
    pure subroutine pair_curve( r, coeff, decay, value, slope )
        real(wp), intent(in)  :: r, coeff(:), decay(2)
        real(wp), intent(out) :: value, slope
        real(wp)              :: damping, rho, power, repulsion
        integer               :: i
        damping   = exp(-decay(1)*r); rho = r*damping
        repulsion = coeff(1)*(exp(-decay(2)*r)/r)
        value     = repulsion; slope = 0.0_wp; power = 1.0_wp
        do i = 2, size(coeff)
            slope = slope+(i-1)*coeff(i)*power
            power = power*rho
            value = value+coeff(i)*power
        enddo
        slope = slope*(1.0_wp-decay(1)*r)*damping-repulsion*(decay(2)+1.0_wp/r)
    end subroutine pair_curve

    !> @brief Contract the fitted terms in the two Li-H distances and the H-H distance and differentiate each term.
    pure subroutine three_body_polynomial( r, decay, coeff, a, b, h, multiplicity, value, slope )
        real(wp), intent(in)  :: r(3), decay(3), coeff(:)
        integer, intent(in)   :: a(:), b(:), h(:), multiplicity(:)
        real(wp), intent(out) :: value, slope(3)
        real(wp)              :: power(0:max(maxval(a), maxval(b), maxval(h)),3)
        real(wp)              :: derivative(0:ubound(power, 1),3), rho(3), damping(3), product_ab, da, db
        integer               :: i, j, k
        damping    = exp(-decay*r); rho = r*damping
        power(0,:) = 1.0_wp; derivative(0,:) = 0.0_wp
        do k = 1, ubound(power, 1)
            derivative(k,:) = k*power(k-1,:)
            power(k,:)      = power(k-1,:)*rho
        enddo
        value = 0.0_wp; slope = 0.0_wp
        do k = 1, size(coeff)
            i          = a(k); j = b(k)
            product_ab = power(i,1)*power(j,2)
            da         = derivative(i,1)*power(j,2); db = power(i,1)*derivative(j,2)
            if( multiplicity(k) == 2 )then
                product_ab = product_ab+power(j,1)*power(i,2)
                da         = da+derivative(j,1)*power(i,2); db = db+power(j,1)*derivative(i,2)
            endif
            value = value+coeff(k)*(product_ab*power(h(k),3))
            slope = slope+coeff(k)*[da*power(h(k),3), db*power(h(k),3), product_ab*derivative(h(k),3)]
        enddo
        slope = slope*((1.0_wp-decay*r)*damping)
    end subroutine three_body_polynomial
end module chempeslib_lih2p_hernandez
