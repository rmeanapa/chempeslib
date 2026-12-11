! Coordinate map for the TROVE ground-state XY3 umbrella inversion fits.
module chempeslib_xy3_morbid
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: inversion_energy

    contains

    !> @brief Evaluate the pyramidal MORBID expansion and optional raw-distance CoYuTe correction.
    subroutine inversion_energy( x, re, alpha, beta, coeff, value, status, correction, weight, umbrella_eighth )
        use chempeslib_constants,        only: PI
        use chempeslib_geometry,         only: bond_angle, cartesian_distance
        use chempeslib_xy3_morbid_basis, only: umbrella_polynomial
        use chempeslib_status,           only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,            only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: x(:,:), re, alpha, beta, coeff(:)
        real(wp), intent(out) :: value
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), intent(in), optional :: correction(:), weight, umbrella_eighth
        real(wp)                       :: r(3), angles(3), stretch(3), bend1, bend2, sinrho, umbrella
        integer                        :: i, j, k
        value = 0.0_wp
        do i = 1, 3
            r(i) = cartesian_distance(x(1,:), x(i+1,:))
        enddo
        if( minval(r) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'The XY3 potential requires three nonzero central bonds')
            return
        endif
        do i = 1, 3
            j         = mod(i, 3)+2; k = mod(i+1, 3)+2
            angles(i) = bond_angle(x(j,:), x(1,:), x(k,:))
        enddo
        sinrho   = min(1.0_wp, 2.0_wp*sin(sum(angles)/6.0_wp)/sqrt(3.0_wp))
        umbrella = 2.0_wp*sin(alpha*PI/360.0_wp)/sqrt(3.0_wp)-sinrho
        stretch  = 1.0_wp-exp(-beta*(r-re))
        bend1    = (2.0_wp*angles(1)-angles(2)-angles(3))/sqrt(6.0_wp)
        bend2    = (angles(2)-angles(3))/sqrt(2.0_wp)
        value    = umbrella_polynomial(stretch(1), stretch(2), stretch(3), bend1, bend2, umbrella, coeff)
        if( present(umbrella_eighth) ) value = value+umbrella_eighth*umbrella**8
        if( present(correction) .and. present(weight) )then
            value = value+weight*umbrella_polynomial(r(1), r(2), r(3), bend1, bend2, -sinrho, correction)
        endif
        value = value/electronvolt_to_inverse_centimeter
    end subroutine inversion_energy
end module chempeslib_xy3_morbid
