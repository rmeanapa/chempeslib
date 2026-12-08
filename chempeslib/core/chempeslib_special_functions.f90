!> @brief Provide reusable mathematical special functions used by PES angular expansions.
module chempeslib_special_functions
    use chempeslib_constants, only: PI
    use chempeslib_kinds,     only: wp
    implicit none
    private
    public :: associated_legendre_polynomial
    public :: spherical_harmonic
    public :: wigner_three_j

    contains

    !> @brief Evaluate an associated Legendre polynomial including the Condon--Shortley phase.
    pure function associated_legendre_polynomial( degree, order, argument ) result(value)
        integer, intent(in)  :: degree, order
        real(wp), intent(in) :: argument
        real(wp)             :: value
        real(wp)             :: factor, previous, previous_previous, root
        integer              :: current_degree, index
        value = 0.0_wp
        if( order < 0 .or. order > degree .or. abs(argument) > 1.0_wp ) return
        previous_previous = 1.0_wp
        if( order > 0 )then
            root   = sqrt(max(0.0_wp, (1.0_wp-argument)*(1.0_wp+argument)))
            factor = 1.0_wp
            do index=1, order
                previous_previous = -previous_previous*factor*root
                factor            = factor+2.0_wp
            enddo
        endif
        if( degree == order )then
            value = previous_previous
            return
        endif
        previous = argument*real(2*order+1, wp)*previous_previous
        if( degree == order+1 )then
            value = previous
            return
        endif
        do current_degree=order+2, degree
            value = (argument*real(2*current_degree-1, wp)*previous - real(current_degree+order-1, wp)* &
                & previous_previous)/real(current_degree-order, wp)
            previous_previous = previous
            previous          = value
        enddo
    end function associated_legendre_polynomial

    !> @brief Return a small nonnegative integer factorial in working precision.
    pure function factorial_value( number ) result( value )
        integer, intent(in) :: number
        real(wp)            :: value
        integer             :: factor
        value = 1.0_wp
        do factor=2, number
            value = value*real(factor, wp)
        enddo
    end function factorial_value

    !> @brief Evaluate a Wigner three-j symbol for integer angular momenta.
    pure function wigner_three_j( j1, j2, j3, m1, m2, m3 ) result( value )
        integer, intent(in) :: j1, j2, j3, m1, m2, m3
        real(wp)            :: value, prefactor, summation
        integer             :: lower, phase, upper, z
        value = 0.0_wp
        if( min(j1, j2, j3) < 0 .or. m1+m2+m3 /= 0 ) return
        if( abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m3) > j3 ) return
        if( j3 > j1+j2 .or. j3 < abs(j1-j2) ) return
        lower = max(0, j2-j3-m1, j1-j3+m2)
        upper = min(j1+j2-j3, j1-m1, j2+m2)
        if( lower > upper ) return
        prefactor = sqrt(factorial_value(j1+j2-j3)*factorial_value(j1-j2+j3)* factorial_value(-j1+j2+j3)/ &
            & factorial_value(j1+j2+j3+1)* factorial_value(j1+m1)*factorial_value(j1-m1)*factorial_value(j2+m2)* &
            & factorial_value(j2-m2)*factorial_value(j3+m3)*factorial_value(j3-m3))
        phase = 1
        if( modulo(j1-j2-m3, 2) /= 0 ) phase=-1
        summation = 0.0_wp
        do z=lower, upper
            summation = summation+real((-1)**z, wp)/(factorial_value(z)*factorial_value(j1+j2-j3-z)* &
                & factorial_value(j1-m1-z)*factorial_value(j2+m2-z)*factorial_value(j3-j2+m1+z)* factorial_value(j3- &
                & j1-m2+z))
        enddo
        value = real(phase, wp)*prefactor*summation
    end function wigner_three_j

    !> @brief Evaluate a normalized complex spherical harmonic with the Condon--Shortley phase.
    pure function spherical_harmonic( degree, order, theta, phi ) result( value )
        integer, intent(in)  :: degree, order
        real(wp), intent(in) :: theta, phi
        complex(wp)          :: value, phase_factor
        real(wp)             :: normalization
        integer              :: magnitude
        magnitude = abs(order)
        if( magnitude > degree )then
            value = cmplx(0.0_wp, 0.0_wp, wp)
            return
        endif
        normalization = sqrt(real(2*degree+1, wp)/(4.0_wp*PI)* factorial_value(degree-magnitude)/ &
            & factorial_value(degree+magnitude))
        phase_factor = exp(cmplx(0.0_wp, real(magnitude, wp)*phi, wp))
        value        = normalization*associated_legendre_polynomial(degree, magnitude, cos(theta))*phase_factor
        if( order < 0 )then
            value = conjg(value)
            if( modulo(magnitude, 2) /= 0 ) value=-value
        endif
    end function spherical_harmonic
end module chempeslib_special_functions
