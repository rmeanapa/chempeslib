!> @brief Evaluate compact multivariate polynomial representations used by PES kernels.
module chempeslib_polynomials
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_shifted_polynomial

    contains

    !> @brief Evaluate a polynomial about a reference geometry with an optional cosine coordinate.
    pure function evaluate_shifted_polynomial( coordinates, reference, exponents, coefficients, &
            & cosine_coordinate ) result( value )
        real(wp), intent(in)          :: coordinates(:), reference(:), coefficients(:)
        integer, intent(in)           :: exponents(:,:)
        integer, intent(in), optional :: cosine_coordinate
        real(wp)                      :: value, term
        integer                       :: coordinate, exponent, polynomial_term
        value = 0.0_wp
        do polynomial_term=1, size(coefficients)
            term = coefficients(polynomial_term)
            do coordinate=1, size(coordinates)
                exponent = exponents(coordinate,polynomial_term)
                if( exponent == 0 ) cycle
                if( present(cosine_coordinate) )then
                    if( coordinate == cosine_coordinate )then
                        term = term*cos(real(exponent, wp)*(coordinates(coordinate)-reference(coordinate)))
                    else
                        term = term*(coordinates(coordinate)-reference(coordinate))**exponent
                    endif
                else
                    term = term*(coordinates(coordinate)-reference(coordinate))**exponent
                endif
            enddo
            value = value+term
        enddo
    end function evaluate_shifted_polynomial
end module chempeslib_polynomials
