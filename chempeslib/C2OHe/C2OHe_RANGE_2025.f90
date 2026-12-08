! System:                        C2OHe
! Functional form:               Legendre angular expansion with natural cubic radial splines
! Common name:                   C2O--He RANGE
! Reference:                     A. Veselinova and C. Bop, Zenodo 15505121 (2025)
! Number of derivatives:         0
! Number of bodies:              2 rigid fragments
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable expansion coefficients are embedded
! Notes:                         The C2O monomer is treated as a rigid linear rotor; theta=0 points toward O.

!> @brief Evaluate the rigid-rotor C2O--He RANGE interaction potential.
module chempeslib_c2ohe_range_2025_pes
    use chempeslib_kinds,                  only: wp
    use chempeslib_c2ohe_range_parameters, only: radial_grid, angular_degrees, radial_coefficients, &
        & radial_second_derivatives
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate an ordinary Legendre polynomial by stable three-term recurrence.
    pure function legendre_polynomial( degree, argument ) result( value )
        integer, intent(in)  :: degree
        real(wp), intent(in) :: argument
        real(wp)             :: value, previous, previous_previous
        integer              :: order
        if( degree == 0 )then
            value = 1.0_wp
        elseif( degree == 1 )then
            value = argument
        else
            previous_previous = 1.0_wp; previous = argument
            do order=2, degree
                value             = ((2.0_wp*order-1.0_wp)*argument*previous-(order-1.0_wp)*previous_previous)/ &
                    & real(order, wp)
                previous_previous = previous; previous = value
            enddo
        endif
    end function legendre_polynomial

    !> @brief Interpolate one released radial Legendre coefficient.
    pure function radial_coefficient( expansion, radius ) result( value )
        integer, intent(in)  :: expansion
        real(wp), intent(in) :: radius
        real(wp)             :: value, argument, interval, lower_weight, upper_weight
        integer              :: lower, upper
        argument = max(radial_grid(1), min(radial_grid(size(radial_grid)), radius))
        lower    = 1; upper = size(radial_grid)
        do while( upper-lower > 1 )
            if( radial_grid((lower+upper)/2) > argument )then
                upper = (lower+upper)/2
            else
                lower = (lower+upper)/2
            endif
        enddo
        interval     = radial_grid(upper)-radial_grid(lower)
        lower_weight = (radial_grid(upper)-argument)/interval
        upper_weight = (argument-radial_grid(lower))/interval
        value = lower_weight*radial_coefficients(lower, expansion) + upper_weight*radial_coefficients(upper, &
            & expansion) + ((lower_weight**3-lower_weight)* radial_second_derivatives(lower, expansion)+ &
            & (upper_weight**3-upper_weight)* radial_second_derivatives(upper, expansion))*interval**2/6.0_wp
    end function radial_coefficient

    !> @brief Evaluate the released two-dimensional Jacobi-coordinate expansion in inverse centimeters.
    pure function interaction_energy( radius_bohr, cosine_angle ) result( energy_inverse_centimeter )
        real(wp), intent(in) :: radius_bohr, cosine_angle
        real(wp)             :: energy_inverse_centimeter
        integer              :: expansion
        energy_inverse_centimeter = 0.0_wp
        do expansion=1, size(angular_degrees)
            energy_inverse_centimeter = energy_inverse_centimeter+radial_coefficient(expansion, radius_bohr)* &
                & legendre_polynomial(angular_degrees(expansion), cosine_angle)
        enddo
    end function interaction_energy

    !> @brief Convert C-C-O-He Cartesian coordinates into the released rigid-rotor Jacobi coordinates.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_atomic_elements, only: atomic_mass_u
        use chempeslib_units,           only: angstrom_to_bohr, electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: center_of_mass(3), molecular_axis(3), radius_vector(3)
        real(wp)              :: carbon_mass, cosine_angle, oxygen_mass, radius_bohr
        carbon_mass    = atomic_mass_u('C'); oxygen_mass = atomic_mass_u('O')
        center_of_mass = (carbon_mass*x(1,:)+carbon_mass*x(2,:)+oxygen_mass*x(3,:))/(2.0_wp*carbon_mass+oxygen_mass)
        molecular_axis = x(3,:)-center_of_mass
        radius_vector  = x(4,:)-center_of_mass
        radius_bohr    = norm2(radius_vector)*angstrom_to_bohr
        cosine_angle   = dot_product(molecular_axis, radius_vector)/(norm2(molecular_axis)*norm2(radius_vector))
        cosine_angle   = max(-1.0_wp, min(1.0_wp, cosine_angle))
        p(1)           = interaction_energy(radius_bohr, cosine_angle)/electronvolt_to_inverse_centimeter
        g              = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_c2ohe_range_2025_pes

!> @brief Expose the C2O--He RANGE interaction surface through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c2ohe_range_2025_pes, only: evaluate
    use chempeslib_kinds,                only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
