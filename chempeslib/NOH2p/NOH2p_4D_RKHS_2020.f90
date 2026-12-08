! System:                        NOH2p
! Functional form:               Coupled spherical harmonics with one-dimensional reciprocal-power RKHS fits
! Common name:                   NO+--H2 4D PES
! Reference:                     C. Orek et al., Zenodo 3928184 (2020)
! Number of derivatives:         0
! Number of bodies:              2 rigid diatomic fragments
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS coefficients are embedded
! Notes:                         Both diatomic bond lengths are frozen by the published four-dimensional model.

!> @brief Evaluate the four-dimensional rigid-rotor NO+--H2 RKHS potential.
module chempeslib_noh2p_4d_rkhs_2020_pes
    use chempeslib_kinds,                    only: wp
    use chempeslib_noh2p_4d_rkhs_parameters, only: radial_support, radial_coefficient_at, long_range_coefficients, &
        & short_l1, short_l2, short_l, long_power, long_l1, long_l2, long_l
    implicit none
    private
    public :: evaluate
    public :: interaction_energy_inverse_centimeter

    contains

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

    !> @brief Evaluate an integer-quantum-number Wigner three-j symbol.
    pure function wigner_three_j( j1, j2, j3, m1, m2, m3 ) result( value )
        integer, intent(in) :: j1, j2, j3, m1, m2, m3
        real(wp)            :: value, prefactor, summation
        integer             :: lower, phase, upper, z
        value = 0.0_wp
        if( m1+m2+m3 /= 0 .or. abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m3) > j3 ) return
        if( j3 > j1+j2 .or. j3 < abs(j1-j2) ) return
        lower = max(0, j2-j3-m1, j1-j3+m2)
        upper = min(j1+j2-j3, j1-m1, j2+m2)
        if( lower > upper ) return
        prefactor = sqrt(factorial_value(j1+j2-j3)*factorial_value(j1-j2+j3)* factorial_value(-j1+j2+j3)/ &
            & factorial_value(j1+j2+j3+1)* factorial_value(j1+m1)* factorial_value(j1-m1)*factorial_value(j2+m2)* &
            & factorial_value(j2-m2)* factorial_value(j3+m3)*factorial_value(j3-m3))
        phase = 1
        if( modulo(j1-j2-m3, 2) /= 0 ) phase = -1
        summation = 0.0_wp
        do z=lower, upper
            summation = summation+real((-1)**z, wp)/(factorial_value(z)*factorial_value(j1+j2-j3-z)* &
                & factorial_value(j1-m1-z)*factorial_value(j2+m2-z)*factorial_value(j3-j2+m1+z)* factorial_value(j3- &
                & j1-m2+z))
        enddo
        value = real(phase, wp)*prefactor*summation
        if( abs(value) <= 1.0e-6_wp ) value=0.0_wp
    end function wigner_three_j

    !> @brief Evaluate the MOLSCAT-normalized associated Legendre function used by the release.
    pure function normalized_associated_legendre( degree, order, argument ) result( value )
        integer, intent(in)  :: degree, order
        real(wp), intent(in) :: argument
        real(wp)             :: value, previous_previous, ratio, next_value
        real(wp)             :: degree_real, first_factor, second_factor, sine_value
        integer              :: index, magnitude
        magnitude = abs(order)
        if( magnitude > degree )then
            value = 0.0_wp
            return
        endif
        if( magnitude == 0 )then
            value = 1.0_wp; previous_previous = 0.0_wp; degree_real = 0.0_wp
            do index=1, degree
                degree_real = degree_real+1.0_wp
                next_value = ((2.0_wp*degree_real-1.0_wp)*argument*value- (degree_real-1.0_wp)*previous_previous)/ &
                    & degree_real
                previous_previous = value; value = next_value
            enddo
        else
            ratio = 1.0_wp
            do index=1, magnitude
                ratio = ratio*real(2*index-1, wp)/real(2*index, wp)
            enddo
            sine_value = sqrt(max(0.0_wp, 1.0_wp-argument*argument))
            value      = sqrt(ratio)*sine_value**magnitude; previous_previous = 0.0_wp
            do index=magnitude+1, degree
                first_factor      = 1.0_wp/sqrt(real((index+magnitude)*(index-magnitude), wp))
                second_factor     = sqrt(real((index+magnitude-1)*(index-magnitude-1), wp))*first_factor
                next_value        = (2.0_wp*index-1.0_wp)*argument*value*first_factor-previous_previous*second_factor
                previous_previous = value; value = next_value
            enddo
            if( order < 0 .and. modulo(order, 2) /= 0 ) value=-value
            degree_real = real(degree, wp)
        endif
        value = value*sqrt(degree_real+0.5_wp)
    end function normalized_associated_legendre

    !> @brief Evaluate one real coupled-spherical-harmonic angular basis function.
    pure function angular_basis( l1, l2, coupled_l, cosine_1, cosine_2, phi ) result( value )
        use chempeslib_constants, only: PI
        integer, intent(in)  :: l1, l2, coupled_l
        real(wp), intent(in) :: cosine_1, cosine_2, phi
        real(wp)             :: value, summation
        integer              :: m, phase
        summation = wigner_three_j(l1, l2, coupled_l, 0, 0, 0)* normalized_associated_legendre(l1, 0, cosine_1)* &
            & normalized_associated_legendre(l2, 0, cosine_2)
        do m=1, min(l1, l2)
            phase = 1
            if( modulo(m, 2) /= 0 ) phase=-1
            summation = summation+2.0_wp*phase*wigner_three_j(l1, l2, coupled_l, m, -m, 0)* &
                & normalized_associated_legendre(l1, m, cosine_1)*normalized_associated_legendre(l2, m, cosine_2)* &
                & cos(real(m, wp)*phi)
        enddo
        phase = 1
        if( modulo(l1+l2, 2) /= 0 ) phase=-1
        value = real(phase, wp)*(2.0_wp*coupled_l+1.0_wp)/(sqrt(4.0_wp*PI)*2.0_wp*PI)*summation
    end function angular_basis

    !> @brief Evaluate the released n=2, m=3 radial reciprocal-power kernel.
    pure function radial_kernel( first, second ) result( value )
        real(wp), intent(in) :: first, second
        real(wp)             :: value, greater, lesser
        greater = max(first, second); lesser = min(first, second)
        value   = 0.2_wp*greater**(-4)*(1.0_wp-(2.0_wp/3.0_wp)*lesser/greater)
    end function radial_kernel

    !> @brief Contract one released radial RKHS expansion.
    pure function radial_expansion( radius, expansion ) result( value )
        real(wp), intent(in) :: radius
        integer, intent(in)  :: expansion
        real(wp)             :: value
        integer              :: point
        value = 0.0_wp
        do point=1, size(radial_support)
            value = value+radial_coefficient_at(point, expansion)*radial_kernel(radial_support(point), radius)
        enddo
    end function radial_expansion

    !> @brief Evaluate the published four-dimensional interaction energy in inverse centimeters.
    pure function interaction_energy_inverse_centimeter( radius, cosine_1, cosine_2, phi ) result( energy )
        real(wp), intent(in) :: radius, cosine_1, cosine_2, phi
        real(wp)             :: energy, long_range, short_range, switch
        integer              :: term
        short_range = 0.0_wp
        do term=1, size(short_l1)
            short_range = short_range+radial_expansion(radius, term)* angular_basis(short_l1(term), short_l2(term), &
                & short_l(term), cosine_1, cosine_2, phi)
        enddo
        long_range = 0.0_wp
        do term=1, size(long_l1)
            long_range = long_range+long_range_coefficients(term)/radius**long_power(term)* &
                & angular_basis(long_l1(term), long_l2(term), long_l(term), cosine_1, cosine_2, phi)
        enddo
        switch = 0.5_wp+0.5_wp*tanh(0.85_wp*(radius-25.0_wp))
        energy = switch*long_range+(1.0_wp-switch)*short_range
    end function interaction_energy_inverse_centimeter

    !> @brief Convert N-O-H-H Cartesian coordinates into the published rigid-diatom Jacobi coordinates.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_atomic_elements, only: atomic_mass_u
        use chempeslib_units,           only: angstrom_to_bohr, electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: axis_1(3), axis_2(3), center_1(3), center_2(3), intermolecular_axis(3)
        real(wp)              :: normal_1(3), normal_2(3), nitrogen_mass, oxygen_mass
        real(wp)              :: cosine_1, cosine_2, phi, radius
        nitrogen_mass       = atomic_mass_u('N'); oxygen_mass = atomic_mass_u('O')
        center_1            = (nitrogen_mass*x(1,:)+oxygen_mass*x(2,:))/(nitrogen_mass+oxygen_mass)
        center_2            = 0.5_wp*(x(3,:)+x(4,:))
        axis_1              = x(2,:)-x(1,:); axis_2 = x(4,:)-x(3,:)
        intermolecular_axis = center_2-center_1
        radius              = norm2(intermolecular_axis)
        cosine_1            = dot_product(axis_1, intermolecular_axis)/(norm2(axis_1)*radius)
        cosine_2            = dot_product(axis_2, intermolecular_axis)/(norm2(axis_2)*radius)
        cosine_1            = max(-1.0_wp, min(1.0_wp, cosine_1)); cosine_2 = max(-1.0_wp, min(1.0_wp, cosine_2))
        normal_1            = axis_1-cosine_1*norm2(axis_1)*intermolecular_axis/radius
        normal_2            = axis_2-cosine_2*norm2(axis_2)*intermolecular_axis/radius
        if( norm2(normal_1) < 1.0e-14_wp .or. norm2(normal_2) < 1.0e-14_wp )then
            phi = 0.0_wp
        else
            phi = acos(max(-1.0_wp, min(1.0_wp, dot_product(normal_1, normal_2)/(norm2(normal_1)*norm2(normal_2)))))
        endif
        p(1) = interaction_energy_inverse_centimeter(radius*angstrom_to_bohr, cosine_1, cosine_2, phi)/ &
            & electronvolt_to_inverse_centimeter
        g = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_noh2p_4d_rkhs_2020_pes

!> @brief Expose the NO+--H2 four-dimensional RKHS potential through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                  only: wp
    use chempeslib_noh2p_4d_rkhs_2020_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
