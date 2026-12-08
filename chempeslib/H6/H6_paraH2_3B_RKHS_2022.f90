! System:                        H6
! Functional form:               Three-dimensional reciprocal-power RKHS with analytic range extensions
! Common name:                   para-H2 three-body RKHS
! Reference:                     A. Ibrahim and P.-N. Roy, J. Chem. Phys. 156, 044301 (2022), doi:10.1063/5.0076494
! Number of derivatives:         0
! Number of bodies:              3 rigid para-H2 molecules
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable released RKHS coefficients are embedded
! Notes:                         Atoms 1--2, 3--4, and 5--6 define the three H2 centers.

!> @brief Evaluate the isotropic nonadditive three-body para-hydrogen interaction.
module chempeslib_h6_parah2_3b_rkhs_2022_pes
    use chempeslib_constants,            only: PI
    use chempeslib_geometry,             only: cartesian_distance
    use chempeslib_h6_parah2_parameters, only: angular_grid, copy_rkhs_coefficients, radial_grid, shape_grid
    use chempeslib_kinds,                only: wp
    implicit none
    private
    public :: evaluate
    public :: interaction_energy_inverse_centimeter
    real(wp), parameter :: c9_coefficient = 34336.220013464925_wp

    contains

    !> @brief Convert the three sorted center distances into the released scaled Jacobi coordinates.
    pure subroutine pair_distances_to_jacobi( distances, radius, shape, angle_fraction )
        real(wp), intent(in)  :: distances(3)
        real(wp), intent(out) :: radius, shape, angle_fraction
        real(wp)              :: cosine_angle, jacobi_radius, minimum_radius
        radius         = distances(1)
        jacobi_radius  = sqrt(0.5_wp*(distances(3)**2+distances(2)**2-0.5_wp*radius**2))
        cosine_angle   = (distances(3)**2-distances(2)**2)/(2.0_wp*radius*jacobi_radius)
        cosine_angle   = max(0.0_wp, min(1.0_wp, cosine_angle))
        minimum_radius = 0.5_wp*radius*(cosine_angle+sqrt(3.0_wp+cosine_angle**2))
        shape          = max(1.0_wp, jacobi_radius/minimum_radius)
        angle_fraction = acos(cosine_angle)/(0.5_wp*PI)
    end subroutine pair_distances_to_jacobi

    !> @brief Evaluate the embedded three-dimensional RKHS at one released Jacobi point.
    pure function raw_rkhs_energy( radius, shape, angle_fraction ) result( energy )
        use chempeslib_rkhs, only: evaluate_ts2_rp2_3d
        real(wp), intent(in) :: radius, shape, angle_fraction
        real(wp)             :: coefficients(8075), energy, derivative(3), point(3)
        point = [angle_fraction, radius, shape]
        call copy_rkhs_coefficients(coefficients)
        call evaluate_ts2_rp2_3d(point, angular_grid, radial_grid, shape_grid, coefficients, 3, 5, energy, &
            & derivative)
    end function raw_rkhs_energy

    !> @brief Return the geometry factor used by the Axilrod--Teller--Muto extension.
    pure function w_term( shape, angle_fraction ) result( value )
        real(wp), intent(in) :: shape, angle_fraction
        real(wp)             :: value, cosine_angle
        cosine_angle = cos(0.5_wp*PI*angle_fraction)
        value        = (shape*(cosine_angle+sqrt(3.0_wp+cosine_angle**2)))**2
    end function w_term

    !> @brief Return the common denominator in the analytic three-body extension.
    pure function t_term( shape, angle_fraction ) result( value )
        real(wp), intent(in) :: shape, angle_fraction
        real(wp)             :: value, w
        w     = w_term(shape, angle_fraction)
        value = 1.0_wp-2.0_wp*w*cos(PI*angle_fraction)+w*w
    end function t_term

    !> @brief Return the angular Axilrod--Teller--Muto factor.
    pure function f_term( shape, angle_fraction ) result( value )
        real(wp), intent(in) :: shape, angle_fraction
        real(wp)             :: value, cosine_angle, w
        cosine_angle = cos(0.5_wp*PI*angle_fraction)
        w            = w_term(shape, angle_fraction)
        value        = -3.0_wp*(1.0_wp-w*cosine_angle**2)*(1.0_wp-w)/t_term(shape, angle_fraction)
    end function f_term

    !> @brief Evaluate the Axilrod--Teller--Muto limiting energy.
    pure function atm_energy( radius, shape, angle_fraction ) result( energy )
        real(wp), intent(in) :: radius, shape, angle_fraction
        real(wp)             :: energy
        energy = 64.0_wp*c9_coefficient*(1.0_wp+f_term(shape, angle_fraction))/ (radius**9*t_term(shape, &
            & angle_fraction)**1.5_wp)
    end function atm_energy

    !> @brief Return the cosine switching fraction between two bounds.
    pure function cosine_transition( argument, lower_bound, upper_bound ) result( fraction )
        real(wp), intent(in) :: argument, lower_bound, upper_bound
        real(wp)             :: fraction
        if( argument <= lower_bound )then
            fraction = 0.0_wp
        elseif( argument >= upper_bound )then
            fraction = 1.0_wp
        else
            fraction = 0.5_wp*(1.0_wp-cos(PI*(argument-lower_bound)/(upper_bound-lower_bound)))
        endif
    end function cosine_transition

    !> @brief Blend an in-domain RKHS value into its analytic long-range limit.
    pure function bounded_energy( radius, shape, angle_fraction, raw_energy ) result( energy )
        real(wp), intent(in) :: radius, shape, angle_fraction, raw_energy
        real(wp)             :: energy, fraction
        if( radius >= 5.35_wp )then
            fraction = cosine_transition(radius, 5.35_wp, 6.25_wp)
            energy   = fraction*atm_energy(radius, shape, angle_fraction)+(1.0_wp-fraction)*raw_energy
        elseif( radius > 3.25_wp .and. shape > 3.5_wp )then
            fraction = cosine_transition(shape, 3.5_wp, 3.85_wp)
            energy   = fraction*atm_energy(radius, shape, angle_fraction)+(1.0_wp-fraction)*raw_energy
        else
            energy = raw_energy
        endif
    end function bounded_energy

    !> @brief Integrate the nonvanishing shape derivative used by the released extrapolation.
    pure function shape_integral( lower_shape, upper_shape, angle_fraction ) result( integral )
        real(wp), intent(in) :: lower_shape, upper_shape, angle_fraction
        real(wp)             :: integral, spacing, shape, term
        integer              :: index
        spacing  = (upper_shape-lower_shape)/999.0_wp
        integral = 0.0_wp
        do index=0, 999
            shape = lower_shape+real(index, wp)*spacing
            term  = shape_derivative_nonvanishing(shape, angle_fraction)
            if( index == 0 .or. index == 999 ) term=0.5_wp*term
            integral = integral+term
        enddo
        integral = integral*spacing
    end function shape_integral

    !> @brief Evaluate the derivative factor used by shape extrapolation.
    pure function shape_derivative_nonvanishing( shape, angle_fraction ) result( value )
        real(wp), intent(in) :: shape, angle_fraction
        real(wp)             :: value, cosine_angle, denominator, w
        cosine_angle = cos(0.5_wp*PI*angle_fraction)
        w            = w_term(shape, angle_fraction)
        denominator  = t_term(shape, angle_fraction)**2
        value        = 6.0_wp*w/shape*(3.0_wp+2.0_wp*w-(1.0_wp+4.0_wp*cosine_angle**2)*w*w)/denominator
    end function shape_derivative_nonvanishing

    !> @brief Extend the RKHS beyond the fitted shape-coordinate interval.
    pure function shape_extrapolated_energy( radius, shape, angle_fraction, lower_shape, upper_shape, &
            & lower_energy, upper_energy ) result( energy )
        real(wp), intent(in) :: radius, shape, angle_fraction, lower_shape, upper_shape
        real(wp), intent(in) :: lower_energy, upper_energy
        real(wp)             :: energy, a, b, f_lower, f_upper, integral, normalized_lower, normalized_upper
        real(wp)             :: sine_angle, fraction
        normalized_lower = radius**9*t_term(lower_shape, angle_fraction)**1.5_wp/(64.0_wp*c9_coefficient)*lower_energy
        normalized_upper = radius**9*t_term(upper_shape, angle_fraction)**1.5_wp/(64.0_wp*c9_coefficient)*upper_energy
        f_lower          = f_term(lower_shape, angle_fraction)
        f_upper          = f_term(upper_shape, angle_fraction)
        integral         = shape_integral(lower_shape, upper_shape, angle_fraction)
        sine_angle       = sin(0.5_wp*PI*angle_fraction)
        a                = (normalized_lower*f_upper-normalized_upper*f_lower)/(sine_angle**2*integral)
        b                = (normalized_upper-normalized_lower)/(sine_angle**2*integral)
        energy = (a+b*f_term(shape, angle_fraction))*64.0_wp*c9_coefficient/ (radius**9*t_term(shape, &
            & angle_fraction)**1.5_wp)
        if( radius > 3.15_wp )then
            fraction = cosine_transition(radius, 3.15_wp, 3.25_wp)
            energy   = fraction*atm_energy(radius, shape, angle_fraction)+(1.0_wp-fraction)*energy
        endif
    end function shape_extrapolated_energy

    !> @brief Extend the RKHS toward smaller first Jacobi distances.
    pure function radius_extrapolated_energy( radius, lower_radius, upper_radius, lower_energy, upper_energy, &
            & current_energy ) result( energy )
        real(wp), intent(in) :: radius, lower_radius, upper_radius
        real(wp), intent(in) :: lower_energy, upper_energy, current_energy
        real(wp)             :: energy, decay, exponential, fraction, linear, magnitude_lower, magnitude_upper
        linear = lower_energy+(upper_energy-lower_energy)*(radius-lower_radius)/(upper_radius-lower_radius)
        if( lower_energy*upper_energy > 0.0_wp )then
            magnitude_lower = max(1.0e-2_wp, abs(lower_energy))
            magnitude_upper = max(1.0e-2_wp, abs(upper_energy))
            if( magnitude_upper < magnitude_lower )then
                decay       = -log(magnitude_upper/magnitude_lower)/(upper_radius-lower_radius)
                exponential = lower_energy*exp(-decay*(radius-lower_radius))
                if( decay <= 10.0_wp )then
                    energy = exponential
                elseif( decay >= 20.0_wp )then
                    energy = linear
                else
                    fraction = cosine_transition(decay, 10.0_wp, 20.0_wp)
                    energy   = fraction*linear+(1.0_wp-fraction)*exponential
                endif
            else
                energy = linear
            endif
        else
            energy = linear
        endif
        fraction = cosine_transition(radius, 2.0_wp, 2.2_wp)
        energy   = fraction*current_energy+(1.0_wp-fraction)*energy
    end function radius_extrapolated_energy

    !> @brief Evaluate the published full-range three-body correction in inverse centimeters.
    pure function interaction_energy_inverse_centimeter( distances ) result( energy )
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, radius, shape, angle_fraction, raw(6), limited_angle
        call pair_distances_to_jacobi(distances, radius, shape, angle_fraction)
        if( (radius >= 3.25_wp .and. shape > 3.85_wp) .or. (radius >= 6.25_wp .and. shape >= 1.0_wp) )then
            energy = atm_energy(radius, shape, angle_fraction)
        elseif( radius < 2.2_wp .and. shape > 3.85_wp )then
            limited_angle = max(angle_fraction, 0.00001_wp/(0.5_wp*PI))
            raw(1)        = raw_rkhs_energy(2.2_wp, 3.55_wp, limited_angle)
            raw(2)        = raw_rkhs_energy(2.2_wp, 3.85_wp, limited_angle)
            raw(3)        = raw_rkhs_energy(2.25_wp, 3.55_wp, limited_angle)
            raw(4)        = raw_rkhs_energy(2.25_wp, 3.85_wp, limited_angle)
            raw(5)        = raw_rkhs_energy(radius, 3.55_wp, limited_angle)
            raw(6)        = raw_rkhs_energy(radius, 3.85_wp, limited_angle)
            raw(1)        = shape_extrapolated_energy(2.2_wp, shape, limited_angle, 3.55_wp, 3.85_wp, raw(1), raw(2))
            raw(2)        = shape_extrapolated_energy(2.25_wp, shape, limited_angle, 3.55_wp, 3.85_wp, raw(3), raw(4))
            raw(3)        = shape_extrapolated_energy(2.25_wp, shape, limited_angle, 3.55_wp, 3.85_wp, raw(5), raw(6))
            energy        = radius_extrapolated_energy(radius, 2.2_wp, 2.25_wp, raw(1), raw(2), raw(3))
        elseif( radius < 2.2_wp )then
            raw(1) = raw_rkhs_energy(2.2_wp, shape, angle_fraction)
            raw(2) = raw_rkhs_energy(2.25_wp, shape, angle_fraction)
            raw(3) = raw_rkhs_energy(radius, shape, angle_fraction)
            energy = radius_extrapolated_energy(radius, 2.2_wp, 2.25_wp, raw(1), raw(2), raw(3))
        elseif( radius < 3.25_wp .and. shape > 3.85_wp .and. angle_fraction >= 0.00001_wp/(0.5_wp*PI) )then
            raw(1) = raw_rkhs_energy(radius, 3.55_wp, angle_fraction)
            raw(2) = raw_rkhs_energy(radius, 3.85_wp, angle_fraction)
            energy = shape_extrapolated_energy(radius, shape, angle_fraction, 3.55_wp, 3.85_wp, raw(1), raw(2))
        else
            energy = bounded_energy(radius, shape, angle_fraction, raw_rkhs_energy(radius, shape, angle_fraction))
        endif
    end function interaction_energy_inverse_centimeter

    !> @brief Evaluate six Cartesian H atoms supplied as three consecutive H2 pairs.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_units, only: electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 6, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: centers(3,3), distances(3), swap
        integer               :: first, second
        centers(1,:) = 0.5_wp*(x(1,:)+x(2,:))
        centers(2,:) = 0.5_wp*(x(3,:)+x(4,:))
        centers(3,:) = 0.5_wp*(x(5,:)+x(6,:))
        distances = [cartesian_distance(centers(1,:), centers(2,:)), cartesian_distance(centers(2,:), centers(3,:)), &
            & cartesian_distance(centers(1,:), centers(3,:))]
        do first=1, 2
            do second=first+1, 3
                if( distances(second) < distances(first) )then
                    swap = distances(first); distances(first) = distances(second); distances(second) = swap
                endif
            enddo
        enddo
        p(1) = interaction_energy_inverse_centimeter(distances)/electronvolt_to_inverse_centimeter
        g    = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_h6_parah2_3b_rkhs_2022_pes

!> @brief Expose the 2022 H6 para-hydrogen three-body correction through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h6_parah2_3b_rkhs_2022_pes, only: evaluate
    use chempeslib_kinds,                      only: wp
    implicit none
    integer, parameter    :: natoms = 6, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
