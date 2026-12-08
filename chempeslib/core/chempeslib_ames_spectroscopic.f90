!> @brief Evaluate the shared Ames triatomic spectroscopic functional form.
module chempeslib_ames_spectroscopic
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: ames_triatomic_energy_hartree
    public :: ames_refined_n2o_energy_hartree

    contains

    !> @brief Evaluate an asymmetric or exchange-symmetric Ames polynomial with its dissociation continuation.
    pure function ames_triatomic_energy_hartree( first_distance_angstrom, second_distance_angstrom, angle_radians, &
            & exchange_symmetric, minimum_hartree, reference_lengths_angstrom, alpha, dissociation_parameters, &
            & damping_parameters, exponents, coefficients, first_stretch_scale, bend_fourth_damping_scale, &
            & half_angle_polynomial, angular_damping_threshold ) &
            & result(energy)
        use chempeslib_constants, only: PI
        use chempeslib_units,     only: hartree_to_inverse_centimeter
        real(wp), intent(in)           :: first_distance_angstrom, second_distance_angstrom, angle_radians
        logical, intent(in)            :: exchange_symmetric
        real(wp), intent(in)           :: minimum_hartree, reference_lengths_angstrom(2), alpha(2)
        real(wp), intent(in)           :: dissociation_parameters(6), damping_parameters(6)
        integer, intent(in)            :: exponents(:,:)
        real(wp), intent(in)           :: coefficients(:)
        real(wp), intent(in), optional :: first_stretch_scale, bend_fourth_damping_scale
        real(wp), intent(in), optional :: angular_damping_threshold
        logical, intent(in), optional  :: half_angle_polynomial
        real(wp)                       :: angular_coordinate, angular_displacement, angular_reference
        real(wp)                       :: bend_coordinate, bend_energy, damping, energy, first_coordinate
        real(wp)                       :: bend_fourth_scale, first_morse, first_scale, polynomial, second_coordinate, second_morse
        real(wp)                       :: stretch_squared, stretch_fourth, term
        logical                        :: use_half_angle_polynomial
        integer                        :: coefficient_index
        first_coordinate          = first_distance_angstrom-reference_lengths_angstrom(1)
        second_coordinate         = second_distance_angstrom-reference_lengths_angstrom(2)
        use_half_angle_polynomial = .false.
        if( present(half_angle_polynomial) ) use_half_angle_polynomial = half_angle_polynomial
        if( exchange_symmetric )then
            angular_coordinate = 1.0_wp+cos(angle_radians)
        elseif( use_half_angle_polynomial )then
            angular_coordinate = sin(0.5_wp*(PI-angle_radians))**2
        else
            angular_coordinate = sin(angle_radians)**2
        endif
        polynomial = 0.0_wp
        do coefficient_index=1, size(coefficients)
            term = coefficients(coefficient_index)*first_coordinate**exponents(coefficient_index,1)* &
                & second_coordinate**exponents(coefficient_index,2)* angular_coordinate**exponents(coefficient_index,3)
            polynomial = polynomial+term
            if( exchange_symmetric .and. exponents(coefficient_index,1) /= exponents(coefficient_index,2) )then
                polynomial = polynomial+coefficients(coefficient_index)* second_coordinate** &
                    & exponents(coefficient_index,1)* first_coordinate**exponents(coefficient_index,2)* &
                    & angular_coordinate**exponents(coefficient_index,3)
            endif
        enddo
        first_scale = 1.0_wp
        if( present(first_stretch_scale) ) first_scale = first_stretch_scale
        bend_fourth_scale = 0.0_wp
        if( present(bend_fourth_damping_scale) ) bend_fourth_scale = bend_fourth_damping_scale
        stretch_squared      = (first_scale*first_coordinate)**2+second_coordinate**2
        stretch_fourth       = (first_scale*first_coordinate)**4+second_coordinate**4
        angular_displacement = PI-angle_radians
        if( exchange_symmetric )then
            angular_reference    = -PI/6.0_wp
            angular_displacement = min(-abs(angular_displacement)-angular_reference, 0.0_wp)
        elseif( present(angular_damping_threshold) )then
            angular_displacement = min(angular_damping_threshold-abs(angular_displacement), 0.0_wp)
        endif
        damping = exp(damping_parameters(1)*stretch_squared+damping_parameters(2)*stretch_fourth + &
            & damping_parameters(3)*angular_displacement**2+damping_parameters(4)*angular_displacement**4)
        first_morse     = 1.0_wp-exp(-alpha(1)*first_coordinate)
        second_morse    = 1.0_wp-exp(-alpha(2)*second_coordinate)
        bend_coordinate = sin(0.5_wp*(PI-angle_radians))
        bend_energy     = dissociation_parameters(5)*bend_coordinate**2 + dissociation_parameters(6)*bend_coordinate**4
        if( exchange_symmetric )then
            bend_energy = bend_energy*exp(damping_parameters(5)*stretch_squared + damping_parameters(6)*stretch_fourth)
        else
            bend_energy = bend_energy*exp(damping_parameters(5)*stretch_squared + bend_fourth_scale* &
                & damping_parameters(6)*stretch_fourth)
        endif
        energy = (polynomial*damping + dissociation_parameters(1)*first_morse**2 + dissociation_parameters(2)* &
            & first_morse**4 + dissociation_parameters(3)*second_morse**2 + dissociation_parameters(4)*second_morse** &
            & 4 + bend_energy)/hartree_to_inverse_centimeter - minimum_hartree
    end function ames_triatomic_energy_hartree

    !> @brief Evaluate the Ames B1b/D2n refined N2O polynomial and dissociation continuation.
    pure function ames_refined_n2o_energy_hartree( nn_distance_angstrom, no_distance_angstrom, angle_radians, &
            & minimum_hartree, reference_lengths_angstrom, alpha, dissociation_parameters, damping_parameters, &
            & exponents, coefficients ) result(energy)
        use chempeslib_constants, only: PI
        use chempeslib_units,     only: hartree_to_inverse_centimeter
        real(wp), intent(in) :: nn_distance_angstrom, no_distance_angstrom, angle_radians
        real(wp), intent(in) :: minimum_hartree, reference_lengths_angstrom(2), alpha(2)
        real(wp), intent(in) :: dissociation_parameters(6), damping_parameters(6)
        integer, intent(in)  :: exponents(:,:)
        real(wp), intent(in) :: coefficients(:)
        real(wp)             :: angular_coordinate, angular_displacement, bend_coordinate, bend_energy
        real(wp)             :: damping, energy, first_coordinate, first_morse, polynomial
        real(wp)             :: second_coordinate, second_morse, stretch_fourth, stretch_squared
        integer              :: coefficient_index
        first_coordinate   = nn_distance_angstrom-reference_lengths_angstrom(1)
        second_coordinate  = no_distance_angstrom-reference_lengths_angstrom(2)
        angular_coordinate = sin(angle_radians)**2
        polynomial         = 0.0_wp
        do coefficient_index=1, size(coefficients)
            polynomial = polynomial+coefficients(coefficient_index)* first_coordinate**exponents(coefficient_index,1)* &
                & second_coordinate**exponents(coefficient_index,2)* angular_coordinate**exponents(coefficient_index,3)
        enddo
        stretch_squared      = (1.5_wp*first_coordinate)**2+second_coordinate**2
        stretch_fourth       = (1.5_wp*first_coordinate)**4+second_coordinate**4
        angular_displacement = PI-angle_radians
        damping = exp(damping_parameters(1)*stretch_squared+damping_parameters(2)*stretch_fourth + &
            & damping_parameters(3)*angular_displacement**2+damping_parameters(4)*angular_displacement**4)
        first_morse     = 1.0_wp-exp(-alpha(1)*first_coordinate)
        second_morse    = 1.0_wp-exp(-alpha(2)*second_coordinate)
        bend_coordinate = 1.0_wp+cos(angle_radians)
        bend_energy = (dissociation_parameters(5)*bend_coordinate**2 + dissociation_parameters(6)*bend_coordinate**4)* &
            & exp(damping_parameters(5)*stretch_squared+damping_parameters(6)*stretch_fourth)
        energy = (polynomial*damping+dissociation_parameters(1)*first_morse**2 + dissociation_parameters(2)* &
            & first_morse**4+dissociation_parameters(3)*second_morse**2 + dissociation_parameters(4)*second_morse**4+ &
            & bend_energy)/hartree_to_inverse_centimeter-minimum_hartree
    end function ames_refined_n2o_energy_hartree
end module chempeslib_ames_spectroscopic
