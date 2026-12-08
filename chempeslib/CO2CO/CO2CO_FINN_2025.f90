! System:                        CO2CO
! Functional form:               fundamental-invariant neural network
! Common name:                   CO2--CO FI-NN
! Reference:                     Y. Feng et al., Chin. J. Chem. Phys. 38, 875--883 (2025)
! Number of derivatives:         1
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released network parameters are embedded
! Notes:                         Full-dimensional 9D interaction with CO2 and CO monomer potentials

!> @brief Evaluate the 2025 full-dimensional CO2--CO FI-NN potential.
module chempeslib_co2co_finn_2025_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CO2--CO energy and published Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry, only: all_pair_distances_and_jacobian, &
            & transform_internal_gradient_to_cartesian
        use chempeslib_status, only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 5, nstates = 1, pair_count = 10
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp) :: cartesian_gradient(3*natoms), distance_jacobian(pair_count,3*natoms)
        real(wp) :: distances(pair_count), distance_gradient(pair_count)
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 .or. igrad == 1 )then
            call all_pair_distances_and_jacobian(x, distances, distance_jacobian)
            call evaluate_energy(distances, p(1), distance_gradient, igrad == 1)
            if( igrad == 1 )then
                call transform_internal_gradient_to_cartesian(distance_gradient, distance_jacobian, &
                    & cartesian_gradient)
                g(1,:,:) = transpose(reshape(cartesian_gradient, [3, natoms]))
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'CO2CO_FINN_2025 provides energy and a first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Combine interaction, CO2, and CO contributions in electronvolt units.
    subroutine evaluate_energy( distances_angstrom, energy_ev, distance_gradient_ev, need_gradient )
        use chempeslib_units, only: bohr_to_angstrom, electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: distances_angstrom(10)
        real(wp), intent(out) :: energy_ev, distance_gradient_ev(10)
        logical, intent(in)   :: need_gradient
        real(wp), parameter   :: interaction_step_angstrom = 0.01_wp
        real(wp), parameter   :: monomer_step_bohr         = 0.01_wp
        real(wp)              :: co2_distances_bohr(3), displaced(10), displaced_co2(3)
        real(wp)              :: co2_energy_ev, co2_minus_ev, co2_plus_ev
        real(wp)              :: co_energy_inverse_centimeter, co_derivative_inverse_centimeter
        real(wp)              :: interaction_inverse_centimeter, minus_value, plus_value
        integer               :: coordinate
        call evaluate_interaction(distances_angstrom, interaction_inverse_centimeter)
        co2_distances_bohr = [distances_angstrom(2), distances_angstrom(5), distances_angstrom(1)]/ bohr_to_angstrom
        call evaluate_co2(co2_distances_bohr, co2_energy_ev)
        call evaluate_co(distances_angstrom(10)/bohr_to_angstrom, co_energy_inverse_centimeter, &
            & co_derivative_inverse_centimeter)
        energy_ev = co2_energy_ev + (interaction_inverse_centimeter+co_energy_inverse_centimeter)/ &
            & electronvolt_to_inverse_centimeter
        distance_gradient_ev = 0.0_wp
        if( .not. need_gradient ) return
        do coordinate=1, 10
            displaced             = distances_angstrom
            displaced(coordinate) = displaced(coordinate)-interaction_step_angstrom
            call evaluate_interaction(displaced, minus_value)
            displaced(coordinate) = distances_angstrom(coordinate)+interaction_step_angstrom
            call evaluate_interaction(displaced, plus_value)
            distance_gradient_ev(coordinate) = (plus_value-minus_value)/ (2.0_wp*interaction_step_angstrom* &
                & electronvolt_to_inverse_centimeter)
        enddo
        do coordinate=1, 3
            displaced_co2             = co2_distances_bohr
            displaced_co2(coordinate) = displaced_co2(coordinate)-monomer_step_bohr
            call evaluate_co2(displaced_co2, co2_minus_ev)
            displaced_co2(coordinate) = co2_distances_bohr(coordinate)+monomer_step_bohr
            call evaluate_co2(displaced_co2, co2_plus_ev)
            select case( coordinate )
            case( 1 )
                distance_gradient_ev(2) = distance_gradient_ev(2) + (co2_plus_ev-co2_minus_ev)/(2.0_wp* &
                    & monomer_step_bohr*bohr_to_angstrom)
            case( 2 )
                distance_gradient_ev(5) = distance_gradient_ev(5) + (co2_plus_ev-co2_minus_ev)/(2.0_wp* &
                    & monomer_step_bohr*bohr_to_angstrom)
            case( 3 )
                distance_gradient_ev(1) = distance_gradient_ev(1) + (co2_plus_ev-co2_minus_ev)/(2.0_wp* &
                    & monomer_step_bohr*bohr_to_angstrom)
            end select
        enddo
        distance_gradient_ev(10) = distance_gradient_ev(10) + co_derivative_inverse_centimeter/ &
            & (electronvolt_to_inverse_centimeter*bohr_to_angstrom)
    end subroutine evaluate_energy

    !> @brief Evaluate the released 13-invariant intermolecular neural network.
    subroutine evaluate_interaction( distances_angstrom, energy_inverse_centimeter )
        use chempeslib_co2co_finn_2025_parameters, only: interaction_hidden_1_biases, &
            & interaction_hidden_2_biases, interaction_hidden_hidden_weights, &
            & interaction_hidden_output_weights, interaction_input_hidden_weights, &
            & interaction_input_ranges, interaction_output_bias, interaction_output_range
        use chempeslib_neural_network, only: evaluate_minmax_two_hidden_tanh_network
        real(wp), intent(in)  :: distances_angstrom(10)
        real(wp), intent(out) :: energy_inverse_centimeter
        real(wp)              :: invariants(13), reciprocal_distances(10)
        reciprocal_distances = 1.0_wp/distances_angstrom
        call fundamental_invariants(reciprocal_distances, invariants)
        call evaluate_minmax_two_hidden_tanh_network(invariants, interaction_input_ranges(1, :), &
            & interaction_input_ranges(2, :), interaction_input_hidden_weights, interaction_hidden_1_biases, &
            & interaction_hidden_hidden_weights, interaction_hidden_2_biases, interaction_hidden_output_weights, &
            & interaction_output_bias(1), interaction_output_range(1), interaction_output_range(2), &
            & energy_inverse_centimeter)
    end subroutine evaluate_interaction

    !> @brief Build the A2BCD fundamental invariants from reciprocal distances.
    pure subroutine fundamental_invariants( reciprocal_distances, invariants )
        real(wp), intent(in)  :: reciprocal_distances(10)
        real(wp), intent(out) :: invariants(13)
        real(wp)              :: r(10)
        r              = reciprocal_distances
        invariants(1)  = r(2)+r(5)
        invariants(2)  = r(3)+r(6)
        invariants(3)  = r(4)+r(7)
        invariants(4)  = sqrt(r(2)**2+r(5)**2)
        invariants(5)  = sqrt(r(3)**2+r(6)**2)
        invariants(6)  = sqrt(r(4)**2+r(7)**2)
        invariants(7)  = sqrt(r(2)*r(3)+r(5)*r(6))
        invariants(8)  = sqrt(r(2)*r(4)+r(5)*r(7))
        invariants(9)  = sqrt(r(3)*r(4)+r(6)*r(7))
        invariants(10) = r(1)
        invariants(11) = r(8)
        invariants(12) = r(9)
        invariants(13) = r(10)
    end subroutine fundamental_invariants

    !> @brief Evaluate the symmetrized CO2 monomer neural network in electronvolts.
    subroutine evaluate_co2( distances_bohr, energy_ev )
        use chempeslib_co2co_finn_2025_parameters, only: co2_hidden_1_biases, co2_hidden_2_biases, &
            & co2_hidden_hidden_weights, co2_hidden_output_weights, co2_input_hidden_weights, &
            & co2_input_ranges, co2_output_bias, co2_output_range
        use chempeslib_neural_network, only: evaluate_minmax_two_hidden_tanh_network
        real(wp), intent(in)  :: distances_bohr(3)
        real(wp), intent(out) :: energy_ev
        real(wp)              :: exchanged_distances(3), first_energy, first_weight, second_energy
        call evaluate_minmax_two_hidden_tanh_network(distances_bohr, co2_input_ranges(1, :), &
            & co2_input_ranges(2, :), co2_input_hidden_weights, co2_hidden_1_biases, co2_hidden_hidden_weights, &
            & co2_hidden_2_biases, co2_hidden_output_weights, co2_output_bias(1), co2_output_range(1), &
            & co2_output_range(2), first_energy)
        exchanged_distances = [distances_bohr(2), distances_bohr(1), distances_bohr(3)]
        call evaluate_minmax_two_hidden_tanh_network(exchanged_distances, co2_input_ranges(1, :), &
            & co2_input_ranges(2, :), co2_input_hidden_weights, co2_hidden_1_biases, co2_hidden_hidden_weights, &
            & co2_hidden_2_biases, co2_hidden_output_weights, co2_output_bias(1), co2_output_range(1), &
            & co2_output_range(2), second_energy)
        first_weight = 1.0_wp/(1.0_wp+exp(-20.0_wp*(distances_bohr(2)-distances_bohr(1))))
        energy_ev    = first_weight*first_energy+(1.0_wp-first_weight)*second_energy
    end subroutine evaluate_co2

    !> @brief Evaluate the released analytic CO monomer energy and radial derivative.
    pure subroutine evaluate_co( distance_bohr, energy_inverse_centimeter, derivative_inverse_centimeter )
        real(wp), intent(in)  :: distance_bohr
        real(wp), intent(out) :: energy_inverse_centimeter, derivative_inverse_centimeter
        integer, parameter    :: node_count                = 8
        real(wp), parameter   :: input_weights(node_count) = [ &
            & 2.5731334302226245e0_wp, -4.1635475296365723e0_wp, 6.2652688635816842e0_wp, &
            & -8.1228824615517947e0_wp, 2.5634824563114837e1_wp, -1.6643878666848999e0_wp, &
            & 1.2863481593265147e1_wp, -5.1395051186435685e0_wp ]
        real(wp), parameter :: hidden_biases(node_count) = [ &
            & -1.6421783363943476e0_wp, 1.5364774081764951e0_wp, -1.1338455332512607e0_wp, &
            & -1.4448051810696709e0_wp, 7.5217573991947644e0_wp, -1.4005229119446290e0_wp, &
            & 1.1053854378210930e1_wp, -5.9299626180269485e0_wp ]
        real(wp), parameter :: output_weights(node_count) = [ &
            & -8.8664820626030757e-3_wp, 7.8571245473773067e-3_wp, -3.6411047563733342e-3_wp, &
            & -4.0358215533209145e-3_wp, 9.6640587889626451e-4_wp, -1.4325782866595651e0_wp, &
            & 1.2002568907875554e-2_wp, 8.3983298757280007e0_wp ]
        real(wp), parameter :: output_bias      = 6.8970075393140338e0_wp
        real(wp), parameter :: distance_minimum = 1.4_wp, distance_maximum = 7.0_wp
        real(wp), parameter :: energy_minimum   = 9.8087308941410573e-2_wp
        real(wp), parameter :: energy_maximum   = 1.9558422718340193e5_wp
        real(wp), parameter :: energy_offset    = 0.560096850315234_wp
        real(wp)            :: hidden_value, normalized_distance, normalized_energy
        integer             :: node
        normalized_distance                  = 2.0_wp*(distance_bohr-distance_minimum)/ (distance_maximum- &
            & distance_minimum)-1.0_wp
        normalized_energy             = 0.0_wp
        derivative_inverse_centimeter = 0.0_wp
        do node=1, node_count
            hidden_value      = tanh(hidden_biases(node)+input_weights(node)*normalized_distance)
            normalized_energy = normalized_energy+output_weights(node)*hidden_value
            derivative_inverse_centimeter = derivative_inverse_centimeter + output_weights(node)*(1.0_wp- &
                & hidden_value**2)*input_weights(node)
        enddo
        normalized_energy = normalized_energy+output_bias
        energy_inverse_centimeter     = (normalized_energy+1.0_wp)*(energy_maximum-energy_minimum)/2.0_wp + &
            & energy_minimum+energy_offset
        derivative_inverse_centimeter = derivative_inverse_centimeter*(energy_maximum-energy_minimum)/ &
            & (distance_maximum-distance_minimum)
    end subroutine evaluate_co
end module chempeslib_co2co_finn_2025_pes

!> @brief Expose CO2CO_FINN_2025 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_co2co_finn_2025_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
