! System:                        OH3
! Functional form:               segmented neural-network potential
! Common name:                   OH3-CXZ
! Reference:                     J. Chen et al., J. Chem. Phys. 138, 154301 (2013)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released network parameters are embedded
! Notes:                         Global OH + H2 <-> H2O + H ground-state potential

!> @brief Evaluate the 2013 OH3-CXZ global reactive potential.
module chempeslib_oh3_cxz_2013_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    integer, parameter :: bond_index(4,4) = reshape([ &
        & -1, 1, 2, 3, 1, -1, 4, 5, 2, 4, -1, 6, 3, 5, 6, -1 ], [4, 4])

    contains

    !> @brief Return the OH3-CXZ energy and a numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step_angstrom = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step_angstrom, p, flat_gradient, &
                & evaluation_status)
            if( .not. evaluation_status%failed() )then
                do atom=1, natoms
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'OH3_CXZ_2013 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one O-H-H-H geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: all_pair_distances
        use chempeslib_status,   only: chempeslib_status_t
        use chempeslib_units,    only: bohr_to_angstrom, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances_bohr(6), energy_hartree
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances_bohr)
        distances_bohr = distances_bohr/bohr_to_angstrom
        call evaluate_global_energy(distances_bohr, energy_hartree)
        values(1) = energy_hartree*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Blend the segmented networks and enforce H-atom permutation smoothness.
    subroutine evaluate_global_energy( input_distances, energy_hartree )
        use chempeslib_constants, only: PI
        use chempeslib_units,     only: electronvolt_to_hartree
        real(wp), intent(in)  :: input_distances(6)
        real(wp), intent(out) :: energy_hartree
        real(wp)              :: blend, original_energy, sorted_distances(6), swapped_distances(6)
        real(wp)              :: water_distances(3), water_energy_hartree, water_weight
        call sort_hydrogen_distances(input_distances, sorted_distances)
        call evaluate_segmented_network(sorted_distances, energy_hartree)
        if( sorted_distances(3)-sorted_distances(2) < 0.1_wp )then
            original_energy          = energy_hartree
            swapped_distances        = sorted_distances
            swapped_distances([2,3]) = swapped_distances([3,2])
            swapped_distances([4,5]) = swapped_distances([5,4])
            call evaluate_segmented_network(swapped_distances, energy_hartree)
            blend          = 0.5_wp*(1.0_wp+sin((sorted_distances(3)-sorted_distances(2))*5.0_wp*PI))
            energy_hartree = energy_hartree*(1.0_wp-blend)+original_energy*blend
        endif
        if( sorted_distances(2)-sorted_distances(1) < 0.1_wp )then
            original_energy          = energy_hartree
            swapped_distances        = sorted_distances
            swapped_distances([1,2]) = swapped_distances([2,1])
            swapped_distances([5,6]) = swapped_distances([6,5])
            call evaluate_segmented_network(swapped_distances, energy_hartree)
            blend          = 0.5_wp*(1.0_wp+sin((sorted_distances(2)-sorted_distances(1))*5.0_wp*PI))
            energy_hartree = energy_hartree*(1.0_wp-blend)+original_energy*blend
        endif
        water_weight = logistic(25.0_wp*(5.0_wp-sorted_distances(2)))* logistic(25.0_wp*(sorted_distances(3)-12.0_wp))
        if( water_weight > 1.0e-6_wp )then
            water_distances = sorted_distances([1,2,4])
            call evaluate_water(water_distances, water_energy_hartree)
            water_energy_hartree = water_energy_hartree+76.84440690_wp-76.86995525_wp
            energy_hartree       = energy_hartree*(1.0_wp-water_weight)+water_energy_hartree*water_weight
        endif
        if( sorted_distances(2) > 30.0_wp )then
            energy_hartree = (evaluate_oh(sorted_distances(1))+evaluate_h2(sorted_distances(6)))* &
                & electronvolt_to_hartree
        endif
    end subroutine evaluate_global_energy

    !> @brief Sort O-H distances and consistently permute all six pair distances.
    pure subroutine sort_hydrogen_distances( input_distances, sorted_distances )
        real(wp), intent(in)  :: input_distances(6)
        real(wp), intent(out) :: sorted_distances(6)
        integer               :: first_hydrogen, first_location(1), first_atom, second_atom
        integer               :: pair, position, sort_index(4), temporary
        sort_index(1)  = 1
        first_location = minloc(input_distances(1:3))
        first_hydrogen = first_location(1)+1
        sort_index(2)  = first_hydrogen
        position       = 3
        do first_atom=2, 4
            if( first_atom == first_hydrogen ) cycle
            sort_index(position) = first_atom
            position             = position+1
        enddo
        if( input_distances(sort_index(3)-1) > input_distances(sort_index(4)-1) )then
            temporary     = sort_index(3)
            sort_index(3) = sort_index(4)
            sort_index(4) = temporary
        endif
        pair = 0
        do first_atom=1, 3
            do second_atom=first_atom+1, 4
                pair                   = pair+1
                sorted_distances(pair) = input_distances(bond_index(sort_index(first_atom),sort_index(second_atom)))
            enddo
        enddo
    end subroutine sort_hydrogen_distances

    !> @brief Evaluate the three released OH3 networks and their coordinate switches.
    subroutine evaluate_segmented_network( distances, energy_hartree )
        use chempeslib_oh3_cxz_2013_parameters, only: channel_13_hidden_1_biases, &
            & channel_13_hidden_2_biases, channel_13_hidden_hidden_weights, &
            & channel_13_hidden_output_weights, channel_13_input_hidden_weights, channel_13_input_ranges, &
            & channel_13_output_bias, channel_13_output_range, channel_22_hidden_1_biases, &
            & channel_22_hidden_2_biases, channel_22_hidden_hidden_weights, &
            & channel_22_hidden_output_weights, channel_22_input_hidden_weights, channel_22_input_ranges, &
            & channel_22_output_bias, channel_22_output_range, channel_40_hidden_1_biases, &
            & channel_40_hidden_2_biases, channel_40_hidden_hidden_weights, &
            & channel_40_hidden_output_weights, channel_40_input_hidden_weights, channel_40_input_ranges, &
            & channel_40_output_bias, channel_40_output_range
        use chempeslib_neural_network, only: evaluate_minmax_two_hidden_tanh_network
        use chempeslib_units,          only: electronvolt_to_hartree
        real(wp), intent(in)  :: distances(6)
        real(wp), intent(out) :: energy_hartree
        real(wp), parameter   :: minimum_weight = 1.0e-8_wp
        real(wp)              :: energy_13_ev, energy_22_ev, energy_40_ev, weight_13, weight_22, weight_40
        weight_22    = logistic(50.0_wp*(distances(2)-3.5_wp))
        weight_13    = logistic(50.0_wp*(distances(3)-6.4_wp))*(1.0_wp-weight_22)
        weight_40    = 1.0_wp-weight_22-weight_13
        energy_13_ev = 0.0_wp; energy_22_ev = 0.0_wp; energy_40_ev = 0.0_wp
        if( weight_22 > minimum_weight )then
            call evaluate_minmax_two_hidden_tanh_network(distances, channel_22_input_ranges(1, :), &
                & channel_22_input_ranges(2, :), channel_22_input_hidden_weights, channel_22_hidden_1_biases, &
                & channel_22_hidden_hidden_weights, channel_22_hidden_2_biases, channel_22_hidden_output_weights, &
                & channel_22_output_bias(1), channel_22_output_range(1), channel_22_output_range(2), energy_22_ev)
        endif
        if( weight_13 > minimum_weight )then
            call evaluate_minmax_two_hidden_tanh_network(distances, channel_13_input_ranges(1, :), &
                & channel_13_input_ranges(2, :), channel_13_input_hidden_weights, channel_13_hidden_1_biases, &
                & channel_13_hidden_hidden_weights, channel_13_hidden_2_biases, channel_13_hidden_output_weights, &
                & channel_13_output_bias(1), channel_13_output_range(1), channel_13_output_range(2), energy_13_ev)
        endif
        if( weight_40 > minimum_weight )then
            call evaluate_minmax_two_hidden_tanh_network(distances, channel_40_input_ranges(1, :), &
                & channel_40_input_ranges(2, :), channel_40_input_hidden_weights, channel_40_hidden_1_biases, &
                & channel_40_hidden_hidden_weights, channel_40_hidden_2_biases, channel_40_hidden_output_weights, &
                & channel_40_output_bias(1), channel_40_output_range(1), channel_40_output_range(2), energy_40_ev)
        endif
        energy_hartree = (weight_22*energy_22_ev+weight_13*energy_13_ev+weight_40*energy_40_ev)* electronvolt_to_hartree
    end subroutine evaluate_segmented_network

    !> @brief Evaluate the symmetrized released H2O neural network in hartree.
    subroutine evaluate_water( distances, energy_hartree )
        use chempeslib_neural_network,          only: evaluate_minmax_two_hidden_tanh_network
        use chempeslib_oh3_cxz_2013_parameters, only: water_hidden_1_biases, water_hidden_2_biases, &
            & water_hidden_hidden_weights, water_hidden_output_weights, water_input_hidden_weights, &
            & water_input_ranges, water_output_bias, water_output_range
        use chempeslib_units, only: electronvolt_to_hartree
        real(wp), intent(in)  :: distances(3)
        real(wp), intent(out) :: energy_hartree
        real(wp)              :: exchanged_distances(3), first_energy_ev, second_energy_ev
        call evaluate_minmax_two_hidden_tanh_network(distances, water_input_ranges(1, :), water_input_ranges(2, :), &
            & water_input_hidden_weights, water_hidden_1_biases, water_hidden_hidden_weights, water_hidden_2_biases, &
            & water_hidden_output_weights, water_output_bias(1), water_output_range(1), water_output_range(2), &
            & first_energy_ev)
        exchanged_distances = [distances(2), distances(1), distances(3)]
        call evaluate_minmax_two_hidden_tanh_network(exchanged_distances, water_input_ranges(1, :), &
            & water_input_ranges(2, :), water_input_hidden_weights, water_hidden_1_biases, water_hidden_hidden_weights, &
            & water_hidden_2_biases, water_hidden_output_weights, water_output_bias(1), water_output_range(1), &
            & water_output_range(2), second_energy_ev)
        energy_hartree = 0.5_wp*(first_energy_ev+second_energy_ev)*electronvolt_to_hartree
    end subroutine evaluate_water

    !> @brief Return the logistic switching function without persistent state.
    pure elemental function logistic( argument ) result(value)
        real(wp), intent(in) :: argument
        real(wp)             :: value
        value = 1.0_wp/(1.0_wp+exp(-argument))
    end function logistic

    !> @brief Evaluate the released OH diatomic neural fit in electronvolts.
    pure function evaluate_oh( distance_bohr ) result(energy_ev)
        real(wp), intent(in) :: distance_bohr
        real(wp)             :: energy_ev
        real(wp), parameter  :: input_weights(5) = [ &
            & 6.4673602067509854e0_wp, -1.3623917123812161e0_wp, 1.9692891975248517e0_wp, &
            & -3.0842317137227271e0_wp, 2.8753386118410593e0_wp ]
        real(wp), parameter :: hidden_biases(5) = [ &
            & -6.2995066766419541e0_wp, 1.1338119520445564e-1_wp, 7.3524071060910179e-1_wp, &
            & -1.9242209086024227e0_wp, 4.6341234161417368e0_wp ]
        real(wp), parameter :: output_weights(5) = [ &
            & 4.4487144796737021e-3_wp, -7.5921384799742464e-1_wp, 4.4369462093719220e-1_wp, &
            & -8.7516096362305562e-2_wp, -4.6326649659746060e1_wp ]
        energy_ev = evaluate_diatomic(distance_bohr, input_weights, hidden_biases, output_weights, &
            & 4.5791134903018026e1_wp, 1.25_wp, 4.1_wp, 2.53e-4_wp, 5.294357_wp)
    end function evaluate_oh

    !> @brief Evaluate the released H2 diatomic neural fit in electronvolts.
    pure function evaluate_h2( distance_bohr ) result(energy_ev)
        real(wp), intent(in) :: distance_bohr
        real(wp)             :: energy_ev
        real(wp), parameter  :: input_weights(5) = [ &
            & 1.6264981845926245e0_wp, -3.6036352665856217e0_wp, -1.4262429547486353e0_wp, &
            & -4.5389257076092262e0_wp, -1.0370365421774828e1_wp ]
        real(wp), parameter :: hidden_biases(5) = [ &
            & -5.9327868896216229e-1_wp, 6.9006605801506959e-1_wp, -9.0839635069711533e-1_wp, &
            & -5.9790603462261309e0_wp, -1.3007124917554380e1_wp ]
        real(wp), parameter :: output_weights(5) = [ &
            & -6.3219690048134394e-2_wp, 6.3788100794878316e-3_wp, -1.0432656434523606e0_wp, &
            & 2.0101618557956517e1_wp, 4.0421850398756270e1_wp ]
        energy_ev = evaluate_diatomic(distance_bohr, input_weights, hidden_biases, output_weights, &
            & 5.9403385445541353e1_wp, 0.6_wp, 6.1_wp, 1.8e-5_wp, 1.1043358e1_wp)
    end function evaluate_h2

    !> @brief Evaluate one released one-hidden-layer diatomic neural potential.
    pure function evaluate_diatomic( distance, input_weights, hidden_biases, output_weights, output_bias, &
            & distance_minimum, distance_maximum, energy_minimum, energy_maximum ) result(energy)
        real(wp), intent(in) :: distance, input_weights(5), hidden_biases(5), output_weights(5), output_bias
        real(wp), intent(in) :: distance_minimum, distance_maximum, energy_minimum, energy_maximum
        real(wp)             :: energy, normalized_distance
        normalized_distance = 2.0_wp*(distance-distance_minimum)/(distance_maximum-distance_minimum)-1.0_wp
        energy              = output_bias+sum(output_weights*tanh(hidden_biases+input_weights*normalized_distance))
        energy              = (energy+1.0_wp)*(energy_maximum-energy_minimum)/2.0_wp+energy_minimum
    end function evaluate_diatomic
end module chempeslib_oh3_cxz_2013_pes

!> @brief Expose OH3_CXZ_2013 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,            only: wp
    use chempeslib_oh3_cxz_2013_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
