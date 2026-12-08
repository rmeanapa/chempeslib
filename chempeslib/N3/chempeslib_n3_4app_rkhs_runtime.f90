!> @brief Adapt the released neutral N3 quartet RKHS fit to Cartesian geometries.
module chempeslib_n3_4app_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_n3_4app_rkhs

    contains

    !> @brief Evaluate the neutral N3 quartet RKHS energy and optional numerical gradient.
    subroutine evaluate_n3_4app_rkhs( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,9)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step, p, flat_gradient, evaluation_status)
            if( .not. evaluation_status%failed() )then
                do atom=1, natoms
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                'N3 quartet RKHS provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate_n3_4app_rkhs

    !> @brief Evaluate the released neutral N3 fit in the CHEMPESLIB eV contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_internal_coordinates, only: prepare_legacy_triatomic_coordinates
        use chempeslib_status,               only: chempeslib_status_t
        use chempeslib_units,                only: hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distance_jacobian(3,9), distances(3)
        if( status%failed() ) return
        call prepare_legacy_triatomic_coordinates(coordinates, distances, distance_jacobian)
        values(1) = n3_4app_energy_hartree(distances)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Blend the three arrangement-channel RKHS representations in hartree.
    pure function n3_4app_energy_hartree( distances ) result(energy)
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy
        real(wp)             :: channel_energy(3), scaled_weight(3), weight(3)
        real(wp)             :: exponent_reference
        channel_energy(1)  = channel_one_energy(distances(1), distances(3), distances(2))
        channel_energy(2)  = channel_two_energy(distances(2), distances(3), distances(1))
        channel_energy(3)  = channel_three_energy(distances(3), distances(2), distances(1))
        exponent_reference = minval(distances*distances)
        scaled_weight      = exp(-(distances*distances-exponent_reference))
        weight             = scaled_weight/sum(scaled_weight)
        energy             = sum(channel_energy*weight)
    end function n3_4app_energy_hartree

    !> @brief Evaluate arrangement channel one and its N2 asymptotic correction.
    pure function channel_one_energy( diatomic_distance, first_distance, second_distance ) result(energy)
        use chempeslib_n3_4app_rkhs_1_parameters, only: angular_grid, asymptotic_coefficients, asymptotic_grid, &
            & coefficients, first_decay_power, first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: diatomic_distance, first_distance, second_distance
        real(wp)             :: energy
        energy = arrangement_energy(diatomic_distance, first_distance, second_distance, angular_grid, &
            & first_radial_grid, second_radial_grid, coefficients, first_decay_power, second_decay_power, &
            & asymptotic_grid, asymptotic_coefficients)
    end function channel_one_energy

    !> @brief Evaluate arrangement channel two and its N2 asymptotic correction.
    pure function channel_two_energy( diatomic_distance, first_distance, second_distance ) result(energy)
        use chempeslib_n3_4app_rkhs_2_parameters, only: angular_grid, asymptotic_coefficients, asymptotic_grid, &
            & coefficients, first_decay_power, first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: diatomic_distance, first_distance, second_distance
        real(wp)             :: energy
        energy = arrangement_energy(diatomic_distance, first_distance, second_distance, angular_grid, &
            & first_radial_grid, second_radial_grid, coefficients, first_decay_power, second_decay_power, &
            & asymptotic_grid, asymptotic_coefficients)
    end function channel_two_energy

    !> @brief Evaluate arrangement channel three and its N2 asymptotic correction.
    pure function channel_three_energy( diatomic_distance, first_distance, second_distance ) result(energy)
        use chempeslib_n3_4app_rkhs_3_parameters, only: angular_grid, asymptotic_coefficients, asymptotic_grid, &
            & coefficients, first_decay_power, first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: diatomic_distance, first_distance, second_distance
        real(wp)             :: energy
        energy = arrangement_energy(diatomic_distance, first_distance, second_distance, angular_grid, &
            & first_radial_grid, second_radial_grid, coefficients, first_decay_power, second_decay_power, &
            & asymptotic_grid, asymptotic_coefficients)
    end function channel_three_energy

    !> @brief Convert one distance triangle to Jacobi coordinates and evaluate its RKHS channel.
    pure function arrangement_energy( diatomic_distance, first_distance, second_distance, angular_grid, &
            first_radial_grid, second_radial_grid, coefficients, first_decay_power, second_decay_power, &
            asymptotic_grid, asymptotic_coefficients ) result(energy)
        use chempeslib_rkhs, only: evaluate_ts2_rp2_3d, reciprocal_power_n2
        real(wp), intent(in) :: diatomic_distance, first_distance, second_distance
        real(wp), intent(in) :: angular_grid(:), first_radial_grid(:), second_radial_grid(:), coefficients(:)
        real(wp), intent(in) :: asymptotic_grid(:), asymptotic_coefficients(:)
        integer, intent(in)  :: first_decay_power, second_decay_power
        real(wp)             :: energy
        real(wp)             :: cosine_theta, derivative(3), jacobi_distance, jacobi_squared, point(3)
        integer              :: index
        jacobi_squared  = 0.5_wp*(first_distance**2+second_distance**2)-0.25_wp*diatomic_distance**2
        jacobi_distance = sqrt(max(jacobi_squared, tiny(1.0_wp)))
        cosine_theta = (0.25_wp*diatomic_distance**2+jacobi_squared-first_distance**2)/ (diatomic_distance* &
            & jacobi_distance)
        cosine_theta = min(1.0_wp, max(-1.0_wp, cosine_theta))
        point        = [(1.0_wp-cosine_theta)/2.0_wp, jacobi_distance, diatomic_distance]
        call evaluate_ts2_rp2_3d(point, angular_grid, first_radial_grid, second_radial_grid, coefficients, &
            & first_decay_power, second_decay_power, energy, derivative, compensated=.false.)
        do index=1, size(asymptotic_grid)
            energy = energy+asymptotic_coefficients(index)* reciprocal_power_n2(diatomic_distance, &
                & asymptotic_grid(index), 6)
        enddo
    end function arrangement_energy
end module chempeslib_n3_4app_rkhs_runtime
