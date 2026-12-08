!> @brief Adapt the released triplet N2O RKHS fits to Cartesian geometries.
module chempeslib_n2o_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_n2o_rkhs
    integer, parameter, public :: surface_3ap = 1, surface_3app = 2

    contains

    !> @brief Evaluate one triplet N2O RKHS surface and optional numerical gradient.
    subroutine evaluate_n2o_rkhs( x, igrad, surface_kind, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad, surface_kind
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
                'N2O RKHS surfaces provide energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the selected triplet fit in the CHEMPESLIB eV contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_internal_coordinates, only: prepare_legacy_triatomic_coordinates
            use chempeslib_status,               only: chempeslib_status_t
            use chempeslib_units,                only: hartree_to_electronvolt
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            real(wp) :: distance_jacobian(3,9), distances(3)
            if( local_status%failed() ) return
            call prepare_legacy_triatomic_coordinates(coordinates, distances, distance_jacobian)
            values(1) = n2o_energy_hartree(distances, surface_kind)*hartree_to_electronvolt
        end subroutine evaluate_energy_ev
    end subroutine evaluate_n2o_rkhs

    !> @brief Dispatch one NNO distance triangle to its immutable triplet fit.
    pure function n2o_energy_hartree( distances, surface_kind ) result(energy)
        real(wp), intent(in) :: distances(3)
        integer, intent(in)  :: surface_kind
        real(wp)             :: energy
        if( surface_kind == surface_3ap )then
            energy = energy_3ap(distances)
        elseif( surface_kind == surface_3app )then
            energy = energy_3app(distances)
        else
            energy = 0.0_wp
        endif
    end function n2o_energy_hartree

    !> @brief Evaluate the triplet A-prime parameterization.
    pure function energy_3ap( distances ) result(energy)
        use chempeslib_n2o_3ap_n2_parameters, only: n2_angular => angular_grid, &
            & n2_asymptotic_coefficients => asymptotic_coefficients, n2_asymptotic_grid => asymptotic_grid, &
            & n2_coefficients => coefficients, n2_first_decay => first_decay_power, &
            & n2_first_grid => first_radial_grid, n2_second_decay => second_decay_power, &
            & n2_second_grid => second_radial_grid
        use chempeslib_n2o_3ap_no_parameters, only: no_angular => angular_grid, &
            & no_asymptotic_coefficients => asymptotic_coefficients, no_asymptotic_grid => asymptotic_grid, &
            & no_coefficients => coefficients, no_first_decay => first_decay_power, &
            & no_first_grid => first_radial_grid, no_second_decay => second_decay_power, &
            & no_second_grid => second_radial_grid
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy
        energy = blended_energy(distances, [1.1_wp, 1.0_wp, 1.0_wp], n2_angular, n2_first_grid, n2_second_grid, &
            & n2_coefficients, n2_first_decay, n2_second_decay, n2_asymptotic_grid, n2_asymptotic_coefficients, &
            & no_angular, no_first_grid, no_second_grid, no_coefficients, no_first_decay, no_second_decay, &
            & no_asymptotic_grid, no_asymptotic_coefficients)
    end function energy_3ap

    !> @brief Evaluate the triplet A-double-prime parameterization.
    pure function energy_3app( distances ) result(energy)
        use chempeslib_n2o_3app_n2_parameters, only: n2_angular => angular_grid, &
            & n2_asymptotic_coefficients => asymptotic_coefficients, n2_asymptotic_grid => asymptotic_grid, &
            & n2_coefficients => coefficients, n2_first_decay => first_decay_power, &
            & n2_first_grid => first_radial_grid, n2_second_decay => second_decay_power, &
            & n2_second_grid => second_radial_grid
        use chempeslib_n2o_3app_no_parameters, only: no_angular => angular_grid, &
            & no_asymptotic_coefficients => asymptotic_coefficients, no_asymptotic_grid => asymptotic_grid, &
            & no_coefficients => coefficients, no_first_decay => first_decay_power, &
            & no_first_grid => first_radial_grid, no_second_decay => second_decay_power, &
            & no_second_grid => second_radial_grid
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy
        energy = blended_energy(distances, [1.2_wp, 1.14_wp, 1.14_wp], n2_angular, n2_first_grid, n2_second_grid, &
            & n2_coefficients, n2_first_decay, n2_second_decay, n2_asymptotic_grid, n2_asymptotic_coefficients, &
            & no_angular, no_first_grid, no_second_grid, no_coefficients, no_first_decay, no_second_decay, &
            & no_asymptotic_grid, no_asymptotic_coefficients)
    end function energy_3app

    !> @brief Blend the N2 and two equivalent NO arrangement channels.
    pure function blended_energy( distances, weight_scale, n2_angular, n2_first_grid, n2_second_grid, &
            n2_coefficients, n2_first_decay, n2_second_decay, n2_asymptotic_grid, n2_asymptotic_coefficients, &
            no_angular, no_first_grid, no_second_grid, no_coefficients, no_first_decay, no_second_decay, &
            no_asymptotic_grid, no_asymptotic_coefficients ) result(energy)
        real(wp), intent(in) :: distances(3), weight_scale(3)
        real(wp), intent(in) :: n2_angular(:), n2_first_grid(:), n2_second_grid(:), n2_coefficients(:)
        real(wp), intent(in) :: n2_asymptotic_grid(:), n2_asymptotic_coefficients(:)
        real(wp), intent(in) :: no_angular(:), no_first_grid(:), no_second_grid(:), no_coefficients(:)
        real(wp), intent(in) :: no_asymptotic_grid(:), no_asymptotic_coefficients(:)
        integer, intent(in)  :: n2_first_decay, n2_second_decay, no_first_decay, no_second_decay
        real(wp)             :: energy
        real(wp), parameter  :: nitrogen_mass = 14.003074_wp, oxygen_mass = 15.99491462_wp
        real(wp)             :: channel(3), scaled_weight(3), reference, weight(3)
        channel(1) = arrangement_energy(distances(1), distances(3), distances(2), nitrogen_mass, nitrogen_mass, &
            & oxygen_mass, n2_angular, n2_first_grid, n2_second_grid, n2_coefficients, n2_first_decay, &
            & n2_second_decay, n2_asymptotic_grid, n2_asymptotic_coefficients)
        channel(2) = arrangement_energy(distances(2), distances(3), distances(1), nitrogen_mass, oxygen_mass, &
            & nitrogen_mass, no_angular, no_first_grid, no_second_grid, no_coefficients, no_first_decay, &
            & no_second_decay, no_asymptotic_grid, no_asymptotic_coefficients)
        channel(3) = arrangement_energy(distances(3), distances(2), distances(1), nitrogen_mass, oxygen_mass, &
            & nitrogen_mass, no_angular, no_first_grid, no_second_grid, no_coefficients, no_first_decay, &
            & no_second_decay, no_asymptotic_grid, no_asymptotic_coefficients)
        reference     = minval((distances/weight_scale)**2)
        scaled_weight = exp(-((distances/weight_scale)**2-reference))
        weight        = scaled_weight/sum(scaled_weight)
        energy        = sum(channel*weight)
    end function blended_energy

    !> @brief Evaluate one mass-weighted Jacobi-coordinate RKHS channel.
    pure function arrangement_energy( diatomic, first_distance, second_distance, first_mass, second_mass, &
            third_mass, angular_grid, first_grid, second_grid, coefficients, first_decay, second_decay, &
            asymptotic_grid, asymptotic_coefficients ) result(energy)
        use chempeslib_rkhs, only: evaluate_ts2_rp2_3d, reciprocal_power_n2
        real(wp), intent(in) :: diatomic, first_distance, second_distance, first_mass, second_mass, third_mass
        real(wp), intent(in) :: angular_grid(:), first_grid(:), second_grid(:), coefficients(:)
        real(wp), intent(in) :: asymptotic_grid(:), asymptotic_coefficients(:)
        integer, intent(in)  :: first_decay, second_decay
        real(wp)             :: energy
        real(wp)             :: cosine_theta, derivative(3), first_fraction, jacobi, jacobi_squared
        real(wp)             :: point(3), second_fraction
        integer              :: index
        first_fraction  = second_mass/(first_mass+second_mass)
        second_fraction = first_mass/(first_mass+second_mass)
        jacobi_squared  = first_fraction*first_distance**2+second_fraction*second_distance**2- first_fraction* &
            & second_fraction*diatomic**2
        jacobi = sqrt(max(jacobi_squared, tiny(1.0_wp)))
        cosine_theta = ((diatomic*second_fraction)**2+jacobi_squared-first_distance**2)/ (2.0_wp*diatomic* &
            & second_fraction*jacobi)
        cosine_theta = min(1.0_wp, max(-1.0_wp, cosine_theta))
        point        = [(1.0_wp-cosine_theta)/2.0_wp, jacobi, diatomic]
        call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, first_decay, &
            & second_decay, energy, derivative, compensated=.false.)
        do index=1, size(asymptotic_grid)
            energy = energy+asymptotic_coefficients(index)* reciprocal_power_n2(diatomic, asymptotic_grid(index), 6)
        enddo
    end function arrangement_energy
end module chempeslib_n2o_rkhs_runtime
