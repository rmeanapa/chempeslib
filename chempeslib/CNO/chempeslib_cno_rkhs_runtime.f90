!> @brief Adapt the released CNO RKHS fits to Cartesian geometries.
module chempeslib_cno_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_cno_rkhs
    integer, parameter, public :: surface_2ap = 1, surface_4app = 2, surface_2app = 3

    contains

    !> @brief Evaluate one CNO electronic-state surface and optional numerical gradient.
    subroutine evaluate_cno_rkhs( x, igrad, surface_kind, p, g, d, status )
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
                'CNO RKHS surfaces provide energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the selected CNO fit in the CHEMPESLIB eV contract.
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
            values(1) = cno_energy_hartree(distances, surface_kind)*hartree_to_electronvolt
        end subroutine evaluate_energy_ev
    end subroutine evaluate_cno_rkhs

    !> @brief Dispatch one CNO distance triangle to its immutable electronic-state fit.
    pure function cno_energy_hartree( distances, surface_kind ) result(energy)
        real(wp), intent(in) :: distances(3)
        integer, intent(in)  :: surface_kind
        real(wp)             :: energy
        if( surface_kind == surface_2ap )then
            energy = energy_2ap(distances)
        elseif( surface_kind == surface_4app )then
            energy = energy_4app(distances)
        elseif( surface_kind == surface_2app )then
            energy = energy_2app(distances)
        else
            energy = 0.0_wp
        endif
    end function cno_energy_hartree

    !> @brief Evaluate the doublet A-prime parameterization.
    pure function energy_2ap( distances ) result(energy)
        use chempeslib_cno_2ap_cn_parameters, only: cn_a => angular_grid, cn_ac => asymptotic_coefficients, &
            & cn_ag => asymptotic_grid, cn_c => coefficients, cn_d1 => first_decay_power, cn_g1 => first_radial_grid, &
            & cn_d2 => second_decay_power, cn_g2 => second_radial_grid
        use chempeslib_cno_2ap_no_parameters, only: no_a => angular_grid, no_ac => asymptotic_coefficients, &
            & no_ag => asymptotic_grid, no_c => coefficients, no_d1 => first_decay_power, no_g1 => first_radial_grid, &
            & no_d2 => second_decay_power, no_g2 => second_radial_grid
        use chempeslib_cno_2ap_co_parameters, only: co_a => angular_grid, co_ac => asymptotic_coefficients, &
            & co_ag => asymptotic_grid, co_c => coefficients, co_d1 => first_decay_power, co_g1 => first_radial_grid, &
            & co_d2 => second_decay_power, co_g2 => second_radial_grid
        real(wp), intent(in) :: distances(3)
        real(wp)             :: channel(3), energy
        real(wp), parameter  :: carbon = 12.0107_wp, nitrogen = 14.0067_wp, oxygen = 15.9994_wp
        channel(1) = arrangement_energy(distances(1), distances(2), distances(3), carbon, nitrogen, oxygen, cn_a, &
            & cn_g1, cn_g2, cn_c, cn_d1, cn_d2, cn_ag, cn_ac)
        channel(2) = arrangement_energy(distances(2), distances(1), distances(3), oxygen, nitrogen, carbon, no_a, &
            & no_g1, no_g2, no_c, no_d1, no_d2, no_ag, no_ac)
        channel(3) = arrangement_energy(distances(3), distances(1), distances(2), oxygen, carbon, nitrogen, co_a, &
            & co_g1, co_g2, co_c, co_d1, co_d2, co_ag, co_ac)+0.090024267768_wp
        energy = blend_channels(distances, [0.71_wp, 0.69_wp, 0.68_wp], channel)
    end function energy_2ap

    !> @brief Evaluate the doublet A-double-prime parameterization.
    pure function energy_2app( distances ) result(energy)
        use chempeslib_cno_2app_cn_parameters, only: cn_a => angular_grid, cn_ac => asymptotic_coefficients, &
            & cn_ag => asymptotic_grid, cn_c => coefficients, cn_d1 => first_decay_power, cn_g1 => first_radial_grid, &
            & cn_d2 => second_decay_power, cn_g2 => second_radial_grid
        use chempeslib_cno_2app_no_parameters, only: no_a => angular_grid, no_ac => asymptotic_coefficients, &
            & no_ag => asymptotic_grid, no_c => coefficients, no_d1 => first_decay_power, no_g1 => first_radial_grid, &
            & no_d2 => second_decay_power, no_g2 => second_radial_grid
        use chempeslib_cno_2app_co_parameters, only: co_a => angular_grid, co_ac => asymptotic_coefficients, &
            & co_ag => asymptotic_grid, co_c => coefficients, co_d1 => first_decay_power, co_g1 => first_radial_grid, &
            & co_d2 => second_decay_power, co_g2 => second_radial_grid
        real(wp), intent(in) :: distances(3)
        real(wp)             :: channel(3), energy
        real(wp), parameter  :: carbon = 12.0_wp, nitrogen = 14.003074_wp, oxygen = 15.99491462_wp
        channel(1) = arrangement_energy(distances(1), distances(2), distances(3), carbon, nitrogen, oxygen, cn_a, &
            & cn_g1, cn_g2, cn_c, cn_d1, cn_d2, cn_ag, cn_ac)
        channel(2) = arrangement_energy(distances(2), distances(1), distances(3), oxygen, nitrogen, carbon, no_a, &
            & no_g1, no_g2, no_c, no_d1, no_d2, no_ag, no_ac)
        channel(3) = arrangement_energy(distances(3), distances(1), distances(2), oxygen, carbon, nitrogen, co_a, &
            & co_g1, co_g2, co_c, co_d1, co_d2, co_ag, co_ac)+0.090024267768_wp
        energy = blend_channels(distances, [0.48_wp, 0.40_wp, 0.28_wp], channel)
    end function energy_2app

    !> @brief Evaluate the quartet A-double-prime parameterization.
    pure function energy_4app( distances ) result(energy)
        use chempeslib_cno_4app_cn_parameters, only: cn_a => angular_grid, cn_ac => asymptotic_coefficients, &
            & cn_ag => asymptotic_grid, cn_c => coefficients, cn_d1 => first_decay_power, cn_g1 => first_radial_grid, &
            & cn_d2 => second_decay_power, cn_g2 => second_radial_grid
        use chempeslib_cno_4app_no_parameters, only: no_a => angular_grid, no_ac => asymptotic_coefficients, &
            & no_ag => asymptotic_grid, no_c => coefficients, no_d1 => first_decay_power, no_g1 => first_radial_grid, &
            & no_d2 => second_decay_power, no_g2 => second_radial_grid
        use chempeslib_cno_4app_co_parameters, only: co_a => angular_grid, co_ac => asymptotic_coefficients, &
            & co_ag => asymptotic_grid, co_c => coefficients, co_d1 => first_decay_power, co_g1 => first_radial_grid, &
            & co_d2 => second_decay_power, co_g2 => second_radial_grid
        real(wp), intent(in) :: distances(3)
        real(wp)             :: channel(3), energy
        real(wp), parameter  :: carbon = 12.0_wp, nitrogen = 14.003074_wp, oxygen = 15.99491462_wp
        channel(1) = arrangement_energy(distances(1), distances(2), distances(3), carbon, nitrogen, oxygen, cn_a, &
            & cn_g1, cn_g2, cn_c, cn_d1, cn_d2, cn_ag, cn_ac)
        channel(2) = arrangement_energy(distances(2), distances(1), distances(3), oxygen, nitrogen, carbon, no_a, &
            & no_g1, no_g2, no_c, no_d1, no_d2, no_ag, no_ac)
        channel(3) = arrangement_energy(distances(3), distances(1), distances(2), oxygen, carbon, nitrogen, co_a, &
            & co_g1, co_g2, co_c, co_d1, co_d2, co_ag, co_ac)
        energy = blend_channels(distances, [1.06_wp, 0.80_wp, 1.0_wp], channel)
    end function energy_4app

    !> @brief Normalize released distance weights and blend three arrangement energies.
    pure function blend_channels( distances, scales, channel ) result(energy)
        real(wp), intent(in) :: distances(3), scales(3), channel(3)
        real(wp)             :: energy, reference, scaled_weight(3)
        reference     = minval((distances/scales)**2)
        scaled_weight = exp(-((distances/scales)**2-reference))
        energy        = sum(channel*scaled_weight)/sum(scaled_weight)
    end function blend_channels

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
            & second_decay, energy, derivative, compensated=.true.)
        do index=1, size(asymptotic_grid)
            energy = energy+asymptotic_coefficients(index)* reciprocal_power_n2(diatomic, asymptotic_grid(index), 6)
        enddo
    end function arrangement_energy
end module chempeslib_cno_rkhs_runtime
