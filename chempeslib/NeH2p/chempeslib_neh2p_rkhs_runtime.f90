!> @brief Adapt the released Ne--H2+ RKHS fit to Cartesian geometries.
module chempeslib_neh2p_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_neh2p_rkhs

    contains

    !> @brief Evaluate the Ne--H2+ surface and an optional numerical gradient.
    subroutine evaluate_neh2p_rkhs( x, igrad, p, g, d, status )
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
                'Ne--H2+ RKHS provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the fit in the CHEMPESLIB eV contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            use chempeslib_units,  only: hartree_to_electronvolt
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = neh2p_energy_hartree(coordinates)*hartree_to_electronvolt
        end subroutine evaluate_energy_ev
    end subroutine evaluate_neh2p_rkhs

    !> @brief Evaluate the released Ne--H2+ fit in hartree from H, H, Ne coordinates.
    function neh2p_energy_hartree( coordinates ) result(energy)
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_units,                only: bohr_to_angstrom
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: energy
        real(wp), parameter  :: hydrogen_masses(2) = [1.00782503223_wp, 1.00782503223_wp]
        real(wp)             :: cosine_theta, diatomic_distance, jacobi_coordinates(3,3), jacobi_distance
        real(wp)             :: ne_distance(2), residual
        logical              :: valid
        jacobi_coordinates(1,:) = coordinates(3,:)
        jacobi_coordinates(2,:) = coordinates(1,:)
        jacobi_coordinates(3,:) = coordinates(2,:)
        call rigid_diatom_jacobi_coordinates(jacobi_coordinates, hydrogen_masses, jacobi_distance, cosine_theta, valid)
        diatomic_distance = cartesian_distance(coordinates(1,:), coordinates(2,:))/bohr_to_angstrom
        ne_distance(1)    = cartesian_distance(coordinates(1,:), coordinates(3,:))/bohr_to_angstrom
        ne_distance(2)    = cartesian_distance(coordinates(2,:), coordinates(3,:))/bohr_to_angstrom
        if( .not. valid )then
            energy = huge(1.0_wp)
            return
        endif
        residual = neh2p_residual(jacobi_distance, diatomic_distance, abs(cosine_theta))
        energy = residual + h2p_pair_energy(diatomic_distance) + nehp_pair_energy(ne_distance(1)) + &
            & nehp_pair_energy(ne_distance(2))
    end function neh2p_energy_hartree

    !> @brief Evaluate the Ne--H2+ three-body RKHS residual.
    pure function neh2p_residual( jacobi_distance, diatomic_distance, cosine_theta ) result(energy)
        use chempeslib_neh2p_ccsdt_rkhs_parameters, only: angular_grid, coefficients, first_decay_power, &
            & first_radial_grid, second_decay_power, second_radial_grid
        use chempeslib_rkhs, only: evaluate_ts2_rp2_3d
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp)             :: derivative(3), energy, point(3)
        point = [(1.0_wp-cosine_theta)/2.0_wp, jacobi_distance, diatomic_distance]
        call evaluate_ts2_rp2_3d(point, angular_grid, first_radial_grid, second_radial_grid, coefficients, &
            & first_decay_power, second_decay_power, energy, derivative, compensated=.false.)
    end function neh2p_residual

    !> @brief Evaluate the embedded H2+ two-body RKHS expansion.
    pure function h2p_pair_energy( distance ) result(energy)
        use chempeslib_neh2p_ccsdt_rkhs_parameters, only: h2p_coefficients, h2p_grid
        real(wp), intent(in) :: distance
        real(wp)             :: energy
        energy = pair_energy(distance, h2p_grid, h2p_coefficients)
    end function h2p_pair_energy

    !> @brief Evaluate the embedded NeH+ two-body RKHS expansion.
    pure function nehp_pair_energy( distance ) result(energy)
        use chempeslib_neh2p_ccsdt_rkhs_parameters, only: nehp_coefficients, nehp_grid
        real(wp), intent(in) :: distance
        real(wp)             :: energy
        energy = pair_energy(distance, nehp_grid, nehp_coefficients)
    end function nehp_pair_energy

    !> @brief Evaluate one order-two reciprocal-power pair expansion with fourth-power decay.
    pure function pair_energy( distance, grid, coefficients ) result(energy)
        use chempeslib_rkhs, only: reciprocal_power_n2
        real(wp), intent(in) :: distance, grid(:), coefficients(:)
        real(wp)             :: energy
        integer              :: index
        energy = 0.0_wp
        do index=1, size(grid)
            energy = energy+coefficients(index)*reciprocal_power_n2(distance, grid(index), 4)
        enddo
    end function pair_energy
end module chempeslib_neh2p_rkhs_runtime
