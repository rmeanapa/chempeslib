!> @brief Adapt the released N3+ RKHS family to the shared Cartesian contract.
module chempeslib_n3p_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_n3p_rkhs

    contains

    !> @brief Evaluate one immutable N3+ RKHS parameterization and optional numerical gradient.
    subroutine evaluate_n3p_rkhs( x, igrad, p, g, d, angular_grid, first_radial_grid, second_radial_grid, &
            coefficients, first_decay_power, second_decay_power, asymptotic_grid, asymptotic_coefficients, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad, first_decay_power, second_decay_power
        real(wp), intent(in)  :: x(natoms,3), angular_grid(:), first_radial_grid(:), second_radial_grid(:)
        real(wp), intent(in)  :: coefficients(:), asymptotic_grid(:), asymptotic_coefficients(:)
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
                'N3+ RKHS surfaces provide energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the selected N3+ fit in the CHEMPESLIB electronvolt contract.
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
            values(1) = n3p_energy_hartree(distances, angular_grid, first_radial_grid, second_radial_grid, &
                & coefficients, first_decay_power, second_decay_power, asymptotic_grid, asymptotic_coefficients)* &
                & hartree_to_electronvolt
        end subroutine evaluate_energy_ev
    end subroutine evaluate_n3p_rkhs

    !> @brief Evaluate one permutation-invariant released N3+ RKHS fit in hartree.
    pure function n3p_energy_hartree( distances, angular_grid, first_radial_grid, second_radial_grid, coefficients, &
            first_decay_power, second_decay_power, asymptotic_grid, asymptotic_coefficients ) result(energy)
        use chempeslib_constants, only: PI
        use chempeslib_rkhs,      only: evaluate_ts2_rp2_3d, reciprocal_power_n2
        real(wp), intent(in) :: distances(3), angular_grid(:), first_radial_grid(:), second_radial_grid(:)
        real(wp), intent(in) :: coefficients(:), asymptotic_grid(:), asymptotic_coefficients(:)
        integer, intent(in)  :: first_decay_power, second_decay_power
        real(wp)             :: energy
        real(wp)             :: asymptotic_energy, derivative(3), jacobi_distance, jacobi_distance_squared
        real(wp)             :: cosine_theta, ordered_distances(3), point(3), theta
        integer              :: index
        ordered_distances = distances
        call sort_three_ascending(ordered_distances)
        jacobi_distance_squared = 0.5_wp*(ordered_distances(2)**2+ordered_distances(3)**2) - 0.25_wp* &
            & ordered_distances(1)**2
        if( minval(ordered_distances) < 1.1_wp .or. sum(ordered_distances) < 4.5_wp .or. &
            jacobi_distance_squared <= tiny(1.0_wp) )then
        energy = 0.25_wp
        return
        endif
        jacobi_distance = sqrt(jacobi_distance_squared)
        cosine_theta = (jacobi_distance_squared+0.25_wp*ordered_distances(1)**2-ordered_distances(2)**2)/ &
            & (jacobi_distance*ordered_distances(1))
        cosine_theta = min(1.0_wp, max(-1.0_wp, cosine_theta))
        theta        = acos(cosine_theta)
        if( theta > PI/3.0_wp )then
            energy = 0.25_wp
            return
        endif
        point = [(1.0_wp-cosine_theta)/2.0_wp, jacobi_distance, ordered_distances(1)]
        call evaluate_ts2_rp2_3d(point, angular_grid, first_radial_grid, second_radial_grid, coefficients, &
            & first_decay_power, second_decay_power, energy, derivative)
        asymptotic_energy = 0.0_wp
        do index=1, size(asymptotic_grid)
            asymptotic_energy = asymptotic_energy+asymptotic_coefficients(index)* &
                & reciprocal_power_n2(ordered_distances(1), asymptotic_grid(index), 6)
        enddo
        energy = min(0.25_wp, energy+asymptotic_energy)
    end function n3p_energy_hartree

    !> @brief Sort the three equivalent N-N distances into the released symmetry wedge.
    pure subroutine sort_three_ascending( values )
        real(wp), intent(inout) :: values(3)
        real(wp)                :: temporary
        if( values(1) > values(2) )then
            temporary = values(1); values(1) = values(2); values(2) = temporary
        endif
        if( values(2) > values(3) )then
            temporary = values(2); values(2) = values(3); values(3) = temporary
        endif
        if( values(1) > values(2) )then
            temporary = values(1); values(1) = values(2); values(2) = temporary
        endif
    end subroutine sort_three_ascending
end module chempeslib_n3p_rkhs_runtime
