! System:                        H2Sp
! Functional form:               two-state diabatic neural network
! Common name:                   H2S+ 2QApp NN
! Reference:                     J. Phys. Chem. A (2025), doi:10.1021/acs.jpca.5c00013
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 2
! Interface:                     DPEM
! Data file:                     none; released weights and biases are embedded
! Notes:                         Two-state diabatic matrix for H2S+ photodissociation dynamics

!> @brief Evaluate the 2025 two-state H2S+ diabatic neural-network model.
module chempeslib_h2sp_2qapp_nn_2025_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the diabatic matrix and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 2
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates*nstates,3*natoms), values(nstates*nstates)
        integer             :: atom, direction, state_i, state_j, value_index
        u = 0.0_wp; ug = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_matrix_ev(x, values, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_matrix_ev, x, step, values, flat_gradient, &
                & evaluation_status)
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'H2Sp_2QApp_NN_2025_DPEM provides a matrix and numerical first derivative')
        endif
        if( .not. evaluation_status%failed() )then
            u = reshape(values, [nstates, nstates])
            if( igrad == 1 )then
                do state_j=1, nstates
                    do state_i=1, nstates
                        value_index = state_i+(state_j-1)*nstates
                        do atom=1, natoms
                            do direction=1, 3
                                ug(state_i,state_j,atom,direction) = flat_gradient(value_index,3*(atom-1)+direction)
                            enddo
                        enddo
                    enddo
                enddo
            endif
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one S-H-H geometry as a flattened electronvolt diabatic matrix.
    subroutine evaluate_matrix_ev( coordinates, values, status )
        use chempeslib_geometry,                      only: all_pair_distances
        use chempeslib_h2sp_2qapp_nn_2025_parameters, only: hidden_1_biases, hidden_2_biases, &
            & hidden_output_weights, hidden_weights, input_hidden_weights, output_biases
        use chempeslib_status, only: chempeslib_status_t, status_numerical_error
        use chempeslib_units,  only: bohr_to_angstrom
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances(3), distances_bohr(3), features(3), hidden_1(45), hidden_2(45)
        real(wp) :: matrix(2,2), midpoint_distance, orientation, output(3)
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        distances_bohr = distances/bohr_to_angstrom
        midpoint_distance = sqrt(max(0.0_wp, 0.5_wp*distances_bohr(1)**2+ 0.5_wp*distances_bohr(2)**2-0.25_wp* &
            & distances_bohr(3)**2))
        if( midpoint_distance <= sqrt(tiny(1.0_wp)) .or. any(distances_bohr <= sqrt(tiny(1.0_wp))) )then
            call status%set(status_numerical_error, 'H2S+ diabatic coordinates are singular')
            values = 0.0_wp
            return
        endif
        features(1) = 1.0_wp/distances_bohr(1)+1.0_wp/distances_bohr(2)
        features(2) = sqrt(1.0_wp/distances_bohr(1)**2+1.0_wp/distances_bohr(2)**2)
        features(3) = 1.0_wp/distances_bohr(3)
        orientation = (midpoint_distance**2+0.25_wp*distances_bohr(3)**2-distances_bohr(1)**2)/ (midpoint_distance* &
            & distances_bohr(3))
        hidden_1    = tanh(hidden_1_biases+matmul(input_hidden_weights, features))
        hidden_2    = tanh(hidden_2_biases+matmul(hidden_weights, hidden_1))
        output      = output_biases+matmul(hidden_output_weights, hidden_2)
        matrix(1,1) = output(1); matrix(2,2) = output(2)
        matrix(1,2) = output(3)*orientation; matrix(2,1) = matrix(1,2)
        values      = reshape(matrix, [4])
    end subroutine evaluate_matrix_ev
end module chempeslib_h2sp_2qapp_nn_2025_dpem_pes

!> @brief Expose H2Sp_2QApp_NN_2025_DPEM through the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_h2sp_2qapp_nn_2025_dpem_pes, only: evaluate
    use chempeslib_kinds,                       only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 2
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
