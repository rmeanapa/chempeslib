! System:                        AgAuHm
! Functional form:               two-hidden-layer neural network of three internuclear distances
! Common name:                   AgAuH- neural-network surface
! Reference:                     J. Chen, AgAuH anion model release (2024)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released neural-network parameters are embedded
! Notes:                         Canonical atom order is H, Ag, Au; energy is returned in electronvolts.

!> @brief Evaluate the released neural-network surface for AgAuH-.
module chempeslib_agauhm_nn_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the AgAuH- energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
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
                'AgAuHm_NN_2024 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the AgAuH- fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            call energy_electronvolt(coordinates, values(1))
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate the released min--max network from H, Ag, Au Cartesian coordinates.
    subroutine energy_electronvolt( coordinates, energy )
        use chempeslib_agauhm_nn_parameters, only: hidden_1_biases, hidden_2_biases, hidden_hidden_weights, &
            & hidden_output_weights, input_hidden_weights, input_ranges, output_bias, output_range
        use chempeslib_geometry,       only: cartesian_distance
        use chempeslib_neural_network, only: evaluate_minmax_two_hidden_tanh_network
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: energy
        real(wp)              :: distances(3)
        distances(1) = cartesian_distance(coordinates(2,:), coordinates(3,:))
        distances(2) = cartesian_distance(coordinates(3,:), coordinates(1,:))
        distances(3) = cartesian_distance(coordinates(1,:), coordinates(2,:))
        call evaluate_minmax_two_hidden_tanh_network(distances, input_ranges(1, :), input_ranges(2, :), &
            & input_hidden_weights, hidden_1_biases, hidden_hidden_weights, hidden_2_biases, &
            & hidden_output_weights, output_bias, output_range(1), output_range(2), energy)
    end subroutine energy_electronvolt
end module chempeslib_agauhm_nn_2024_pes

!> @brief Expose AgAuHm_NN_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_agauhm_nn_2024_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
