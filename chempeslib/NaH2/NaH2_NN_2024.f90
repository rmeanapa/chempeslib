! System:                        NaH2
! Functional form:               symmetry-adapted neural network
! Common name:                   NaH2 NN
! Reference:                     Molecules 29, 4871 (2024)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released weights and biases are embedded
! Notes:                         Global ground-state reactive Na + H2 surface

!> @brief Evaluate the 2024 global NaH2 neural-network surface.
module chempeslib_nah2_nn_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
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
                do atom=1, 3
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'NaH2_NN_2024 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Na-H-H geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,                only: all_pair_distances
        use chempeslib_nah2_nn_2024_parameters, only: hidden_1_biases, hidden_2_biases, &
            & hidden_output_weights, hidden_weights, input_hidden_weights, input_maxima, input_minima, &
            & output_bias, output_maximum, output_minimum
        use chempeslib_status, only: chempeslib_status_t
        use chempeslib_units,  only: bohr_to_angstrom, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances(3), features(3), hidden_1(15), hidden_2(15), morse(3), scaled_output
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        morse         = exp(-0.2_wp*distances/bohr_to_angstrom)
        features(1)   = 0.5_wp*(morse(1)+morse(2))
        features(2)   = morse(1)*morse(2)
        features(3)   = morse(3)
        features      = 2.0_wp*(features-input_minima)/(input_maxima-input_minima)-1.0_wp
        hidden_1      = tanh(hidden_1_biases+matmul(input_hidden_weights, features))
        hidden_2      = tanh(hidden_2_biases+matmul(hidden_weights, hidden_1))
        scaled_output = output_bias+dot_product(hidden_output_weights, hidden_2)
        values(1) = (0.5_wp*(scaled_output+1.0_wp)*(output_maximum-output_minimum)+output_minimum)* &
            & hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_nah2_nn_2024_pes

!> @brief Expose NaH2_NN_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,            only: wp
    use chempeslib_nah2_nn_2024_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
