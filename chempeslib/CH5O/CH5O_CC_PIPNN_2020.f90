! System:                        CH5O
! Functional form:               permutation-invariant polynomial neural network
! Common name:                   H + CH3OH CC PIP-NN 2020
! Reference:                     D. Lu, J. Behler, and J. Li, J. Phys. Chem. A 124, 5737-5745 (2020)
!                                DOI 10.1021/acs.jpca.0c04182
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              7
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable network parameters are embedded
! Notes:                         Global H + CH3OH abstraction surface; atom order H H H H H C O.

!> @brief Implement the CH5O_CC_PIPNN_2020 potential energy surface.
module chempeslib_ch5o_cc_pipnn_2020_pes
    use chempeslib_ch5o_cc_pipnn_2020_basis,      only: evaluate_basis
    use chempeslib_ch5o_cc_pipnn_2020_parameters, only: activation_function, alpha, hidden_1_biases, hidden_2_biases, &
        & hidden_hidden_weights, hidden_output_weights, input_hidden_weights, natom, nbasis, ndim, ninput, &
        & nscale, output_biases, scale_averages, scale_deltas, vpesmin
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CQPES energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = natom, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step, p, flat_gradient, &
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
                'CH5O_CC_PIPNN_2020 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,       only: all_pair_distances
        use chempeslib_neural_network, only: evaluate_two_hidden_network
        use chempeslib_status,         only: chempeslib_status_t
        use chempeslib_units,          only: hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: basis(0:nbasis-1), distances(ndim), inputs(ninput), relative_energy
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        call evaluate_basis(exp(-distances/(alpha)), basis)
        inputs = basis(1:ninput)
        call evaluate_two_hidden_network(inputs, scale_averages(1:ninput, 1), scale_deltas(1:ninput, 1), &
            & input_hidden_weights(:, :, 1), hidden_1_biases(:, 1), hidden_hidden_weights(:, :, 1), &
            & hidden_2_biases(:, 1), hidden_output_weights(:, 1, 1), output_biases(1, 1), activation_function, &
            & scale_averages(nscale, 1), scale_deltas(nscale, 1), relative_energy)
        values(1) = relative_energy+vpesmin*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_ch5o_cc_pipnn_2020_pes

!> @brief Expose CH5O_CC_PIPNN_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ch5o_cc_pipnn_2020_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms = 7, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
