! System:                        H4O
! Functional form:               permutation-invariant polynomial neural network
! Common name:                   H4O CC/MRCI PIP-NN 2022
! Reference:                     J. Li, Y. Liu, H. Guo, and J. Li, Phys. Chem. Chem. Phys. 24, 27548-27557 (2022)
!                                DOI 10.1039/D2CP04521D
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable network parameters are embedded
! Notes:                         Full-dimensional H2 + H2O hydrogen-exchange surface; atom order H H H H O.

!> @brief Implement the H4O_CC_MRCI_PIPNN_2022 potential energy surface.
module chempeslib_h4o_cc_mrci_pipnn_2022_pes
    use chempeslib_h4o_cc_mrci_pipnn_2022_basis,      only: evaluate_basis
    use chempeslib_h4o_cc_mrci_pipnn_2022_parameters, only: activation_function, alpha, hidden_1_biases, hidden_2_biases, &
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
                'H4O_CC_MRCI_PIPNN_2022 provides energy and a numerical first derivative')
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
end module chempeslib_h4o_cc_mrci_pipnn_2022_pes

!> @brief Expose H4O_CC_MRCI_PIPNN_2022 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h4o_cc_mrci_pipnn_2022_pes, only: evaluate
    use chempeslib_kinds,                      only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
