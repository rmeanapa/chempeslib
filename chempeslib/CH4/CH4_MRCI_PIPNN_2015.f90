! System:                        CH4
! Functional form:               permutation-invariant polynomial neural network
! Common name:                   CH4 MRCI-F12 PIP-NN 2015
! Reference:                     M. Majumder et al., Mol. Phys. 113, 1823-1833 (2015)
!                                DOI 10.1080/00268976.2015.1015642
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable network parameters are embedded
! Notes:                         Full-dimensional methane surface; atom order H H H H C.

!> @brief Implement the CH4_MRCI_PIPNN_2015 potential energy surface.
module chempeslib_ch4_mrci_pipnn_2015_pes
    use chempeslib_ch4_mrci_pipnn_2015_basis,      only: evaluate_basis
    use chempeslib_ch4_mrci_pipnn_2015_parameters, only: activation_function, alpha, hidden_1_biases, hidden_2_biases, &
        & hidden_hidden_weights, hidden_output_weights, input_hidden_weights, natom, nbasis, ndim, ninput, &
        & network_count, nscale, output_biases, scale_averages, scale_deltas, vpesmin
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
                'CH4_MRCI_PIPNN_2015 provides energy and a numerical first derivative')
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
        integer  :: network
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        call evaluate_basis(exp(-distances/(alpha)), basis)
        inputs    = basis(1:ninput)
        values(1) = 0.0_wp
        do network=1, network_count
            call evaluate_two_hidden_network(inputs, scale_averages(1:ninput, network), &
                & scale_deltas(1:ninput, network), input_hidden_weights(:, :, network), &
                & hidden_1_biases(:, network), hidden_hidden_weights(:, :, network), &
                & hidden_2_biases(:, network), hidden_output_weights(:, 1, network), &
                & output_biases(1, network), activation_function, scale_averages(nscale, network), &
                & scale_deltas(nscale, network), relative_energy)
            values(1) = values(1)+relative_energy
        enddo
        values(1) = values(1)/real(network_count, wp)+vpesmin*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_ch4_mrci_pipnn_2015_pes

!> @brief Expose CH4_MRCI_PIPNN_2015 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ch4_mrci_pipnn_2015_pes, only: evaluate
    use chempeslib_kinds,                   only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
