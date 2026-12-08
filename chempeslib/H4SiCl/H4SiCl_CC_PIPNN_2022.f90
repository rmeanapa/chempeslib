! System:                        H4SiCl
! Functional form:               permutation-invariant polynomial neural network
! Common name:                   Cl + SiH4 CC PIP-NN 2022
! Reference:                     X. Xu and J. Li, J. Phys. Chem. A 126, 6456-6466 (2022)
!                                DOI 10.1021/acs.jpca.2c05417
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              6
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable network parameters are embedded
! Notes:                         Global Cl + SiH4 abstraction surface; atom order H H H H Si Cl.

!> @brief Implement the H4SiCl_CC_PIPNN_2022 potential energy surface.
module chempeslib_h4sicl_cc_pipnn_2022_pes
    use chempeslib_h4sicl_cc_pipnn_2022_basis,      only: evaluate_basis
    use chempeslib_h4sicl_cc_pipnn_2022_parameters, only: activation_function, alpha, hidden_1_biases, hidden_2_biases, &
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
                'H4SiCl_CC_PIPNN_2022 provides energy and a numerical first derivative')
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
        real(wp), parameter :: published_morse_length_angstrom = 0.5291772_wp
        real(wp)            :: basis(0:nbasis-1), distances(ndim), inputs(ninput), relative_energy
        integer             :: network
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        call evaluate_basis(exp(-distances/(alpha*published_morse_length_angstrom)), basis)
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
end module chempeslib_h4sicl_cc_pipnn_2022_pes

!> @brief Expose H4SiCl_CC_PIPNN_2022 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h4sicl_cc_pipnn_2022_pes, only: evaluate
    use chempeslib_kinds,                    only: wp
    implicit none
    integer, parameter    :: natoms = 6, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
