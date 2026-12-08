! System:                        ClH6NO (NH3--HCl--H2O)
! Functional form:               fundamental-invariant neural network
! Common name:                   NH3_HCl_H2O_FI_NN_2026
! Reference:                     wsmrt33/NH3-HCl_hydrate_PES release,
!                                revision 8efa4988e288d12e4b54f0d9173c507726c4ad8f
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              9
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released network parameters are embedded

!> @brief Evaluate the full-dimensional NH3--HCl--H2O FI-NN potential.
module chempeslib_nh3_hcl_h2o_fi_nn_2026_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return relative energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        use chempeslib_units,             only: bohr_to_angstrom
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 9, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-3_wp*bohr_to_angstrom
        real(wp)            :: flat_gradient(1,3*natoms)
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
                & 'NH3_HCl_H2O_FI_NN_2026 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cartesian geometry and return relative energy in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_nh3_hcl_h2o_fi_basis,         only: evaluate_basis
        use chempeslib_nh3_hcl_h2o_fi_nn_parameters, only: decay_length, hidden_1_biases, hidden_2_biases, &
            & hidden_hidden_weights, hidden_output_weights, input_count, input_hidden_weights, &
            & input_maxima, input_minima, output_bias, output_maximum, output_minimum, pair_count
        use chempeslib_geometry,       only: all_pair_distances
        use chempeslib_neural_network, only: evaluate_minmax_two_hidden_tanh_network
        use chempeslib_status,         only: chempeslib_status_t
        use chempeslib_units,          only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: coordinates_bohr(size(coordinates, 1),3), distances(pair_count)
        real(wp) :: invariants(0:input_count-1), pair_variables(0:pair_count-1)
        real(wp) :: relative_energy_hartree
        if( status%failed() ) return
        coordinates_bohr = coordinates*angstrom_to_bohr
        call all_pair_distances(coordinates_bohr, distances)
        pair_variables = exp(-distances/decay_length)
        call evaluate_basis(pair_variables, invariants)
        call evaluate_minmax_two_hidden_tanh_network(invariants, input_minima, input_maxima, &
            & input_hidden_weights, hidden_1_biases, hidden_hidden_weights, hidden_2_biases, &
            & hidden_output_weights, output_bias, output_minimum, output_maximum, relative_energy_hartree)
        values(1) = relative_energy_hartree*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_nh3_hcl_h2o_fi_nn_2026_pes

!> @brief Expose NH3_HCl_H2O_FI_NN_2026 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_nh3_hcl_h2o_fi_nn_2026_pes, only: evaluate
    use chempeslib_kinds,                      only: wp
    implicit none
    integer, parameter    :: natoms = 9, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
