! System:                        C4H4N2O2
! Functional form:               four-state vibronic-coupling Hamiltonian
! Common name:                   Uracil cation VCM
! Reference:                     M. Assmann, H. Koppel, and S. Matsika,
!                                J. Phys. Chem. A 119, 866-875 (2015), doi:10.1021/jp512221x
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              12
! Number of electronic surfaces: 4
! Interface:                     DPEM
! Data file:                     none; released normal modes and fit parameters are embedded
! Notes:                         Local vibronic model around the released reference geometry

!> @brief Implement the four-state Cartesian uracil-cation vibronic Hamiltonian.
module chempeslib_c4h4n2o2_uracil_vcm_2015_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the uracil diabatic matrix and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 12, nstates = 4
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
                & 'C4H4N2O2_Uracil_VCM_2015_DPEM provides a matrix and numerical first derivative')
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

    !> @brief Evaluate one C-C-N-C-N-C-O-O-H-H-H-H geometry as a flattened matrix in electronvolts.
    subroutine evaluate_matrix_ev( coordinates, values, status )
        use chempeslib_geometry,              only: flatten_cartesian_coordinates
        use chempeslib_status,                only: chempeslib_status_t
        use chempeslib_units,                 only: coordinates_to_bohr, hartree_to_electronvolt
        use chempeslib_uracil_vcm_parameters, only: coordinate_mass_au, coupling_electronvolt, &
            & frequency_hartree, linear_electronvolt, morse_center, morse_depth_electronvolt, morse_exponent, &
            & morse_offset_electronvolt, normal_mode_transformation, published_electronvolt_to_hartree, &
            & quadratic_electronvolt, quartic_electronvolt, reference_cartesian_bohr, state_energy_electronvolt, &
            & uracil_atom_count, uracil_mode_count, uracil_state_count
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: coordinates_bohr(uracil_atom_count,3), displacement(uracil_mode_count)
        real(wp) :: matrix_hartree(uracil_state_count,uracil_state_count), modes(uracil_mode_count)
        real(wp) :: exponential
        integer  :: mode, state_i, state_j
        if( status%failed() ) return
        call coordinates_to_bohr(coordinates, coordinates_bohr)
        call flatten_cartesian_coordinates(coordinates_bohr, displacement)
        displacement = sqrt(coordinate_mass_au)*(displacement-reference_cartesian_bohr)
        modes        = 0.0_wp
        do mode=1, uracil_mode_count
            modes(mode) = sqrt(frequency_hartree(mode))*dot_product(normal_mode_transformation(:, mode), displacement)
        enddo
        matrix_hartree = 0.0_wp
        do state_i=1, uracil_state_count
            matrix_hartree(state_i,state_i) = state_energy_electronvolt(state_i)*published_electronvolt_to_hartree
            do mode=29, 33
                matrix_hartree(state_i,state_i) = matrix_hartree(state_i,state_i)+ 0.5_wp*frequency_hartree(mode)* &
                    & modes(mode)**2
            enddo
            do mode=34, 36
                exponential = exp(morse_exponent(state_i, mode)*(modes(mode)-morse_center(state_i, mode)))
                matrix_hartree(state_i,state_i) = matrix_hartree(state_i,state_i)+published_electronvolt_to_hartree* &
                    & (morse_depth_electronvolt(state_i, mode)*(exponential-1.0_wp)**2+ &
                    & morse_offset_electronvolt(state_i, mode))
            enddo
            matrix_hartree(state_i,state_i) = matrix_hartree(state_i,state_i)+published_electronvolt_to_hartree* &
                & (dot_product(linear_electronvolt(state_i, :), modes)+ 0.5_wp* &
                & dot_product(quadratic_electronvolt(state_i, :), modes**2)+ dot_product(quartic_electronvolt(state_i, &
                & :), modes**4)/24.0_wp)
            do state_j=state_i+1, uracil_state_count
                matrix_hartree(state_i,state_j) = published_electronvolt_to_hartree* &
                    & dot_product(coupling_electronvolt(state_i, state_j, :), modes)
                matrix_hartree(state_j,state_i) = matrix_hartree(state_i,state_j)
            enddo
        enddo
        values = reshape(matrix_hartree*hartree_to_electronvolt, [uracil_state_count**2])
    end subroutine evaluate_matrix_ev
end module chempeslib_c4h4n2o2_uracil_vcm_2015_dpem_pes

!> @brief Provide the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_c4h4n2o2_uracil_vcm_2015_dpem_pes, only: evaluate
    use chempeslib_kinds,                             only: wp
    implicit none
    integer, parameter    :: natoms = 12, nstates = 4
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
