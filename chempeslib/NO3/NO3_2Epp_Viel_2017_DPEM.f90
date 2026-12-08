! System:                        NO3
! Functional form:               two-state diabatic vibronic-coupling polynomial
! Common name:                   NO3 2E'' Viel 2017
! Reference:                     W. Eisfeld and A. Viel, J. Chem. Phys. 146, 034303 (2017),
!                                doi:10.1063/1.4973983
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 2
! Interface:                     DPEM
! Data file:                     none; released coefficients are embedded

!> @brief Expose the full-dimensional two-state NO3 diabatic surface through CHEMPESLIB.
module chempeslib_no3_2epp_viel_2017_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the NO3 diabatic matrix and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 2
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
                & 'NO3_2Epp_Viel_2017_DPEM provides a matrix and numerical first derivative')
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

    !> @brief Evaluate one N-O-O-O Cartesian geometry and flatten its diabatic matrix in electronvolts.
    subroutine evaluate_matrix_ev( coordinates, values, status )
        use chempeslib_no3_jcp2017_kernel, only: evaluate_no3_diabatic_hartree
        use chempeslib_status,             only: chempeslib_status_t
        use chempeslib_units,              only: bohr_to_angstrom, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: coordinates_bohr(0:3,3), matrix_hartree(2,2)
        if( status%failed() ) return
        coordinates_bohr(0,:)   = coordinates(1,:)/bohr_to_angstrom
        coordinates_bohr(1:3,:) = coordinates(2:4,:)/bohr_to_angstrom
        call evaluate_no3_diabatic_hartree(coordinates_bohr, matrix_hartree)
        values = reshape(matrix_hartree*hartree_to_electronvolt, [4])
    end subroutine evaluate_matrix_ev
end module chempeslib_no3_2epp_viel_2017_dpem_pes

!> @brief Provide the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_kinds,                       only: wp
    use chempeslib_no3_2epp_viel_2017_dpem_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 4, nstates = 2
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
