! System:                        C6H6O
! Functional form:               two-coordinate analytic diabatic Hamiltonian
! Common name:                   Lan--Domcke phenol model
! Reference:                     Z. Lan et al., J. Chem. Phys. 122, 224315 (2005)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              13
! Number of electronic surfaces: 3
! Interface:                     DPEM
! Data file:                     none; all published constants are embedded
! Notes:                         Depends on O--H distance and C--C--O--H dihedral only

!> @brief Expose the three-state diabatic phenol Hamiltonian and its Cartesian gradient.
module chempeslib_c6h6o_phenol_lan_2005_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the diabatic matrix and optional centered finite-difference gradient.
    subroutine evaluate( x, igrad, u, ug )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_phenol_lan_2005,   only: evaluate_diabatic_flat_ev, evaluate_diabatic_matrix_ev
        use chempeslib_status,            only: chempeslib_status_t
        integer, parameter    :: natoms = 13, nstates = 3
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates*nstates,3*natoms), flat_values(nstates*nstates)
        integer             :: atom, direction, first_state, second_state, value_index
        u = 0.0_wp; ug = 0.0_wp
        call status%clear()
        if( igrad == 0 )then
            call evaluate_diabatic_matrix_ev(x, u, status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_diabatic_flat_ev, x, step, flat_values, &
                & flat_gradient, status)
            if( .not. status%failed() )then
                u = reshape(flat_values, [nstates, nstates])
                do second_state=1, nstates
                    do first_state=1, nstates
                        value_index = first_state+nstates*(second_state-1)
                        do atom=1, natoms
                            do direction=1, 3
                                ug(first_state,second_state,atom,direction) = flat_gradient(value_index,3*(atom-1)+ &
                                    & direction)
                            enddo
                        enddo
                    enddo
                enddo
            endif
        endif
    end subroutine evaluate
end module chempeslib_c6h6o_phenol_lan_2005_dpem_pes

!> @brief Provide the Python-facing phenol DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_c6h6o_phenol_lan_2005_dpem_pes, only: evaluate
    use chempeslib_kinds,                          only: wp
    implicit none
    integer, parameter    :: natoms = 13, nstates = 3
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
