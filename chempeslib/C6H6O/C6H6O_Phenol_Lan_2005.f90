! System:                        C6H6O
! Functional form:               two-coordinate analytic diabatic Hamiltonian
! Common name:                   Lan--Domcke phenol model
! Reference:                     Z. Lan et al., J. Chem. Phys. 122, 224315 (2005)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              13
! Number of electronic surfaces: 3
! Interface:                     PES
! Data file:                     none; all published constants are embedded
! Notes:                         Depends on O--H distance and C--C--O--H dihedral only

!> @brief Expose the three ordered adiabatic energies of the reduced phenol Hamiltonian.
module chempeslib_c6h6o_phenol_lan_2005_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate adiabatic energies and optional centered finite-difference gradients.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_phenol_lan_2005,   only: evaluate_adiabatic_values_ev
        use chempeslib_status,            only: chempeslib_status_t
        integer, parameter    :: natoms = 13, nstates = 3
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
        integer             :: atom, direction, state
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call status%clear()
        if( igrad == 0 )then
            call evaluate_adiabatic_values_ev(x, p, status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_adiabatic_values_ev, x, step, p, flat_gradient, status)
            if( .not. status%failed() )then
                do state=1, nstates
                    do atom=1, natoms
                        do direction=1, 3
                            g(state,atom,direction) = flat_gradient(state,3*(atom-1)+direction)
                        enddo
                    enddo
                enddo
            endif
        endif
    end subroutine evaluate
end module chempeslib_c6h6o_phenol_lan_2005_pes

!> @brief Provide the Python-facing phenol PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c6h6o_phenol_lan_2005_pes, only: evaluate
    use chempeslib_kinds,                     only: wp
    implicit none
    integer, parameter    :: natoms = 13, nstates = 3
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
