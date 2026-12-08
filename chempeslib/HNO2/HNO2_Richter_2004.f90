! System:                        HNO2
! Functional form:               six-dimensional valence-coordinate polynomial
! Common name:                   HONO Richter 2004
! Reference:                     F. Richter, M. Hochlaf, P. Rosmus, F. Gatti, and H.-D. Meyer,
!                                J. Chem. Phys. 120, 1306-1317 (2004), doi:10.1063/1.1633267
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released coefficients are embedded

!> @brief Expose the full-dimensional Richter HONO surface through the CHEMPESLIB contract.
module chempeslib_hno2_richter_2004_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the HONO energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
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
                & 'HNO2_Richter_2004 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one O-N-H-O Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_hono_polynomial,      only: evaluate_hono_internal
        use chempeslib_internal_coordinates, only: chain_tetratomic_coordinates
        use chempeslib_status,               only: chempeslib_status_t
        use chempeslib_units,                only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: chain_coordinates(6), fit_coordinates(6)
        if( status%failed() ) return
        call chain_tetratomic_coordinates(coordinates, 1, 2, 3, 4, chain_coordinates)
        fit_coordinates    = chain_coordinates
        fit_coordinates(1) = chain_coordinates(1)*angstrom_to_bohr
        fit_coordinates(2) = chain_coordinates(2)*angstrom_to_bohr
        fit_coordinates(4) = chain_coordinates(4)*angstrom_to_bohr
        call evaluate_hono_internal(fit_coordinates, values(1))
        values(1) = values(1)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_hno2_richter_2004_pes

!> @brief Provide the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hno2_richter_2004_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
