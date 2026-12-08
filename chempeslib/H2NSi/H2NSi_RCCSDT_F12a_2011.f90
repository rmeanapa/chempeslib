! System:                        H2NSi
! Functional form:               six-dimensional valence-coordinate polynomial
! Common name:                   H2NSi F12a
! Reference:                     D. Lauvergnat, M. L. Senent, L. Jutier, and M. Hochlaf,
!                                J. Chem. Phys. 135, 074301 (2011), doi:10.1063/1.3624563
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released coefficients are embedded

!> @brief Evaluate the H2NSi RCCSD(T)-F12a/cc-pVTZ-F12 potential energy surface.
module chempeslib_h2nsi_rccsdt_f12a_2011_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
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
        real(wp)            :: flat_gradient(1,12)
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
                & 'H2NSi_RCCSDT_F12a_2011 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one N-Si-H-H Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_h2nsi_f12a_parameters, only: coefficients, exponents, reference_coordinates
        use chempeslib_internal_coordinates,  only: branched_tetratomic_coordinates
        use chempeslib_polynomials,           only: evaluate_shifted_polynomial
        use chempeslib_status,                only: chempeslib_status_t
        use chempeslib_units,                 only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: fit_coordinates(6), internal_coordinates(6)
        if( status%failed() ) return
        call branched_tetratomic_coordinates(coordinates, 1, 2, 3, 4, internal_coordinates)
        internal_coordinates([1,2,4]) = internal_coordinates([1,2,4])*angstrom_to_bohr
        fit_coordinates               = internal_coordinates([2,4,1,3,5,6])
        values(1) = evaluate_shifted_polynomial(fit_coordinates, reference_coordinates, exponents, coefficients)* &
            & hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_h2nsi_rccsdt_f12a_2011_pes

!> @brief Expose H2NSi_RCCSDT_F12a_2011 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2nsi_rccsdt_f12a_2011_pes, only: evaluate
    use chempeslib_kinds,                      only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
