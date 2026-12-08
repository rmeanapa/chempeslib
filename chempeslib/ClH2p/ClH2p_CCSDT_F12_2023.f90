! System:                        ClH2+
! Functional form:               symmetric internal-coordinate polynomial
! Common name:                   ClH2+ CCSD(T)-F12
! Reference:                     K. M. R. Afansounoudji, R. Issa, K. Sodoga, and D. Lauvergnat,
!                                ChemRxiv (2023), doi:10.26434/chemrxiv-2023-b4hhm
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released coefficients are embedded

!> @brief Evaluate the ClH2+ CCSD(T)-F12b/cc-pVTZ-F12 potential energy surface.
module chempeslib_clh2p_ccsdt_f12_2023_pes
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
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,9)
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
                & 'ClH2p_CCSDT_F12_2023 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cl-H-H Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_clh2p_ccsdt_f12_parameters, only: coefficients, exponents, reference_coordinates
        use chempeslib_geometry,                   only: bond_angle, ordered_pair_distances
        use chempeslib_polynomials,                only: evaluate_shifted_polynomial
        use chempeslib_status,                     only: chempeslib_status_t
        use chempeslib_units,                      only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer, parameter  :: first_atoms(2)   = [1, 1], second_atoms(2) = [2, 3]
        real(wp), parameter :: reference_energy = -460.59052688_wp
        real(wp)            :: distances(2), symmetric_coordinates(3)
        if( status%failed() ) return
        call ordered_pair_distances(coordinates, first_atoms, second_atoms, distances)
        distances                = distances*angstrom_to_bohr
        symmetric_coordinates(1) = bond_angle(coordinates(2,:), coordinates(1,:), coordinates(3,:))
        symmetric_coordinates(2) = 0.5_wp*(distances(1)+distances(2))
        symmetric_coordinates(3) = 0.5_wp*(distances(1)-distances(2))
        values(1) = (reference_energy+evaluate_shifted_polynomial(symmetric_coordinates, reference_coordinates, &
            & exponents, coefficients))*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_clh2p_ccsdt_f12_2023_pes

!> @brief Expose ClH2p_CCSDT_F12_2023 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_clh2p_ccsdt_f12_2023_pes, only: evaluate
    use chempeslib_kinds,                    only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
