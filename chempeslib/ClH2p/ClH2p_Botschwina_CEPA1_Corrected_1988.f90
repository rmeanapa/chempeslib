! System:                        ClH2+
! Functional form:               symmetric internal-coordinate polynomial
! Common name:                   corrected Botschwina CEPA-1
! Reference:                     P. Botschwina, J. Chem. Soc., Faraday Trans. 2 84, 1263-1276 (1988)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded

!> @brief Evaluate the corrected Botschwina CEPA-1 chloronium potential.
module chempeslib_clh2p_botschwina_cepa1_corrected_1988_pes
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
                & 'ClH2p_Botschwina_CEPA1_Corrected_1988 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cl-H-Cl geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_clh2p_botschwina_support, only: evaluate_botschwina_internal
        use chempeslib_geometry,                 only: bond_angle, ordered_pair_distances
        use chempeslib_status,                   only: chempeslib_status_t
        use chempeslib_units,                    only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer, parameter :: first_atoms(2) = [1, 1], second_atoms(2) = [2, 3]
        real(wp)           :: angle, distances(2)
        if( status%failed() ) return
        call ordered_pair_distances(coordinates, first_atoms, second_atoms, distances)
        distances = distances*angstrom_to_bohr
        angle     = bond_angle(coordinates(2,:), coordinates(1,:), coordinates(3,:))
        call evaluate_botschwina_internal(distances(1), distances(2), angle, .true., values(1))
        values(1) = values(1)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_clh2p_botschwina_cepa1_corrected_1988_pes

!> @brief Expose ClH2p_Botschwina_CEPA1_Corrected_1988 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_clh2p_botschwina_cepa1_corrected_1988_pes, only: evaluate
    use chempeslib_kinds,                                     only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
