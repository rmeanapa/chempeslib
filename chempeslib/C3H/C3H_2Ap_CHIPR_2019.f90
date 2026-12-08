! System:                        C3H
! Functional form:               combined hyperbolic inverse-power representation
! Common name:                   ground-state C3H CHIPR
! Reference:                     C. M. R. Rocha and A. J. C. Varandas,
!                                Phys. Chem. Chem. Phys. 21, 24406-24418 (2019),
!                                doi:10.1039/C9CP04890A
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Global ground-state doublet surface for the
!                                C2 + CH to C3 + H reactive system.

!> @brief Evaluate the global ground-state doublet C3H CHIPR surface.
module chempeslib_c3h_2ap_chipr_2019_pes
    use chempeslib_c3h_rocha_chipr_support, only: evaluate_internal
    use chempeslib_kinds,                   only: wp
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
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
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
                'C3H_2Ap_CHIPR_2019 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cartesian geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: all_pair_distances
        use chempeslib_status,   only: chempeslib_status_t
        use chempeslib_units,    only: bohr_to_angstrom, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances(6)
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        call evaluate_internal(distances/bohr_to_angstrom, values(1))
        values(1) = values(1)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_c3h_2ap_chipr_2019_pes

!> @brief Expose C3H_2Ap_CHIPR_2019 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c3h_2ap_chipr_2019_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(4,3)
    real(wp), intent(out) :: p(1), g(1,4,3), d(1,1,4,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
