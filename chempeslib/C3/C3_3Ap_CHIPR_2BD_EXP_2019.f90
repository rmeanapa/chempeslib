! System:                        C3
! Functional form:               combined hyperbolic inverse-power representation
! Common name:                   triplet C3 CHIPR-2BD-EXP
! Reference:                     C. M. R. Rocha and A. J. C. Varandas,
!                                J. Phys. Chem. A 123, 8154-8169 (2019),
!                                doi:10.1021/acs.jpca.9b03194
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Experimentally adjusted C2 two-body diabats.

!> @brief Evaluate the experimental-two-body lowest-triplet C3 CHIPR surface.
module chempeslib_c3_3ap_chipr_2bd_exp_2019_pes
    use chempeslib_c3_rocha_chipr_support, only: evaluate_triplet_internal
    use chempeslib_kinds,                  only: wp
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
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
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
                'C3_3Ap_CHIPR_2BD_EXP_2019 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cartesian geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_internal_coordinates, only: prepare_legacy_triatomic_coordinates
        use chempeslib_status,               only: chempeslib_status_t
        use chempeslib_units,                only: hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distance_jacobian(3,9), distances(3)
        if( status%failed() ) return
        call prepare_legacy_triatomic_coordinates(coordinates, distances, distance_jacobian)
        call evaluate_triplet_internal(distances, .true., values(1))
        values(1) = values(1)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev
end module chempeslib_c3_3ap_chipr_2bd_exp_2019_pes

!> @brief Expose C3_3Ap_CHIPR_2BD_EXP_2019 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c3_3ap_chipr_2bd_exp_2019_pes, only: evaluate
    use chempeslib_kinds,                         only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
