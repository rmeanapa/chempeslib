! System:                        SiC2
! Functional form:               combined hyperbolic inverse-power representation
! Common name:                   ground-state SiC2 CHIPR
! Reference:                     C. M. R. Rocha, H. Linnartz, and A. J. C. Varandas,
!                                J. Chem. Phys. 157, 084119 (2022),
!                                doi:10.1063/5.0096364
! Number of derivatives:         1 (analytic)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Global lowest-singlet surface with C-C, C-Si,
!                                and three-body CHIPR terms.

!> @brief Evaluate the global ground-state SiC2 CHIPR surface.
module chempeslib_sic2_1ap_chipr_2022_pes
    use chempeslib_internal_coordinates, only: finalize_legacy_triatomic_surface, &
        & prepare_legacy_triatomic_coordinates
    use chempeslib_kinds,                    only: wp
    use chempeslib_sic2_rocha_chipr_support, only: evaluate_internal
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return energy and the optional analytic Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status, only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        real(wp)              :: distance_jacobian(3,9), distances_bohr(3)
        real(wp)              :: energy_hartree, internal_gradient(3)
        call prepare_legacy_triatomic_coordinates(x, distances_bohr, distance_jacobian)
        call evaluate_internal(distances_bohr, energy_hartree, igrad == 1, internal_gradient)
        call finalize_legacy_triatomic_surface(igrad, energy_hartree, internal_gradient, &
            & distance_jacobian, p, g, d)
    end subroutine evaluate
end module chempeslib_sic2_1ap_chipr_2022_pes

!> @brief Expose SiC2_1Ap_CHIPR_2022 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                   only: wp
    use chempeslib_sic2_1ap_chipr_2022_pes, only: evaluate
    implicit none
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(3,3)
    real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
