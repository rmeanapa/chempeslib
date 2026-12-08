! System:                        N3p
! Functional form:               reproducing-kernel Hilbert-space interpolation
! Common name:                   N3+ CCSD(T)-F12b/aVTZ-F12 2020
! Reference:                     D. Koner, M. Schwilk, S. Patra, E. J. Bieske,
!                                and M. Meuwly, arXiv:2004.12404 (2020)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and asymptotic parameters are embedded
! Notes:                         Ground-state reactive N+ + N2 surface.

!> @brief Bind the CCSD(T)-F12b/aVTZ-F12 N3+ fit to the shared RKHS runtime.
module chempeslib_n3p_ccsdt_f12b_avtz_2020_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CCSD(T)-F12b/aVTZ-F12 energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_n3p_ccsdt_f12b_avtz_parameters, only: angular_grid, asymptotic_coefficients, asymptotic_grid, &
            & coefficients, first_decay_power, first_radial_grid, second_decay_power, second_radial_grid
        use chempeslib_n3p_rkhs_runtime, only: evaluate_n3p_rkhs
        use chempeslib_status,           only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_n3p_rkhs(x, igrad, p, g, d, angular_grid, first_radial_grid, second_radial_grid, coefficients, &
            & first_decay_power, second_decay_power, asymptotic_grid, asymptotic_coefficients, status)
    end subroutine evaluate
end module chempeslib_n3p_ccsdt_f12b_avtz_2020_pes

!> @brief Expose N3p_CCSDT_F12b_aVTZ_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_n3p_ccsdt_f12b_avtz_2020_pes, only: evaluate
    use chempeslib_kinds,                        only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
