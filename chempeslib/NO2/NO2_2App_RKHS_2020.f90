! System:                        NO2
! Functional form:               three-channel reproducing-kernel Hilbert-space interpolation
! Common name:                   NO2 doublet A-double-prime RKHS 2020
! Reference:                     J. C. San Vicente Veliz, D. Koner, M. Schwilk,
!                                R. J. Bemish, and M. Meuwly, arXiv:1911.04792
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and asymptotic parameters are embedded
! Notes:                         Global doublet A-double-prime surface for N + O2 and O + NO.

!> @brief Expose the NO2 doublet A-double-prime RKHS potential.
module chempeslib_no2_2app_rkhs_2020_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the doublet A-double-prime energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_no2_rkhs_runtime, only: evaluate_no2_rkhs, surface_2app
        use chempeslib_status,           only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_no2_rkhs(x, igrad, surface_2app, p, g, d, status)
    end subroutine evaluate
end module chempeslib_no2_2app_rkhs_2020_pes

!> @brief Expose NO2_2App_RKHS_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_no2_2app_rkhs_2020_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
