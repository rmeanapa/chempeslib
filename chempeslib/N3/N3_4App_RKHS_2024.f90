! System:                        N3
! Functional form:               three-channel reproducing-kernel Hilbert-space interpolation
! Common name:                   N3 quartet A-double-prime RKHS 2024
! Reference:                     J. Wang, J. C. San Vicente Veliz, and M. Meuwly,
!                                J. Phys. Chem. A 128, 8322-8332 (2024)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and asymptotic parameters are embedded
! Notes:                         Global quartet A-double-prime surface for N + N2.

!> @brief Expose the 2024 neutral N3 quartet RKHS potential.
module chempeslib_n3_4app_rkhs_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the neutral N3 quartet RKHS energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_n3_4app_rkhs_runtime, only: evaluate_n3_4app_rkhs
        use chempeslib_status,               only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_n3_4app_rkhs(x, igrad, p, g, d, status)
    end subroutine evaluate
end module chempeslib_n3_4app_rkhs_2024_pes

!> @brief Expose N3_4App_RKHS_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_n3_4app_rkhs_2024_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
