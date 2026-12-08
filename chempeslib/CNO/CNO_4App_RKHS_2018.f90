! System:                        CNO
! Functional form:               three-channel reproducing-kernel Hilbert-space interpolation
! Common name:                   CNO quartet A-double-prime RKHS 2018
! Reference:                     D. Koner, R. J. Bemish, and M. Meuwly,
!                                J. Chem. Phys. 149, 094305 (2018)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and asymptotic parameters are embedded
! Notes:                         Global quartet A-double-prime surface for C + NO, O + CN, and N + CO.

!> @brief Expose the CNO quartet A-double-prime RKHS potential.
module chempeslib_cno_4app_rkhs_2018_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the quartet A-double-prime energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_cno_rkhs_runtime, only: evaluate_cno_rkhs, surface_4app
        use chempeslib_status,           only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_cno_rkhs(x, igrad, surface_4app, p, g, d, status)
    end subroutine evaluate
end module chempeslib_cno_4app_rkhs_2018_pes

!> @brief Expose CNO_4App_RKHS_2018 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_cno_4app_rkhs_2018_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
