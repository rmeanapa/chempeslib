! System:                        N2O
! Functional form:               three-channel reproducing-kernel Hilbert-space interpolation
! Common name:                   N2O triplet A-prime RKHS 2020
! Reference:                     D. Koner, J. C. San Vicente Veliz, R. J. Bemish,
!                                and M. Meuwly, Phys. Chem. Chem. Phys. 22, 18488-18498 (2020)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and asymptotic parameters are embedded
! Notes:                         Global triplet A-prime surface for N + NO and O + N2.

!> @brief Expose the 2020 N2O triplet A-prime RKHS potential.
module chempeslib_n2o_3ap_rkhs_2020_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the triplet A-prime energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_n2o_rkhs_runtime, only: evaluate_n2o_rkhs, surface_3ap
        use chempeslib_status,           only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_n2o_rkhs(x, igrad, surface_3ap, p, g, d, status)
    end subroutine evaluate
end module chempeslib_n2o_3ap_rkhs_2020_pes

!> @brief Expose N2O_3Ap_RKHS_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_n2o_3ap_rkhs_2020_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
