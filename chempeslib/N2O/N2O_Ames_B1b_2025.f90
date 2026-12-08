! System:                        N2O
! Functional form:               damped internal-coordinate polynomial with dissociation continuation
! Common name:                   Ames-B1b
! Reference:                     X. Huang, D. W. Schwenke, and S. Tashkun, JQSRT (2025)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released B1b coefficients are embedded
! Notes:                         Ground-state spectroscopic surface in the N(center)-N-O atom order.

!> @brief Evaluate the Ames-B1b ground-state spectroscopic surface for N2O.
module chempeslib_n2o_ames_b1b_2025_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the Ames-B1b energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_n2o_ames_b1b_2025_parameters, only: alpha, coefficients, damping_parameters, &
            & dissociation_parameters, exponents, minimum_hartree, reference_lengths_angstrom
        use chempeslib_n2o_refined_runtime, only: evaluate_n2o_refined
        use chempeslib_status,              only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_n2o_refined(x, igrad, minimum_hartree, reference_lengths_angstrom, alpha, &
            & dissociation_parameters, damping_parameters, exponents, coefficients, p, g, d, status)
    end subroutine evaluate
end module chempeslib_n2o_ames_b1b_2025_pes

!> @brief Expose N2O_Ames_B1b_2025 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                 only: wp
    use chempeslib_n2o_ames_b1b_2025_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
