! System:                        NeH2p
! Functional form:               reproducing-kernel Hilbert-space interpolation
! Common name:                   Ne--H2+ CCSD(T) RKHS 2023
! Reference:                     MMunibas rgh2 release, revision 8cebd02281cca56648ff9f3e2743eb748cb9c6ef
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and two-body parameters are embedded
! Notes:                         CCSD(T)/aug-cc-pV5Z surface for the H2+--Ne complex.

!> @brief Expose the CCSD(T) Ne--H2+ RKHS potential.
module chempeslib_neh2p_ccsdt_rkhs_2023_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CCSD(T) energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_neh2p_rkhs_runtime, only: evaluate_neh2p_rkhs
        use chempeslib_status,             only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_neh2p_rkhs(x, igrad, p, g, d, status)
    end subroutine evaluate
end module chempeslib_neh2p_ccsdt_rkhs_2023_pes

!> @brief Expose NeH2p_CCSDT_RKHS_2023 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_neh2p_ccsdt_rkhs_2023_pes, only: evaluate
    use chempeslib_kinds,                     only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
