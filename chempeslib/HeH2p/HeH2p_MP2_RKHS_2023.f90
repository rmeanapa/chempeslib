! System:                        HeH2p
! Functional form:               reproducing-kernel Hilbert-space interpolation
! Common name:                   He--H2+ MP2 RKHS 2023
! Reference:                     L. I. Vazquez-Salazar and M. Meuwly,
!                                Zenodo 10.5281/zenodo.10358206 (2023)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS and two-body parameters are embedded
! Notes:                         MP2/aug-cc-pVTZ surface for the H2+--He complex.

!> @brief Expose the MP2 He--H2+ RKHS potential.
module chempeslib_heh2p_mp2_rkhs_2023_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the MP2 energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_heh2p_rkhs_runtime, only: evaluate_heh2p_rkhs, level_mp2
        use chempeslib_status,             only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_heh2p_rkhs(x, igrad, level_mp2, p, g, d, status)
    end subroutine evaluate
end module chempeslib_heh2p_mp2_rkhs_2023_pes

!> @brief Expose HeH2p_MP2_RKHS_2023 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_heh2p_mp2_rkhs_2023_pes, only: evaluate
    use chempeslib_kinds,                   only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
