! System:                        C3
! Functional form:               double many-body expansion (DMBE-II)
! Common name:                   C3 singlet DMBE-II 2018
! Reference:                     C. M. R. Rocha and A. J. C. Varandas,
!                                Phys. Chem. Chem. Phys. 20, 20746-20760 (2018),
!                                doi:10.1039/C7CP06656B
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Global singlet C3 surface with the separated
!                                C(3P)+C2(a3Pi-u) fragments as the energy zero.

!> @brief Evaluate the global singlet C3 DMBE-II surface of Rocha and Varandas.
module chempeslib_c3_1ap_dmbeii_2018_pes
    use chempeslib_c3_rocha_dmbe_support, only: evaluate_dmbe_cartesian
    use chempeslib_kinds,                 only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate C3_1Ap_DMBEII_2018 for Cartesian coordinates in angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status, only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        call evaluate_dmbe_cartesian(x, igrad, p, g, d)
    end subroutine evaluate
end module chempeslib_c3_1ap_dmbeii_2018_pes

!> @brief Expose C3_1Ap_DMBEII_2018 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c3_1ap_dmbeii_2018_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms  = 3
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
