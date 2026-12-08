! System:                        C3
! Functional form:               energy-switched DMBE and spectroscopic surface
! Common name:                   C3 DMBE/ES/SS beta 50
! Reference:                     C. M. R. Rocha and A. J. C. Varandas,
!                                Chem. Phys. Lett. 700, 36-43 (2018),
!                                doi:10.1016/j.cplett.2018.04.005
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Global/local energy-switched singlet C3 surface
!                                using the published beta=50 switching parameter.

!> @brief Evaluate the beta-50 energy-switched singlet C3 DMBE/ES/SS surface.
module chempeslib_c3_1ap_dmbe_es_ss_beta50_2018_pes
    use chempeslib_c3_rocha_dmbe_support, only: evaluate_switched_cartesian
    use chempeslib_kinds,                 only: wp
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: switching_beta = 50.0_wp

    contains

    !> @brief Evaluate C3_1Ap_DMBE_ES_SS_BETA50_2018 in the Cartesian contract.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status, only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        call evaluate_switched_cartesian(x, igrad, switching_beta, p, g, d)
    end subroutine evaluate
end module chempeslib_c3_1ap_dmbe_es_ss_beta50_2018_pes

!> @brief Expose C3_1Ap_DMBE_ES_SS_BETA50_2018 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c3_1ap_dmbe_es_ss_beta50_2018_pes, only: evaluate
    use chempeslib_kinds,                             only: wp
    implicit none
    integer, parameter    :: natoms  = 3
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
