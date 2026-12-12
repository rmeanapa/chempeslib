! System:                        LiH2p
! Functional form:               Aguado-Paniagua many-body expansion
! Common name:                   LiH2+ first triplet A double prime surface
! Reference:                     Hernández et al., PCCP (2023), doi:10.1039/D3CP02959J
! Number of derivatives:         1
! Gradient method:               analytic
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     parameters from supplementary Fortran listing 6, embedded at build time
! Notes:                         H,H,Li atom order. Retains the separated-fragments energy convention of the listing.

!> @brief Evaluate the first triplet A double prime LiH2+ surface for the two hydrogen-exchange arrangements.
module chempeslib_lih2p_1_3app_2023_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the first triplet A double prime adiabatic energy in eV and optional gradient in eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_lih2p_1_3app_2023_fit, only: lih_coeff, hh_coeff, tri_coeff, lih_decay1, lih_decay2, &
            hh_decay1, hh_decay2, tri_decay1, tri_decay2, power_a, power_b, power_hh, multiplicity
        use chempeslib_lih2p_hernandez, only: evaluate_state
        use chempeslib_status,          only: chempeslib_status_t
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        real(wp), parameter :: pair_decay(2,2) = reshape([lih_decay1, lih_decay2, hh_decay1, hh_decay2], [2, 2])
        call evaluate_state(x, igrad, p, g, d, status, lih_coeff, hh_coeff, pair_decay, tri_coeff, &
            [tri_decay1, tri_decay1, tri_decay2], power_a, power_b, power_hh, multiplicity)
    end subroutine evaluate
end module chempeslib_lih2p_1_3app_2023_pes

!> @brief Expose LiH2p_1_3App_2023 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_lih2p_1_3app_2023_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms  = 3
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
