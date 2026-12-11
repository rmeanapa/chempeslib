! System:                        NH3
! Functional form:               TROVE symmetry-adapted spectroscopic expansion
! Common name:                   Ammonia umbrella inversion (CoYuTe)
! Reference:                     Coles et al., doi:10.1016/j.jqsrt.2018.07.022
! Number of derivatives:         1
! Gradient method:               numerical (centered Cartesian differences)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     ExoMol fit parameters embedded at build time
! Notes:                         Native atom order N,H,H,H. Input angstrom, output eV and eV/angstrom.

!> @brief Evaluate ammonia umbrella inversion on the ground electronic surface.
module chempeslib_nh3_coyute_2019_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate ammonia umbrella inversion energies and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Evaluate the CoYuTe fit in the released internal coordinates.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_nh3_coyute_2019_fit, only: alpha, beta, coeff, re, correction, weight
        use chempeslib_xy3_morbid,          only: inversion_energy
        use chempeslib_status,              only: chempeslib_status_t
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        call inversion_energy(coordinates, re, alpha, beta, coeff, values(1), status, correction, weight)
    end subroutine evaluate_energy_ev
end module chempeslib_nh3_coyute_2019_pes

!> @brief Expose NH3_CoYuTe_2019 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_nh3_coyute_2019_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
