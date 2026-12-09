! System:                        C2H2O
! Functional form:               many-body permutationally invariant polynomial
! Common name:                   Garashchuk–Rassolov–Braams O + acetylene singlet potential
! Reference:                     S. Garashchuk, V. A. Rassolov and B. J. Braams, doi:10.1016/j.cplett.2013.09.060
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; the released fitted coefficients are embedded
! Notes:                         Absolute energy from the singlet RCCSD(T)/aug-cc-pVTZ fit, atom order H,H,C,C,O.

!> @brief Evaluate the GRB singlet reactive surface for atomic oxygen and acetylene.
module chempeslib_c2h2o_grb_singlet_2013_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the singlet absolute energy in eV and its requested numerical gradient in eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        implicit none
        integer, parameter    :: natoms = 5, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Contract the GRB invariant basis with the fitted singlet coefficients.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_c2h2o_grb,                    only: grb_energy_ev
        use chempeslib_c2h2o_grb_singlet_parameters, only: pair_coefficients, coefficients
        use chempeslib_status,                       only: chempeslib_status_t
        implicit none
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        call grb_energy_ev(coordinates, pair_coefficients, coefficients, values, status)
    end subroutine evaluate_energy_ev
end module chempeslib_c2h2o_grb_singlet_2013_pes

!> @brief Expose the O + acetylene GRB singlet potential through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c2h2o_grb_singlet_2013_pes, only: evaluate
    use chempeslib_kinds,                      only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
