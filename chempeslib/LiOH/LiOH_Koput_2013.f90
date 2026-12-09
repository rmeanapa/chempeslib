! System:                        LiOH
! Functional form:               Koput LiOH ground-state spectroscopic expansion
! Common name:                   LiOH_Koput_2013
! Reference:                     J. Koput, J. Chem. Phys. 138, 234301 (2013); Owens et al., MNRAS 527, 731 (2024).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; coefficients embedded
! Notes:                         Two Simons-Parr-Finlan stretches and the Li-O-H bend.

!> @brief Evaluate the Koput LiOH ground-state spectroscopic expansion.
module chempeslib_lioh_koput_2013_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    integer, parameter :: nterms           = 45
    integer, parameter :: powers(3,nterms) = reshape([ &
        & 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 2, 0, 0, 0, 4, 1, 1, 0, 1, 0, 2, 0, 1, 2, 3, 0, 0, 0, 3, 0, &
        & 0, 0, 6, 1, 2, 0, 1, 0, 4, 0, 1, 4, 2, 1, 0, 2, 0, 2, 0, 2, 2, 1, 1, 2, 4, 0, 0, 0, 4, 0, &
        & 0, 0, 8, 1, 3, 0, 1, 0, 6, 0, 1, 6, 3, 1, 0, 3, 0, 2, 0, 3, 2, 2, 2, 0, 2, 0, 4, 0, 2, 4, &
        & 1, 1, 4, 1, 2, 2, 2, 1, 2, 5, 0, 0, 0, 5, 0, 0, 0, 10, 1, 0, 8, 4, 0, 2, 2, 0, 6, 0, 2, 6, &
        & 3, 0, 4, 1, 1, 6, 3, 1, 2, 1, 2, 4, 2, 2, 2 ], [3, nterms])
    real(wp), parameter :: coefficients(nterms) = [ &
        & 0.0_wp, 1339.453670979_wp, 166281.0033838_wp, 204030.639859_wp, 46.52862170204_wp, &
        & -476.9183724459_wp, -16458.8415032_wp, -2824.419022092_wp, -105274.518195_wp, &
        & -41225.45620116_wp, 28.5317019871_wp, 424.2444610851_wp, 4746.797312131_wp, &
        & -208.2814245058_wp, -21584.23255324_wp, 11126.26640182_wp, -3896.991542177_wp, &
        & -2481.380174355_wp, -39485.24185458_wp, -79416.01720942_wp, -7.90108670412_wp, &
        & -9845.412457226_wp, -571.950887526_wp, 50.04021579276_wp, 13204.91062889_wp, &
        & 433.0234463119_wp, -2726.972286075_wp, -33805.01893821_wp, -3194.672724033_wp, &
        & 89.32617468269_wp, 2887.188766464_wp, -7650.007726634_wp, 10407.26751174_wp, &
        & 43606.31699467_wp, -65593.06602056_wp, 2.63369556804_wp, 9.65688374948_wp, &
        & 14453.06285351_wp, 115.0047064711_wp, -126.1979126353_wp, -1308.727222685_wp, &
        & -592.3620281783_wp, -11943.15097717_wp, 2895.74827706_wp, 19328.69177385_wp ]

    contains

    !> @brief Evaluate the LiOH energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Evaluate the two dimensionless stretch coordinates and the bend relative to linear LiOH.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_constants,   only: PI
        use chempeslib_geometry,    only: bond_angle, cartesian_distance
        use chempeslib_polynomials, only: evaluate_shifted_polynomial
        use chempeslib_status,      only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,       only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: equilibrium(2) = [1.57820_wp, 0.94795_wp], origin(3) = 0.0_wp
        real(wp)            :: bonds(2), internal(3)
        values = 0.0_wp
        if( status%failed() ) return
        bonds(1) = cartesian_distance(coordinates(1,:), coordinates(2,:))
        bonds(2) = cartesian_distance(coordinates(3,:), coordinates(2,:))
        if( minval(bonds) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'LiOH_Koput_2013 requires nonzero Li-O and O-H bonds')
            return
        endif
        internal(:2) = (bonds-equilibrium)/bonds
        internal(3)  = bond_angle(coordinates(1,:), coordinates(2,:), coordinates(3,:))-PI
        values(1) = evaluate_shifted_polynomial(internal, origin, powers, coefficients)/ &
            & electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev
end module chempeslib_lioh_koput_2013_pes

!> @brief Expose LiOH_Koput_2013 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_lioh_koput_2013_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
