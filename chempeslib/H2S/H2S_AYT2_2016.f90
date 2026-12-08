! System:                        H2S
! Functional form:               symmetric Morse/cosine spectroscopic expansion
! Common name:                   AYT2 PES-Y0125 neutral H2S potential
! Reference:                     A. A. A. Azzam et al., MNRAS 460, 4063 (2016), doi:10.1093/mnras/stw1133
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; fit parameters are embedded
! Notes:                         Two flexible S-H stretches and the included angle; electronic ground state.

!> @brief Evaluate the AYT2 PES-Y0125 neutral H2S potential.
module chempeslib_h2s_ayt2_2016_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! The H-exchanged monomials use the same fitted coefficient. The first 9 are linear or quadratic.
    integer, parameter :: nterms           = 120, quadratic_terms = 9
    integer, parameter :: powers(3,nterms) = reshape([ &
        & 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 2, 1, 0, 1, 0, 1, 1, 1, 1, 0, 2, 0, 0, &
        & 0, 2, 0, 0, 0, 3, 1, 0, 2, 0, 1, 2, 1, 1, 1, 2, 0, 1, 0, 2, 1, 2, 1, 0, &
        & 1, 2, 0, 3, 0, 0, 0, 3, 0, 0, 0, 4, 1, 0, 3, 0, 1, 3, 1, 1, 2, 2, 0, 2, &
        & 0, 2, 2, 2, 1, 1, 1, 2, 1, 2, 2, 0, 3, 0, 1, 0, 3, 1, 3, 1, 0, 1, 3, 0, &
        & 4, 0, 0, 0, 4, 0, 0, 0, 5, 1, 0, 4, 0, 1, 4, 1, 1, 3, 2, 0, 3, 0, 2, 3, &
        & 2, 1, 2, 1, 2, 2, 2, 2, 1, 3, 0, 2, 0, 3, 2, 3, 1, 1, 1, 3, 1, 3, 2, 0, &
        & 2, 3, 0, 4, 0, 1, 0, 4, 1, 4, 1, 0, 1, 4, 0, 5, 0, 0, 0, 5, 0, 0, 0, 6, &
        & 1, 0, 5, 0, 1, 5, 1, 1, 4, 2, 0, 4, 0, 2, 4, 2, 1, 3, 1, 2, 3, 2, 2, 2, &
        & 3, 0, 3, 0, 3, 3, 3, 1, 2, 1, 3, 2, 3, 2, 1, 2, 3, 1, 3, 3, 0, 4, 0, 2, &
        & 0, 4, 2, 4, 1, 1, 1, 4, 1, 4, 2, 0, 2, 4, 0, 5, 0, 1, 0, 5, 1, 5, 1, 0, &
        & 1, 5, 0, 6, 0, 0, 0, 6, 0, 0, 0, 7, 1, 0, 6, 0, 1, 6, 1, 1, 5, 2, 0, 5, &
        & 0, 2, 5, 2, 1, 4, 1, 2, 4, 2, 2, 3, 3, 0, 4, 0, 3, 4, 3, 1, 3, 1, 3, 3, &
        & 3, 2, 2, 2, 3, 2, 3, 3, 1, 4, 0, 3, 0, 4, 3, 4, 1, 2, 1, 4, 2, 4, 2, 1, &
        & 2, 4, 1, 4, 3, 0, 3, 4, 0, 5, 0, 2, 0, 5, 2, 5, 1, 1, 1, 5, 1, 5, 2, 0, &
        & 2, 5, 0, 6, 0, 1, 0, 6, 1, 6, 1, 0, 1, 6, 0, 7, 0, 0, 0, 7, 0, 0, 0, 8 ], [3, nterms])
    ! TROVE input coefficients rounded once to binary32 as in the authors' standalone PES-Y0125 release.
    real(wp), parameter :: coefficients(nterms) = [ &
        & 2.529872417449951_wp, 7.600144386291504_wp, 7.600144386291504_wp, &
        & 19119.869140625_wp, -2633.794189453125_wp, -2633.794189453125_wp, &
        & -346.4138488769531_wp, 37146.640625_wp, 37146.640625_wp, &
        & 1037.2457275390625_wp, -4836.68115234375_wp, -4836.68115234375_wp, &
        & 3117.89794921875_wp, -1271.11767578125_wp, -1271.11767578125_wp, &
        & -187.2621612548828_wp, -187.2621612548828_wp, -1179.6148681640625_wp, &
        & -1179.6148681640625_wp, 4747.37646484375_wp, -1361.0350341796875_wp, &
        & -1361.0350341796875_wp, 2914.43798828125_wp, -5065.3359375_wp, &
        & -5065.3359375_wp, -1109.7147216796875_wp, -1109.7147216796875_wp, &
        & 103.7528305053711_wp, 4804.73291015625_wp, 4804.73291015625_wp, &
        & -140.6001739501953_wp, -140.6001739501953_wp, 2242.535400390625_wp, &
        & 2242.535400390625_wp, 1791.449951171875_wp, -981.842041015625_wp, &
        & -981.842041015625_wp, 61.29430389404297_wp, -2715.169677734375_wp, &
        & -2715.169677734375_wp, 2611.9013671875_wp, 2611.9013671875_wp, &
        & -6170.30712890625_wp, -4883.37353515625_wp, -4883.37353515625_wp, &
        & 1004.9288940429688_wp, 1004.9288940429688_wp, 287.08062744140625_wp, &
        & 287.08062744140625_wp, 6785.20166015625_wp, 6785.20166015625_wp, &
        & -1048.9708251953125_wp, -1048.9708251953125_wp, 747.2738037109375_wp, &
        & 747.2738037109375_wp, 2049.65234375_wp, 248.07518005371094_wp, &
        & 248.07518005371094_wp, -1957.8363037109375_wp, 70.16663360595703_wp, &
        & 70.16663360595703_wp, 5182.36767578125_wp, 5182.36767578125_wp, &
        & -2973.660400390625_wp, -3906.888671875_wp, -3906.888671875_wp, &
        & 2270.781005859375_wp, 2270.781005859375_wp, 23793.552734375_wp, &
        & 23793.552734375_wp, -3493.2314453125_wp, 859.2320556640625_wp, &
        & 859.2320556640625_wp, -11327.9873046875_wp, -11327.9873046875_wp, &
        & 376.6856994628906_wp, 376.6856994628906_wp, -15953.5498046875_wp, &
        & -15953.5498046875_wp, 1489.0386962890625_wp, 1489.0386962890625_wp, &
        & 514.8440551757812_wp, 514.8440551757812_wp, -5461.70166015625_wp, &
        & -69.94351959228516_wp, -69.94351959228516_wp, 1742.7705078125_wp, &
        & 291.4756164550781_wp, 291.4756164550781_wp, -3364.600341796875_wp, &
        & -3364.600341796875_wp, -1120.227294921875_wp, -383.2333679199219_wp, &
        & -383.2333679199219_wp, 2644.115234375_wp, 2644.115234375_wp, &
        & 1936.60498046875_wp, 1936.60498046875_wp, 3817.57177734375_wp, &
        & 3077.836669921875_wp, 3077.836669921875_wp, -2635.38818359375_wp, &
        & -2635.38818359375_wp, 8399.9501953125_wp, 8399.9501953125_wp, &
        & -5245.09521484375_wp, -5245.09521484375_wp, -347.2941589355469_wp, &
        & -347.2941589355469_wp, -5005.068359375_wp, -5005.068359375_wp, &
        & -2821.1904296875_wp, -2821.1904296875_wp, -10580.6962890625_wp, &
        & -10580.6962890625_wp, 5378.2998046875_wp, 5378.2998046875_wp, &
        & -997.3475341796875_wp, -997.3475341796875_wp, -740.4683227539062_wp ]

    contains

    !> @brief Evaluate the H2S energy and optional numerical Cartesian gradient.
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

    !> @brief Evaluate the H2S Morse/cosine expansion and its H-H short-range repulsion.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_constants,   only: PI
        use chempeslib_geometry,    only: cartesian_distance, cosine_between_vectors
        use chempeslib_kinds,       only: sp
        use chempeslib_polynomials, only: evaluate_shifted_polynomial
        use chempeslib_status,      only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,       only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: equilibrium_bond = 1.3359007_wp, morse_exponent = 1.704_wp
        ! The standalone release uses a default-real pi literal inside its double-precision angle conversion.
        real(wp), parameter :: equilibrium_angle = 92.265883_wp*real(real(PI, sp), wp)/180.0_wp
        real(wp), parameter :: origin(3)         = 0.0_wp
        real(wp)            :: stretches(2), hh, bend_cosine, internal(3), polynomial, repulsion
        values = 0.0_wp
        if( status%failed() ) return
        stretches(1) = cartesian_distance(coordinates(1,:), coordinates(2,:))
        stretches(2) = cartesian_distance(coordinates(1,:), coordinates(3,:))
        if( minval(stretches) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'H2S_AYT2_2016 requires two nonzero S-H bonds')
            return
        endif
        hh           = cartesian_distance(coordinates(2,:), coordinates(3,:))
        bend_cosine  = cosine_between_vectors(coordinates(2,:)-coordinates(1,:), coordinates(3,:)-coordinates(1,:))
        internal(:2) = 1.0_wp-exp(-morse_exponent*(stretches-equilibrium_bond))
        internal(3)  = bend_cosine-cos(equilibrium_angle)
        repulsion    = 800000.0_wp*exp(-13.0_wp*hh)+80000.0_wp*exp(-5.5_wp*hh**2)
        polynomial = evaluate_shifted_polynomial(internal, origin, powers(:,:quadratic_terms), &
            & coefficients(:quadratic_terms))
        ! PES-Y0125 keeps only quadratic and lower powers beyond this energy in cm^-1.
        if( polynomial <= 50000.0_wp )then
            polynomial = polynomial+evaluate_shifted_polynomial(internal, origin, powers(:,quadratic_terms+1:), &
                & coefficients(quadratic_terms+1:))
        endif
        values(1) = (polynomial+repulsion)/electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev
end module chempeslib_h2s_ayt2_2016_pes

!> @brief Expose H2S_AYT2_2016 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2s_ayt2_2016_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
