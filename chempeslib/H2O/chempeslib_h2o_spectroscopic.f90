!> @brief Evaluate the common water geometry, Darwin correction and vibrational fit coordinates.
module chempeslib_h2o_spectroscopic
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_water, spectroscopic_polynomial, darwin_correction, qed_coordinates
    public :: published_bohr_length
    ! The fit converts bohr to angstrom using its original rounded factor.
    real(wp), parameter :: published_bohr_length = 0.5291772_wp
    ! The original correction fits use default-real literals promoted to double precision.
    real(wp), parameter :: darwin_coefficients(55) = [ &
        & -3263.067626953125_wp, -9.179582595825195_wp, -0.5165610909461975_wp, -0.515721321105957_wp, &
        & 18.311614990234375_wp, 30.141937255859375_wp, -13.625438690185547_wp, -43.37232208251953_wp, &
        & -50.50353240966797_wp, 70.36441040039062_wp, 27.439353942871094_wp, 123.75199127197266_wp, &
        & -76.80240631103516_wp, -9.500178337097168_wp, -363.44873046875_wp, 113.19402313232422_wp, &
        & 376.656005859375_wp, -164.65237426757812_wp, 9.162568092346191_wp, -1.2223010063171387_wp, &
        & 1.330325722694397_wp, -0.9482212066650391_wp, 0.7645471096038818_wp, -11.772706985473633_wp, &
        & -0.4065994620323181_wp, -2.1136512756347656_wp, -3.6539218425750732_wp, 26.539831161499023_wp, &
        & 3.0991642475128174_wp, -0.46682459115982056_wp, 0.058454133570194244_wp, 2.7087223529815674_wp, &
        & -2.5784823894500732_wp, -0.16053922474384308_wp, -10.577804565429688_wp, -3.496293783187866_wp, &
        & 23.462806701660156_wp, 1.8547816276550293_wp, -0.40036627650260925_wp, 3.0402300357818604_wp, &
        & -4.9557390213012695_wp, 14.053648948669434_wp, -21.6926326751709_wp, -1.3214647769927979_wp, &
        & 2.298844575881958_wp, -2.6334054470062256_wp, 20.97178840637207_wp, -32.186588287353516_wp, &
        & -0.5992226004600525_wp, 2.0598275661468506_wp, 0.6453850269317627_wp, -0.46206894516944885_wp, &
        & 0.7465042471885681_wp, -0.1254018098115921_wp, 0.01947721280157566_wp]
    integer, parameter :: darwin_powers(3,55) = reshape([ &
        & 0, 0, 0, 2, 0, 0, 4, 0, 0, 6, 0, 0, 0, 1, 0, 2, 1, 0, 4, 1, 0, 0, 2, 0, 2, 2, 0, 4, 2, 0, 0, 3, 0, 2, 3, &
        & 0, 4, 3, 0, 0, 4, 0, 2, 4, 0, 0, 5, 0, 2, 5, 0, 0, 6, 0, 0, 0, 1, 2, 0, 1, 0, 1, 1, 2, 1, 1, 4, 1, 1, 0, &
        & 2, 1, 4, 2, 1, 0, 3, 1, 2, 4, 1, 0, 6, 1, 0, 0, 2, 2, 0, 2, 4, 0, 2, 0, 1, 2, 2, 1, 2, 4, 1, 2, 0, 2, 2, &
        & 0, 3, 2, 0, 4, 2, 0, 0, 3, 2, 0, 3, 0, 1, 3, 0, 2, 3, 0, 3, 3, 0, 4, 3, 0, 0, 4, 2, 0, 4, 0, 1, 4, 0, 2, &
        & 4, 0, 3, 4, 0, 0, 5, 0, 1, 5, 0, 2, 5, 0, 0, 6, 0, 1, 6, 0, 0, 7, 0, 0, 8], [3, 55])
    abstract interface
        !> @brief Evaluate the isotope-specific fit for two O-H lengths in bohr and their included angle.
        pure function water_kernel( r1, r2, angle ) result( energy )
            import :: wp
            real(wp), intent(in) :: r1, r2, angle
            real(wp)             :: energy
        end function water_kernel
    end interface

    contains

    !> @brief Return a scalar water energy in eV and its requested numerical Cartesian gradient.
    subroutine evaluate_water( kernel, x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        procedure(water_kernel) :: kernel
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(cartesian_energy, x, igrad, p, g(1,:,:), status)

        contains

        !> @brief Convert the public O-H-H geometry into the bond-coordinate form of the released evaluator.
        subroutine cartesian_energy( coordinates, values, local_status )
            use chempeslib_geometry, only: bond_angle, cartesian_distance
            use chempeslib_status,   only: status_invalid_input
            use chempeslib_units,    only: angstrom_to_bohr, hartree_to_electronvolt
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            real(wp) :: r1, r2, angle
            r1 = cartesian_distance(coordinates(1,:), coordinates(2,:))*angstrom_to_bohr
            r2 = cartesian_distance(coordinates(1,:), coordinates(3,:))*angstrom_to_bohr
            if( min(r1, r2) <= tiny(1.0_wp) )then
                values = 0.0_wp
                call local_status%set(status_invalid_input, 'Water fit requires two positive O-H bond lengths')
                return
            endif
            angle     = bond_angle(coordinates(2,:), coordinates(1,:), coordinates(3,:))
            values(1) = kernel(r1, r2, angle)*hartree_to_electronvolt
        end subroutine cartesian_energy
    end subroutine evaluate_water

    !> @brief Contract a water polynomial in its three transformed coordinates.
    pure function spectroscopic_polynomial( coordinates, powers, coefficients ) result( value )
        use chempeslib_polynomials, only: evaluate_shifted_polynomial
        real(wp), intent(in) :: coordinates(3), coefficients(:)
        integer, intent(in)  :: powers(:,:)
        real(wp)             :: value
        real(wp), parameter  :: origin(3) = 0.0_wp
        value                             = evaluate_shifted_polynomial(coordinates, origin, powers, coefficients)
    end function spectroscopic_polynomial

    !> @brief Evaluate the common two-electron Darwin correction in hartree.
    pure function darwin_correction( r1, r2, angle ) result( value )
        real(wp), intent(in) :: r1, r2, angle
        real(wp)             :: value, a, b, coordinates(3)
        a           = min(r1, 3.5_wp)
        b           = min(r2, 3.5_wp)
        coordinates = [a-b, 0.5_wp*(a+b)-1.809645_wp, angle-1.8240445_wp]
        value       = 1.0e-6_wp*spectroscopic_polynomial(coordinates, darwin_powers, darwin_coefficients)
    end function darwin_correction

    !> @brief Construct the asymmetric stretch, symmetric stretch and angle displacements of the QED fits.
    pure function qed_coordinates( r1, r2, angle ) result( coordinates )
        real(wp), intent(in) :: r1, r2, angle
        real(wp)             :: coordinates(3)
        ! These shifts retain the default-real rounding in both source releases.
        coordinates = [r1-r2, 0.5_wp*(r1+r2)-1.8096590042114258_wp, angle-1.824044942855835_wp]
    end function qed_coordinates
end module chempeslib_h2o_spectroscopic
