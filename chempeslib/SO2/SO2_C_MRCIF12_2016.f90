! System:                        SO2
! Functional form:               Nested cubic interpolation of an irregular ab initio valence-coordinate grid
! Common name:                   SO2 C MRCI-F12
! Reference:                     J. Klos et al., J. Chem. Phys. 144, 174301 (2016)
! Number of derivatives:         0
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable release grid is embedded
! Notes:                         Excited C(1B2), 2A-prime state fitted at the MRCISD-F12a+Q level.

!> @brief Evaluate the SO2 excited C-state MRCISD-F12 potential.
module chempeslib_so2_c_mrcif12_2016_pes
    use chempeslib_kinds,                    only: wp
    use chempeslib_so2_c_mrcif12_parameters, only: first_grid, second_grid, angle_count, angle_grids, angle_kind_at, &
        & energy_at
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate S-O-O Cartesian coordinates in angstrom and return energy in electronvolt.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_constants,          only: PI
        use chempeslib_geometry,           only: bond_angle, cartesian_distance
        use chempeslib_so2_spline_runtime, only: evaluate_irregular_so2_grid
        use chempeslib_units,              only: angstrom_to_bohr
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: angle_degrees, long_distance, short_distance
        short_distance = min(cartesian_distance(x(1,:), x(2,:)), cartesian_distance(x(1,:), x(3,:)))*angstrom_to_bohr
        long_distance  = max(cartesian_distance(x(1,:), x(2,:)), cartesian_distance(x(1,:), x(3,:)))*angstrom_to_bohr
        short_distance = max(2.0_wp, min(7.0_wp, short_distance))
        long_distance  = max(2.0_wp, min(7.0_wp, long_distance))
        angle_degrees  = bond_angle(x(2,:), x(1,:), x(3,:))*180.0_wp/PI
        call evaluate_irregular_so2_grid(first_grid, second_grid, angle_kind_at, angle_count, angle_grids, energy_at, &
            & long_distance, short_distance, angle_degrees, p(1))
        g = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_so2_c_mrcif12_2016_pes

!> @brief Expose the SO2 C-state MRCISD-F12 potential through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                  only: wp
    use chempeslib_so2_c_mrcif12_2016_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
