! System:                        H2O2
! Functional form:               TROVE symmetry-adapted spectroscopic expansion
! Common name:                   Hydrogen peroxide torsional isomerization
! Reference:                     Al-Refaie et al., doi:10.1093/mnras/stw1295
! Number of derivatives:         1
! Gradient method:               numerical (centered Cartesian differences)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     ExoMol fit parameters embedded at build time
! Notes:                         Native atom order H,O,O,H. Input angstrom, output eV and eV/angstrom.

!> @brief Evaluate hydrogen peroxide torsional isomerization on the ground electronic surface.
module chempeslib_h2o2_apty_2016_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate hydrogen peroxide torsional isomerization energies and optional numerical Cartesian gradient.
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

    !> @brief Evaluate the APTY polynomial in the released internal coordinates.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_constants,            only: PI
        use chempeslib_geometry,             only: cross_product_3d
        use chempeslib_h2o2_apty_2016_fit,   only: coeff, powers
        use chempeslib_internal_coordinates, only: chain_tetratomic_coordinates
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        ! TROVE uses this fitted-surface scale to report its polynomial in inverse centimeters.
        real(wp), parameter :: trove_wavenumber_scale = 219474.63067_wp
        real(wp)            :: q(6), y(5), axis(3), weight, polynomial
        integer             :: term, n(6)
        values = 0.0_wp
        axis   = coordinates(3,:)-coordinates(2,:)
        if( min(norm2(cross_product_3d(axis, coordinates(1,:)-coordinates(2,:))), &
            norm2(cross_product_3d(axis, coordinates(4,:)-coordinates(3,:)))) <= tiny(1.0_wp) )then
        call status%set(status_invalid_input, 'HOOH torsion requires two defined H-O-O planes')
        return
        endif
        call chain_tetratomic_coordinates(coordinates, 2, 3, 1, 4, q)
        y(1:3)     = 1.0_wp-[coeff(1), coeff(2), coeff(2)]/q([1,2,4])
        y(4:5)     = q([3,5])-coeff(3)*PI/180.0_wp
        polynomial = 0.0_wp
        do term = 1, size(powers, 2)
            n          = powers(:, term)
            weight     = coeff(term+4)*cos(n(6)*q(6))
            polynomial = polynomial+weight*product(y**n(1:5))
            if( n(2) /= n(3) .or. n(4) /= n(5) )then
                polynomial = polynomial+weight*product(y**n([1,3,2,5,4]))
            endif
        enddo
        values(1) = polynomial*trove_wavenumber_scale/electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev
end module chempeslib_h2o2_apty_2016_pes

!> @brief Expose H2O2_APTY_2016 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2o2_apty_2016_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
