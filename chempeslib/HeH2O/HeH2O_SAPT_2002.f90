! System:                        HeH2O
! Functional form:               damped multipole expansion and exponential short-range SAPT fit
! Common name:                   Patkowski He-water SAPT
! Reference:                     Patkowski et al., J. Mol. Struct. THEOCHEM 591, 231 (2002).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     embedded Hibridon dispersion, induction and short-range coefficients
! Notes:                         Rigid water interaction energy. The polar axis points from O towards the H atoms.

!> @brief Evaluate the Patkowski SAPT interaction of helium with a rigid water molecule.
module chempeslib_heh2o_sapt_2002_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the scalar interaction energy and the optional Cartesian gradient of the rigid-frame projection.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(interaction_energy, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Combine the short-range fit and damped inverse powers in the released spherical-harmonic convention.
    subroutine interaction_energy( coordinates, values, status )
        use chempeslib_dispersion,            only: tang_toennies_damping
        use chempeslib_heh2o_sapt_parameters, only: degree, order, exponent_index, exponent, polynomial_index, polynomial, &
            & dispersion_induction
        use chempeslib_internal_coordinates, only: atom_bent_xy2_coordinates
        use chempeslib_special_functions,    only: associated_legendre_polynomial
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        ! Nuclear masses (u) for the center of mass of H2(16)O.
        real(wp), parameter :: masses(3) = [15.99491461957_wp, 1.00782503223_wp, 1.00782503223_wp]
        real(wp)            :: radius, cosine_theta, phi, basis(size(degree)), normalization, slope, intercept, energy
        real(wp)            :: radial_powers(4)
        integer             :: i, l, m, n
        logical             :: valid
        call atom_bent_xy2_coordinates(coordinates, masses, radius, cosine_theta, phi, valid)
        if( .not. valid )then
            call status%set(status_invalid_input, 'HeH2O requires bent water and a finite He to water-COM separation')
            return
        endif
        do i=1, size(basis)
            l             = degree(i); m = order(i)
            normalization = sqrt(gamma(real(l-m+1, wp))/(gamma(real(l+m+1, wp))*(2*l+1)))
            basis(i)      = (-1)**l*normalization*associated_legendre_polynomial(l, m, cosine_theta)*cos(m*phi)
        enddo
        slope         = dot_product(exponent(2, :), basis(exponent_index))
        intercept     = dot_product(exponent(1, :), basis(exponent_index))
        radial_powers = [1.0_wp, radius, radius**2, radius**3]
        energy        = exp(intercept+slope*radius)*dot_product(basis(polynomial_index), matmul(polynomial, &
            & radial_powers))
        do n=6, 12
            energy = energy-dot_product(dispersion_induction(:, n-5), basis)*tang_toennies_damping(n, -slope*radius)/ &
                & radius**n
        enddo
        values(1) = energy/electronvolt_to_inverse_centimeter
    end subroutine interaction_energy
end module chempeslib_heh2o_sapt_2002_pes

!> @brief Expose the HeH2O_SAPT_2002 interaction through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_heh2o_sapt_2002_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
