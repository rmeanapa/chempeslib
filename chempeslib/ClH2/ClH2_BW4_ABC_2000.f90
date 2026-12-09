! System:                        ClH2
! Functional form:               Bian-Werner BW4 spin-free scaled MRCI+Q Aguado-Paniagua expansion
! Common name:                   ClH2_BW4_ABC_2000
! Reference:                     W. Bian and H.-J. Werner, J. Chem. Phys. 112, 220 (2000).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     Embedded ABC ADMX v1.0 coefficients, DOI 10.17632/r4ccz5y9xs.1.
! Notes:                         The ABC clh2pt interface caps the energy at 50 eV relative to Cl + H2(re).

!> @brief Evaluate the Bian-Werner BW4 spin-free scaled MRCI+Q Aguado-Paniagua expansion for ClH2.
module chempeslib_clh2_bw4_abc_2000_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! ABC defines its public eV scale with this historical factor.
    real(wp), parameter :: abc_energy_scale = 27.2113961_wp

    contains

    !> @brief Return the ABC energy in eV and optionally its numerical Cartesian gradient in eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Transform Cartesian coordinates in X,H,H order to the published bond coordinates in bohr.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: ordered_pair_distances
        use chempeslib_status,   only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,    only: bohr_to_angstrom
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances(3)
        values = 0.0_wp
        call ordered_pair_distances(coordinates, [1, 2, 1], [2, 3, 3], distances)
        if( minval(distances) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'ClH2_BW4_ABC_2000 requires distinct atomic positions')
            return
        endif
        values(1) = surface_energy(distances/bohr_to_angstrom)
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the BW4 fit using Cl-H1, H1-H2 and Cl-H2 distances in the released order.
    pure function surface_energy( distances ) result(energy)
        use chempeslib_clh2_abc_parameters, only: powers, coefficients, nonlinear, pair_parameters
        real(wp), intent(in) :: distances(3)
        integer, parameter   :: degree           = maxval(powers)
        real(wp), parameter  :: asymptotic_shift = 0.1747737310_wp, ceiling_ev = 50.0_wp
        real(wp)             :: energy, basis(3,0:degree), rho(3), fit
        integer              :: term, n
        rho        = distances*exp(-nonlinear*distances)
        basis(:,0) = 1.0_wp
        do n=1, degree
            basis(:,n) = basis(:,n-1)*rho
        enddo
        fit = 0.0_wp
        do term=1, size(coefficients)
            fit = fit+basis(1,powers(1, term))*basis(2,powers(2, term))*basis(3,powers(3, term))*coefficients(term)
        enddo
        fit    = fit+pair_energy(distances(1), pair_parameters(:9))+pair_energy(distances(2), &
            & pair_parameters(10:18)) + pair_energy(distances(3), pair_parameters(19:))
        energy = min(ceiling_ev, abc_energy_scale*(fit+asymptotic_shift))
    end function surface_energy

    !> @brief Evaluate a BW4 diatomic curve using the binary32-rounded parameters of the ABC release.
    pure function pair_energy( distance, parameters ) result(energy)
        real(wp), intent(in) :: distance, parameters(9)
        real(wp)             :: energy, rho
        integer              :: i
        rho    = distance*exp(-parameters(9)*distance)
        energy = parameters(1)*exp(-parameters(8)*distance)/distance
        do i=1, 6
            energy = energy+parameters(i+1)*rho**i
        enddo
    end function pair_energy
end module chempeslib_clh2_bw4_abc_2000_pes

!> @brief Expose ClH2_BW4_ABC_2000 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_clh2_bw4_abc_2000_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
