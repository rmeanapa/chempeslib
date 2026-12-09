! System:                        FH2
! Functional form:               Stark-Werner modified Aguado-Paniagua expansion
! Common name:                   FH2_SW_1996
! Reference:                     K. Stark and H.-J. Werner, J. Chem. Phys. 104, 6515 (1996).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     Embedded ABC ADMX v1.0 coefficients, DOI 10.17632/r4ccz5y9xs.1.
! Notes:                         Energy zero is the bottom of the asymptotic F + H2 valley.

!> @brief Evaluate the Stark-Werner modified Aguado-Paniagua expansion for FH2.
module chempeslib_fh2_sw_1996_pes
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
            call status%set(status_invalid_input, 'FH2_SW_1996 requires distinct atomic positions')
            return
        endif
        values(1) = surface_energy(distances/bohr_to_angstrom)
    end subroutine evaluate_energy_ev

    !> @brief Combine the permuted three-body expansion with two HF and one H2 pair potentials.
    pure function surface_energy( distances ) result(energy)
        use chempeslib_fh2_abc_parameters, only: powers, coefficients, nonlinear, pair_parameters
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, x, y, z, exponent, monomial, fit
        integer              :: term, i, j, k
        x   = min(distances(1), distances(3))
        y   = distances(2)
        z   = max(distances(1), distances(3))
        fit = 0.0_wp
        do term=1, size(coefficients)
            i = powers(1, term); j = powers(2, term); k = powers(3, term)
            exponent = i*nonlinear(1)*(x-nonlinear(4)) + j*nonlinear(2)*(y-nonlinear(5)) + k*nonlinear(3)*(z- &
                & nonlinear(6))
            monomial = (x**i*y**j*z**k)*exp(-exponent)
            fit      = fit+coefficients(term)*monomial
        enddo
        energy = abc_energy_scale*(fit+pair_energy(x, pair_parameters(:6))+pair_energy(y, pair_parameters(7:)) + &
            & pair_energy(z, pair_parameters(:6)))
    end function surface_energy

    !> @brief Evaluate a displaced SW diatomic curve at its bond distance in bohr.
    pure function pair_energy( distance, parameters ) result(energy)
        real(wp), intent(in) :: distance, parameters(6)
        real(wp)             :: energy, shift
        shift = distance-parameters(3)
        energy = -parameters(1)*(1.0_wp+parameters(2)*shift+parameters(4)*shift**2+parameters(5)*shift**3) * exp(- &
            & parameters(2)*shift)+parameters(6)
    end function pair_energy
end module chempeslib_fh2_sw_1996_pes

!> @brief Expose FH2_SW_1996 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_fh2_sw_1996_pes, only: evaluate
    use chempeslib_kinds,           only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
