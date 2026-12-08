! System:                        D2CO_H2
! Functional form:               146-term coupled spherical-harmonic expansion with radial cubic splines
! Common name:                   D2CO--H2 VLM
! Reference:                     P. Pirlot Jankowiak et al., A&A (2026), doi:10.1051/0004-6361/202660504
! Number of derivatives:         0
! Number of bodies:              2 rigid molecular fragments
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable Zenodo 21211294 coefficients are embedded
! Notes:                         The public order is C, O, D, D, H, H; the final two atoms form H2.

!> @brief Evaluate the rigid-rotor D2CO--H2 coupled angular-expansion potential.
module chempeslib_d2co_h2_vlm_2026_pes
    use chempeslib_d2co_h2_parameters, only: copy_radial_coefficients, l1_values, l2_values, l_values, m1_values, &
        & radial_grid
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate one C-O-D-D/H-H Cartesian geometry in angstrom.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_atomic_elements,       only: atomic_mass_u
        use chempeslib_internal_coordinates,  only: rigid_asymmetric_top_linear_coordinates
        use chempeslib_rigid_rotor_expansion, only: evaluate_asymmetric_top_linear_expansion
        use chempeslib_units,                 only: electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 6, nstates = 1, nterms = 146, nradial = 29
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp), allocatable :: flat_coefficients(:), radial_coefficients(:,:)
        real(wp)              :: energy, phi_1, phi_2, radius, theta_1, theta_2, top_masses(4)
        logical               :: valid
        allocate(flat_coefficients(nterms*nradial), radial_coefficients(nterms,nradial))
        top_masses = [atomic_mass_u('C'), atomic_mass_u('O'), atomic_mass_u('D'), atomic_mass_u('D')]
        call rigid_asymmetric_top_linear_coordinates(x, top_masses, radius, theta_1, phi_1, theta_2, phi_2, valid)
        p = 0.0_wp; g = 0.0_wp*real(igrad, wp); d = 0.0_wp
        if( .not.valid ) return
        call copy_radial_coefficients(flat_coefficients)
        radial_coefficients = reshape(flat_coefficients, shape(radial_coefficients))
        call evaluate_asymmetric_top_linear_expansion(radius, theta_1, phi_1, theta_2, phi_2, radial_grid, &
            & l1_values, m1_values, l2_values, l_values, radial_coefficients, energy)
        p(1) = energy/electronvolt_to_inverse_centimeter
    end subroutine evaluate
end module chempeslib_d2co_h2_vlm_2026_pes

!> @brief Expose the 2026 D2CO--H2 rigid-rotor expansion through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_d2co_h2_vlm_2026_pes, only: evaluate
    use chempeslib_kinds,                only: wp
    implicit none
    integer, parameter    :: natoms = 6, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
