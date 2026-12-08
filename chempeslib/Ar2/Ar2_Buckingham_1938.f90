! System:                        Ar2
! Functional form:               exponential-six Buckingham pair potential
! Common name:                   Buckingham Ar--Ar potential
! Reference:                     R. A. Buckingham, Proc. R. Soc. A 168, 264--283 (1938)
! Number of derivatives:         1 (analytic)
! Number of bodies:              2
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; the published equation-27 constants are embedded
! Notes:                         Uses the Ar--Ar parameters distributed by QuantumModelLib

!> @brief Implement the 1938 Buckingham argon-dimer pair potential.
module chempeslib_ar2_buckingham_1938_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the Ar2 energy and optional analytic Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_geometry, only: cartesian_distance
        use chempeslib_units,    only: bohr_to_angstrom, hartree_to_electronvolt
        integer, parameter    :: natoms = 2, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp), parameter   :: repulsion_hartree        = 387.63744459726228783977_wp
        real(wp), parameter   :: repulsion_inverse_bohr   = 1.93837805257707347985_wp
        real(wp), parameter   :: dispersion_hartree_bohr6 = 106.54483566475760255666_wp
        real(wp)              :: derivative_hartree_per_bohr, displacement(3), distance_angstrom, distance_bohr
        p                 = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        distance_angstrom = cartesian_distance(x(1,:), x(2,:))
        distance_bohr     = distance_angstrom/bohr_to_angstrom
        p(1) = (repulsion_hartree*exp(-repulsion_inverse_bohr*distance_bohr)- dispersion_hartree_bohr6/distance_bohr** &
            & 6)*hartree_to_electronvolt
        if( igrad == 1 )then
            derivative_hartree_per_bohr = -repulsion_hartree*repulsion_inverse_bohr* exp(-repulsion_inverse_bohr* &
                & distance_bohr)+6.0_wp*dispersion_hartree_bohr6/distance_bohr**7
            displacement = (x(1,:)-x(2,:))/distance_angstrom
            g(1,1,:)     = derivative_hartree_per_bohr*hartree_to_electronvolt/bohr_to_angstrom*displacement
            g(1,2,:)     = -g(1,1,:)
        endif
    end subroutine evaluate
end module chempeslib_ar2_buckingham_1938_pes

!> @brief Provide the Python-facing Ar2 Buckingham PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ar2_buckingham_1938_pes, only: evaluate
    use chempeslib_kinds,                   only: wp
    implicit none
    integer, parameter    :: natoms = 2, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
