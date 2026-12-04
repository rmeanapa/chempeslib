! System:                        CnH(2n+2), n = 4 to 30
! Functional form:               Transferable many-body permutationally invariant polynomial
! Common name:                   Transferable n-alkane MB-PIP
! Reference:                     C. Qu et al., J. Chem. Theory Comput. 20, 9339 (2024)
! Number of derivatives:         0
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     variable-atom PES
! Data file:                     none; immutable released coefficients are embedded
! Notes:                         Trained on n-C14H30 and tested from n-C4H10 through n-C30H62.

!> @brief Expose the transferable n-alkane MB-PIP through the CHEMPOTPY contract.
module chempotpy_nalkane_mb_pip_2024_pes
    use chempotpy_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate one linear-alkane geometry supplied in angstrom.
    subroutine evaluate( x, natoms, igrad, p, g, d )
        use chempotpy_geometry,        only: flatten_cartesian_coordinates
        use chempotpy_nalkane_runtime, only: nalkane_energy
        use chempotpy_units,           only: angstrom_to_bohr, hartree_to_electronvolt
        integer, parameter    :: nstates = 1
        real(wp), intent(in)  :: x(10000,3)
        integer, intent(in)   :: natoms, igrad
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: coordinates_bohr(natoms,3), flat_coordinates(3*natoms), energy_hartree
        integer               :: ncarbon, nhydrogen
        ncarbon          = (natoms-2)/3
        nhydrogen        = natoms-ncarbon
        coordinates_bohr = x(1:natoms,:)*angstrom_to_bohr
        call flatten_cartesian_coordinates(coordinates_bohr, flat_coordinates)
        call nalkane_energy(flat_coordinates, ncarbon, nhydrogen, energy_hartree)
        p(1) = energy_hartree*hartree_to_electronvolt
        g    = 0.0_wp*real(igrad, wp)
        d    = 0.0_wp
    end subroutine evaluate
end module chempotpy_nalkane_mb_pip_2024_pes

!> @brief Expose the transferable n-alkane MB-PIP through the Python-facing PES entry point.
subroutine pes( x, natoms, igrad, p, g, d )
    use chempotpy_kinds,                   only: wp
    use chempotpy_nalkane_mb_pip_2024_pes, only: evaluate
    implicit none
    integer, parameter    :: nstates = 1
    real(wp), intent(in)  :: x(10000,3)
    integer, intent(in)   :: natoms, igrad
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, natoms, igrad, p, g, d)
end subroutine pes
