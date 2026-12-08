! System:                        HNi
! Functional form:               embedded-atom method
! Common name:                   EAM7 H on Ni(111)
! Reference:                     S. E. Wonchoba and D. G. Truhlar, J. Phys. Chem. B 102, 6842 (1998)
! Number of derivatives:         1
! Number of bodies:              1 active H plus a fixed 698-atom Ni(111) environment
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable POTLIB potfile1 parameters are embedded
! Notes:                         The public coordinate is the active H atom; the canonical Ni(111) slab is fixed.

!> @brief Evaluate the EAM7 interaction of one active H atom with the canonical Ni(111) environment.
module chempeslib_hni_eam7_1998_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return EAM7 energy and analytic H-atom gradient in the CHEMPESLIB eV/angstrom contract.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_hni_eam67_parameters, only: eam7_asymptote_correction_electronvolt, energy_zero_hartree
        use chempeslib_hni_eam67_runtime,    only: evaluate_fixed_hydrogen_eam
        use chempeslib_hni_ni111_parameters, only: fixed_ni_coordinates_bohr
        use chempeslib_status,               only: chempeslib_status_t, status_derivative_unavailable
        use chempeslib_units,                only: bohr_to_angstrom, hartree_to_electronvolt
        implicit none
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 1, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        real(wp), allocatable :: coordinates(:,:)
        real(wp)              :: energy_electronvolt, gradient(3)
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad == 0 .or. igrad == 1 )then
            allocate(coordinates(1+size(fixed_ni_coordinates_bohr, 1),3))
            coordinates(1,:)  = x(1,:)
            coordinates(2:,:) = fixed_ni_coordinates_bohr*bohr_to_angstrom
            call evaluate_fixed_hydrogen_eam(coordinates, 7, energy_electronvolt, gradient)
            p(1) = energy_electronvolt+energy_zero_hartree*hartree_to_electronvolt+ &
                & eam7_asymptote_correction_electronvolt
            if( igrad == 1 ) g(1,1,:) = gradient
        elseif( present(status) )then
            call status%set(status_derivative_unavailable, 'HNi_EAM7_1998 provides energy and first derivatives')
        endif
    end subroutine evaluate
end module chempeslib_hni_eam7_1998_pes

!> @brief Provide the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hni_eam7_1998_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 1, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
