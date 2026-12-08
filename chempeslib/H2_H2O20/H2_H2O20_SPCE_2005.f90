! System:                        H2_H2O20
! Functional form:               SPC/E electrostatic plus Lennard-Jones cage interaction
! Common name:                   H2 in the small sII clathrate cage
! Reference:                     S. Alavi, J. A. Ripmeester, and D. D. Klug,
!                                J. Chem. Phys. 123, 024507 (2005), doi:10.1063/1.1953577
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              62 (2 active H atoms and a fixed 20-water cage)
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; the released fixed cage is embedded
! Notes:                         Public coordinates contain only the two active H2 atoms

!> @brief Implement the fixed-cage H2@(H2O)20 SPC/E interaction potential.
module chempeslib_h2_h2o20_spce_2005_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the cage-interaction energy and optional Cartesian gradient of H2.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 2, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step, p, flat_gradient, evaluation_status)
            if( .not. evaluation_status%failed() )then
                do atom=1, natoms
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'H2_H2O20_SPCE_2005 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate the interaction with all 20 fixed water molecules in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,            only: cartesian_distance
        use chempeslib_h2_h2o20_parameters, only: cage_coordinates_bohr
        use chempeslib_status,              only: chempeslib_status_t
        use chempeslib_units,               only: coordinates_to_bohr, electronvolt_to_inverse_centimeter, &
            & electronvolt_to_kilojoule_per_mole, hartree_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: published_angstrom_per_bohr              = 0.529177_wp
        real(wp), parameter :: lennard_jones_sigma_angstrom             = 3.10134_wp
        real(wp), parameter :: lennard_jones_epsilon_kilojoule_per_mole = 0.430624_wp
        real(wp), parameter :: water_hydrogen_charge                    = 0.4238_wp
        real(wp), parameter :: water_oxygen_charge                      = -0.8476_wp
        real(wp), parameter :: h2_center_charge                         = -0.9864_wp
        real(wp), parameter :: h2_hydrogen_charge                       = 0.4932_wp
        real(wp)            :: center(3), coordinates_bohr(2,3), distances(9), oxygen(3), water_hydrogen_1(3)
        real(wp)            :: water_hydrogen_2(3), coulomb_hartree, energy_inverse_centimeter, lennard_jones_ratio
        real(wp)            :: lennard_jones_kilojoule_per_mole, oxygen_center_distance
        integer             :: water
        if( status%failed() ) return
        call coordinates_to_bohr(coordinates, coordinates_bohr)
        center                    = 0.5_wp*(coordinates_bohr(1,:)+coordinates_bohr(2,:))
        energy_inverse_centimeter = 0.0_wp
        do water=1, 20
            oxygen                 = cage_coordinates_bohr(:, water)
            water_hydrogen_1       = cage_coordinates_bohr(:, 20+2*water-1)
            water_hydrogen_2       = cage_coordinates_bohr(:, 20+2*water)
            oxygen_center_distance = cartesian_distance(oxygen, center)
            distances(1)           = cartesian_distance(oxygen, coordinates_bohr(1,:))
            distances(2)           = cartesian_distance(oxygen, coordinates_bohr(2,:))
            distances(3)           = oxygen_center_distance
            distances(4)           = cartesian_distance(water_hydrogen_1, coordinates_bohr(1,:))
            distances(5)           = cartesian_distance(water_hydrogen_1, coordinates_bohr(2,:))
            distances(6)           = cartesian_distance(water_hydrogen_1, center)
            distances(7)           = cartesian_distance(water_hydrogen_2, coordinates_bohr(1,:))
            distances(8)           = cartesian_distance(water_hydrogen_2, coordinates_bohr(2,:))
            distances(9)           = cartesian_distance(water_hydrogen_2, center)
            lennard_jones_ratio    = lennard_jones_sigma_angstrom/ (oxygen_center_distance*published_angstrom_per_bohr)
            lennard_jones_kilojoule_per_mole = 4.0_wp*lennard_jones_epsilon_kilojoule_per_mole* (lennard_jones_ratio** &
                & 12-lennard_jones_ratio**6)
            coulomb_hartree = water_oxygen_charge*h2_hydrogen_charge/distances(1)+ h2_hydrogen_charge* &
                & water_oxygen_charge/distances(2)+ h2_center_charge*water_oxygen_charge/distances(3)+ &
                & water_hydrogen_charge*h2_hydrogen_charge/distances(4)+ water_hydrogen_charge*h2_hydrogen_charge/ &
                & distances(5)+ water_hydrogen_charge*h2_center_charge/distances(6)+ water_hydrogen_charge* &
                & h2_hydrogen_charge/distances(7)+ water_hydrogen_charge*h2_hydrogen_charge/distances(8)+ &
                & water_hydrogen_charge*h2_center_charge/distances(9)
            energy_inverse_centimeter = energy_inverse_centimeter+coulomb_hartree*hartree_to_inverse_centimeter+ &
                & lennard_jones_kilojoule_per_mole/electronvolt_to_kilojoule_per_mole* &
                & electronvolt_to_inverse_centimeter
        enddo
        values(1) = energy_inverse_centimeter/electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev
end module chempeslib_h2_h2o20_spce_2005_pes

!> @brief Provide the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2_h2o20_spce_2005_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms = 2, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
