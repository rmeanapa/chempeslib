!> @brief Adapt internal-coordinate PES kernels to Cartesian CHEMPOTPY interfaces.
module chempotpy_internal_coordinates
    use chempotpy_geometry, only: cross_product_3d, transform_internal_gradient_to_cartesian, &
        & triatomic_distance_jacobian
    use chempotpy_kinds, only: wp
    use chempotpy_units, only: bohr_to_angstrom, hartree_per_bohr_to_ev_per_angstrom, &
        & hartree_to_electronvolt
    implicit none
    private
    public :: branched_tetratomic_coordinates
    public :: chain_tetratomic_coordinates
    public :: finalize_legacy_triatomic_surface
    public :: prepare_legacy_triatomic_coordinates
    public :: rigid_diatom_jacobi_coordinates

    contains

    !> @brief Build bond, stretch, angle, and torsion coordinates for X-A-B-X.
    pure subroutine branched_tetratomic_coordinates( coordinates, center, terminal, first_substituent, &
            & second_substituent, internal_coordinates )
        use chempotpy_constants, only: PI
        real(wp), intent(in)  :: coordinates(:,:)
        integer, intent(in)   :: center, terminal, first_substituent, second_substituent
        real(wp), intent(out) :: internal_coordinates(6)
        real(wp)              :: axis(3), first_bond(3), first_normal(3), second_bond(3), second_normal(3)
        real(wp)              :: cosine_torsion, sine_torsion
        axis                    = coordinates(terminal,:)-coordinates(center,:)
        first_bond              = coordinates(first_substituent,:)-coordinates(center,:)
        second_bond             = coordinates(second_substituent,:)-coordinates(center,:)
        internal_coordinates(1) = norm2(axis)
        internal_coordinates(2) = norm2(first_bond)
        internal_coordinates(3) = acos(max(-1.0_wp, min(1.0_wp, dot_product(first_bond, axis)/ &
            & (internal_coordinates(2)*internal_coordinates(1)))))
        internal_coordinates(4) = norm2(second_bond)
        internal_coordinates(5) = acos(max(-1.0_wp, min(1.0_wp, dot_product(second_bond, axis)/ &
            & (internal_coordinates(4)*internal_coordinates(1)))))
        first_normal   = cross_product_3d(first_bond, axis)
        second_normal  = cross_product_3d(second_bond, axis)
        cosine_torsion = dot_product(second_normal, first_normal)
        sine_torsion            = dot_product(second_normal, cross_product_3d(first_normal, axis))/ &
            & internal_coordinates(1)
        internal_coordinates(6) = modulo(atan2(sine_torsion, cosine_torsion), 2.0_wp*PI)
    end subroutine branched_tetratomic_coordinates

    !> @brief Build bond, terminal stretches, angles, and torsion for X-A-B-Y.
    pure subroutine chain_tetratomic_coordinates( coordinates, first_center, second_center, first_terminal, &
            & second_terminal, internal_coordinates )
        use chempotpy_constants, only: PI
        real(wp), intent(in)  :: coordinates(:,:)
        integer, intent(in)   :: first_center, second_center, first_terminal, second_terminal
        real(wp), intent(out) :: internal_coordinates(6)
        real(wp)              :: axis(3), first_bond(3), first_normal(3), second_bond(3), second_normal(3)
        real(wp)              :: cosine_torsion, sine_torsion
        axis                    = coordinates(first_center,:)-coordinates(second_center,:)
        first_bond              = coordinates(first_terminal,:)-coordinates(first_center,:)
        second_bond             = coordinates(second_terminal,:)-coordinates(second_center,:)
        internal_coordinates(1) = norm2(axis)
        internal_coordinates(2) = norm2(first_bond)
        internal_coordinates(3) = acos(max(-1.0_wp, min(1.0_wp, -dot_product(first_bond, axis)/ &
            & (internal_coordinates(2)*internal_coordinates(1)))))
        internal_coordinates(4) = norm2(second_bond)
        internal_coordinates(5) = acos(max(-1.0_wp, min(1.0_wp, dot_product(second_bond, axis)/ &
            & (internal_coordinates(4)*internal_coordinates(1)))))
        first_normal   = cross_product_3d(second_bond, axis)
        second_normal  = cross_product_3d(first_bond, axis)
        cosine_torsion = dot_product(first_normal, second_normal)
        sine_torsion            = dot_product(first_normal, cross_product_3d(second_normal, axis))/ &
            & internal_coordinates(1)
        internal_coordinates(6) = modulo(atan2(sine_torsion, cosine_torsion), 2.0_wp*PI)
    end subroutine chain_tetratomic_coordinates

    !> @brief Build historical triatomic distances in bohr and their Cartesian Jacobian.
    pure subroutine prepare_legacy_triatomic_coordinates( coordinates_angstrom, distances_bohr, distance_jacobian )
        real(wp), intent(in)  :: coordinates_angstrom(3,3)
        real(wp), intent(out) :: distances_bohr(3), distance_jacobian(3,9)
        real(wp)              :: distances_angstrom(3)
        call triatomic_distance_jacobian(coordinates_angstrom, distances_angstrom, distance_jacobian)
        distances_bohr = distances_angstrom/bohr_to_angstrom
    end subroutine prepare_legacy_triatomic_coordinates

    !> @brief Convert rare-gas--diatom Cartesian coordinates to rigid-rotor Jacobi coordinates.
    pure subroutine rigid_diatom_jacobi_coordinates( coordinates_angstrom, diatom_masses, distance_bohr, &
            & cosine_theta, valid )
        real(wp), intent(in)           :: coordinates_angstrom(3,3), diatom_masses(2)
        real(wp), intent(out)          :: distance_bohr, cosine_theta
        logical, intent(out), optional :: valid
        real(wp)                       :: bond_axis(3), bond_length, center_of_mass(3)
        real(wp)                       :: intermolecular_axis(3), distance_angstrom, total_mass
        total_mass = sum(diatom_masses)
        if( total_mass <= 0.0_wp )then
            distance_bohr = 0.0_wp; cosine_theta = 0.0_wp
            if( present(valid) ) valid = .false.
            return
        endif
        center_of_mass      = (diatom_masses(1)*coordinates_angstrom(2,:)+ diatom_masses(2)*coordinates_angstrom(3, &
            & :))/total_mass
        bond_axis           = coordinates_angstrom(3,:)-coordinates_angstrom(2,:)
        intermolecular_axis = center_of_mass-coordinates_angstrom(1,:)
        bond_length         = norm2(bond_axis)
        distance_angstrom   = norm2(intermolecular_axis)
        distance_bohr       = distance_angstrom/bohr_to_angstrom
        if( bond_length <= tiny(1.0_wp) .or. distance_angstrom <= tiny(1.0_wp) )then
            cosine_theta = 0.0_wp
            if( present(valid) ) valid = .false.
            return
        endif
        cosine_theta = dot_product(bond_axis, intermolecular_axis)/(bond_length*distance_angstrom)
        cosine_theta = max(-1.0_wp, min(1.0_wp, cosine_theta))
        if( present(valid) ) valid = .true.
    end subroutine rigid_diatom_jacobi_coordinates

    !> @brief Convert and pack one triatomic internal-coordinate result for the historical PES contract.
    subroutine finalize_legacy_triatomic_surface( derivative_order, energy_hartree, internal_gradient, &
            distance_jacobian, energy_electronvolt, gradient_electronvolt_per_angstrom, coupling_per_angstrom )
        integer, intent(in)   :: derivative_order
        real(wp), intent(in)  :: energy_hartree, internal_gradient(3), distance_jacobian(3,9)
        real(wp), intent(out) :: energy_electronvolt(1)
        real(wp), intent(out) :: gradient_electronvolt_per_angstrom(1,3,3)
        real(wp), intent(out) :: coupling_per_angstrom(1,1,3,3)
        real(wp)              :: cartesian_gradient(9)
        gradient_electronvolt_per_angstrom = 0.0_wp
        coupling_per_angstrom              = 0.0_wp
        energy_electronvolt(1)             = energy_hartree*hartree_to_electronvolt
        if( derivative_order == 1 )then
            call transform_internal_gradient_to_cartesian( &
                internal_gradient*hartree_per_bohr_to_ev_per_angstrom, distance_jacobian, cartesian_gradient)
            gradient_electronvolt_per_angstrom(1,:,:) = transpose(reshape(cartesian_gradient, [3, 3]))
        elseif( derivative_order == 2 )then
        endif
    end subroutine finalize_legacy_triatomic_surface
end module chempotpy_internal_coordinates
