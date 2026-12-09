!> @brief Adapt internal-coordinate PES kernels to Cartesian CHEMPESLIB interfaces.
module chempeslib_internal_coordinates
    use chempeslib_geometry, only: cross_product_3d, transform_internal_gradient_to_cartesian, &
        & triatomic_distance_jacobian
    use chempeslib_kinds, only: wp
    use chempeslib_units, only: bohr_to_angstrom, hartree_per_bohr_to_ev_per_angstrom, &
        & hartree_to_electronvolt
    implicit none
    private
    public :: branched_tetratomic_coordinates
    public :: chain_tetratomic_coordinates
    public :: finalize_legacy_triatomic_surface
    public :: prepare_legacy_triatomic_coordinates
    public :: atom_bent_xy2_coordinates
    public :: rigid_diatom_jacobi_coordinates
    public :: rigid_asymmetric_top_linear_coordinates

    contains

    !> @brief Build bond, stretch, angle, and torsion coordinates for X-A-B-X.
    pure subroutine branched_tetratomic_coordinates( coordinates, center, terminal, first_substituent, &
            & second_substituent, internal_coordinates )
        use chempeslib_constants, only: PI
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
        use chempeslib_constants, only: PI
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

    !> @brief Locate an atom in the bisector frame of a bent XY2 monomer, with origin at its mass center.
    pure subroutine atom_bent_xy2_coordinates( xyz, masses, radius, cosine_theta, phi, valid )
        real(wp), intent(in)  :: xyz(4,3), masses(3)
        real(wp), intent(out) :: radius, cosine_theta, phi
        logical, intent(out)  :: valid
        real(wp)              :: first(3), second(3), polar(3), planar(3), relative(3), x, y
        real(wp)              :: length_first, length_second, length_polar, length_planar
        ! Atom order: external atom, X, Y1, Y2. The polar axis points from X towards the Y atoms.
        valid = .false.; radius = 0.0_wp; cosine_theta = 0.0_wp; phi = 0.0_wp
        if( any(masses <= 0.0_wp) ) return
        first         = xyz(3,:)-xyz(2,:)
        second        = xyz(4,:)-xyz(2,:)
        length_first  = norm2(first)
        length_second = norm2(second)
        if( min(length_first, length_second) <= tiny(1.0_wp) ) return
        first        = first/length_first; second = second/length_second
        polar        = first+second; planar = first-second
        length_polar = norm2(polar); length_planar = norm2(planar)
        if( min(length_polar, length_planar) <= epsilon(1.0_wp) ) return
        polar    = polar/length_polar; planar = planar/length_planar
        relative = (xyz(1,:)-xyz(2,:))-(masses(2)*(xyz(3,:)-xyz(2,:))+masses(3)*(xyz(4,:)-xyz(2,:)))/sum(masses)
        radius   = norm2(relative)
        if( radius <= epsilon(1.0_wp)*max(length_first, length_second) ) return
        relative     = relative/radius
        cosine_theta = max(-1.0_wp, min(1.0_wp, dot_product(relative, polar)))
        x            = dot_product(relative, planar); y = dot_product(relative, cross_product_3d(polar, planar))
        if( max(abs(x), abs(y)) > tiny(1.0_wp) ) phi = atan2(y, x)
        valid = .true.
    end subroutine atom_bent_xy2_coordinates

    !> @brief Convert a planar four-atom asymmetric top and a linear rotor to five rigid-rotor coordinates.
    pure subroutine rigid_asymmetric_top_linear_coordinates( coordinates_angstrom, top_masses, radius_bohr, &
            & theta_1, phi_1, theta_2, phi_2, valid )
        use chempeslib_constants, only: PI
        real(wp), intent(in)           :: coordinates_angstrom(6,3), top_masses(4)
        real(wp), intent(out)          :: radius_bohr, theta_1, phi_1, theta_2, phi_2
        logical, intent(out), optional :: valid
        real(wp)                       :: body_x(3), body_x_reference(3), body_y(3), body_z(3)
        real(wp)                       :: body_z_reference(3), rotor_axis(3), separation(3)
        real(wp)                       :: inertia_xx, inertia_xz, inertia_zz, principal_axis_angle
        real(wp)                       :: rotor_center(3), top_center(3), total_mass, x_component, y_component
        real(wp)                       :: relative_position(3), z_component, vector_length
        integer                        :: atom
        total_mass = sum(top_masses)
        if( total_mass <= 0.0_wp )then
            radius_bohr = 0.0_wp; theta_1 = 0.0_wp; phi_1 = 0.0_wp; theta_2 = 0.0_wp; phi_2 = 0.0_wp
            if( present(valid) ) valid=.false.
            return
        endif
        top_center       = matmul(top_masses, coordinates_angstrom(1:4,:))/total_mass
        rotor_center     = 0.5_wp*(coordinates_angstrom(5,:)+coordinates_angstrom(6,:))
        body_z_reference = coordinates_angstrom(2,:)-coordinates_angstrom(1,:)
        body_z_reference = body_z_reference/norm2(body_z_reference)
        body_x_reference = coordinates_angstrom(4,:)-coordinates_angstrom(3,:)
        body_x_reference = body_x_reference-dot_product(body_x_reference, body_z_reference)*body_z_reference
        if( norm2(body_x_reference) <= tiny(1.0_wp) )then
            radius_bohr = 0.0_wp; theta_1 = 0.0_wp; phi_1 = 0.0_wp; theta_2 = 0.0_wp; phi_2 = 0.0_wp
            if( present(valid) ) valid=.false.
            return
        endif
        body_x_reference = body_x_reference/norm2(body_x_reference)
        inertia_xx       = 0.0_wp; inertia_xz = 0.0_wp; inertia_zz = 0.0_wp
        do atom=1, 4
            relative_position = coordinates_angstrom(atom,:)-top_center
            x_component       = dot_product(relative_position, body_x_reference)
            z_component       = dot_product(relative_position, body_z_reference)
            inertia_xx        = inertia_xx+top_masses(atom)*z_component**2
            inertia_xz        = inertia_xz-top_masses(atom)*x_component*z_component
            inertia_zz        = inertia_zz+top_masses(atom)*x_component**2
        enddo
        principal_axis_angle = 0.5_wp*atan2(-2.0_wp*inertia_xz, inertia_xx-inertia_zz)
        body_x               = cos(principal_axis_angle)*body_x_reference-sin(principal_axis_angle)*body_z_reference
        body_z               = sin(principal_axis_angle)*body_x_reference+cos(principal_axis_angle)*body_z_reference
        body_y               = cross_product_3d(body_z, body_x)
        body_y               = body_y/norm2(body_y)
        separation           = rotor_center-top_center
        rotor_axis           = coordinates_angstrom(6,:)-coordinates_angstrom(5,:)
        vector_length        = norm2(separation)
        if( vector_length <= tiny(1.0_wp) .or. norm2(rotor_axis) <= tiny(1.0_wp) )then
            radius_bohr = 0.0_wp; theta_1 = 0.0_wp; phi_1 = 0.0_wp; theta_2 = 0.0_wp; phi_2 = 0.0_wp
            if( present(valid) ) valid=.false.
            return
        endif
        radius_bohr   = vector_length/bohr_to_angstrom
        x_component   = dot_product(separation, body_x)
        y_component   = dot_product(separation, body_y)
        z_component   = dot_product(separation, body_z)
        theta_1       = acos(max(-1.0_wp, min(1.0_wp, z_component/vector_length)))
        phi_1         = modulo(atan2(y_component, x_component), 2.0_wp*PI)
        vector_length = norm2(rotor_axis)
        x_component   = dot_product(rotor_axis, body_x)
        y_component   = dot_product(rotor_axis, body_y)
        z_component   = dot_product(rotor_axis, body_z)
        theta_2       = acos(max(-1.0_wp, min(1.0_wp, z_component/vector_length)))
        phi_2         = modulo(atan2(y_component, x_component), 2.0_wp*PI)
        if( present(valid) ) valid=.true.
    end subroutine rigid_asymmetric_top_linear_coordinates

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
end module chempeslib_internal_coordinates
