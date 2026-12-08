!> @brief Adapt the released He--H2+ RKHS fits to Cartesian geometries.
module chempeslib_heh2p_rkhs_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_heh2p_rkhs
    integer, parameter, public :: level_fci               = 1, level_mrciq_lr = 2, level_mp2 = 3
    real(wp), parameter        :: fci_he_coefficients(13) = [ &
        1.4607052781134291_wp, 2.8820010945364949_wp, -3.4215724179324090_wp, &
        96.452411178877199_wp, -3304.8226974189261_wp, 89711.319427535549_wp, &
        -1677314.4764108122_wp, 21179550.008693457_wp, -176458143.78657210_wp, &
        928389438.74672687_wp, -2792961078.7000194_wp, 3667131828.9247351_wp, &
        2.1770149125762095_wp]
    real(wp), parameter :: fci_h2_coefficients(13) = [ &
        1.0187329739360240_wp, 1.6427288815351817_wp, -0.73635966940340725_wp, &
        5.1598925267102205_wp, -83.517326447967520_wp, 881.03015485244248_wp, &
        -5696.2664864874414_wp, 23534.011016663684_wp, -62775.390381188619_wp, &
        104921.46142264079_wp, -100077.26031466493_wp, 41598.163770554645_wp, &
        0.99821070143869606_wp]
    real(wp), parameter :: mrciq_he_coefficients(13) = [ &
        3.2233398865576910_wp, 2.8140238576362075_wp, -3.3885062843889191_wp, &
        86.578369632144941_wp, -2929.2064910602976_wp, 73876.513409500127_wp, &
        -1280675.3543930338_wp, 14775779.204776313_wp, -110729495.67500649_wp, &
        512524888.74876255_wp, -1315519328.5011687_wp, 1401896260.3220801_wp, &
        2.1737434370604722_wp]
    real(wp), parameter :: mrciq_h2_coefficients(13) = [ &
        1.0185817913777047_wp, 1.6426016158795942_wp, -0.73688350635547695_wp, &
        5.1706704100481042_wp, -83.346600494014567_wp, 874.72395010350556_wp, &
        -5621.3191308852929_wp, 23054.489047468251_wp, -60955.753058022863_wp, &
        100818.87103555651_wp, -94989.664045708429_wp, 38921.331029687601_wp, &
        0.99809657513307815_wp]
    real(wp), parameter :: mp2_he_coefficients(13) = [ &
        10.6695577_wp, 2.38249330_wp, -4.42390579_wp, 60.4109106_wp, -3861.25161_wp, &
        104235.653_wp, -1887015.08_wp, 20959578.6_wp, -1.3551e8_wp, 4.1434e8_wp, &
        -44915363.6_wp, -2023399936.0_wp, 2.23281122_wp]
    real(wp), parameter :: mp2_h2_coefficients(13) = [ &
        1.01921689_wp, 1.64361518_wp, -0.73449753_wp, 5.10324938_wp, -81.5643228_wp, &
        847.329344_wp, -5377.78872_wp, 21730.0685_wp, -56454.3034_wp, 91470.4779_wp, &
        -84131.3637_wp, 33516.3571_wp, 0.99789130_wp]

    contains

    !> @brief Evaluate one He--H2+ surface and an optional numerical gradient.
    subroutine evaluate_heh2p_rkhs( x, igrad, electronic_level, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad, electronic_level
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,9)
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
                'He--H2+ RKHS surfaces provide energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the selected fit in the CHEMPESLIB eV contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            use chempeslib_units,  only: hartree_to_electronvolt
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = heh2p_energy_hartree(coordinates, electronic_level)*hartree_to_electronvolt
        end subroutine evaluate_energy_ev
    end subroutine evaluate_heh2p_rkhs

    !> @brief Evaluate a released He--H2+ fit in hartree from H, H, He coordinates.
    function heh2p_energy_hartree( coordinates, electronic_level ) result(energy)
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_units,                only: bohr_to_angstrom
        real(wp), intent(in) :: coordinates(:,:)
        integer, intent(in)  :: electronic_level
        real(wp)             :: energy
        real(wp), parameter  :: hydrogen_masses(2) = [1.007825032_wp, 1.007825032_wp]
        real(wp)             :: cosine_theta, diatomic_distance, he_distance(2), jacobi_coordinates(3,3)
        real(wp)             :: jacobi_distance, residual, short_range
        logical              :: valid
        jacobi_coordinates(1,:) = coordinates(3,:)
        jacobi_coordinates(2,:) = coordinates(1,:)
        jacobi_coordinates(3,:) = coordinates(2,:)
        call rigid_diatom_jacobi_coordinates(jacobi_coordinates, hydrogen_masses, jacobi_distance, cosine_theta, valid)
        diatomic_distance = cartesian_distance(coordinates(1,:), coordinates(2,:))/bohr_to_angstrom
        he_distance(1)    = cartesian_distance(coordinates(1,:), coordinates(3,:))/bohr_to_angstrom
        he_distance(2)    = cartesian_distance(coordinates(2,:), coordinates(3,:))/bohr_to_angstrom
        if( .not. valid )then
            energy = huge(1.0_wp)
            return
        endif
        cosine_theta = abs(cosine_theta)
        if( electronic_level == level_fci )then
            residual = fci_residual(jacobi_distance, diatomic_distance, cosine_theta)
            short_range = residual + aguado_paniagua(he_distance(1), fci_he_coefficients) + &
                & aguado_paniagua(he_distance(2), fci_he_coefficients) + long_range_he(he_distance(1), 1.4633_wp) + &
                & long_range_he(he_distance(2), 1.4633_wp) + aguado_paniagua(diatomic_distance, fci_h2_coefficients) + &
                & long_range_h2(diatomic_distance, 2.005815_wp)
            energy = short_range
        elseif( electronic_level == level_mrciq_lr )then
            residual = mrciq_residual(jacobi_distance, diatomic_distance, cosine_theta)
            short_range = residual + aguado_paniagua(he_distance(1), mrciq_he_coefficients) + &
                & aguado_paniagua(he_distance(2), mrciq_he_coefficients) + long_range_he(he_distance(1), 1.4633_wp) + &
                & long_range_he(he_distance(2), 1.4633_wp) + aguado_paniagua(diatomic_distance, &
                & mrciq_h2_coefficients) + long_range_h2(diatomic_distance, 2.005815_wp)
            energy = blend_mrciq_long_range(jacobi_distance, diatomic_distance, cosine_theta, short_range)
        elseif( electronic_level == level_mp2 )then
            residual = mp2_residual(jacobi_distance, diatomic_distance, cosine_theta)
            short_range = residual + aguado_paniagua(he_distance(1), mp2_he_coefficients) + &
                & aguado_paniagua(he_distance(2), mp2_he_coefficients) + long_range_he(he_distance(1), 1.4588686_wp) + &
                & long_range_he(he_distance(2), 1.4588686_wp) + aguado_paniagua(diatomic_distance, &
                & mp2_h2_coefficients) + long_range_h2(diatomic_distance, 1.9973041778_wp)
            energy = short_range
        else
            energy = 0.0_wp
        endif
    end function heh2p_energy_hartree

    !> @brief Evaluate the FCI three-body RKHS residual.
    pure function fci_residual( jacobi_distance, diatomic_distance, cosine_theta ) result(energy)
        use chempeslib_heh2p_fci_rkhs_parameters, only: angular_grid, coefficients, first_decay_power, &
            & first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp)             :: energy
        call rkhs_residual(jacobi_distance, diatomic_distance, cosine_theta, angular_grid, first_radial_grid, &
            & second_radial_grid, coefficients, first_decay_power, second_decay_power, energy)
    end function fci_residual

    !> @brief Evaluate the MRCI+Q three-body RKHS residual.
    pure function mrciq_residual( jacobi_distance, diatomic_distance, cosine_theta ) result(energy)
        use chempeslib_heh2p_mrciq_lr_rkhs_parameters, only: angular_grid, coefficients, first_decay_power, &
            & first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp)             :: energy
        call rkhs_residual(jacobi_distance, diatomic_distance, cosine_theta, angular_grid, first_radial_grid, &
            & second_radial_grid, coefficients, first_decay_power, second_decay_power, energy)
    end function mrciq_residual

    !> @brief Evaluate the MP2 three-body RKHS residual.
    pure function mp2_residual( jacobi_distance, diatomic_distance, cosine_theta ) result(energy)
        use chempeslib_heh2p_mp2_rkhs_parameters, only: angular_grid, coefficients, first_decay_power, &
            & first_radial_grid, second_decay_power, second_radial_grid
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp)             :: energy
        call rkhs_residual(jacobi_distance, diatomic_distance, cosine_theta, angular_grid, first_radial_grid, &
            & second_radial_grid, coefficients, first_decay_power, second_decay_power, energy)
    end function mp2_residual

    !> @brief Evaluate one angular--radial--radial RKHS residual.
    pure subroutine rkhs_residual( jacobi_distance, diatomic_distance, cosine_theta, angular_grid, first_grid, &
            second_grid, coefficients, first_decay, second_decay, energy )
        use chempeslib_rkhs, only: evaluate_ts2_rp2_3d
        real(wp), intent(in)  :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp), intent(in)  :: angular_grid(:), first_grid(:), second_grid(:), coefficients(:)
        integer, intent(in)   :: first_decay, second_decay
        real(wp), intent(out) :: energy
        real(wp)              :: derivative(3), point(3)
        point = [(1.0_wp-cosine_theta)/2.0_wp, jacobi_distance, diatomic_distance]
        call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, first_decay, &
            & second_decay, energy, derivative, compensated=.false.)
    end subroutine rkhs_residual

    !> @brief Evaluate one released Aguado--Paniagua two-body fit.
    pure function aguado_paniagua( distance, coefficients ) result(energy)
        real(wp), intent(in) :: distance, coefficients(13)
        real(wp)             :: energy, exponential, first_term, reduced_distance
        integer              :: order
        exponential      = exp(-coefficients(13)*distance)
        reduced_distance = distance*exponential
        first_term       = coefficients(1)*exp(-coefficients(2)*distance)/distance
        energy           = first_term
        do order=1, 10
            energy = energy+coefficients(order+2)*reduced_distance**order
        enddo
    end function aguado_paniagua

    !> @brief Evaluate the damped long-range He--H+ pair contribution.
    pure function long_range_he( distance, equilibrium_distance ) result(energy)
        real(wp), intent(in) :: distance, equilibrium_distance
        real(wp)             :: energy, shifted_distance
        shifted_distance = distance+8.0_wp*exp(-(distance-equilibrium_distance))
        energy = -0.5_wp*1.384_wp/shifted_distance**4 -0.5_wp*2.275_wp/shifted_distance**6 - 0.5_wp*10.620_wp/ &
            & shifted_distance**8 -20.41_wp/(6.0_wp*shifted_distance**7) - 37.56_wp/(24.0_wp*shifted_distance**8)
    end function long_range_he

    !> @brief Evaluate the damped long-range H--H+ pair contribution.
    pure function long_range_h2( distance, equilibrium_distance ) result(energy)
        real(wp), intent(in) :: distance, equilibrium_distance
        real(wp)             :: energy, shifted_distance
        shifted_distance = distance+10.0_wp*exp(-(distance-equilibrium_distance))
        energy = -0.5_wp*4.5_wp/shifted_distance**4 -0.5_wp*15.0_wp/shifted_distance**6 - 0.5_wp*131.25_wp/ &
            & shifted_distance**8 -159.75_wp/(6.0_wp*shifted_distance**7) - 1333.125_wp/(24.0_wp*shifted_distance**8)
    end function long_range_h2

    !> @brief Blend the short-range MRCI+Q fit with its analytical long-range tail.
    pure function blend_mrciq_long_range( jacobi_distance, diatomic_distance, cosine_theta, short_range ) &
            result(energy)
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta, short_range
        real(wp)             :: energy, long_range, switch
        long_range = heh2_long_range(jacobi_distance, diatomic_distance, cosine_theta) + &
            & aguado_paniagua(diatomic_distance, mrciq_h2_coefficients) + long_range_h2(diatomic_distance, 2.005815_wp)
        if( jacobi_distance <= 8.5_wp )then
            switch = 1.0_wp/(1.0_wp+exp((jacobi_distance-8.5_wp)/0.2_wp))
        else
            switch = exp(-(jacobi_distance-8.5_wp)/0.2_wp)/ (1.0_wp+exp(-(jacobi_distance-8.5_wp)/0.2_wp))
        endif
        energy = switch*short_range+(1.0_wp-switch)*long_range
    end function blend_mrciq_long_range

    !> @brief Evaluate the published anisotropic He--H2+ long-range interaction.
    pure function heh2_long_range( jacobi_distance, diatomic_distance, cosine_theta ) result(energy)
        real(wp), intent(in) :: jacobi_distance, diatomic_distance, cosine_theta
        real(wp)             :: energy, cap_phi, cap_theta, c6_0, c6_2, c8_0, c8_2
        real(wp)             :: induction, legendre2, legendre4, dispersion
        legendre2 = 0.5_wp*(3.0_wp*cosine_theta**2-1.0_wp)
        legendre4 = 0.125_wp*(35.0_wp*cosine_theta**4-30.0_wp*cosine_theta**2+3.0_wp)
        cap_theta = long_range_parameter(diatomic_distance, 1)
        cap_phi   = long_range_parameter(diatomic_distance, 2)
        c6_0      = long_range_parameter(diatomic_distance, 3)
        c6_2      = long_range_parameter(diatomic_distance, 4)
        c8_0      = long_range_parameter(diatomic_distance, 5)
        c8_2      = long_range_parameter(diatomic_distance, 6)
        induction = -1.384_wp/(2.0_wp*jacobi_distance**4) -2.275_wp/(2.0_wp*jacobi_distance**6) - 10.620_wp/(2.0_wp* &
            & jacobi_distance**8) -20.41_wp/(6.0_wp*jacobi_distance**7) - 37.56_wp/(24.0_wp*jacobi_distance**8) - &
            & 3.0_wp*cap_theta*legendre2/jacobi_distance**6 - 5.0_wp*1.384_wp*cap_phi*legendre4/jacobi_distance**8 - &
            & 6.0_wp*2.275_wp*cap_theta*legendre2/jacobi_distance**8
        dispersion = (-c6_0-c6_2*legendre2)/jacobi_distance**6 - (-c8_0-c8_2*legendre2)/jacobi_distance**8
        energy     = induction+dispersion
    end function heh2_long_range

    !> @brief Interpolate one H2+ multipole or dispersion parameter near two bohr.
    pure function long_range_parameter( distance, parameter_index ) result(value)
        real(wp), intent(in) :: distance
        integer, intent(in)  :: parameter_index
        real(wp)             :: value, displacement
        real(wp), parameter  :: table(6,3) = reshape([ &
            1.5306_wp, 1.6622_wp, 2.0825_wp, 0.55555_wp, 22.2_wp, 4.44_wp, &
            1.4178_wp, 3.2303_wp, 1.4542_wp, 0.7498_wp, 19.6_wp, 6.96_wp, &
            0.56403_wp, 4.6367_wp, 0.5620_wp, 0.6786_wp, 13.24_wp, 7.94_wp], [6, 3])
        displacement = distance-2.0_wp
        value = table(parameter_index,1)+table(parameter_index,2)*displacement + 0.5_wp*table(parameter_index,3)* &
            & displacement**2
        if( parameter_index == 2 ) value = value+3.8853_wp*displacement**3/6.0_wp
    end function long_range_parameter
end module chempeslib_heh2p_rkhs_runtime
