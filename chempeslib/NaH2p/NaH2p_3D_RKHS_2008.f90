! System:                        NaH2p
! Functional form:               three-dimensional reproducing-kernel Hilbert-space interpolation
! Common name:                   Na+--H2 3D RKHS
! Reference:                     B. L. J. Poad et al., J. Chem. Phys. 129, 184306 (2008)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released grid, coefficients, and H2 spline are embedded
! Notes:                         Full H2 stretch, Na+--H2 Jacobi distance, and Jacobi angle.

!> @brief Evaluate the Poad-Buchachenko-Bennett Na+--H2 three-dimensional surface.
module chempeslib_nah2p_3d_rkhs_2008_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the Na+--H2 energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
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
                'NaH2p_3D_RKHS_2008 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the Na+--H2 fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate the complete released Na+--H2 and H2 surface in electronvolts.
    function energy_electronvolt( coordinates ) result(energy)
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_units,                only: bohr_to_angstrom, hartree_to_electronvolt, &
            & hartree_to_inverse_centimeter
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: energy
        real(wp), parameter  :: hydrogen_masses(2) = [1.00782503223_wp, 1.00782503223_wp]
        real(wp)             :: cosine_theta, diatomic_distance_angstrom, diatomic_distance_bohr
        real(wp)             :: interaction_inverse_cm, jacobi_coordinates(3,3), jacobi_distance_bohr
        real(wp)             :: pair_inverse_cm
        logical              :: valid
        jacobi_coordinates(1,:) = coordinates(3,:)
        jacobi_coordinates(2,:) = coordinates(1,:)
        jacobi_coordinates(3,:) = coordinates(2,:)
        call rigid_diatom_jacobi_coordinates(jacobi_coordinates, hydrogen_masses, jacobi_distance_bohr, &
            & cosine_theta, valid)
        diatomic_distance_angstrom = cartesian_distance(coordinates(1,:), coordinates(2,:))
        diatomic_distance_bohr     = diatomic_distance_angstrom/bohr_to_angstrom
        if( .not. valid )then
            energy = huge(1.0_wp)
            return
        endif
        interaction_inverse_cm = interaction_energy_inverse_cm(diatomic_distance_bohr, jacobi_distance_bohr, &
            & cosine_theta)
        pair_inverse_cm = h2_pair_energy_inverse_cm(diatomic_distance_angstrom)
        energy          = (interaction_inverse_cm+pair_inverse_cm)/hartree_to_inverse_centimeter*hartree_to_electronvolt
    end function energy_electronvolt

    !> @brief Evaluate the released tensor-product RKHS interaction in inverse centimeters.
    pure function interaction_energy_inverse_cm( diatomic_distance_bohr, jacobi_distance_bohr, cosine_theta ) &
            result(energy)
        use chempeslib_constants,                only: PI
        use chempeslib_nah2p_3d_2008_parameters, only: angular_grid_degrees, coefficients, &
            & diatomic_grid_bohr, jacobi_grid_bohr
        use chempeslib_rkhs,              only: reciprocal_power_n2
        use chempeslib_special_functions, only: associated_legendre_polynomial
        real(wp), intent(in) :: diatomic_distance_bohr, jacobi_distance_bohr, cosine_theta
        real(wp)             :: energy
        real(wp)             :: angular_kernel, diatomic_kernel, grid_cosine, radial_kernel
        real(wp)             :: first_reduced, second_reduced
        integer              :: degree, index, power
        energy         = 0.0_wp
        second_reduced = (diatomic_distance_bohr-1.4_wp)/1.4_wp
        do index=1, size(coefficients)
            radial_kernel  = reciprocal_power_n2(jacobi_grid_bohr(index), jacobi_distance_bohr, 2)
            grid_cosine    = cos(angular_grid_degrees(index)*PI/180.0_wp)
            angular_kernel = 0.0_wp
            do degree=0, 6, 2
                angular_kernel = angular_kernel + associated_legendre_polynomial(degree, 0, grid_cosine)* &
                    & associated_legendre_polynomial(degree, 0, cosine_theta)
            enddo
            first_reduced   = (diatomic_grid_bohr(index)-1.4_wp)/1.4_wp
            diatomic_kernel = 1.0_wp
            do power=1, 10
                diatomic_kernel = diatomic_kernel+(first_reduced*second_reduced)**power
            enddo
            energy = energy+coefficients(index)*radial_kernel*angular_kernel*diatomic_kernel
        enddo
    end function interaction_energy_inverse_cm

    !> @brief Evaluate the released 42-point H2 cubic spline in inverse centimeters.
    function h2_pair_energy_inverse_cm( distance_angstrom ) result(energy)
        use chempeslib_interpolation, only: cubic_spline_polynomial_coefficients, &
            & evaluate_cubic_spline_polynomial
        use chempeslib_nah2p_3d_2008_parameters, only: h2_spline_coordinates_angstrom, &
            & h2_spline_values_inverse_cm
        real(wp), intent(in) :: distance_angstrom
        real(wp)             :: energy
        real(wp)             :: first(42), second(42), third(42)
        call cubic_spline_polynomial_coefficients(h2_spline_coordinates_angstrom, h2_spline_values_inverse_cm, &
            & first, second, third)
        energy = evaluate_cubic_spline_polynomial(h2_spline_coordinates_angstrom, h2_spline_values_inverse_cm, first, &
            & second, third, distance_angstrom)
    end function h2_pair_energy_inverse_cm
end module chempeslib_nah2p_3d_rkhs_2008_pes

!> @brief Expose NaH2p_3D_RKHS_2008 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                  only: wp
    use chempeslib_nah2p_3d_rkhs_2008_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
