!> @brief Evaluate coupled spherical-harmonic expansions for rigid asymmetric-top--linear-rotor interactions.
module chempeslib_rigid_rotor_expansion
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_asymmetric_top_linear_expansion
    public :: asymmetric_top_linear_angular_basis

    contains

    !> @brief Evaluate one real asymmetric-top--linear-rotor coupled angular basis function.
    pure function asymmetric_top_linear_angular_basis( l1, m1, l2, coupled_l, theta_1, phi_1, theta_2, phi_2 ) &
            result( basis )
        use chempeslib_special_functions, only: spherical_harmonic, wigner_three_j
        integer, intent(in)  :: l1, m1, l2, coupled_l
        real(wp), intent(in) :: theta_1, phi_1, theta_2, phi_2
        real(wp)             :: basis, normalization
        complex(wp)          :: summation
        integer              :: delta_m0, phase, r, r1, r2, sign_index
        delta_m0 = 0
        if( m1 == 0 ) delta_m0=1
        normalization = sqrt(real((1+delta_m0)*(2*l1+1), wp)/2.0_wp)/real(1+delta_m0, wp)
        phase         = 1
        if( modulo(l1+m1+l2+coupled_l, 2) /= 0 ) phase=-1
        summation = cmplx(0.0_wp, 0.0_wp, wp)
        do sign_index=1, 2-delta_m0
            if( sign_index == 1 )then
                r1 = m1
            else
                r1 = -m1
            endif
            do r2=-l2, l2
                r = -r1-r2
                if( abs(r) > coupled_l ) cycle
                if( r1 == m1 )then
                    summation = summation+wigner_three_j(l1, l2, coupled_l, r1, r2, r)* spherical_harmonic(l2, r2, &
                        & theta_2, phi_2)* spherical_harmonic(coupled_l, r, theta_1, phi_1)
                endif
                if( r1 == -m1 )then
                    summation = summation+real(phase, wp)*wigner_three_j(l1, l2, coupled_l, r1, r2, r)* &
                        & spherical_harmonic(l2, r2, theta_2, phi_2)* spherical_harmonic(coupled_l, r, theta_1, phi_1)
                endif
            enddo
        enddo
        basis = normalization*real(summation, wp)
    end function asymmetric_top_linear_angular_basis

    !> @brief Interpolate and contract a tabulated rigid-rotor angular expansion.
    subroutine evaluate_asymmetric_top_linear_expansion( radius, theta_1, phi_1, theta_2, phi_2, radial_grid, &
            & l1_values, m1_values, l2_values, l_values, radial_coefficients, energy )
        use chempeslib_interpolation, only: cubic_spline_coefficients, evaluate_cubic_spline
        real(wp), intent(in)  :: radius, theta_1, phi_1, theta_2, phi_2, radial_grid(:)
        integer, intent(in)   :: l1_values(:), m1_values(:), l2_values(:), l_values(:)
        real(wp), intent(in)  :: radial_coefficients(size(l1_values),size(radial_grid))
        real(wp), intent(out) :: energy
        real(wp)              :: coefficient, second_derivatives(size(radial_grid)), scaled_radius
        integer               :: term
        energy        = 0.0_wp
        scaled_radius = min(max(radius, radial_grid(1)), radial_grid(size(radial_grid)))
        do term=1, size(l1_values)
            call cubic_spline_coefficients(radial_grid, radial_coefficients(term,:), 1.0e30_wp, 1.0e30_wp, &
                & second_derivatives)
            call evaluate_cubic_spline(radial_grid, radial_coefficients(term,:), second_derivatives, scaled_radius, &
                & coefficient)
            if( radius < radial_grid(1) )then
                coefficient = coefficient*(radial_grid(1)/radius)**12
            elseif( radius > radial_grid(size(radial_grid)) )then
                coefficient = coefficient*(radial_grid(size(radial_grid))/radius)**6
            endif
            energy = energy+coefficient*asymmetric_top_linear_angular_basis(l1_values(term), m1_values(term), &
                & l2_values(term), l_values(term), theta_1, phi_1, theta_2, phi_2)
        enddo
    end subroutine evaluate_asymmetric_top_linear_expansion
end module chempeslib_rigid_rotor_expansion
