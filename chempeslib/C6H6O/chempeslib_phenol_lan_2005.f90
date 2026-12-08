!> @brief Implement the Lan--Domcke two-coordinate, three-state phenol Hamiltonian.
module chempeslib_phenol_lan_2005
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_adiabatic_values_ev
    public :: evaluate_diabatic_flat_ev
    public :: evaluate_diabatic_matrix_ev
    public :: phenol_active_coordinates

    contains

    !> @brief Extract the O--H distance and periodic C--C--O--H dihedral from ordered phenol Cartesians.
    pure subroutine phenol_active_coordinates( coordinates, distance_angstrom, dihedral_radian )
        use chempeslib_geometry, only: cartesian_distance, signed_dihedral_angle
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: distance_angstrom, dihedral_radian
        real(wp)              :: raw_dihedral
        distance_angstrom = cartesian_distance(coordinates(7,:), coordinates(13,:))
        raw_dihedral       = signed_dihedral_angle(coordinates(2,:), coordinates(1,:), coordinates(7,:), &
            & coordinates(13,:))
        dihedral_radian = 0.5_wp*atan2(sin(2.0_wp*raw_dihedral), cos(2.0_wp*raw_dihedral))
        if( abs(dihedral_radian) < epsilon(1.0_wp) ) dihedral_radian = 0.0_wp
    end subroutine phenol_active_coordinates

    !> @brief Evaluate the released diabatic matrix in electronvolts.
    subroutine evaluate_diabatic_matrix_ev( coordinates, matrix, status )
        use chempeslib_status, only: chempeslib_status_t, status_invalid_input
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: matrix(3,3)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distance, dihedral
        real(wp) :: v201, v202, v20_minus, v20_plus, v211, v212, v21_minus, v21_plus
        real(wp) :: v221, v222, v22_minus, v22_plus, angular_factor
        matrix = 0.0_wp
        if( status%failed() ) return
        if( size(coordinates, 1) /= 13 .or. size(coordinates, 2) /= 3 )then
            call status%set(status_invalid_input, 'phenol coordinates must have shape (13,3)')
            return
        endif
        call phenol_active_coordinates(coordinates, distance, dihedral)
        angular_factor = 1.0_wp-cos(2.0_wp*dihedral)
        matrix(1,1) = morse(distance, 4.26302_wp, 2.66021_wp, 0.96994_wp)+ sigmoid(distance, 0.27037_wp, 1.96606_wp, &
            & 0.685264_wp, -1.0_wp)*angular_factor
        v201      = morse(distance, 0.192205_wp, 5.67356_wp, 1.03171_wp)+5.50696_wp
        v202      = 4.70601_wp*exp(-2.49826_wp*(distance-0.988188_wp))+3.3257_wp
        v20_plus  = v201+v202
        v20_minus = v201-v202
        v211      = sigmoid(distance, -0.2902_wp, 2.05715_wp, 1.01574_wp, -1.0_wp)
        v212      = sigmoid(distance, -73.329_wp, 1.48285_wp, -0.1111_wp, -1.0_wp)-0.00055_wp
        v21_plus  = v211+v212
        v21_minus = v211-v212
        v221      = sigmoid(distance, 27.3756_wp, 1.66881_wp, 0.20557_wp, 1.0_wp)
        v222      = sigmoid(distance, 0.35567_wp, 1.43492_wp, 0.56968_wp, -1.0_wp)
        v22_plus  = v221+v222
        v22_minus = v221-v222
        matrix(2,2) = 0.5_wp*(v20_plus-sqrt(v20_minus**2+0.326432_wp))+ 0.5_wp*(v21_plus+sqrt(v21_minus**2+ &
            & 0.021105_wp))*angular_factor+ 0.5_wp*(v22_plus-sqrt(v22_minus**2))*angular_factor**2
        matrix(3,3) = morse(distance, 4.47382_wp, 2.38671_wp, 0.96304_wp)+4.85842_wp+ sigmoid(distance, 0.110336_wp, &
            & 1.21724_wp, 0.06778_wp, -1.0_wp)*angular_factor
        matrix(1,2) = sigmoid(distance, 1.47613_wp, 1.96984_wp, 0.494373_wp, -1.0_wp)*sin(dihedral)
        matrix(2,1) = matrix(1,2)
        matrix(2,3) = sigmoid(distance, 0.327204_wp, 1.22594_wp, 0.0700604_wp, -1.0_wp)*sin(dihedral)
        matrix(3,2) = matrix(2,3)
    end subroutine evaluate_diabatic_matrix_ev

    !> @brief Evaluate the flattened diabatic matrix for shared finite differences.
    subroutine evaluate_diabatic_flat_ev( coordinates, values, status )
        use chempeslib_status, only: chempeslib_status_t
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: matrix(3,3)
        call evaluate_diabatic_matrix_ev(coordinates, matrix, status)
        if( .not. status%failed() ) values = reshape(matrix, [9])
    end subroutine evaluate_diabatic_flat_ev

    !> @brief Evaluate the ordered adiabatic energies in electronvolts.
    subroutine evaluate_adiabatic_values_ev( coordinates, values, status )
        use chempeslib_linear_algebra, only: symmetric_eigendecomposition
        use chempeslib_status,         only: chempeslib_status_t, status_numerical_error
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: matrix(3,3)
        integer  :: solver_status
        call evaluate_diabatic_matrix_ev(coordinates, matrix, status)
        if( status%failed() ) return
        call symmetric_eigendecomposition(matrix, values, info=solver_status)
        if( solver_status /= 0 ) &
            call status%set(status_numerical_error, 'phenol diabatic diagonalization did not converge')
    end subroutine evaluate_adiabatic_values_ev

    !> @brief Evaluate a Morse potential in its published units.
    pure function morse( coordinate, depth, exponent, equilibrium ) result( value )
        real(wp), intent(in) :: coordinate, depth, exponent, equilibrium
        real(wp)             :: value
        value = depth*(1.0_wp-exp(-exponent*(coordinate-equilibrium)))**2
    end function morse

    !> @brief Evaluate the published signed sigmoid function.
    pure function sigmoid( coordinate, amplitude, center, width, sign_value ) result( value )
        real(wp), intent(in) :: coordinate, amplitude, center, width, sign_value
        real(wp)             :: value
        value = 0.5_wp*amplitude*(1.0_wp+sign_value*tanh((coordinate-center)/width))
    end function sigmoid
end module chempeslib_phenol_lan_2005
