!> @brief Evaluate two-state XH2 neural networks expressed in inverse distances and a Jacobi angle.
module chempeslib_xh2_diabatic
    use chempeslib_geometry,       only: all_pair_distances, cross_product_3d
    use chempeslib_neural_network, only: evaluate_two_hidden_tanh_outputs
    use chempeslib_kinds,          only: wp
    use chempeslib_status,         only: chempeslib_status_t, status_derivative_unavailable, status_invalid_input, &
        & status_numerical_error
    use chempeslib_units, only: angstrom_to_bohr, hartree_to_electronvolt
    implicit none
    private
    public :: evaluate_xh2_dpem, xh2_network_matrix

    contains

    !> @brief Return a two-state Cartesian DPEM and its optional centered gradient.
    subroutine evaluate_xh2_dpem( matrix_at, x, igrad, u, ug, status )
        use chempeslib_finite_difference,  only: central_finite_difference_gradient, pes_value_evaluator
        use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
        procedure(pes_value_evaluator) :: matrix_at
        real(wp), intent(in)  :: x(3,3)
        integer, intent(in)   :: igrad
        real(wp), intent(out) :: u(2,2), ug(2,2,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        type(chempeslib_status_t) :: local_status
        real(wp)            :: values(4), gradient(4,9)
        real(wp), parameter :: step_angstrom = 1.0e-5_wp
        integer             :: atom, direction
        call local_status%clear()
        ug = 0.0_wp
        select case( igrad )
        case( 0 )
            call matrix_at(x, values, local_status)
        case( 1 )
            call central_finite_difference_gradient(matrix_at, x, step_angstrom, values, gradient, local_status)
            if( .not. local_status%failed() )then
                do atom=1, 3
                    do direction=1, 3
                        ug(:,:,atom,direction) = reshape(gradient(:,3*(atom-1)+direction), [2, 2])
                    enddo
                enddo
            endif
        case default
            call local_status%set(status_derivative_unavailable, 'XH2 DPEM supports derivative orders zero and one')
        end select
        if( local_status%failed() )then
            ! The Python ABI has no status argument. An undefined matrix must remain distinguishable from a zero DPEM.
            u  = ieee_value(0.0_wp, ieee_quiet_nan)
            ug = ieee_value(0.0_wp, ieee_quiet_nan)
        else
            u = reshape(values, [2, 2])
        endif
        if( present(status) ) status = local_status
    end subroutine evaluate_xh2_dpem

    !> @brief Contract released weights using the signed X-H2 angle and the optional short-range cap.
    subroutine xh2_network_matrix( x, values, status, w1, b1, w2, b2, w3, b3, sine_modulation, repulsive_core_bohr )
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(wp), intent(in)  :: x(:,:), w1(:,:), b1(:), w2(:,:), b2(:), w3(:,:), b3(:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        logical, intent(in)            :: sine_modulation
        real(wp), intent(in), optional :: repulsive_core_bohr(3)
        real(wp)                       :: distances(3), inverse_distances(3), descriptor(3), angular_factor, midpoint_distance
        real(wp)                       :: hh_axis(3), midpoint_to_x(3), output(3)
        ! Both original evaluators divide their fitted network outputs by this factor to return hartree.
        real(wp), parameter :: release_output_scale = 27.211438505_wp
        values = 0.0_wp
        if( status%failed() ) return
        if( .not. all(ieee_is_finite(x)) )then
            call status%set(status_invalid_input, 'XH2 coordinates must be finite')
            return
        endif
        call all_pair_distances(x, distances)
        distances = distances*angstrom_to_bohr
        if( present(repulsive_core_bohr) )then
            if( any(distances < repulsive_core_bohr) )then
                values = [hartree_to_electronvolt, 0.0_wp, 0.0_wp, hartree_to_electronvolt]
                return
            endif
        endif
        if( any(distances <= tiny(1.0_wp)) )then
            call status%set(status_numerical_error, 'XH2 inverse distances are undefined for coincident atoms')
            return
        endif
        hh_axis           = x(3,:)-x(2,:)
        midpoint_to_x     = (x(1,:)-x(2,:)) - 0.5_wp*hh_axis
        midpoint_distance = norm2(midpoint_to_x)
        if( midpoint_distance <= epsilon(1.0_wp)*norm2(hh_axis) )then
            call status%set(status_numerical_error, 'XH2 diabatic coupling has no unique limit at the H2 midpoint')
            return
        endif
        hh_axis        = hh_axis/norm2(hh_axis)
        midpoint_to_x  = midpoint_to_x/midpoint_distance
        angular_factor = dot_product(midpoint_to_x, hh_axis)
        if( sine_modulation ) angular_factor = angular_factor*norm2(cross_product_3d(midpoint_to_x, hh_axis))
        inverse_distances = 1.0_wp/distances
        descriptor        = [sum(inverse_distances(1:2)), norm2(inverse_distances(1:2)), inverse_distances(3)]
        call evaluate_two_hidden_tanh_outputs(descriptor, w1, b1, w2, b2, w3, b3, output)
        values = [output(1), output(3)*angular_factor, output(3)*angular_factor, output(2)] * &
            & (hartree_to_electronvolt/release_output_scale)
    end subroutine xh2_network_matrix
end module chempeslib_xh2_diabatic
