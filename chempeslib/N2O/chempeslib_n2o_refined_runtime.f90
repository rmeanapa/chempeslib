!> @brief Evaluate the shared Ames B1b, D2n, and D2nB N2O functional form.
module chempeslib_n2o_refined_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_n2o_refined

    contains

    !> @brief Return one refined N2O energy and its optional numerical Cartesian gradient.
    subroutine evaluate_n2o_refined( x, igrad, minimum_hartree, reference_lengths_angstrom, alpha, &
            & dissociation_parameters, damping_parameters, exponents, coefficients, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: igrad, exponents(:,:)
        real(wp), intent(in)  :: x(3,3), minimum_hartree, reference_lengths_angstrom(2), alpha(2)
        real(wp), intent(in)  :: dissociation_parameters(6), damping_parameters(6), coefficients(:)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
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
                do atom=1, 3
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'The refined N2O surfaces provide energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the selected fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev

        !> @brief Evaluate one refined N2O parameterization in electronvolts.
        pure function energy_electronvolt( coordinates ) result(energy)
            use chempeslib_ames_spectroscopic, only: ames_refined_n2o_energy_hartree
            use chempeslib_geometry,           only: cartesian_distance
            use chempeslib_units,              only: hartree_to_electronvolt
            real(wp), intent(in) :: coordinates(:,:)
            real(wp)             :: angle, energy, first_distance, first_vector(3)
            real(wp)             :: second_distance, second_vector(3)
            first_vector    = coordinates(2,:)-coordinates(1,:)
            second_vector   = coordinates(3,:)-coordinates(1,:)
            first_distance  = cartesian_distance(coordinates(1,:), coordinates(2,:))
            second_distance = cartesian_distance(coordinates(1,:), coordinates(3,:))
            angle = acos(max(-1.0_wp, min(1.0_wp, dot_product(first_vector, second_vector)/ (first_distance* &
                & second_distance))))
            energy = ames_refined_n2o_energy_hartree(first_distance, second_distance, angle, minimum_hartree, &
                & reference_lengths_angstrom, alpha, dissociation_parameters, damping_parameters, exponents, &
                & coefficients)*hartree_to_electronvolt
        end function energy_electronvolt
    end subroutine evaluate_n2o_refined
end module chempeslib_n2o_refined_runtime
