! System:                        CH2O
! Functional form:               gradient-trained symmetric reproducing-kernel Hilbert-space interpolation
! Common name:                   CH2O energy-gradient RKHS
! Reference:                     D. Koner and M. Meuwly, MMunibas RKHS_CH2O release
! Number of derivatives:         1 (analytic)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; rebuilt RKHS coefficients and training distances are embedded
! Notes:                         Cartesian atom order is C, O, H, H; energies are relative to separated atoms.

!> @brief Evaluate the gradient-trained formaldehyde RKHS potential.
module chempeslib_ch2o_rkhs_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CH2O RKHS energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry, only: all_pair_distances_and_jacobian, transform_internal_gradient_to_cartesian
        use chempeslib_status,   only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp) :: cartesian_gradient(12), distance_gradient(6), distance_jacobian(6,12), distances(6)
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 .or. igrad == 1 )then
            call all_pair_distances_and_jacobian(x, distances, distance_jacobian)
            call kernel_energy_gradient(distances, p(1), distance_gradient)
            if( igrad == 1 )then
                call transform_internal_gradient_to_cartesian(distance_gradient, distance_jacobian, cartesian_gradient)
                g(1,:,:) = transpose(reshape(cartesian_gradient, [3, natoms]))
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'CH2O_RKHS provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate the symmetric six-distance RKHS energy and distance derivatives.
    pure subroutine kernel_energy_gradient( distances, energy, distance_gradient )
        use chempeslib_ch2o_rkhs_parameters, only: coefficients, training_distances
        use chempeslib_rkhs,                 only: add_compensated
        real(wp), intent(in)  :: distances(6)
        real(wp), intent(out) :: energy, distance_gradient(6)
        real(wp)              :: basis, d0(10), d1(10), d5(10), k0(10), k1(10), k5(10), reference(6)
        real(wp)              :: correction(7), partial(7), term(7)
        integer               :: index
        partial = 0.0_wp; correction = 0.0_wp
        do index=1, size(coefficients)
            reference = training_distances(index, :)
            call kernel_values(distances, reference, 5, k5, d5)
            call kernel_values(distances, reference, 1, k1, d1)
            call kernel_values(distances, reference, 0, k0, d0)
            basis = 2.0_wp*k5(1)+k5(2)+k5(3)+k5(4)+k5(5)+k5(6)+k5(7)+k5(8)+k5(9) + 2.0_wp*k5(10) + k1(1)*k1(2)*k1(6)+ &
                & k1(1)*k1(3)*k1(7)+k1(1)*k1(4)*k1(8) + k1(1)*k1(5)*k1(9)+k1(2)*k1(5)*k1(10)+k1(3)*k1(4)*k1(10) + &
                & k1(6)*k1(9)*k1(10)+k1(7)*k1(8)*k1(10) + k0(1)*k0(2)*k0(5)*k0(6)*k0(9)*k0(10) + k0(1)*k0(3)*k0(4)* &
                & k0(7)*k0(8)*k0(10)
            term(1) = basis*coefficients(index)
            term(2) = (2.0_wp*d5(1) + d1(1)*k1(2)*k1(6)+d1(1)*k1(3)*k1(7)+d1(1)* k1(4)*k1(8)+d1(1)*k1(5)*k1(9) + &
                & d0(1)*k0(2)*k0(5)*k0(6)*k0(9)*k0(10) + d0(1)*k0(3)*k0(4)*k0(7)* k0(8)*k0(10))*coefficients(index)
            term(3) = (d5(2)+d5(3) + k1(1)*d1(2)*k1(6)+k1(1)*d1(3)*k1(7)+d1(2)* k1(5)*k1(10) + d1(3)*k1(4)*k1(10)+ &
                & k0(1)*d0(2)*k0(5)*k0(6)*k0(9)*k0(10) + k0(1)*d0(3)*k0(4)*k0(7)* k0(8)*k0(10))*coefficients(index)
            term(4) = (d5(4)+d5(5) + k1(1)*d1(4)*k1(8)+k1(1)*d1(5)*k1(9)+k1(2)* d1(5)*k1(10) + k1(3)*d1(4)*k1(10)+ &
                & k0(1)*k0(2)*d0(5)*k0(6)*k0(9)*k0(10) + k0(1)*k0(3)*d0(4)*k0(7)* k0(8)*k0(10))*coefficients(index)
            term(5) = (d5(6)+d5(7) + k1(1)*k1(2)*d1(6)+k1(1)*k1(3)*d1(7)+d1(6)* k1(9)*k1(10) + d1(7)*k1(8)*k1(10)+ &
                & k0(1)*k0(2)*k0(5)*d0(6)*k0(9)*k0(10) + k0(1)*k0(3)*k0(4)*d0(7)* k0(8)*k0(10))*coefficients(index)
            term(6) = (d5(8)+d5(9) + k1(1)*k1(4)*d1(8)+k1(1)*k1(5)*d1(9)+k1(6)* d1(9)*k1(10) + k1(7)*d1(8)*k1(10)+ &
                & k0(1)*k0(2)*k0(5)*k0(6)*d0(9)*k0(10) + k0(1)*k0(3)*k0(4)*k0(7)* d0(8)*k0(10))*coefficients(index)
            term(7) = (2.0_wp*d5(10) + k1(2)*k1(5)*d1(10)+k1(3)*k1(4)*d1(10)+k1(6)* k1(9)*d1(10) + k1(7)*k1(8)*d1(10)+ &
                & k0(1)*k0(2)*k0(5)*k0(6)*k0(9)*d0(10) + k0(1)*k0(3)*k0(4)*k0(7)* k0(8)*d0(10))*coefficients(index)
            call add_compensated(term, partial, correction)
        enddo
        energy            = partial(1)+correction(1)
        distance_gradient = partial(2:7)+correction(2:7)
    end subroutine kernel_energy_gradient

    !> @brief Build the ten H-exchange-symmetrized n=3 reciprocal-power kernel values.
    pure subroutine kernel_values( distances, reference, decay_power, values, derivatives )
        use chempeslib_rkhs, only: reciprocal_power_n3, reciprocal_power_n3_derivative
        real(wp), intent(in)  :: distances(6), reference(6)
        integer, intent(in)   :: decay_power
        real(wp), intent(out) :: values(10), derivatives(10)
        values(1)       = reciprocal_power_n3(distances(1), reference(1), decay_power)
        values(2)       = reciprocal_power_n3(distances(2), reference(2), decay_power)
        values(3)       = reciprocal_power_n3(distances(2), reference(3), decay_power)
        values(4)       = reciprocal_power_n3(distances(3), reference(2), decay_power)
        values(5)       = reciprocal_power_n3(distances(3), reference(3), decay_power)
        values(6)       = reciprocal_power_n3(distances(4), reference(4), decay_power)
        values(7)       = reciprocal_power_n3(distances(4), reference(5), decay_power)
        values(8)       = reciprocal_power_n3(distances(5), reference(4), decay_power)
        values(9)       = reciprocal_power_n3(distances(5), reference(5), decay_power)
        values(10)      = reciprocal_power_n3(distances(6), reference(6), decay_power)
        derivatives(1)  = reciprocal_power_n3_derivative(distances(1), reference(1), decay_power)
        derivatives(2)  = reciprocal_power_n3_derivative(distances(2), reference(2), decay_power)
        derivatives(3)  = reciprocal_power_n3_derivative(distances(2), reference(3), decay_power)
        derivatives(4)  = reciprocal_power_n3_derivative(distances(3), reference(2), decay_power)
        derivatives(5)  = reciprocal_power_n3_derivative(distances(3), reference(3), decay_power)
        derivatives(6)  = reciprocal_power_n3_derivative(distances(4), reference(4), decay_power)
        derivatives(7)  = reciprocal_power_n3_derivative(distances(4), reference(5), decay_power)
        derivatives(8)  = reciprocal_power_n3_derivative(distances(5), reference(4), decay_power)
        derivatives(9)  = reciprocal_power_n3_derivative(distances(5), reference(5), decay_power)
        derivatives(10) = reciprocal_power_n3_derivative(distances(6), reference(6), decay_power)
    end subroutine kernel_values
end module chempeslib_ch2o_rkhs_pes

!> @brief Expose CH2O_RKHS through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ch2o_rkhs_pes, only: evaluate
    use chempeslib_kinds,         only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
