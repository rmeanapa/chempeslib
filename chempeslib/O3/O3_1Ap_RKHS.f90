! System:                        O3
! Functional form:               three-arrangement reproducing-kernel Hilbert-space interpolation
! Common name:                   high-energy O3 1A-prime RKHS
! Reference:                     M. Meuwly and co-workers, High-Energy Reaction Dynamics of O3
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released RKHS and asymptotic coefficients are embedded
! Notes:                         Permutationally invariant three-channel ground-singlet surface.

!> @brief Evaluate the high-energy O3 ground-singlet RKHS surface.
module chempeslib_o3_1ap_rkhs_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the O3 RKHS energy and optional numerical Cartesian gradient.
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
                & 'O3_1Ap_RKHS provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the O3 fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate the permutationally blended three-arrangement O3 energy.
    pure function energy_electronvolt( coordinates ) result(energy)
        use chempeslib_geometry, only: cartesian_distance
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: distances(3), energy, channel_energies(3), weights(3)
        distances(1)        = cartesian_distance(coordinates(1,:), coordinates(2,:))
        distances(2)        = cartesian_distance(coordinates(2,:), coordinates(3,:))
        distances(3)        = cartesian_distance(coordinates(3,:), coordinates(1,:))
        channel_energies(1) = arrangement_energy(distances(1), distances(3), distances(2), 1)
        channel_energies(2) = arrangement_energy(distances(2), distances(3), distances(1), 2)
        channel_energies(3) = arrangement_energy(distances(3), distances(2), distances(1), 3)
        call arrangement_weights(distances, weights)
        energy = dot_product(channel_energies, weights)
    end function energy_electronvolt

    !> @brief Transform one atom-diatom arrangement and evaluate its RKHS plus asymptote.
    pure function arrangement_energy( diatomic_distance, first_side, second_side, channel ) result(energy)
        use chempeslib_o3_1ap_rkhs_parameters, only: angular_grid, asymptotic_coefficients, asymptotic_grid, &
            & diatomic_grid, jacobi_grid, lookup_column
        use chempeslib_rkhs, only: evaluate_ts2_rp24_rp26_fast_3d, reciprocal_power_n2, rkhs_lookup_index_3d
        real(wp), intent(in) :: diatomic_distance, first_side, second_side
        integer, intent(in)  :: channel
        real(wp)             :: angle, cosine_angle, energy, jacobi_distance, lookup_sums(96), point(3)
        integer              :: index, lookup_index
        jacobi_distance = sqrt(0.5_wp*(first_side**2+second_side**2)-0.25_wp*diatomic_distance**2)
        cosine_angle = (0.25_wp*diatomic_distance**2+jacobi_distance**2-first_side**2)/ (diatomic_distance* &
            & jacobi_distance)
        angle        = acos(max(-1.0_wp, min(1.0_wp, cosine_angle)))
        point(1)     = 0.5_wp*(1.0_wp-cos(angle))
        point(2)     = jacobi_distance
        point(3)     = diatomic_distance
        lookup_index = rkhs_lookup_index_3d(point, angular_grid, jacobi_grid, diatomic_grid)
        call lookup_column(lookup_index, lookup_sums)
        call evaluate_ts2_rp24_rp26_fast_3d(point, lookup_sums, energy)
        do index=1, size(asymptotic_grid, 1)
            energy = energy+asymptotic_coefficients(index, channel)* reciprocal_power_n2(diatomic_distance, &
                & asymptotic_grid(index, channel), 6)
        enddo
    end function arrangement_energy

    !> @brief Return smooth arrangement weights for the three O-O pairings.
    pure subroutine arrangement_weights( distances, weights )
        real(wp), intent(in)  :: distances(3)
        real(wp), intent(out) :: weights(3)
        real(wp), parameter   :: scale = 1.4_wp
        real(wp)              :: shifted(3), total
        shifted = distances
        do
            weights = exp(-(shifted/scale)**4)
            total   = sum(weights)
            if( total >= epsilon(1.0_wp) ) exit
            shifted = shifted-0.1_wp
        enddo
        weights = weights/total
    end subroutine arrangement_weights
end module chempeslib_o3_1ap_rkhs_pes

!> @brief Expose O3_1Ap_RKHS through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,           only: wp
    use chempeslib_o3_1ap_rkhs_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
