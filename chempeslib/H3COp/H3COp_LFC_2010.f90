! System:                        H3COp
! Functional form:               Modified Shepard interpolation of QCISD/aug-cc-pVDZ Taylor expansions
! Common name:                   Le–Frankcombe–Collins H3+ + CO
! Reference:                     H.-A. Le, T. J. Frankcombe, M. A. Collins, doi:10.1021/jp1060182 (2010).
! Number of derivatives:         1
! Gradient method:               analytic
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; 1242 local fits and geometry-dependent confidence metrics embedded
! Notes:                         H,H,H,O,C; absolute electronic energy, with both HCO+ and HOC+ product channels.

!> @brief Interpolate the ground-state energy and gradient for proton transfer from H3+ to CO.
module chempeslib_h3cop_lfc_2010_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Convert the ten inverse-distance Taylor expansions to an energy and optional Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry, only: all_pair_distances, all_pair_distance_jacobian, &
            & transform_internal_gradient_to_cartesian
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use chempeslib_units,              only: bohr_to_angstrom, hartree_to_electronvolt, hartree_per_bohr_to_ev_per_angstrom
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 5, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: distance(10), jacobian(10,15), radial(1,10), energy
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( present(status) ) call status%clear()
        if( igrad < 0 .or. igrad > 1 )then
            if( present(status) ) call status%set(status_derivative_unavailable, 'H3COp_LFC_2010 supports energies and gradients')
            return
        endif
        if( .not. all(ieee_is_finite(x)) )then
            if( present(status) ) call status%set(status_invalid_input, 'H3COp_LFC_2010 requires finite coordinates')
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1)
            return
        endif
        call all_pair_distances(x, distance)
        if( minval(distance) <= tiny(1.0_wp) )then
            if( present(status) ) call status%set(status_invalid_input, 'H3COp_LFC_2010 requires distinct nuclei')
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1)
            return
        endif
        call shepard_interpolation(bohr_to_angstrom/distance, igrad == 1, energy, radial(1,:))
        p(1) = energy*hartree_to_electronvolt
        if( igrad == 1 )then
            call all_pair_distance_jacobian(x, distance, jacobian)
            call transform_internal_gradient_to_cartesian(radial*hartree_per_bohr_to_ev_per_angstrom, jacobian, g)
        endif
    end subroutine evaluate

    !> @brief Combine neighboring expansions using the released two-power weights and inner-neighbor criterion.
    subroutine shepard_interpolation( reciprocal, want_gradient, energy, gradient )
        use chempeslib_h3cop_lfc_parameters, only: expansions, permutation
        real(wp), intent(in)  :: reciprocal(10)
        logical, intent(in)   :: want_gradient
        real(wp), intent(out) :: energy, gradient(10)
        real(wp), allocatable :: metric(:,:)
        real(wp)              :: displacement(10), radii(10), total_weight, cutoff, distance, weight
        real(wp)              :: local, derivative(10), log_derivative(10), sum_log(10), weighted_delta, energy_origin
        integer               :: i, j, order(10)
        allocate(metric(6,size(expansions)))
        total_weight = 0.0_wp; gradient = 0.0_wp
        do i=1, size(expansions)
            do j=1, 6
                order        = permutation(:, j)
                displacement = reciprocal-expansions(i)%reciprocal_center(order)
                radii        = expansions(i)%confidence(order)
                distance     = sum(displacement**2/radii)
                ! At a data center the Shepard limit is its own Taylor polynomial and derivative.
                if( distance < 1.0e-24_wp )then
                    call local_expansion(i, order, displacement, reciprocal, energy, gradient)
                    return
                endif
                metric(j,i)  = distance
                total_weight = total_weight+1.0_wp/(distance**2+distance**12)
            enddo
        enddo
        cutoff = 1.0e-5_wp*total_weight
        if( cutoff > 1.0_wp )then
            cutoff = 1.0_wp/sqrt(cutoff)
        else
            cutoff = 1.0_wp/cutoff**(1.0_wp/12.0_wp)
        endif
        ! The outer list always contains the inner list; the latter alone determines the release energy.
        total_weight  = 0.0_wp; weighted_delta = 0.0_wp; sum_log = 0.0_wp
        energy_origin = expansions(1)%energy
        do i=1, size(expansions)
            do j=1, 6
                distance = metric(j,i)
                if( distance >= cutoff ) cycle
                order        = permutation(:, j)
                displacement = reciprocal-expansions(i)%reciprocal_center(order)
                weight       = 1.0_wp/(distance**2+distance**12)
                call local_expansion(i, order, displacement, reciprocal, local, derivative)
                local          = local-energy_origin
                weighted_delta = weighted_delta+weight*local
                total_weight   = total_weight+weight
                if( want_gradient )then
                    radii = expansions(i)%confidence(order)
                    log_derivative = 2.0_wp*(2.0_wp+12.0_wp*distance**10)/(1.0_wp+distance**10) *displacement* &
                        & reciprocal**2/(radii*distance)
                    sum_log  = sum_log+weight*log_derivative
                    gradient = gradient+weight*(derivative+local*log_derivative)
                endif
            enddo
        enddo
        weighted_delta = weighted_delta/total_weight
        energy         = energy_origin+weighted_delta
        if( want_gradient ) gradient = (gradient-weighted_delta*sum_log)/total_weight
    end subroutine shepard_interpolation

    !> @brief Evaluate one second-order expansion and its derivatives with respect to the ten pair lengths.
    pure subroutine local_expansion( index, order, displacement, reciprocal, energy, gradient )
        use chempeslib_h3cop_lfc_parameters, only: expansions
        integer, intent(in)   :: index, order(10)
        real(wp), intent(in)  :: displacement(10), reciprocal(10)
        real(wp), intent(out) :: energy, gradient(10)
        real(wp)              :: z(9), force_constant_term(9), transform(10,9)
        transform           = expansions(index)%transform(order,:)
        z                   = matmul(displacement, transform)
        force_constant_term = expansions(index)%quadratic*z
        energy              = expansions(index)%energy+dot_product(z, expansions(index)%linear+0.5_wp* &
            & force_constant_term)
        gradient = -reciprocal**2*matmul(transform, expansions(index)%linear+force_constant_term)
    end subroutine local_expansion
end module chempeslib_h3cop_lfc_2010_pes

!> @brief Expose the H3+ + CO energy and analytic gradient through the Python-facing PES interface.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h3cop_lfc_2010_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
