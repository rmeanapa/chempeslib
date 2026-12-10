! System:                        HBr
! Functional form:               Switched Gaussian and inverse-power curves
! Common name:                   Valero-Truhlar-Jasper spin-coupled adiabatic HBr
! Reference:                     J. Phys. Chem. A 112, 5756 (2008), doi:10.1021/jp800738b
! Number of derivatives:         1
! Number of bodies:              2
! Number of electronic surfaces: 12
! Interface:                     PES
! Data file:                     Embedded ANT 2023 revision B adiabatic coefficients
! Notes:                         0.85 to 9 angstrom. Released state order and degeneracies. Adiabatic energies and gradients only.

!> @brief Evaluate the twelve spin-coupled HBr photodissociation curves in the released order.
module chempeslib_hbr_vtj_2008_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Switch between the Gaussian fits and dispersion tails and differentiate each radial curve.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry,           only: cartesian_distance, all_pair_distances_and_jacobian
        use chempeslib_geometry,           only: transform_internal_gradient_to_cartesian
        use chempeslib_hbr_ant_parameters, only: amplitude, width, center, switch
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        use, intrinsic :: iso_fortran_env, only: real32
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(2,3)
        real(wp), intent(out) :: p(12), g(12,2,3), d(12,12,2,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        integer, parameter  :: curve(12) = [1, 2, 2, 3, 3, 4, 5, 6, 6, 7, 8, 8]
        integer, parameter  :: power(3)  = [6, 8, 10]
        real(wp), parameter :: low       = real(-0.1523_real32, wp), high = real(0.3046_real32, wp)
        real(wp), parameter :: offset(8) = [low, low, low, low, high, low, high, high]
        type(chempeslib_status_t) :: result
        real(wp) :: r, radii(1), jac(1,6), e(8), slope(8), radial(12,1), f, delta(10), gaussian(10), tail(3)
        integer  :: k
        real(wp) :: short_slope, long_slope, dswitch
        g = 0.0_wp; d = 0.0_wp
        r = cartesian_distance(x(1,:), x(2,:))
        if( .not.all(ieee_is_finite(x)) .or. r < 0.85_wp .or. r > 9.0_wp )then
            call result%set(status_invalid_input, 'HBr VTJ requires a finite bond length between 0.85 and 9 angstrom')
        elseif( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'HBr VTJ provides adiabatic energies and gradients')
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1)
        else
            do k = 1, 8
                delta    = r-center(:, k)
                gaussian = amplitude(1:10, k)*exp(-width(:, k)*delta**2)
                tail     = amplitude(11:13, k)/r**power
                f        = 0.5_wp*(1+tanh(switch(1, k)*(r-switch(2, k))))
                e(k)     = sum(gaussian)+(sum(tail)-sum(gaussian))*f+offset(k)+real(4.02793160_real32, wp)
                if( igrad == 1 )then
                    short_slope = -2*sum(gaussian*width(:, k)*delta)
                    long_slope  = -sum(power*tail)/r
                    dswitch     = 0.5_wp*switch(1, k)/cosh(switch(1, k)*(r-switch(2, k)))**2
                    slope(k)    = short_slope+(long_slope-short_slope)*f+(sum(tail)-sum(gaussian))*dswitch
                endif
            enddo
            p = e(curve)
            if( igrad == 1 )then
                radial(:,1) = slope(curve)
                call all_pair_distances_and_jacobian(x, radii, jac)
                call transform_internal_gradient_to_cartesian(radial, jac, g)
            endif
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_hbr_vtj_2008_pes

!> @brief Expose HBr_VTJ_2008 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hbr_vtj_2008_pes, only: evaluate
    use chempeslib_kinds,            only: wp
    implicit none
    integer, parameter    :: natoms = 2, nstates = 12
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
