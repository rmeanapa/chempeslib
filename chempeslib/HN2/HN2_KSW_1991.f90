! System:                        HN2
! Functional form:               Bicubic Jacobi spline and N2 Morse potential
! Common name:                   Koizumi-Schatz-Walch HN2, ANT BS2 variant
! Reference:                     J. Chem. Phys. 95, 4130 (1991), doi:10.1063/1.460768
! Number of derivatives:         1
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     Immutable ANT 2023 revision B spline coefficients
! Notes:                         H,N,N order. HN2 decay to H + N2. The NH + N channel is outside the fit.

!> @brief Evaluate the HN2 unimolecular decay surface released in ANT.
module chempeslib_hn2_ksw_1991_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the HN2 energy and the centered Cartesian derivatives used in ANT.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        use chempeslib_units,             only: bohr_to_angstrom
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(energy, x, igrad, p, g(1,:,:), status, 0.001_wp*bohr_to_angstrom)
    end subroutine evaluate

    !> @brief Interpolate the three Morse parameters in H-to-N2 distance and folded Jacobi angle.
    subroutine energy( x, values, status )
        use chempeslib_geometry,           only: all_pair_distances
        use chempeslib_units,              only: bohr_to_angstrom, hartree_to_electronvolt
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input
        use chempeslib_hn2_ant_parameters, only: radius_grid, angle_grid, spline
        use, intrinsic :: iso_fortran_env, only: real32
        real(wp), intent(in)  :: x(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: r(3), radius, angle, cosine, clamped, u, v, hx, hy, param(3), edge(2,2)
        integer  :: i, j, k, side, derivative
        call all_pair_distances(x/bohr_to_angstrom, r)
        values = 0.0_wp
        if( minval(r) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'HN2 requires distinct nuclei')
            return
        endif
        radius  = max(0.1_wp, sqrt(max(0.0_wp, 0.5_wp*(r(1)**2+r(2)**2)-0.25_wp*r(3)**2)))
        cosine  = min(1.0_wp, abs(r(2)**2-r(1)**2)/(2*radius*r(3)))
        angle   = real(57.29577951_real32, wp)*asin(cosine)
        clamped = min(5.0_wp, max(2.0_wp, radius))
        i       = max(1, min(size(radius_grid)-1, count(radius_grid < clamped)))
        j       = max(1, min(size(angle_grid)-1, count(angle_grid < angle)))
        hx      = radius_grid(i+1)-radius_grid(i); hy = angle_grid(j+1)-angle_grid(j)
        u       = (clamped-radius_grid(i))/hx; v = (angle-angle_grid(j))/hy
        do k = 1, 3
            do side = 1, 2
                do derivative = 1, 2
                    edge(derivative,side) = hermite(spline(:, i, derivative, j+side-1, k), spline(:, i+1, derivative, &
                        & j+side-1, k), hx, u)
                enddo
            enddo
            param(k) = hermite(edge(:,1), edge(:,2), hy, v)
        enddo
        param(1) = param(1)*exp(-2*(radius-clamped))
        values(1) = (0.41668_wp*(1-exp(-param(3)*(r(3)-param(2))))**2+param(1)-0.0439_wp*exp(-1.03_wp*radius))* &
            & hartree_to_electronvolt
    end subroutine energy

    !> @brief Evaluate a cubic segment from the values and slopes at its endpoints.
    pure function hermite( left, right, width, t ) result(value)
        real(wp), intent(in) :: left(2), right(2), width, t
        real(wp)             :: value, delta
        delta = right(1)-left(1)
        value = left(1)+t*(width*left(2)+t*(3*delta-width*(right(2)+2*left(2))+t*(-2*delta+width*(left(2)+right(2)))))
    end function hermite
end module chempeslib_hn2_ksw_1991_pes

!> @brief Expose HN2_KSW_1991 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hn2_ksw_1991_pes, only: evaluate
    use chempeslib_kinds,            only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
