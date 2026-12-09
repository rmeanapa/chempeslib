! System:                        HeH2p
! Functional form:               Four-state hyperspherical adiabatic-to-diabatic transformation
! Common name:                   Four-state hyperspherical adiabatic-to-diabatic transformation
! Reference:                     10.1021/acs.jpca.3c01047
! Number of derivatives:         0
! Number of bodies:              3
! Number of electronic surfaces: 4
! Interface:                     DPEM
! Data file:                     none at evaluation time
! Notes:                         H,H,He; matrix elements in eV in the published electronic basis.

!> @brief Evaluate the Four-state hyperspherical adiabatic-to-diabatic transformation.
module chempeslib_heh2p_adt_2023_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate HeH2p_ADT_2023_DPEM for Cartesian coordinates in angstrom and return energies in eV.
    recursive subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        use chempeslib_heh2p_adt_grid,     only: rho_grid, grid_row
        use chempeslib_units,              only: angstrom_to_bohr
        use chempeslib_constants,          only: PI
        use iso_fortran_env,               only: int64
        integer, parameter    :: natoms = 3, nstates = 4
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        integer             :: i, j
        real(wp), parameter :: h     = 1.008_wp, he = 4.002_wp, total = he+2*h
        real(wp), parameter :: scale = sqrt(2*h*he/(total*sqrt(he*h*h/total)))
        real(wp)            :: hh(3), separation(3), r, big_r, rho, theta, phi, cosine, w(10)
        real(wp)            :: wr(50), wt(91), wf(361), rotation(4,4), column(4), c, s, factor
        character(25270)    :: row
        integer(int64)      :: value
        integer             :: ir, it, ip, k, m, digit, pos
        u = 0.0_wp; ug = 0.0_wp
        if( igrad < 0 .or. igrad > 0 )then
            call result%set(status_derivative_unavailable, 'Requested derivative unavailable for HeH2p_ADT_2023_DPEM')
        elseif( .not. all(ieee_is_finite(x)) )then
            call result%set(status_invalid_input, 'Expected finite coordinates')
        else
            do i = 1, natoms-1
                do j = i+1, natoms
                    if( norm2(x(i,:)-x(j,:)) == 0.0_wp ) call result%set(status_invalid_input, 'Coincident atoms')
                enddo
            enddo
        endif
        if( .not. result%failed() )then
            hh     = x(2,:)-x(1,:); separation = x(3,:)-(x(1,:)+x(2,:))/2
            r      = norm2(hh)*angstrom_to_bohr/scale; big_r = norm2(separation)*angstrom_to_bohr*scale
            rho    = hypot(r, big_r)
            cosine = 0.0_wp
            if( big_r > 0.0_wp ) cosine = dot_product(hh/norm2(hh), separation/norm2(separation))
            theta = acos(min(1.0_wp, 2*r*big_r/rho**2*sqrt(max(0.0_wp, 1-cosine**2))))
            phi   = 0.0_wp
            if( sin(theta) > epsilon(theta) ) phi = acos(max(-1.0_wp, min(1.0_wp, (2*(r/rho)**2-1)/sin(theta))))
            call cardinal_weights(rho_grid, rho, wr)
            call cardinal_weights([(real(i-1, wp), i=1, 91)], theta*180/PI, wt)
            call cardinal_weights([(real(i-1, wp), i=1, 361)], phi*180/PI, wf)
            w = 0.0_wp
            do ir = 1, 50
                do it = 1, 91
                    factor = wr(ir)*wt(it)
                    if( abs(factor) < 1.e-24_wp ) cycle
                    call grid_row(ir, it, row)
                    do ip = 1, 361
                        if( abs(factor*wf(ip)) < 1.e-24_wp ) cycle
                        pos = 70*(ip-1)
                        do m = 1, 10
                            value = 0_int64
                            do digit = 1, 7
                                pos   = pos+1
                                value = 64_int64*value + iachar(row(pos:pos))-48
                            enddo
                            w(m) = w(m) + factor*wf(ip)*real(value-2_int64**41, wp)/1.e8_wp
                        enddo
                    enddo
                enddo
            enddo
            rotation = 0.0_wp
            do i = 1, 4
                rotation(i,i) = 1.0_wp
            enddo
            k = 4
            do j = 2, 4
                do i = 1, j-1
                    k             = k+1; c = cos(w(k)); s = sin(w(k)); column = rotation(:,i)
                    rotation(:,i) = c*column-s*rotation(:,j)
                    rotation(:,j) = s*column+c*rotation(:,j)
                enddo
            enddo
            u = matmul(transpose(rotation), spread(w(1:4), 2, 4)*rotation)
        endif
        if( result%failed() )then
            u = ieee_value(0.0_wp, ieee_quiet_nan); ug = u(1,1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Compute the linear weights of the authors' natural cubic spline at one argument.
    subroutine cardinal_weights( grid, point, weights )
        use chempeslib_interpolation, only: cubic_spline_coefficients, evaluate_cubic_spline
        real(wp), intent(in)  :: grid(:), point
        real(wp), intent(out) :: weights(size(grid))
        real(wp)              :: y(size(grid)), second(size(grid))
        integer               :: i
        y = 0.0_wp
        do i = 1, size(y)
            y(i) = 1.0_wp
            call cubic_spline_coefficients(grid, y, 1.e30_wp, 1.e30_wp, second)
            call evaluate_cubic_spline(grid, y, second, point, weights(i))
            y(i) = 0.0_wp
        enddo
    end subroutine cardinal_weights
end module chempeslib_heh2p_adt_2023_dpem_pes

!> @brief Expose HeH2p_ADT_2023_DPEM through the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_heh2p_adt_2023_dpem_pes, only: evaluate
    use chempeslib_kinds,                   only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 4
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
