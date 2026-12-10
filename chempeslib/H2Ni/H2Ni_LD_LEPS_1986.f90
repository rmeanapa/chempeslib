! System:                        H2Ni
! Functional form:               Lee-DePristo modified LEPS for dissociative adsorption on rigid fcc Ni(100)
! Common name:                   H2Ni_LD_LEPS_1986
! Reference:                     doi:10.1063/1.450889
! Number of derivatives:         1
! Number of bodies:              2
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none
! Notes:                         Supply both hydrogen positions in the substrate frame. Nickel sites are fixed.

!> @brief Lee-DePristo modified LEPS for dissociative adsorption on rigid fcc Ni(100).
module chempeslib_h2ni_ld_leps_1986_pes
    use chempeslib_kinds,     only: wp
    use chempeslib_constants, only: pi, bohr_radius_angstrom, hartree_energy_electronvolt
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate H2Ni_LD_LEPS_1986 in eV and eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        integer, parameter    :: natoms = 2, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        type(chempeslib_status_t) :: result
        real(wp) :: energy, gradient(3,natoms)
        logical  :: valid
        g = 0.0_wp; d = 0.0_wp
        if( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'Only energy and first derivatives are available')
        elseif( .not.all(ieee_is_finite(x)) )then
            call result%set(status_invalid_input, 'Coordinates must be finite')
        else
            call surface(transpose(x)/bohr_radius_angstrom, energy, gradient, valid)
            if( valid )then
                p(1) = energy*hartree_energy_electronvolt
                if( igrad == 1 ) g(1,:,:) = transpose(gradient)*(hartree_energy_electronvolt/bohr_radius_angstrom)
            else
                call result%set(status_invalid_input, 'Singular molecular geometry')
            endif
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Combine H-H and H-substrate Coulomb and exchange integrals in the modified LEPS expression.
    pure subroutine surface( x, energy, gradient, valid )
        real(wp), intent(in)  :: x(3,2)
        real(wp), intent(out) :: energy, gradient(3,2)
        logical, intent(out)  :: valid
        real(wp), parameter   :: depth = 4.7466_wp, alpha = 1.04435_wp, equilibrium = 1.402_wp
        ! The scale and reference shift occur together in the fitted POLYRATE Hamiltonian.
        real(wp), parameter :: fit_scale = 0.03675024898_wp, zero = -0.0049103998_wp
        real(wp)            :: r, y, q, exchange, s, t, split, dq, dj, direction(3)
        real(wp)            :: qs(2), js(2), dqs(3,2), djs(3,2), radial
        integer             :: i
        direction = x(:,1)-x(:,2); r = norm2(direction)
        valid     = r > tiny(r)
        if( .not.valid ) return
        direction = direction/r
        do i = 1, 2
            call lattice_integrals(x(:,i), qs(i), js(i), dqs(:,i), djs(:,i), valid)
            if( .not.valid ) return
        enddo
        y     = exp(-alpha*(r-equilibrium))
        s     = depth*y*(y-2); t = 0.5_wp*depth*y*(y+2)
        q     = (s+t)/2; exchange = (s-t)/2
        s     = -2*alpha*depth*y*(y-1); t = -alpha*depth*y*(y+1)
        dq    = (s+t)/2; dj = (s-t)/2
        s     = sum(js)
        split = sqrt(exchange*(exchange-s)+s*s)
        valid = split > tiny(split)
        if( .not.valid ) return
        energy        = (sum(qs)+q-split+depth)*fit_scale-zero
        radial        = dq-(2*exchange-s)*dj/(2*split)
        gradient      = dqs-((2*s-exchange)/(2*split))*djs
        gradient(:,1) = gradient(:,1)+radial*direction
        gradient(:,2) = gradient(:,2)-radial*direction
        gradient      = gradient*fit_scale
    end subroutine surface

    !> @brief Sum switched pair and embedding terms for one hydrogen over the 817-site Ni(100) cluster.
    pure subroutine lattice_integrals( position, q, exchange, dq, dj, valid )
        real(wp), intent(in)  :: position(3)
        real(wp), intent(out) :: q, exchange, dq(3), dj(3)
        logical, intent(out)  :: valid
        real(wp), parameter   :: spacing = 3.325_wp, inner = 13.3_wp, outer = 19.95_wp
        real(wp), parameter   :: alpha   = 1.1167_wp, beta = 1.3407_wp, depth = 0.19997_wp
        real(wp), parameter   :: embed   = 1.8_wp, alpha_h = 0.31138_wp, sato = (1-0.20_wp)/(1+0.20_wp)
        real(wp)              :: v(3), dv(3,3), terms(3), slopes(3), delta(3), r, y, window, slope, phase
        real(wp)              :: rs, drs(3), attr, rep, da(3), db(3)
        integer               :: ix, iy, iz, k
        valid = .true.; v = 0.0_wp; dv = 0.0_wp
        ! The release enumerates the fcc half-sphere from the top layer down, in row order.
        do iz = 0, -8, -1
            do iy = -8, 8
                do ix = -8, 8
                    if( mod(ix+iy+iz, 2) /= 0 .or. ix*ix+iy*iy+iz*iz > 80 ) cycle
                    delta = position-spacing*[ix, iy, iz]; r = norm2(delta)
                    if( r >= outer ) cycle
                    valid = r > tiny(r)
                    if( .not.valid ) return
                    window = 1.0_wp; slope = 0.0_wp
                    if( r > inner )then
                        phase  = pi*(2*r-inner-outer)/(inner-outer)
                        window = (r-outer)/(inner-outer)+sin(phase)/(2*pi)
                        slope  = (1+cos(phase))/(inner-outer)
                    endif
                    y      = exp(-alpha*(r-3.7335_wp))
                    terms  = [exp(-beta*r), y*(y-2), y*(y+2)]
                    slopes = [-beta*terms(1), -2*alpha*y*(y-1), -2*alpha*y*(y+1)]
                    v      = v+window*terms
                    do k = 1, 3
                        dv(:,k) = dv(:,k)+(window*slopes(k)+slope*terms(k))*(delta/r)
                    enddo
                enddo
            enddo
        enddo
        y = 0.0_wp; drs = 0.0_wp
        if( v(1) > tiny(r) )then
            rs = (0.75_wp/(pi*0.18727_wp*0.3_wp*v(1)))**(1.0_wp/3)
            y  = exp(-alpha_h*(rs-4.51141_wp))
            if( y > tiny(y) ) drs = -rs*dv(:,1)/(3*v(1))
        endif
        attr = depth*v(2)+embed*y*(y-2); rep = sato*(depth*v(3)+embed*y*(y+2))/2
        da   = depth*dv(:,2)-2*alpha_h*embed*y*(y-1)*drs
        db   = sato*(depth*dv(:,3)-2*alpha_h*embed*y*(y+1)*drs)/2
        q    = (attr+rep)/2; exchange = (attr-rep)/2
        dq   = (da+db)/2; dj = (da-db)/2
    end subroutine lattice_integrals
end module chempeslib_h2ni_ld_leps_1986_pes

!> @brief Expose H2Ni_LD_LEPS_1986 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2ni_ld_leps_1986_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms  = 2
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
