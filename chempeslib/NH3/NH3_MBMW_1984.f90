! System:                        NH3
! Functional form:               Morino anharmonic force field with a Wolfsberg umbrella inversion double well
! Common name:                   NH3_MBMW_1984
! Reference:                     doi:10.1515/zna-1984-1017
! Number of derivatives:         1
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none
! Notes:                         N, H, H, H. Local inversion and vibrational motion near the two pyramidal wells.

!> @brief Morino anharmonic force field with a Wolfsberg umbrella inversion double well.
module chempeslib_nh3_mbmw_1984_pes
    use chempeslib_kinds,     only: wp
    use chempeslib_constants, only: pi, bohr_radius_angstrom, hartree_energy_electronvolt
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate NH3_MBMW_1984 in eV and eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
        integer, parameter    :: natoms = 4, nstates = 1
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

    !> @brief Differentiate the three stretches, three opposite bond angles, and signed umbrella coordinate.
    pure subroutine surface( x, energy, gradient, valid )
        use chempeslib_geometry, only: cross_product_3d
        real(wp), intent(in)  :: x(3,4)
        real(wp), intent(out) :: energy, gradient(3,4)
        logical, intent(out)  :: valid
        ! The published force field takes lengths in its original angstrom convention.
        real(wp), parameter :: fit_length = 0.52917706_wp, equilibrium = 1.024_wp
        real(wp), parameter :: angle_eq   = 107.3_wp*pi/180, offset = 0.2533613651_wp
        real(wp), parameter :: a          = 0.53190e-11_wp*2.2937e10_wp, b = 1.1406e-11_wp*2.2937e10_wp, c = 0.6140_wp
        real(wp)            :: bonds(3,3), unit(3,3), r(3), angles(3), cosines(3), heights(3)
        real(wp)            :: edge1(3), edge2(3), normal(3), area, rho, bell, dheight(3)
        real(wp)            :: dr(3), da(3), du(3,3), dn(3), de1(3), de2(3), weight
        integer             :: i, j, k
        valid = .false.
        do i = 1, 3
            bonds(:,i) = (x(:,i+1)-x(:,1))*fit_length
            r(i)       = norm2(bonds(:,i))
            if( r(i) <= tiny(area) ) return
            unit(:,i) = bonds(:,i)/r(i)
        enddo
        edge1  = bonds(:,2)-bonds(:,1); edge2 = bonds(:,3)-bonds(:,1)
        normal = cross_product_3d(edge1, edge2); area = norm2(normal)
        if( area <= tiny(area) ) return
        normal = normal/area
        do i = 1, 3
            j          = mod(i, 3)+1; k = mod(j, 3)+1
            cosines(i) = dot_product(unit(:,j), unit(:,k))
            heights(i) = -dot_product(unit(:,i), normal)
        enddo
        if( maxval(abs(cosines)) >= 1 .or. maxval(abs(heights)) >= 1 ) return
        angles = acos(cosines)-angle_eq
        call morino(r-equilibrium, angles, energy, dr, da)
        rho     = sum(asin(heights))/sqrt(3.0_wp)
        bell    = b*exp(-c*rho**2)
        energy  = energy+a*rho**2+bell-offset
        dheight = 2*rho*(a-c*bell)/sqrt(3*(1-heights**2))
        dn      = -matmul(unit, dheight)
        dn      = (dn-normal*dot_product(normal, dn))/area
        de1     = cross_product_3d(edge2, dn); de2 = cross_product_3d(dn, edge1)
        do i = 1, 3
            du(:,i) = -dheight(i)*normal
        enddo
        do i = 1, 3
            j       = mod(i, 3)+1; k = mod(j, 3)+1
            weight  = -da(i)/sqrt(1-cosines(i)**2)
            du(:,j) = du(:,j)+weight*unit(:,k)
            du(:,k) = du(:,k)+weight*unit(:,j)
        enddo
        do i = 1, 3
            gradient(:,i+1) = dr(i)*unit(:,i)+(du(:,i)-unit(:,i)*dot_product(unit(:,i), du(:,i)))/r(i)
        enddo
        gradient(:,2) = gradient(:,2)-de1-de2
        gradient(:,3) = gradient(:,3)+de1; gradient(:,4) = gradient(:,4)+de2
        gradient(:,1) = -sum(gradient(:,2:4), dim=2)
        gradient      = gradient*fit_length
        valid         = .true.
    end subroutine surface

    !> @brief Evaluate the Morino stretch and bend polynomial and its six internal-coordinate derivatives.
    pure subroutine morino( r, a, energy, dr, da )
        real(wp), intent(in)  :: r(3), a(3)
        real(wp), intent(out) :: energy, dr(3), da(3)
        real(wp), parameter   :: c2(6) = [3.52595_wp, 0.22163_wp, -0.22163_wp, 0.01480_wp, -0.11620_wp, 0.05810_wp]
        real(wp), parameter   :: c3(8) = [-0.55_wp, -0.54_wp, -7.01_wp, -0.03778_wp, 0.05667_wp, &
            -0.22667_wp, -0.07_wp, 0.07_wp]
        real(wp), parameter :: c4 = 11.07417_wp, scale = 0.22937_wp
        real(wp)            :: sr, sa, rr, aa, cross_r(3), cross_a(3), pair_a, ra
        sr      = sum(r); sa = sum(a); rr = dot_product(r, r); aa = dot_product(a, a); ra = dot_product(r, a)
        cross_r = cshift(r, 1)*cshift(r, 2); cross_a = cshift(a, 1)*cshift(a, 2); pair_a = sum(cross_a)
        energy = c2(1)*rr+c2(2)*aa+c2(3)*pair_a+c2(4)*sum(cross_r)+c2(5)*ra+c2(6)*(sr*sa-ra) + c3(1)*(sr*rr-sum(r** &
            & 3))+c3(2)*product(r)+c3(3)*sum(r**3)+c3(4)*sum(a**3) + c3(5)*(sa*aa-sum(a**3))+c3(6)*product(a)+c3(7)* &
            & sr*aa+c3(8)*sr*pair_a+c4*sum(r**4)
        dr = 2*c2(1)*r+c2(4)*(sr-r)+c2(5)*a+c2(6)*(sa-a)+c3(1)*(rr+2*sr*r-3*r**2) + c3(2)*cross_r+3*c3(3)*r**2+c3(7)* &
            & aa+c3(8)*pair_a+4*c4*r**3
        da = 2*c2(2)*a+c2(3)*(sa-a)+c2(5)*r+c2(6)*(sr-r)+3*c3(4)*a**2 + c3(5)*(aa+2*sa*a-3*a**2)+c3(6)*cross_a+2* &
            & c3(7)*sr*a+c3(8)*sr*(sa-a)
        energy = scale*energy; dr = scale*dr; da = scale*da
    end subroutine morino
end module chempeslib_nh3_mbmw_1984_pes

!> @brief Expose NH3_MBMW_1984 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_nh3_mbmw_1984_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms  = 4
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
