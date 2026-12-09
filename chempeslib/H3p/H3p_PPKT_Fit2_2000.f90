! System:                        H3p
! Functional form:               Polyansky-Prosmiti-Klopper-Tennyson H3+ global Fit 2
! Common name:                   H3p_PPKT_Fit2_2000
! Reference:                     O. L. Polyansky et al., Mol. Phys. 98, 261 (2000), doi:10.1080/00268970009483290.
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; coefficients embedded
! Notes:                         Switched spectroscopic, many-body and ion-diatom long-range energies.

!> @brief Evaluate the Polyansky-Prosmiti-Klopper-Tennyson H3+ global Fit 2.
module chempeslib_h3p_ppkt_fit2_2000_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! Fit 2's internal scales link independently parametrized regions to their published energy zero.
    real(wp), parameter :: fit_length_scale     = 0.52917706_wp, fit_energy_scale = 0.036749_wp
    real(wp), parameter :: fit_wavenumber_scale = 219474.6354_wp
    integer, parameter  :: exponents(3,30)      = reshape([ &
        & 1, 0, 0, 2, 0, 0, 1, 1, 0, 3, 0, 0, 2, 1, 0, 1, 1, 1, 4, 0, 0, 3, 1, 0, 2, 2, 0, 2, 1, 1, &
        & 5, 0, 0, 4, 1, 0, 3, 2, 0, 3, 1, 1, 2, 2, 1, 6, 0, 0, 5, 1, 0, 4, 2, 0, 3, 3, 0, 4, 1, 1, &
        & 3, 2, 1, 2, 2, 2, 7, 0, 0, 5, 2, 0, 6, 1, 0, 5, 1, 1, 4, 3, 0, 4, 2, 1, 3, 3, 1, 3, 2, 2 ], [3, 30])
    ! The thirty reassigned coefficients in the release are single precision before promotion.
    real(wp), parameter :: a_coefficients(30) = [ &
        & -0.5714079737663269_wp, 0.5064820051193237_wp, -1.3903759717941284_wp, &
        & -0.06767600029706955_wp, 0.26939499378204346_wp, 0.5068429708480835_wp, &
        & -1.1121699810028076_wp, 1.3673369884490967_wp, -0.5059329867362976_wp, &
        & -0.29397499561309814_wp, 1.0672240257263184_wp, -0.7036349773406982_wp, &
        & -0.36198800802230835_wp, -0.7943249940872192_wp, -0.07724499702453613_wp, &
        & -0.39935699105262756_wp, 0.09787599742412567_wp, 1.0057710409164429_wp, &
        & -1.435034990310669_wp, -0.5003179907798767_wp, 1.1422230005264282_wp, &
        & -3.5526680946350098_wp, 0.013631000183522701_wp, -0.4772149920463562_wp, &
        & 0.17696599662303925_wp, -0.35202500224113464_wp, 0.28953298926353455_wp, &
        & 0.20180000364780426_wp, -0.2945770025253296_wp, 0.17026999592781067_wp ]
    real(wp), parameter :: b_coefficients(10) = [ &
        & 0.0393_wp, -0.0035_wp, 0.0711_wp, 0.0269_wp, 0.0078_wp, 0.1452_wp, 0.0097_wp, -0.0318_wp, &
        & 0.0234_wp, 0.0305_wp ]
    real(wp), parameter :: coupling_coefficients(10) = [ &
        & 0.3192_wp, -0.7084_wp, -0.2253_wp, 0.9527_wp, 0.1778_wp, 0.0597_wp, -0.5182_wp, -0.1_wp, &
        & 0.1582_wp, 0.0426_wp ]
    real(wp), parameter :: low_coefficients(98) = [ &
        & -0.087789852_wp, 0.98045682_wp, 44864.41269_wp, 21476.84833_wp, -10851.63608_wp, &
        & -51590.2709_wp, -7204.4524_wp, 5829.603497_wp, 52139.88524_wp, 21815.41705_wp, &
        & -169.8098455_wp, 637.9898341_wp, -32129.45288_wp, -28540.41255_wp, -2878.831201_wp, &
        & 363.2206034_wp, -2329.206071_wp, 15281.97447_wp, 21353.68336_wp, 9764.910178_wp, &
        & 399.6016332_wp, 56.90514503_wp, 4.871752983_wp, -8406.165782_wp, -4778.100604_wp, &
        & -12375.47595_wp, -13632.50888_wp, -3939.977682_wp, -501.9498256_wp, -257.2286076_wp, &
        & -10.65931215_wp, 16786.79531_wp, 6419.982177_wp, 14318.43234_wp, 14420.94969_wp, &
        & 9337.455963_wp, 1124.258252_wp, 866.4016246_wp, -37.10320237_wp, -26.3356168_wp, &
        & 1.808227334_wp, 20981.73391_wp, -7708.894559_wp, -12335.83598_wp, -16641.8539_wp, &
        & -12336.83354_wp, -802.6889977_wp, -1360.451838_wp, 114.1768807_wp, 303.0208632_wp, &
        & 123.5641465_wp, 13.70748335_wp, 0.085017887_wp, -37925.14149_wp, -8082.294389_wp, &
        & -11659.72527_wp, -3844.084482_wp, -5892.174876_wp, -1023.092602_wp, 1231.687805_wp, &
        & 950.0774708_wp, -522.5815229_wp, -388.9429905_wp, -9.834074368_wp, 2.756489421_wp, &
        & -2.363427916_wp, -5.380949488_wp, -17044.04289_wp, 6625.762365_wp, 19679.34106_wp, &
        & 36270.14125_wp, 32713.47521_wp, 5834.930375_wp, -1089.532875_wp, -783.2395159_wp, &
        & -104.7708236_wp, 546.8593236_wp, -273.7888178_wp, -16.56040114_wp, -20.8278439_wp, &
        & -10.33875408_wp, -2.580694632_wp, 0.013348447_wp, 29519.49476_wp, 5046.99291_wp, &
        & -4009.477109_wp, -23426.87491_wp, -21373.81002_wp, -5816.439009_wp, 790.8732935_wp, &
        & -672.0810895_wp, 442.1395696_wp, -329.8193608_wp, 340.1812585_wp, 15.70723083_wp, &
        & 30.39865845_wp, 22.11444588_wp, 3.282330882_wp ]

    contains

    !> @brief Evaluate the H3p energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Blend the low-energy spectroscopic fit and the lower many-body eigenvalue in hartree.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_legacy_coordinates, only: triatomic_distances_to_bohr
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,              only: hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: start_energy = 0.131126703_wp, dissociation = 0.169361_wp
        real(wp), parameter :: midpoint     = (dissociation+start_energy)/2.0_wp
        real(wp)            :: distances(3), sides(3), bond, radius, cos_theta, high, low, delta, arg, tail
        integer             :: pair
        values = 0.0_wp
        if( status%failed() ) return
        call triatomic_distances_to_bohr(coordinates, distances)
        if( minval(distances) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'H3p_PPKT_Fit2_2000 requires distinct hydrogen nuclei')
            return
        endif
        ! Choose the shortest bond for the ion-diatom channel. Every long-range term is even in cos(theta).
        pair      = minloc(distances, dim=1)
        sides     = cshift(distances, pair-1)
        bond      = sides(1)
        radius    = sqrt(0.5_wp*(sides(2)**2+sides(3)**2)-0.25_wp*bond**2)
        cos_theta = (sides(3)-sides(2))*(sides(3)+sides(2))/(2.0_wp*bond*radius)
        tail      = 0.0_wp
        if( radius > 4.0_wp ) tail = charge_induced_energy(bond, radius, cos_theta)
        high = many_body_energy(distances, bond, radius, tail)
        low  = (37170.0_wp+38180.0_wp)/fit_wavenumber_scale+tail +fit_energy_scale*neutral_pair_energy(bond* &
            & fit_length_scale)
        if( radius <= 4.0_wp )then
            low = spectroscopic_energy(distances)
        elseif( radius < 7.0_wp )then
            low = low+inner_weight(radius, 4.0_wp, 7.0_wp)*(spectroscopic_energy(distances)-low)
        endif
        delta     = high-midpoint
        arg       = delta*(1.14877995_wp/(midpoint-start_energy)+1.1e5_wp*delta**2)
        values(1) = (0.5_wp*(1.0_wp+tanh(arg))*high+0.5_wp*(1.0_wp+tanh(-arg))*low)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the fitted Morse symmetric stretch and polar E-mode expansion around equilateral H3+.
    pure function spectroscopic_energy( distances ) result( energy )
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, dr(3), symmetric, x, y, radius, phi
        integer              :: order, n, k, term
        dr        = distances-1.65_wp
        symmetric = sum(1.0_wp-exp((-1.3_wp/1.65_wp)*dr))/(1.3_wp*sqrt(3.0_wp))
        x         = (2.0_wp*dr(3)-dr(1)-dr(2))/sqrt(6.0_wp)
        y         = (dr(2)-dr(1))/sqrt(2.0_wp)
        radius    = hypot(x, y)
        ! All nonconstant azimuthal terms vanish at the equilateral geometry.
        phi = 0.0_wp
        if( radius > 0.0_wp ) phi = atan2(y, x)
        term   = 1
        energy = low_coefficients(1)
        do order=1, 12
            do n=order, 0, -1
                do k=0, order-n, 3
                    if( mod(order-k-n, 2) /= 0 ) cycle
                    term = term+1
                    if( term > size(low_coefficients) ) exit
                    energy = energy+low_coefficients(term)*symmetric**n*radius**(order-n)*cos(k*phi)
                enddo
            enddo
        enddo
        energy = energy/fit_wavenumber_scale
    end function spectroscopic_energy

    !> @brief Evaluate the neutral H2 extended-Rydberg pair potential in fit-scale eV.
    elemental function neutral_pair_energy( distance ) result( energy )
        real(wp), intent(in) :: distance
        real(wp)             :: energy, dr
        dr     = distance-0.7408_wp
        energy = -4.73379_wp*(1.0_wp+dr*(4.38128657_wp+dr*(6.12491079_wp+dr*5.99581549_wp)))*exp(-4.38128657_wp*dr)
    end function neutral_pair_energy

    !> @brief Couple neutral- and ionic-pair many-body channels and return the lower eigenvalue in hartree.
    pure function many_body_energy( distances, bond, radius, tail ) result( energy )
        real(wp), intent(in) :: distances(3), bond, radius, tail
        real(wp)             :: energy, r(3), dr(3), va, vb, vab, inner
        r   = distances*fit_length_scale
        va  = three_body(r-0.89175599_wp, 3.782643_wp, 0.820040_wp, a_coefficients)
        vb  = three_body(r-1.5358_wp, 10.2785_wp, 1.5027_wp, b_coefficients)
        vab = three_body(r-1.1783_wp, 0.3878_wp, 2.1492_wp, coupling_coefficients)
        if( radius > 4.5_wp )then
            inner = inner_weight(radius, 4.5_wp, 10.0_wp)
            va    = inner*va+(1.0_wp-inner)*tail/fit_energy_scale
        endif
        if( bond > 5.0_wp )then
            inner = inner_weight(bond, 5.0_wp, 11.0_wp)
            vb    = inner*vb-(1.0_wp-inner)*(4.5_wp/bond**4+15.0_wp/bond**6)/fit_energy_scale
        endif
        va = va+sum(neutral_pair_energy(r))
        dr = r-1.05835_wp
        vb = vb-2.792820072_wp*sum((1.0_wp+dr*(3.09142103_wp+dr*(3.4386363_wp+dr*2.70834046_wp)))*exp(-3.09142103_wp* &
            & dr))
        energy = (0.5_wp*(va+vb-hypot(va-vb, 2.0_wp*vab))+9.342357355_wp)*fit_energy_scale
    end function many_body_energy

    !> @brief Sum each distinct symmetric monomial once and damp the resulting three-body term.
    pure function three_body( shifts, amplitude, damping, coefficients ) result( energy )
        real(wp), intent(in) :: shifts(3), amplitude, damping, coefficients(:)
        real(wp)             :: energy, power(3,0:7), basis
        integer              :: i, j, k, term, a, b, c
        power(:,0) = 1.0_wp
        do i=1, 7
            power(:,i) = power(:,i-1)*shifts
        enddo
        energy = 1.0_wp
        do term=1, size(coefficients)
            a     = exponents(1,term); b = exponents(2,term); c = exponents(3,term)
            basis = 0.0_wp
            do i=1, 3
                do j=1, 3
                    if( i == j ) cycle
                    k = 6-i-j
                    if( a == b .and. j < i ) cycle
                    if( b == c .and. k < j ) cycle
                    basis = basis+power(i,a)*power(j,b)*power(k,c)
                enddo
            enddo
            energy = energy+coefficients(term)*basis
        enddo
        energy = amplitude*product(1.0_wp-tanh(0.5_wp*damping*shifts))*energy
    end function three_body

    !> @brief Switch smoothly between the inner fit and ion-diatom tail across the published radial interval.
    pure function inner_weight( distance, lower, upper ) result( weight )
        real(wp), intent(in) :: distance, lower, upper
        real(wp)             :: weight, fraction
        ! The rounded half-period belongs to both radial switches of the published fit.
        real(wp), parameter :: switch_phase = 0.5_wp*3.1415927_wp
        fraction = max(0.0_wp, min(1.0_wp, (distance-lower)/(upper-lower)))
        weight   = cos(switch_phase*fraction)**2
        if( distance >= upper ) weight = 0.0_wp
    end function inner_weight

    !> @brief Evaluate the charge-quadrupole and induction tail for H+ interacting with H2.
    pure function charge_induced_energy( bond, radius, cosine ) result( energy )
        real(wp), intent(in) :: bond, radius, cosine
        real(wp)             :: energy, rho, scalar, anisotropic, quadrupole, p2
        rho         = bond-1.39990951_wp
        scalar      = 2.6091_wp+(2.246_wp+(0.3181_wp-0.1194_wp*rho)*rho)*rho
        anisotropic = 0.60735_wp+(1.3586_wp+(0.5573_wp-0.3170_wp*rho)*rho)*rho
        quadrupole  = 0.45886_wp+(0.53223_wp+(0.03234_wp-0.091474_wp*rho)*rho)*rho
        p2          = (3.0_wp*cosine**2-1.0_wp)/2.0_wp
        energy      = -(scalar+anisotropic*p2)/radius**4+quadrupole*p2/radius**3
    end function charge_induced_energy
end module chempeslib_h3p_ppkt_fit2_2000_pes

!> @brief Expose H3p_PPKT_Fit2_2000 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h3p_ppkt_fit2_2000_pes, only: evaluate
    use chempeslib_kinds,                  only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
