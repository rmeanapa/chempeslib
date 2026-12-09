! System:                        SiH4
! Functional form:               refined OY2T ground-state silane spectroscopic potential
! Common name:                   SiH4_OY2T_2017
! Reference:                     A. Owens et al., MNRAS 471, 5025 (2017).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; coefficients embedded
! Notes:                         Four Si-H Morse stretches and five angular symmetry coordinates of tetrahedral silane.

!> @brief Evaluate the refined OY2T ground-state silane spectroscopic potential.
module chempeslib_sih4_oy2t_2017_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: coefficients(104) = [ &
        & 6.3743350836462_wp, 57.821452991273_wp, 12870.981956415_wp, 10514.148797452_wp, &
        & 1550.4299477256_wp, 669.83806445661_wp, 34457.356006438_wp, 17888.562266813_wp, &
        & -6275.736036971_wp, -325.86275032795_wp, -1141.1332554482_wp, -356.60186373075_wp, &
        & -1253.9986351164_wp, -1397.0261153251_wp, 1615.817700592_wp, -1486.6129783375_wp, &
        & -372.64549495805_wp, -899.55446602329_wp, -294.82067768968_wp, 8628.1497473051_wp, &
        & 636.76801588271_wp, 1501.4980625187_wp, 3047.4818998051_wp, 425.87640835217_wp, &
        & 195.34484749748_wp, 2350.8791783977_wp, -783.8920562987_wp, -617.70135607867_wp, &
        & 682.88511749123_wp, -772.14635752363_wp, 307.80801203952_wp, -514.22706100467_wp, &
        & 1047.1168806862_wp, 461.10386617833_wp, -408.73983144307_wp, 874.16890881948_wp, &
        & -336.01676401212_wp, -2324.5938632789_wp, 894.13823102001_wp, -394.80272943889_wp, &
        & -22.011441352283_wp, -1411.0016055492_wp, -1483.7437667113_wp, 2359.234729537_wp, &
        & 26795.956102331_wp, 187.25979364024_wp, -1419.702361969_wp, -1055.8952519168_wp, &
        & 18658.605158211_wp, 2541.7442789316_wp, 99.350448596165_wp, 280.98493095957_wp, &
        & -460.89073679399_wp, -833.39826506444_wp, -519.498192677_wp, 580.645919817_wp, &
        & 1107.0507528572_wp, 1137.2142139974_wp, -4282.3748788963_wp, 189.96566514943_wp, &
        & 662.93884253677_wp, -620.93745496777_wp, -707.46310577956_wp, -976.51940759744_wp, &
        & -779.23593536783_wp, -1312.7544497578_wp, -1823.8047958563_wp, -1249.2943693697_wp, &
        & 1023.8191274332_wp, -3942.0131592916_wp, -1635.6780402446_wp, -1391.3027514979_wp, &
        & 681.406383711_wp, 6983.3372663716_wp, -389.94422827364_wp, 71460.558923745_wp, &
        & 9740.4360670328_wp, -62.379668448693_wp, -2624.1246104825_wp, 1841.6052396924_wp, &
        & 2328.0186485882_wp, -24965.655353702_wp, 1653.1077289754_wp, 1606.2376873228_wp, &
        & 817.91155239507_wp, 1707.642050755_wp, -61.636573213216_wp, -1459.2786234497_wp, &
        & -5364.4048838847_wp, -7324.0566630327_wp, -638.56222023287_wp, 729.11855283585_wp, &
        & 262.0566888781_wp, 1665.3406811521_wp, 1349.8690314702_wp, -1714.9985415088_wp, &
        & 644.98447585113_wp, 1972.7559232545_wp, -5279.7118691549_wp, -284.72430557943_wp, &
        & -829.40888023018_wp, 864.64213125708_wp, -1116.1579177145_wp, 1076.3990291147_wp ]

    contains

    !> @brief Evaluate the SiH4 energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 5, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Build the four Morse stretches and the tetrahedral E and F2 angular coordinates.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: bond_angle, cartesian_distance
        use chempeslib_status,   only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,    only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: equilibrium_bond = 1.47409146_wp, morse_exponent = 1.47_wp
        real(wp)            :: stretches(4), angles(6), angular(5), length
        integer             :: i, j, pair
        values = 0.0_wp
        if( status%failed() ) return
        do i=1, 4
            length = cartesian_distance(coordinates(i+1,:), coordinates(1,:))
            if( length <= tiny(1.0_wp) )then
                call status%set(status_invalid_input, 'SiH4_OY2T_2017 requires four nonzero Si-H bonds')
                return
            endif
            stretches(i) = 1.0_wp-exp(-morse_exponent*(length-equilibrium_bond))
        enddo
        pair = 0
        do i=1, 3
            do j=i+1, 4
                pair         = pair+1
                angles(pair) = bond_angle(coordinates(i+1,:), coordinates(1,:), coordinates(j+1,:))
            enddo
        enddo
        angular(1) = (2.0_wp*(angles(1)+angles(6))-sum(angles(2:5)))/sqrt(12.0_wp)
        angular(2) = (angles(2)-angles(3)-angles(4)+angles(5))/2.0_wp
        angular(3) = (angles(5)-angles(2))/sqrt(2.0_wp)
        angular(4) = (angles(4)-angles(3))/sqrt(2.0_wp)
        angular(5) = (angles(6)-angles(1))/sqrt(2.0_wp)
        values(1)  = tetrahedral_expansion(stretches, angular)/electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the 104 Td invariants with nonzero coefficients in the OY2T parameter set.
    pure function tetrahedral_expansion( stretches, angular ) result( energy )
        real(wp), intent(in) :: stretches(4), angular(5)
        real(wp), parameter  :: root_three = sqrt(3.0_wp)
        real(wp)             :: energy, basis(104), y1, y2, y3, y4, y5, y6, y7, y8, y9
        y1       = stretches(1); y2 = stretches(2); y3 = stretches(3); y4 = stretches(4)
        y5       = angular(1); y6 = angular(2); y7 = angular(3); y8 = angular(4); y9 = angular(5)
        basis(1) = 1.0_wp
        basis(2) = y2+y3+y4+y1
        basis(3) = y8**2+y7**2+y9**2
        basis(4) = y6**2+y5**2
        basis(5) = (-y7-y8-y9)*y1+(y7-y9+y8)*y2+(y8+y9-y7)*y3+(y9+y7-y8)*y4
        basis(6) = (y4+y3+y2)*y1+(y4+y3)*y2+y3*y4
        basis(7) = y2**2+y3**2+y4**2+y1**2
        basis(8) = y7*y8*y9
        basis(9) = (-root_three*y7**2/3.0_wp-root_three*y8**2/3.0_wp+2.0_wp/3.0_wp*root_three*y9**2)*y5+(y7**2 -y8** &
            & 2)*y6
        basis(10) = y5**3-3.0_wp*y5*y6**2
        basis(11) = ((y8-2.0_wp*y9+y7)*y5+(root_three*y8-root_three*y7)*y6)*y1+((-y8-2.0_wp*y9-y7)*y5 +(root_three*y7- &
            & root_three*y8)*y6)*y2+((2.0_wp*y9+y7-y8)*y5+(-root_three*y8-root_three*y7)*y6)*y3 +((2.0_wp*y9+y8-y7)* &
            & y5+(root_three*y7+root_three*y8)*y6)*y4
        basis(12) = ((y9+y8)*y7+y8*y9)*y1+((y8-y9)*y7-y8*y9)*y2+((-y9-y8)*y7+y8*y9)*y3+((-y8+y9)*y7-y8*y9)*y4
        basis(13) = (y8**2+y7**2+y9**2)*y1+(y8**2+y7**2+y9**2)*y2+(y8**2+y7**2+y9**2)*y3+(y8**2+y7**2+y9**2)*y4
        basis(14) = (y6**2+y5**2)*y1+(y6**2+y5**2)*y2+(y6**2+y5**2)*y3+(y6**2+y5**2)*y4
        basis(15) = (y3*y7+y4*y8+y2*y9)*y1+(-y3*y8-y4*y7)*y2-y3*y4*y9
        basis(16) = (y2*y5+(-y5/2.0_wp+root_three*y6/2.0_wp)*y3+(-y5/2.0_wp-root_three*y6/2.0_wp)*y4)*y1+(( -y5/ &
            & 2.0_wp-root_three*y6/2.0_wp)*y3+(-y5/2.0_wp+root_three*y6/2.0_wp)*y4)*y2+y3*y4*y5
        basis(17) = ((y4+y3)*y2+y3*y4)*y1+y2*y3*y4
        basis(18) = (y9+y7+y8)*y1**2+(-y7+y9-y8)*y2**2+(-y8-y9+y7)*y3**2+(-y7-y9+y8)*y4**2
        basis(19) = y3**3+y1**3+y4**3+y2**3
        basis(20) = (y9**2+y8**2)*y7**2+y8**2*y9**2
        basis(21) = y9**4+y8**4+y7**4
        basis(22) = -root_three*y5**2*y9**2/2.0_wp+(y7**2-y8**2)*y6*y5+(root_three*y9**2/6.0_wp -root_three*y8**2/ &
            & 3.0_wp-root_three*y7**2/3.0_wp)*y6**2
        basis(23) = (y8**2+y7**2+y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2
        basis(24) = y6**4+y5**4+2.0_wp*y5**2*y6**2
        basis(25) = (-y7-y8-y9)*y1**3+(y7-y9+y8)*y2**3+(y8+y9-y7)*y3**3+(y9+y7-y8)*y4**3
        basis(26) = y4**4+y3**4+y2**4+y1**4
        basis(27) = ((y9+y8)*y7**2+(y9**2+y8**2)*y7+y8*y9**2+y8**2*y9)*y1+((-y8+y9)*y7**2+(-y9**2-y8**2)*y7 +y8**2*y9- &
            & y8*y9**2)*y2+((-y9-y8)*y7**2+(y9**2+y8**2)*y7-y8**2*y9-y8*y9**2)*y3+((y8-y9)*y7**2+(-y9**2 -y8**2)*y7+ &
            & y8*y9**2-y8**2*y9)*y4
        basis(28) = (y9**3+y8**3+y7**3)*y1+(y9**3-y8**3-y7**3)*y2+(-y8**3-y9**3+y7**3)*y3+(-y7**3-y9**3+y8**3)*y4
        basis(29) = ((-root_three*y7**2/3.0_wp-root_three*y8**2/3.0_wp+2.0_wp/3.0_wp*root_three*y9**2)*y5+(y7**2 -y8** &
            & 2)*y6)*y1+((-root_three*y7**2/3.0_wp-root_three*y8**2/3.0_wp+2.0_wp/3.0_wp*root_three*y9**2)*y5 +(y7**2- &
            & y8**2)*y6)*y2+((-root_three*y7**2/3.0_wp-root_three*y8**2/3.0_wp +2.0_wp/3.0_wp*root_three*y9**2)*y5+ &
            & (y7**2-y8**2)*y6)*y3+((-root_three*y7**2/3.0_wp -root_three*y8**2/3.0_wp+2.0_wp/3.0_wp*root_three*y9** &
            & 2)*y5+(y7**2-y8**2)*y6)*y4
        basis(30) = (((y8-y9/2.0_wp)*y7-y8*y9/2.0_wp)*y5+(-root_three*y7*y9/2.0_wp+root_three*y8*y9/2.0_wp)*y6)*y1 + &
            & (((y8+y9/2.0_wp)*y7+y8*y9/2.0_wp)*y5+(-root_three*y8*y9/2.0_wp+root_three*y7*y9/2.0_wp)*y6)*y2 +(((y9/ &
            & 2.0_wp-y8)*y7-y8*y9/2.0_wp)*y5+(root_three*y8*y9/2.0_wp+root_three*y7*y9/2.0_wp)*y6)*y3+((( -y9/2.0_wp- &
            & y8)*y7+y8*y9/2.0_wp)*y5+(-root_three*y8*y9/2.0_wp-root_three*y7*y9/2.0_wp)*y6)*y4
        basis(31) = (-root_three*y5**2*y9/2.0_wp+(y7-y8)*y6*y5+(root_three*y9/6.0_wp-root_three*y7/3.0_wp -root_three* &
            & y8/3.0_wp)*y6**2)*y1+(-root_three*y5**2*y9/2.0_wp+(y8-y7)*y6*y5+(root_three*y9/6.0_wp +root_three*y8/ &
            & 3.0_wp+root_three*y7/3.0_wp)*y6**2)*y2+(root_three*y5**2*y9/2.0_wp+(y7+y8)*y6*y5 +(root_three*y8/3.0_wp- &
            & root_three*y7/3.0_wp-root_three*y9/6.0_wp)*y6**2)*y3 +(root_three*y5**2*y9/2.0_wp+(-y8-y7)*y6*y5+(- &
            & root_three*y9/6.0_wp+root_three*y7/3.0_wp -root_three*y8/3.0_wp)*y6**2)*y4
        basis(32) = ((y9+y7+y8)*y5**2+(y9+y7+y8)*y6**2)*y1+((-y7+y9-y8)*y5**2+(-y7+y9-y8)*y6**2)*y2+((-y8-y9 +y7)*y5** &
            & 2+(-y8-y9+y7)*y6**2)*y3+((-y7-y9+y8)*y5**2+(-y7-y9+y8)*y6**2)*y4
        basis(33) = (y3*y7**2+y2*y9**2+y4*y8**2)*y1+(y4*y7**2+y3*y8**2)*y2+y3*y4*y9**2
        basis(34) = (y4*y7*y9+y3*y8*y9+y2*y7*y8)*y1+(-y4*y8*y9-y3*y7*y9)*y2-y3*y4*y7*y8
        basis(35) = ((y8**2+y7**2)*y2+(y9**2+y8**2)*y3+(y7**2+y9**2)*y4)*y1+((y7**2+y9**2)*y3+(y9**2+y8**2)*y4)*y2 + &
            & (y8**2+y7**2)*y4*y3
        basis(36) = ((y6**2+y5**2)*y2+(y6**2+y5**2)*y3+(y6**2+y5**2)*y4)*y1+((y6**2+y5**2)*y3+(y6**2+y5**2)*y4)*y2 + &
            & (y6**2+y5**2)*y4*y3
        basis(37) = ((root_three*y6**2/2.0_wp-root_three*y5**2/6.0_wp)*y2+(y5*y6+root_three*y5**2/3.0_wp)*y3 + &
            & (root_three*y5**2/3.0_wp-y5*y6)*y4)*y1+((root_three*y5**2/3.0_wp-y5*y6)*y3+(y5*y6 +root_three*y5**2/ &
            & 3.0_wp)*y4)*y2+(root_three*y6**2/2.0_wp-root_three*y5**2/6.0_wp)*y4*y3
        basis(38) = (y2*y5*y9+(-y5*y7/2.0_wp+root_three*y6*y7/2.0_wp)*y3+(-y5*y8/2.0_wp -root_three*y6*y8/2.0_wp)*y4)* &
            & y1+((y5*y8/2.0_wp+root_three*y6*y8/2.0_wp)*y3+(y5*y7/2.0_wp -root_three*y6*y7/2.0_wp)*y4)*y2-y3*y4*y5*y9
        basis(39) = (y3*y7+y4*y8+y2*y9)*y1**2+(y4**2*y8+y3**2*y7+y2**2*y9)*y1+(-y3*y8-y4*y7)*y2**2+(-y3**2*y8 -y4**2* &
            & y7)*y2-y3*y4**2*y9-y3**2*y4*y9
        basis(40) = (y2*y5+(-y5/2.0_wp+root_three*y6/2.0_wp)*y3+(-y5/2.0_wp-root_three*y6/2.0_wp)*y4)*y1**2 +(y2**2* &
            & y5+(-y5/2.0_wp+root_three*y6/2.0_wp)*y3**2+(-y5/2.0_wp-root_three*y6/2.0_wp)*y4**2)*y1+(( -y5/2.0_wp- &
            & root_three*y6/2.0_wp)*y3+(-y5/2.0_wp+root_three*y6/2.0_wp)*y4)*y2**2+((-y5/2.0_wp -root_three*y6/ &
            & 2.0_wp)*y3**2+(-y5/2.0_wp+root_three*y6/2.0_wp)*y4**2)*y2+y3*y4**2*y5+y3**2*y4*y5
        basis(41) = (y4+y3+y2)*y1**3+(y4**3+y3**3+y2**3)*y1+(y4+y3)*y2**3+(y4**3+y3**3)*y2+y3*y4**3+y3**3*y4
        basis(42) = (y8**2+y7**2+y9**2)*y1**2+(y8**2+y7**2+y9**2)*y2**2+(y8**2+y7**2+y9**2)*y3**2+(y8**2+y7**2 +y9** &
            & 2)*y4**2
        basis(43) = (y6**2+y5**2)*y1**2+(y6**2+y5**2)*y2**2+(y6**2+y5**2)*y3**2+(y6**2+y5**2)*y4**2
        basis(44) = ((y9-y8/2.0_wp-y7/2.0_wp)*y5+(root_three*y7/2.0_wp-root_three*y8/2.0_wp)*y6)*y1**2+((y9 +y7/ &
            & 2.0_wp+y8/2.0_wp)*y5+(-root_three*y7/2.0_wp+root_three*y8/2.0_wp)*y6)*y2**2+((-y7/2.0_wp-y9 +y8/2.0_wp)* &
            & y5+(root_three*y7/2.0_wp+root_three*y8/2.0_wp)*y6)*y3**2+((y7/2.0_wp-y8/2.0_wp-y9)*y5+( -root_three*y7/ &
            & 2.0_wp-root_three*y8/2.0_wp)*y6)*y4**2
        basis(45) = y7**3*y8*y9+(y8**3*y9+y8*y9**3)*y7
        basis(46) = (2.0_wp/3.0_wp*root_three*y9**4-root_three*y8**4/3.0_wp-root_three*y7**4/3.0_wp)*y5+(-y8**4 +y7** &
            & 4)*y6
        basis(47) = root_three*y5**3*y9**2+(y7**2-y8**2)*y6*y5**2+(-root_three*y9**2/3.0_wp -4.0_wp/3.0_wp*root_three* &
            & y7**2-4.0_wp/3.0_wp*root_three*y8**2)*y6**2*y5+(y7**2-y8**2)*y6**3
        basis(48) = ((-y9**2/2.0_wp+y8**2)*y7**2-y8**2*y9**2/2.0_wp)*y5+(root_three*y8**2*y9**2/2.0_wp -root_three* &
            & y7**2*y9**2/2.0_wp)*y6
        basis(49) = y5**2*y7*y8*y9+y6**2*y7*y8*y9
        basis(50) = (y8**2+y7**2+y9**2)*y5**3+(-3.0_wp*y8**2-3.0_wp*y7**2-3.0_wp*y9**2)*y6**2*y5
        basis(51) = -3.0_wp*y5*y6**4+y5**5-2.0_wp*y5**3*y6**2
        basis(52) = ((((y9/2.0_wp-y8)*y7**2+(y9**2/2.0_wp-y8**2)*y7+y8*y9**2/2.0_wp+y8**2*y9/2.0_wp)*y5+( -root_three* &
            & y8*y9**2/2.0_wp-root_three*y8**2*y9/2.0_wp+root_three*y7*y9**2/2.0_wp +root_three*y7**2*y9/2.0_wp)*y6)* &
            & y1+(((y8+y9/2.0_wp)*y7**2+(-y9**2/2.0_wp+y8**2)*y7-y8*y9**2/2.0_wp +y8**2*y9/2.0_wp)*y5+(-root_three*y7* &
            & y9**2/2.0_wp+root_three*y8*y9**2/2.0_wp +root_three*y7**2*y9/2.0_wp-root_three*y8**2*y9/2.0_wp)*y6)*y2)+ &
            & (((y8-y9/2.0_wp)*y7**2+(y9**2/2.0_wp -y8**2)*y7-y8**2*y9/2.0_wp-y8*y9**2/2.0_wp)*y5+(-root_three*y7**2* &
            & y9/2.0_wp +root_three*y8*y9**2/2.0_wp+root_three*y7*y9**2/2.0_wp+root_three*y8**2*y9/2.0_wp)*y6)*y3+ &
            & ((( -y9/2.0_wp-y8)*y7**2+(-y9**2/2.0_wp+y8**2)*y7-y8**2*y9/2.0_wp+y8*y9**2/2.0_wp)*y5 +(root_three*y8** &
            & 2*y9/2.0_wp-root_three*y8*y9**2/2.0_wp-root_three*y7*y9**2/2.0_wp -root_three*y7**2*y9/2.0_wp)*y6)*y4
        basis(53) = (-root_three*y5**2*y9**2/2.0_wp+(y7**2-y8**2)*y6*y5+(root_three*y9**2/6.0_wp -root_three*y8**2/ &
            & 3.0_wp-root_three*y7**2/3.0_wp)*y6**2)*y1+(-root_three*y5**2*y9**2/2.0_wp+(y7**2 -y8**2)*y6*y5+ &
            & (root_three*y9**2/6.0_wp-root_three*y8**2/3.0_wp-root_three*y7**2/3.0_wp)*y6**2)*y2+( -root_three*y5**2* &
            & y9**2/2.0_wp+(y7**2-y8**2)*y6*y5+(root_three*y9**2/6.0_wp-root_three*y8**2/3.0_wp -root_three*y7**2/ &
            & 3.0_wp)*y6**2)*y3+(-root_three*y5**2*y9**2/2.0_wp+(y7**2-y8**2)*y6*y5 +(root_three*y9**2/6.0_wp- &
            & root_three*y8**2/3.0_wp-root_three*y7**2/3.0_wp)*y6**2)*y4
        basis(54) = (((y9+y8)*y7+y8*y9)*y5**2+((y9+y8)*y7+y8*y9)*y6**2)*y1+(((y8-y9)*y7-y8*y9)*y5**2+((y8-y9)*y7 -y8* &
            & y9)*y6**2)*y2+(((-y9-y8)*y7+y8*y9)*y5**2+((-y9-y8)*y7+y8*y9)*y6**2)*y3+(((-y8+y9)*y7-y8*y9)*y5**2 +((- &
            & y8+y9)*y7-y8*y9)*y6**2)*y4
        basis(55) = ((y8**2+y7**2+y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2)*y1+((y8**2+y7**2+y9**2)*y5**2+(y8**2 +y7**2+ &
            & y9**2)*y6**2)*y2+((y8**2+y7**2+y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2)*y3+((y8**2+y7**2 +y9**2)*y5**2+ &
            & (y8**2+y7**2+y9**2)*y6**2)*y4
        basis(56) = (-2.0_wp*y2*y5*y9**2+(-root_three*y6*y7**2+y5*y7**2)*y3+(y5*y8**2+root_three*y6*y8**2)*y4)*y1 + &
            & ((y5*y8**2+root_three*y6*y8**2)*y3+(-root_three*y6*y7**2+y5*y7**2)*y4)*y2-2.0_wp*y3*y4*y5*y9**2
        basis(57) = ((-root_three*y6**2*y9/6.0_wp+root_three*y5**2*y9/2.0_wp)*y2+(-y5*y6*y7 +root_three*y6**2*y7/ &
            & 3.0_wp)*y3+(root_three*y6**2*y8/3.0_wp+y5*y6*y8)*y4)*y1+(( -root_three*y6**2*y8/3.0_wp-y5*y6*y8)*y3+(- &
            & root_three*y6**2*y7/3.0_wp+y5*y6*y7)*y4)*y2 +(root_three*y6**2*y9/6.0_wp-root_three*y5**2*y9/2.0_wp)*y4*y3
        basis(58) = (y3*y7**2+y2*y9**2+y4*y8**2)*y1**2+(y4**2*y8**2+y3**2*y7**2+y2**2*y9**2)*y1+(y4*y7**2 +y3*y8**2)* &
            & y2**2+(y4**2*y7**2+y3**2*y8**2)*y2+y3*y4**2*y9**2+y3**2*y4*y9**2
        basis(59) = y2**2*y7*y8*y9+y3**2*y7*y8*y9+y1**2*y7*y8*y9+y4**2*y7*y8*y9
        basis(60) = ((-y9-y8)*y7**2+(-y9**2-y8**2)*y7-y8*y9**2-y8**2*y9)*y1**2+((y8-y9)*y7**2+(y9**2+y8**2)*y7 -y8**2* &
            & y9+y8*y9**2)*y2**2+((y9+y8)*y7**2+(-y9**2-y8**2)*y7+y8**2*y9+y8*y9**2)*y3**2+((-y8+y9)*y7**2 +(y9**2+ &
            & y8**2)*y7-y8*y9**2+y8**2*y9)*y4**2
        basis(61) = (-y8**3-y7**3-y9**3)*y1**2+(-y9**3+y8**3+y7**3)*y2**2+(y8**3+y9**3-y7**3)*y3**2+(y7**3+y9**3 -y8** &
            & 3)*y4**2
        basis(62) = ((y8**2+y7**2-2.0_wp*y9**2)*y5+(root_three*y8**2-root_three*y7**2)*y6)*y1**2+((y8**2+y7**2 - &
            & 2.0_wp*y9**2)*y5+(root_three*y8**2-root_three*y7**2)*y6)*y2**2+((y8**2+y7**2-2.0_wp*y9**2)*y5 + &
            & (root_three*y8**2-root_three*y7**2)*y6)*y3**2+((y8**2+y7**2-2.0_wp*y9**2)*y5+(root_three*y8**2 - &
            & root_three*y7**2)*y6)*y4**2
        basis(63) = ((-root_three*y7/2.0_wp-root_three*y8/2.0_wp)*y5**2+(y8-y7)*y6*y5+(-root_three*y8/6.0_wp -2.0_wp/ &
            & 3.0_wp*root_three*y9-root_three*y7/6.0_wp)*y6**2)*y1**2+((root_three*y7/2.0_wp +root_three*y8/2.0_wp)* &
            & y5**2+(y7-y8)*y6*y5+(-2.0_wp/3.0_wp*root_three*y9+root_three*y8/6.0_wp +root_three*y7/6.0_wp)*y6**2)* &
            & y2**2+((-root_three*y7/2.0_wp+root_three*y8/2.0_wp)*y5**2+(-y8 -y7)*y6*y5+(-root_three*y7/6.0_wp+2.0_wp/ &
            & 3.0_wp*root_three*y9+root_three*y8/6.0_wp)*y6**2)*y3**2 +((root_three*y7/2.0_wp-root_three*y8/2.0_wp)* &
            & y5**2+(y7+y8)*y6*y5+(2.0_wp/3.0_wp*root_three*y9 +root_three*y7/6.0_wp-root_three*y8/6.0_wp)*y6**2)*y4**2
        basis(64) = ((y9+y7+y8)*y5**2+(y9+y7+y8)*y6**2)*y1**2+((-y7+y9-y8)*y5**2+(-y7+y9-y8)*y6**2)*y2**2+((-y8-y9 + &
            & y7)*y5**2+(-y8-y9+y7)*y6**2)*y3**2+((-y7-y9+y8)*y5**2+(-y7-y9+y8)*y6**2)*y4**2
        basis(65) = (2.0_wp/3.0_wp*root_three*y2*y5*y9+(-root_three*y5*y7/3.0_wp+y6*y7)*y3+( -root_three*y5*y8/3.0_wp- &
            & y6*y8)*y4)*y1**2+(2.0_wp/3.0_wp*root_three*y2**2*y5*y9+( -root_three*y5*y7/3.0_wp+y6*y7)*y3**2+(- &
            & root_three*y5*y8/3.0_wp-y6*y8)*y4**2)*y1 +((root_three*y5*y8/3.0_wp+y6*y8)*y3+(-y6*y7+root_three*y5*y7/ &
            & 3.0_wp)*y4)*y2**2 +((root_three*y5*y8/3.0_wp+y6*y8)*y3**2+(-y6*y7+root_three*y5*y7/3.0_wp)*y4**2)*y2 - &
            & 2.0_wp/3.0_wp*root_three*y3*y4**2*y5*y9-2.0_wp/3.0_wp*root_three*y3**2*y4*y5*y9
        basis(66) = (y8**2+y7**2+y9**2)*y1**3+(y8**2+y7**2+y9**2)*y2**3+(y8**2+y7**2+y9**2)*y3**3+(y8**2+y7**2 +y9** &
            & 2)*y4**3
        basis(67) = ((-2.0_wp/3.0_wp*root_three*y9+root_three*y8/3.0_wp+root_three*y7/3.0_wp)*y5+(y8-y7)*y6)*y1**3 + &
            & ((-root_three*y7/3.0_wp-2.0_wp/3.0_wp*root_three*y9-root_three*y8/3.0_wp)*y5+(y7-y8)*y6)*y2**3 + &
            & ((root_three*y7/3.0_wp-root_three*y8/3.0_wp+2.0_wp/3.0_wp*root_three*y9)*y5+(-y8-y7)*y6)*y3**3 + &
            & ((2.0_wp/3.0_wp*root_three*y9+root_three*y8/3.0_wp-root_three*y7/3.0_wp)*y5+(y7+y8)*y6)*y4**3
        basis(68) = (y6**2+y5**2)*y1**3+(y6**2+y5**2)*y2**3+(y6**2+y5**2)*y3**3+(y6**2+y5**2)*y4**3
        basis(69) = y4**5+y3**5+y2**5+y1**5
        basis(70) = (y7**2*y8*y9+(y8*y9**2+y8**2*y9)*y7)*y1+(-y7**2*y8*y9+(y8*y9**2-y8**2*y9)*y7)*y2+(y7**2*y8*y9+( - &
            & y8**2*y9-y8*y9**2)*y7)*y3+(-y7**2*y8*y9+(-y8*y9**2+y8**2*y9)*y7)*y4
        basis(71) = ((y9**2+y8**2)*y7**2+y8**2*y9**2)*y1+((y9**2+y8**2)*y7**2+y8**2*y9**2)*y2+((y9**2+y8**2)*y7**2 + &
            & y8**2*y9**2)*y3+((y9**2+y8**2)*y7**2+y8**2*y9**2)*y4
        basis(72) = ((y9+y8)*y7**3+(y9**3+y8**3)*y7+y8**3*y9+y8*y9**3)*y1+((y8-y9)*y7**3+(y8**3-y9**3)*y7-y8*y9**3 - &
            & y8**3*y9)*y2+((-y9-y8)*y7**3+(-y9**3-y8**3)*y7+y8**3*y9+y8*y9**3)*y3+((-y8+y9)*y7**3+(y9**3 -y8**3)*y7- &
            & y8*y9**3-y8**3*y9)*y4
        basis(73) = (((root_three*y7*y9**2/2.0_wp-root_three*y8**2*y9/2.0_wp-root_three*y7**2*y9/2.0_wp +root_three* &
            & y8*y9**2/2.0_wp)*y5+((y8+y9/2.0_wp)*y7**2+(-y9**2/2.0_wp-y8**2)*y7-y8**2*y9/2.0_wp +y8*y9**2/2.0_wp)* &
            & y6)*y1+((-root_three*y7*y9**2/2.0_wp-root_three*y8*y9**2/2.0_wp -root_three*y7**2*y9/2.0_wp-root_three* &
            & y8**2*y9/2.0_wp)*y5+((y9/2.0_wp-y8)*y7**2+(y9**2/2.0_wp +y8**2)*y7-y8*y9**2/2.0_wp-y8**2*y9/2.0_wp)*y6)* &
            & y2)+((root_three*y7**2*y9/2.0_wp +root_three*y7*y9**2/2.0_wp+root_three*y8**2*y9/2.0_wp-root_three*y8* &
            & y9**2/2.0_wp)*y5+((-y9/2.0_wp -y8)*y7**2+(-y9**2/2.0_wp-y8**2)*y7+y8**2*y9/2.0_wp-y8*y9**2/2.0_wp)*y6)* &
            & y3 +((root_three*y8**2*y9/2.0_wp+root_three*y8*y9**2/2.0_wp-root_three*y7*y9**2/2.0_wp +root_three*y7** &
            & 2*y9/2.0_wp)*y5+((y8-y9/2.0_wp)*y7**2+(y9**2/2.0_wp+y8**2)*y7+y8**2*y9/2.0_wp +y8*y9**2/2.0_wp)*y6)*y4
        basis(74) = (y9**2+y8**2)*y7**4+(y8**4+y9**4)*y7**2+y8**4*y9**2+y8**2*y9**4
        basis(75) = y7**6+y9**6+y8**6
        basis(76) = y7**2*y8**2*y9**2
        basis(77) = ((y9**2+y8**2)*y7**2+y8**2*y9**2)*y5**2+((y9**2+y8**2)*y7**2+y8**2*y9**2)*y6**2
        basis(78) = -6.0_wp*y5**2*y6**4+9.0_wp*y5**4*y6**2+y6**6
        basis(79) = (y7**3*y8*y9+(-2.0_wp*y8*y9**3+y8**3*y9)*y7)*y5+(root_three*y7*y8**3*y9 -root_three*y7**3*y8*y9)*y6
        basis(80) = ((2.0_wp/3.0_wp*root_three*y8**2+root_three*y9**2/6.0_wp)*y7**2 +root_three*y8**2*y9**2/6.0_wp)* &
            & y5**2+(-y8**2*y9**2+y7**2*y9**2)*y6*y5+(root_three*y7**2*y9**2/2.0_wp +root_three*y8**2*y9**2/2.0_wp)* &
            & y6**2
        basis(81) = -root_three*y5**2*y9**4/2.0_wp+(-y8**4+y7**4)*y6*y5+(-root_three*y7**4/3.0_wp -root_three*y8**4/ &
            & 3.0_wp+root_three*y9**4/6.0_wp)*y6**2
        basis(82) = -y5**3*y7*y8*y9/3.0_wp+y5*y6**2*y7*y8*y9
        basis(83) = (y9**4+y8**4+y7**4)*y5**2+(y9**4+y8**4+y7**4)*y6**2
        basis(84) = 3.0_wp/4.0_wp*y5**4*y9**2+(-y9**2/2.0_wp+y7**2+y8**2)*y6**2*y5**2+( -2.0_wp/3.0_wp*root_three*y7** &
            & 2+2.0_wp/3.0_wp*root_three*y8**2)*y6**3*y5+(y8**2/3.0_wp+y9**2/12.0_wp +y7**2/3.0_wp)*y6**4
        basis(85) = -root_three*y5**4*y9**2/4.0_wp+(y7**2-y8**2)*y6*y5**3-root_three*y5**2*y6**2*y9**2/2.0_wp+( -y8** &
            & 2/3.0_wp+y7**2/3.0_wp)*y6**3*y5+(-2.0_wp/9.0_wp*root_three*y8**2+7.0_wp/36.0_wp*root_three*y9**2 - &
            & 2.0_wp/9.0_wp*root_three*y7**2)*y6**4
        basis(86) = (-y9**2/2.0_wp+y7**2+y8**2)*y5**4+3.0_wp*y5**2*y6**2*y9**2+(4.0_wp/3.0_wp*root_three*y7**2 - &
            & 4.0_wp/3.0_wp*root_three*y8**2)*y6**3*y5+(y8**2/3.0_wp+5.0_wp/6.0_wp*y9**2+y7**2/3.0_wp)*y6**4
        basis(87) = 9.0_wp*y5**2*y6**4+y5**6-6.0_wp*y5**4*y6**2
        basis(88) = ((y9**2+y8**2)*y7**3+(y9**3+y8**3)*y7**2+y8**3*y9**2+y8**2*y9**3)*y1+((-y9**2-y8**2)*y7**3 +(y9** &
            & 3-y8**3)*y7**2+y8**2*y9**3-y8**3*y9**2)*y2+((y9**2+y8**2)*y7**3+(-y9**3-y8**3)*y7**2 -y8**2*y9**3-y8**3* &
            & y9**2)*y3+((-y9**2-y8**2)*y7**3+(y8**3-y9**3)*y7**2+y8**3*y9**2-y8**2*y9**3)*y4
        basis(89) = ((y8*y9**2+y8**2*y9)*y7**2+y7*y8**2*y9**2)*y1+((-y8*y9**2+y8**2*y9)*y7**2-y7*y8**2*y9**2)*y2+(( - &
            & y8**2*y9-y8*y9**2)*y7**2+y7*y8**2*y9**2)*y3+((y8*y9**2-y8**2*y9)*y7**2-y7*y8**2*y9**2)*y4
        basis(90) = (y7**3*y8*y9+(y8**3*y9+y8*y9**3)*y7)*y1+(y7**3*y8*y9+(y8**3*y9+y8*y9**3)*y7)*y2+(y7**3*y8*y9 + &
            & (y8**3*y9+y8*y9**3)*y7)*y3+(y7**3*y8*y9+(y8**3*y9+y8*y9**3)*y7)*y4
        basis(91) = ((y9+y8)*y7**4+(y8**4+y9**4)*y7+y8**4*y9+y8*y9**4)*y1+((-y8+y9)*y7**4+(-y8**4-y9**4)*y7 +y8**4*y9- &
            & y8*y9**4)*y2+((-y9-y8)*y7**4+(y8**4+y9**4)*y7-y8**4*y9-y8*y9**4)*y3+((y8-y9)*y7**4+(-y8**4 -y9**4)*y7+ &
            & y8*y9**4-y8**4*y9)*y4
        basis(92) = (((-root_three*y7**3*y9/2.0_wp+root_three*y7*y9**3/2.0_wp+root_three*y8*y9**3/2.0_wp -root_three* &
            & y8**3*y9/2.0_wp)*y5+((y8+y9/2.0_wp)*y7**3+(-y9**3/2.0_wp-y8**3)*y7-y8**3*y9/2.0_wp +y8*y9**3/2.0_wp)* &
            & y6)*y1+((root_three*y8**3*y9/2.0_wp+root_three*y7**3*y9/2.0_wp -root_three*y7*y9**3/2.0_wp-root_three* &
            & y8*y9**3/2.0_wp)*y5+((y8-y9/2.0_wp)*y7**3+(y9**3/2.0_wp -y8**3)*y7+y8**3*y9/2.0_wp-y8*y9**3/2.0_wp)*y6)* &
            & y2)+((-root_three*y7*y9**3/2.0_wp -root_three*y8**3*y9/2.0_wp+root_three*y7**3*y9/2.0_wp+root_three*y8* &
            & y9**3/2.0_wp)*y5+((-y9/2.0_wp -y8)*y7**3+(y8**3+y9**3/2.0_wp)*y7-y8**3*y9/2.0_wp+y8*y9**3/2.0_wp)*y6)* &
            & y3 +((root_three*y8**3*y9/2.0_wp-root_three*y7**3*y9/2.0_wp+root_three*y7*y9**3/2.0_wp -root_three*y8* &
            & y9**3/2.0_wp)*y5+((y9/2.0_wp-y8)*y7**3+(-y9**3/2.0_wp+y8**3)*y7+y8**3*y9/2.0_wp -y8*y9**3/2.0_wp)*y6)*y4
        basis(93) = ((-2.0_wp*y9**4+y7**4+y8**4)*y5+(root_three*y8**4-root_three*y7**4)*y6)*y1+((-2.0_wp*y9**4 +y7**4+ &
            & y8**4)*y5+(root_three*y8**4-root_three*y7**4)*y6)*y2+((-2.0_wp*y9**4+y7**4+y8**4)*y5 +(root_three*y8**4- &
            & root_three*y7**4)*y6)*y3+((-2.0_wp*y9**4+y7**4+y8**4)*y5+(root_three*y8**4 -root_three*y7**4)*y6)*y4
        basis(94) = ((((y9/2.0_wp-y8)*y7**3+(y9**3/2.0_wp-y8**3)*y7+y8**3*y9/2.0_wp+y8*y9**3/2.0_wp)*y5+( -root_three* &
            & y8*y9**3/2.0_wp+root_three*y7*y9**3/2.0_wp+root_three*y7**3*y9/2.0_wp -root_three*y8**3*y9/2.0_wp)*y6)* &
            & y1+(((-y9/2.0_wp-y8)*y7**3+(-y9**3/2.0_wp-y8**3)*y7-y8**3*y9/2.0_wp -y8*y9**3/2.0_wp)*y5+(-root_three* &
            & y7*y9**3/2.0_wp+root_three*y8**3*y9/2.0_wp +root_three*y8*y9**3/2.0_wp-root_three*y7**3*y9/2.0_wp)*y6)* &
            & y2)+(((y8-y9/2.0_wp)*y7**3+(-y9**3/2.0_wp +y8**3)*y7+y8**3*y9/2.0_wp+y8*y9**3/2.0_wp)*y5+(-root_three* &
            & y8*y9**3/2.0_wp -root_three*y7*y9**3/2.0_wp-root_three*y8**3*y9/2.0_wp-root_three*y7**3*y9/2.0_wp)*y6)* &
            & y3+(((y8 +y9/2.0_wp)*y7**3+(y8**3+y9**3/2.0_wp)*y7-y8**3*y9/2.0_wp-y8*y9**3/2.0_wp)*y5 +(root_three*y7* &
            & y9**3/2.0_wp+root_three*y8**3*y9/2.0_wp+root_three*y7**3*y9/2.0_wp +root_three*y8*y9**3/2.0_wp)*y6)*y4
        basis(95) = (-y8**3-y7**3-y9**3)*y1**3+(-y9**3+y8**3+y7**3)*y2**3+(y8**3+y9**3-y7**3)*y3**3+(y7**3+y9**3 -y8** &
            & 3)*y4**3
        basis(96) = ((root_three*y8**2/3.0_wp+root_three*y7**2/3.0_wp-2.0_wp/3.0_wp*root_three*y9**2)*y5+(-y7**2 +y8** &
            & 2)*y6)*y1**3+((root_three*y8**2/3.0_wp+root_three*y7**2/3.0_wp -2.0_wp/3.0_wp*root_three*y9**2)*y5+(- &
            & y7**2+y8**2)*y6)*y2**3+((root_three*y8**2/3.0_wp +root_three*y7**2/3.0_wp-2.0_wp/3.0_wp*root_three*y9** &
            & 2)*y5+(-y7**2+y8**2)*y6)*y3**3 +((root_three*y8**2/3.0_wp+root_three*y7**2/3.0_wp-2.0_wp/3.0_wp* &
            & root_three*y9**2)*y5+(-y7**2 +y8**2)*y6)*y4**3
        basis(97) = ((2.0_wp/3.0_wp*root_three*y9-root_three*y7/3.0_wp-root_three*y8/3.0_wp)*y5+(y7-y8)*y6)*y1**4 + &
            & ((root_three*y8/3.0_wp+2.0_wp/3.0_wp*root_three*y9+root_three*y7/3.0_wp)*y5+(y8-y7)*y6)*y2**4+(( - &
            & root_three*y7/3.0_wp+root_three*y8/3.0_wp-2.0_wp/3.0_wp*root_three*y9)*y5+(y7+y8)*y6)*y3**4+(( - &
            & root_three*y8/3.0_wp-2.0_wp/3.0_wp*root_three*y9+root_three*y7/3.0_wp)*y5+(-y8-y7)*y6)*y4**4
        basis(98) = ((-y8**2/3.0_wp-y7**2/3.0_wp-y9**2/3.0_wp)*y5**3+(y8**2+y7**2+y9**2)*y6**2*y5)*y1+(( -y8**2/ &
            & 3.0_wp-y7**2/3.0_wp-y9**2/3.0_wp)*y5**3+(y8**2+y7**2+y9**2)*y6**2*y5)*y2+((-y8**2/3.0_wp -y7**2/3.0_wp- &
            & y9**2/3.0_wp)*y5**3+(y8**2+y7**2+y9**2)*y6**2*y5)*y3+((-y8**2/3.0_wp-y7**2/3.0_wp -y9**2/3.0_wp)*y5**3+ &
            & (y8**2+y7**2+y9**2)*y6**2*y5)*y4
        basis(99) = (y5**2*y7*y8*y9+y6**2*y7*y8*y9)*y1+(y5**2*y7*y8*y9+y6**2*y7*y8*y9)*y2+(y5**2*y7*y8*y9 +y6**2*y7* &
            & y8*y9)*y3+(y5**2*y7*y8*y9+y6**2*y7*y8*y9)*y4
        basis(100) = (((y9+y8)*y7**2+(y9**2+y8**2)*y7+y8*y9**2+y8**2*y9)*y5**2+((y9+y8)*y7**2+(y9**2+y8**2)*y7 +y8* &
            & y9**2+y8**2*y9)*y6**2)*y1+(((-y8+y9)*y7**2+(-y9**2-y8**2)*y7+y8**2*y9-y8*y9**2)*y5**2+((-y8 +y9)*y7**2+ &
            & (-y9**2-y8**2)*y7+y8**2*y9-y8*y9**2)*y6**2)*y2+(((-y9-y8)*y7**2+(y9**2+y8**2)*y7-y8**2*y9 -y8*y9**2)* &
            & y5**2+((-y9-y8)*y7**2+(y9**2+y8**2)*y7-y8**2*y9-y8*y9**2)*y6**2)*y3+(((y8-y9)*y7**2+( -y9**2-y8**2)*y7+ &
            & y8*y9**2-y8**2*y9)*y5**2+((y8-y9)*y7**2+(-y9**2-y8**2)*y7+y8*y9**2-y8**2*y9)*y6**2)*y4
        basis(101) = ((y9**2+y8**2)*y7**2+y8**2*y9**2)*y1**2+((y9**2+y8**2)*y7**2+y8**2*y9**2)*y2**2+((y9**2 +y8**2)* &
            & y7**2+y8**2*y9**2)*y3**2+((y9**2+y8**2)*y7**2+y8**2*y9**2)*y4**2
        basis(102) = ((-root_three*y7**3/3.0_wp-root_three*y8**3/3.0_wp+2.0_wp/3.0_wp*root_three*y9**3)*y5+(-y8**3 + &
            & y7**3)*y6)*y1**2+((root_three*y7**3/3.0_wp+2.0_wp/3.0_wp*root_three*y9**3 +root_three*y8**3/3.0_wp)*y5+ &
            & (-y7**3+y8**3)*y6)*y2**2+((-2.0_wp/3.0_wp*root_three*y9**3 -root_three*y7**3/3.0_wp+root_three*y8**3/ &
            & 3.0_wp)*y5+(y8**3+y7**3)*y6)*y3**2+(( -2.0_wp/3.0_wp*root_three*y9**3+root_three*y7**3/3.0_wp- &
            & root_three*y8**3/3.0_wp)*y5+(-y7**3 -y8**3)*y6)*y4**2
        basis(103) = ((y8**2+y7**2+y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2)*y1**2+((y8**2+y7**2+y9**2)*y5**2+(y8**2 + &
            & y7**2+y9**2)*y6**2)*y2**2+((y8**2+y7**2+y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2)*y3**2+((y8**2+y7**2 + &
            & y9**2)*y5**2+(y8**2+y7**2+y9**2)*y6**2)*y4**2
        basis(104) = y3**6+y4**6+y1**6+y2**6
        energy     = dot_product(basis, coefficients)
    end function tetrahedral_expansion
end module chempeslib_sih4_oy2t_2017_pes

!> @brief Expose SiH4_OY2T_2017 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_sih4_oy2t_2017_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
