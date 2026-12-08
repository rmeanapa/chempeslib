!> @brief Implement the Rocha--Varandas C3 DMBE-II and energy-switched kernels.
module chempeslib_c3_rocha_dmbe_support
    use chempeslib_constants,            only: PI
    use chempeslib_internal_coordinates, only: finalize_legacy_triatomic_surface, &
        & prepare_legacy_triatomic_coordinates
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_dmbe_internal
    public :: evaluate_dmbe_cartesian
    public :: evaluate_switched_internal
    public :: evaluate_switched_cartesian

    contains

    !> @brief Evaluate the C3 DMBE-II surface through the Cartesian CHEMPESLIB contract.
    subroutine evaluate_dmbe_cartesian( x, igrad, p, g, d )
        real(wp), intent(in)  :: x(3,3)
        integer, intent(in)   :: igrad
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        real(wp)              :: distance_jacobian(3,9), distances_bohr(3)
        real(wp)              :: energy_hartree, internal_gradient(3)
        call prepare_legacy_triatomic_coordinates(x, distances_bohr, distance_jacobian)
        call evaluate_dmbe_internal(distances_bohr, energy_hartree)
        call numerical_internal_gradient(distances_bohr, igrad, 0.0_wp, .false., internal_gradient)
        call finalize_legacy_triatomic_surface(igrad, energy_hartree, internal_gradient, distance_jacobian, p, g, d)
    end subroutine evaluate_dmbe_cartesian

    !> @brief Evaluate an energy-switched C3 DMBE/ES/SS surface through the Cartesian contract.
    subroutine evaluate_switched_cartesian( x, igrad, beta_value, p, g, d )
        real(wp), intent(in)  :: x(3,3), beta_value
        integer, intent(in)   :: igrad
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        real(wp)              :: distance_jacobian(3,9), distances_bohr(3)
        real(wp)              :: energy_hartree, internal_gradient(3)
        call prepare_legacy_triatomic_coordinates(x, distances_bohr, distance_jacobian)
        call evaluate_switched_internal(distances_bohr, beta_value, energy_hartree)
        call numerical_internal_gradient(distances_bohr, igrad, beta_value, .true., internal_gradient)
        call finalize_legacy_triatomic_surface(igrad, energy_hartree, internal_gradient, distance_jacobian, p, g, d)
    end subroutine evaluate_switched_cartesian

    !> @brief Differentiate one C3 DMBE kernel with the released fourth-order stencil.
    subroutine numerical_internal_gradient( distances, derivative_order, beta_value, switched, gradient )
        real(wp), intent(in)  :: distances(3), beta_value
        integer, intent(in)   :: derivative_order
        logical, intent(in)   :: switched
        real(wp), intent(out) :: gradient(3)
        real(wp), parameter   :: step = 1.0e-4_wp
        real(wp)              :: displaced(3), far_backward, backward, forward, far_forward
        integer               :: coordinate
        gradient = 0.0_wp
        if( derivative_order /= 1 ) return
        do coordinate=1, 3
            displaced             = distances
            displaced(coordinate) = distances(coordinate)-2.0_wp*step
            call evaluate_selected_internal(displaced, beta_value, switched, far_backward)
            displaced(coordinate) = distances(coordinate)-step
            call evaluate_selected_internal(displaced, beta_value, switched, backward)
            displaced(coordinate) = distances(coordinate)+step
            call evaluate_selected_internal(displaced, beta_value, switched, forward)
            displaced(coordinate) = distances(coordinate)+2.0_wp*step
            call evaluate_selected_internal(displaced, beta_value, switched, far_forward)
            gradient(coordinate) = (far_backward-8.0_wp*backward+8.0_wp*forward-far_forward)/(12.0_wp*step)
        enddo
    end subroutine numerical_internal_gradient

    !> @brief Select the global or energy-switched internal C3 kernel.
    subroutine evaluate_selected_internal( distances, beta_value, switched, energy )
        real(wp), intent(in)  :: distances(3), beta_value
        logical, intent(in)   :: switched
        real(wp), intent(out) :: energy
        if( switched )then
            call evaluate_switched_internal(distances, beta_value, energy)
        else
            call evaluate_dmbe_internal(distances, energy)
        endif
    end subroutine evaluate_selected_internal

    !> @brief Evaluate the energy-switched DMBE/ES/SS C3 kernel at one set of bond distances.
    subroutine evaluate_switched_internal( r, beta_value, pot )
        implicit none
        real(wp), parameter   :: cm2eh = 219474.63137050000000e+00_wp
        real(wp), parameter   :: zero  = 1.000e-12_wp
        real(wp), intent(in)  :: r(3), beta_value
        real(wp), intent(out) :: pot
        integer               :: n
        real(wp)              :: v1, v2
        real(wp)              :: emin, eref
        real(wp)              :: de, deref
        real(wp)              :: f
        real(wp)              :: beta
        real(wp)              :: potzero
        emin = -0.2904272716415073900e+00_wp
        eref = emin+(6250.0000e+00_wp/cm2eh)
        call evaluate_dmbe_internal(r, v1)
        call ssc3(r, v2)
        if( v1 <= emin .and. v1 >= emin )then
            de = zero
        else
            de = (v1-emin)
        endif
        deref   = (eref-emin)
        beta    = beta_value
        n       = 2
        f       = es(beta, de, deref, n)
        potzero = 0.00000000000000000e+00_wp                             ! POTZERO=-0.29042727164150739e+00_wp FOR DVR
        pot     = (v2+(v1-v2)*f)-potzero
    end subroutine evaluate_switched_internal

    !> @brief Evaluate the smooth energy-switching function.
    real(wp) function es( beta, demin, deref, n )
        implicit none
        real(wp), intent(in) :: beta, demin, deref
        integer, intent(in)  :: n
        real(wp)             :: ratio
        es = 0.0_wp
        if( demin >= deref )then
            es = 1.000e+00_wp
        elseif( demin < deref )then
            ratio = ((deref/demin)-1.000e+00_wp)
            es    = exp(-beta*ratio**n)
        endif
    end function es

    ! C3 GROUND-STATE LOCAL SURFACE OF B. SCHRODER AND P. SEBALD
    ! The Journal of Chemical Physics 144, 044307 (2016); doi: 10.1063/1.4940780
    ! COORDINATES R1, R2 AND R3 IN BOHRS
    ! COEFFICIENTS ALSO IN A.U
    !> @brief Evaluate the Schroder--Sebald local C3 spectroscopic surface.
    subroutine ssc3( r, lp )
        implicit none
        real(wp), parameter   :: deg       = 180.0000000000000000000e+00_wp
        real(wp), parameter   :: angs2bohr = 0.529177209097955e+00_wp
        real(wp), parameter   :: re        = 1.2939700000000000000000e+00_wp          ! ANGS
        real(wp), parameter   :: vref      = -0.2904272716415073900e+00_wp          ! A.U
        real(wp), parameter   :: angmax    = 100.0000000000000000e+00_wp          ! DEGS
        real(wp), intent(in)  :: r(3)
        real(wp), intent(out) :: lp
        integer               :: i, j, k, l, nparam
        integer               :: ordermin, ordermax
        real(wp)              :: vecdist(3)
        integer               :: positmin(1), positmax(1)
        integer               :: posit
        real(wp)              :: f1, f2, f3, theta, costheta, v
        real(wp)              :: dd1, dd2, dtheta
        real(wp)              :: w(369)
        vecdist(1) = r(1)
        vecdist(2) = r(2)
        vecdist(3) = r(3)
        positmin   = minloc(vecdist)
        positmax   = maxloc(vecdist)
        posit      = 6-(positmin(1)+positmax(1))
        if( maxval(abs(r-r(1))) <= 0.0_wp )then
            f3 = r(3)
            f1 = r(1)
            f2 = r(2)
        else
            f3 = vecdist(positmax(1))
            f1 = vecdist(positmin(1))
            f2 = vecdist(posit)
        endif
        costheta = ((f3**2-f1**2-f2**2)/(-2.00e+00_wp*f1*f2))            ! BRUTE-FORCE PERMUTATION - ALWAYS CHANNEL #3
        if( costheta > 1.00e+00_wp )then
            costheta = 1.00e+00_wp
        elseif( costheta < -1.00e+00_wp )then
            costheta = -1.00e+00_wp
        endif
        theta    = acos(costheta)
        dd1      = (f1-(re/angs2bohr))
        dd2      = (f2-(re/angs2bohr))
        dtheta   = PI-theta
        v        = 0.000000e+00_wp
        lp       = 0.000000e+00_wp
        ordermin = 2
        ordermax = 14
        nparam   = 0
        w(1  )   = 0.000413870e+00_wp !002
        w(2  )   = 0.332406930e+00_wp !020
        w(3  )   = -0.00355710e+00_wp !110
        w(4  )   = 0.332406930e+00_wp !200
        w(5  )   = -0.00449159e+00_wp !012
        w(6  )   = -0.35060064e+00_wp !030
        w(7  )   = -0.00449159e+00_wp !102
        w(8  )   = -0.00614366e+00_wp !120
        w(9  )   = -0.00614366e+00_wp !210
        w(10 )   = -0.35060064e+00_wp !300
        w(11 )   = 0.000646540e+00_wp !004
        w(12 )   = -0.00103148e+00_wp !022
        w(13 )   = 0.226902090e+00_wp !040
        w(14 )   = -0.01222084e+00_wp !112
        w(15 )   = -0.00075277e+00_wp !130
        w(16 )   = -0.00103148e+00_wp !202
        w(17 )   = 0.000396800e+00_wp !220
        w(18 )   = -0.00075277e+00_wp !310
        w(19 )   = 0.226902090e+00_wp !400
        w(20 )   = -0.00042866e+00_wp !014
        w(21 )   = 0.001555570e+00_wp !032
        w(22 )   = -0.11822982e+00_wp !050
        w(23 )   = -0.00042866e+00_wp !104
        w(24 )   = 0.014602430e+00_wp !122
        w(25 )   = 0.002159950e+00_wp !140
        w(26 )   = 0.014602430e+00_wp !212
        w(27 )   = 0.005448950e+00_wp !230
        w(28 )   = 0.001555570e+00_wp !302
        w(29 )   = 0.005448950e+00_wp !320
        w(30 )   = 0.002159950e+00_wp !410
        w(31 )   = -0.11822982e+00_wp !500
        w(32 )   = 0.000165470e+00_wp !006
        w(33 )   = 0.003274710e+00_wp !024
        w(34 )   = 0.015707020e+00_wp !042
        w(35 )   = 0.053588550e+00_wp !060
        w(36 )   = -0.00263969e+00_wp !114
        w(37 )   = -0.01948533e+00_wp !132
        w(38 )   = -0.02856759e+00_wp !150
        w(39 )   = 0.003274710e+00_wp !204
        w(40 )   = 0.005767650e+00_wp !222
        w(41 )   = 0.001766880e+00_wp !240
        w(42 )   = -0.01948533e+00_wp !312
        w(43 )   = 0.013937690e+00_wp !330
        w(44 )   = 0.015707020e+00_wp !402
        w(45 )   = 0.001766880e+00_wp !420
        w(46 )   = -0.02856759e+00_wp !510
        w(47 )   = 0.053588550e+00_wp !600
        w(48 )   = 0.000455290e+00_wp !016
        w(49 )   = -0.00321668e+00_wp !034
        w(50 )   = 0.000000000e+00_wp !052
        w(51 )   = -0.02849987e+00_wp !070
        w(52 )   = 0.000455290e+00_wp !106
        w(53 )   = -0.00004568e+00_wp !124
        w(54 )   = 0.000000000e+00_wp !142
        w(55 )   = 0.000000000e+00_wp !160
        w(56 )   = -0.00004568e+00_wp !214
        w(57 )   = 0.000000000e+00_wp !232
        w(58 )   = 0.000000000e+00_wp !250
        w(59 )   = -0.00321668e+00_wp !304
        w(60 )   = 0.000000000e+00_wp !322
        w(61 )   = 0.000000000e+00_wp !340
        w(62 )   = 0.000000000e+00_wp !412
        w(63 )   = 0.000000000e+00_wp !430
        w(64 )   = 0.000000000e+00_wp !502
        w(65 )   = 0.000000000e+00_wp !520
        w(66 )   = 0.000000000e+00_wp !610
        w(67 )   = -0.02849987e+00_wp !700
        w(68 )   = -0.00004851e+00_wp !008
        w(69 )   = -0.00074881e+00_wp !026
        w(70 )   = -0.06550030e+00_wp !044
        w(71 )   = 0.000000000e+00_wp !062
        w(72 )   = 0.020014950e+00_wp !080
        w(73 )   = 0.001621080e+00_wp !116
        w(74 )   = 0.069681790e+00_wp !134
        w(75 )   = 0.000000000e+00_wp !152
        w(76 )   = 0.000000000e+00_wp !170
        w(77 )   = -0.00074881e+00_wp !206
        w(78 )   = -0.05757693e+00_wp !224
        w(79 )   = 0.000000000e+00_wp !242
        w(80 )   = 0.000000000e+00_wp !260
        w(81 )   = 0.069681790e+00_wp !314
        w(82 )   = 0.000000000e+00_wp !332
        w(83 )   = 0.000000000e+00_wp !350
        w(84 )   = -0.06550030e+00_wp !404
        w(85 )   = 0.000000000e+00_wp !422
        w(86 )   = 0.000000000e+00_wp !440
        w(87 )   = 0.000000000e+00_wp !512
        w(88 )   = 0.000000000e+00_wp !530
        w(89 )   = 0.000000000e+00_wp !602
        w(90 )   = 0.000000000e+00_wp !620
        w(91 )   = 0.000000000e+00_wp !710
        w(92 )   = 0.020014950e+00_wp !800
        w(93 )   = -0.00020893e+00_wp !018
        w(94 )   = 0.005371820e+00_wp !036
        w(95 )   = 0.000000000e+00_wp !054
        w(96 )   = 0.000000000e+00_wp !072
        w(97 )   = 0.000000000e+00_wp !090
        w(98 )   = -0.00020893e+00_wp !108
        w(99 )   = -0.00172969e+00_wp !126
        w(100)   = 0.000000000e+00_wp !144
        w(101)   = 0.000000000e+00_wp !162
        w(102)   = 0.000000000e+00_wp !180
        w(103)   = -0.00172969e+00_wp !216
        w(104)   = 0.000000000e+00_wp !234
        w(105)   = 0.000000000e+00_wp !252
        w(106)   = 0.000000000e+00_wp !270
        w(107)   = 0.005371820e+00_wp !306
        w(108)   = 0.000000000e+00_wp !324
        w(109)   = 0.000000000e+00_wp !342
        w(110)   = 0.000000000e+00_wp !360
        w(111)   = 0.000000000e+00_wp !414
        w(112)   = 0.000000000e+00_wp !432
        w(113)   = 0.000000000e+00_wp !450
        w(114)   = 0.000000000e+00_wp !504
        w(115)   = 0.000000000e+00_wp !522
        w(116)   = 0.000000000e+00_wp !540
        w(117)   = 0.000000000e+00_wp !612
        w(118)   = 0.000000000e+00_wp !630
        w(119)   = 0.000000000e+00_wp !702
        w(120)   = 0.000000000e+00_wp !720
        w(121)   = 0.000000000e+00_wp !810
        w(122)   = 0.000000000e+00_wp !900
        w(123)   = 0.000106040e+00_wp !0010
        w(124)   = -0.00157956e+00_wp !028
        w(125)   = 0.063146770e+00_wp !046
        w(126)   = 0.000000000e+00_wp !064
        w(127)   = 0.000000000e+00_wp !082
        w(128)   = 0.000000000e+00_wp !0100
        w(129)   = 0.000683530e+00_wp !118
        w(130)   = -0.06693212e+00_wp !136
        w(131)   = 0.000000000e+00_wp !154
        w(132)   = 0.000000000e+00_wp !172
        w(133)   = 0.000000000e+00_wp !190
        w(134)   = -0.00157956e+00_wp !208
        w(135)   = 0.017050800e+00_wp !226
        w(136)   = 0.000000000e+00_wp !244
        w(137)   = 0.000000000e+00_wp !262
        w(138)   = 0.000000000e+00_wp !280
        w(139)   = -0.06693212e+00_wp !316
        w(140)   = 0.000000000e+00_wp !334
        w(141)   = 0.000000000e+00_wp !352
        w(142)   = 0.000000000e+00_wp !370
        w(143)   = 0.063146770e+00_wp !406
        w(144)   = 0.000000000e+00_wp !424
        w(145)   = 0.000000000e+00_wp !442
        w(146)   = 0.000000000e+00_wp !460
        w(147)   = 0.000000000e+00_wp !514
        w(148)   = 0.000000000e+00_wp !532
        w(149)   = 0.000000000e+00_wp !550
        w(150)   = 0.000000000e+00_wp !604
        w(151)   = 0.000000000e+00_wp !622
        w(152)   = 0.000000000e+00_wp !640
        w(153)   = 0.000000000e+00_wp !712
        w(154)   = 0.000000000e+00_wp !730
        w(155)   = 0.000000000e+00_wp !802
        w(156)   = 0.000000000e+00_wp !820
        w(157)   = 0.000000000e+00_wp !910
        w(158)   = 0.000000000e+00_wp !1000
        w(159)   = 0.000000000e+00_wp !0110
        w(160)   = -0.00220384e+00_wp !038
        w(161)   = 0.000000000e+00_wp !056
        w(162)   = 0.000000000e+00_wp !074
        w(163)   = 0.000000000e+00_wp !092
        w(164)   = 0.000000000e+00_wp !0110
        w(165)   = 0.000000000e+00_wp !1010
        w(166)   = -0.00059965e+00_wp !128
        w(167)   = 0.000000000e+00_wp !146
        w(168)   = 0.000000000e+00_wp !164
        w(169)   = 0.000000000e+00_wp !182
        w(170)   = 0.000000000e+00_wp !1100
        w(171)   = -0.00059965e+00_wp !218
        w(172)   = 0.000000000e+00_wp !236
        w(173)   = 0.000000000e+00_wp !254
        w(174)   = 0.000000000e+00_wp !272
        w(175)   = 0.000000000e+00_wp !290
        w(176)   = -0.00220384e+00_wp !308
        w(177)   = 0.000000000e+00_wp !326
        w(178)   = 0.000000000e+00_wp !344
        w(179)   = 0.000000000e+00_wp !362
        w(180)   = 0.000000000e+00_wp !380
        w(181)   = 0.000000000e+00_wp !416
        w(182)   = 0.000000000e+00_wp !434
        w(183)   = 0.000000000e+00_wp !452
        w(184)   = 0.000000000e+00_wp !470
        w(185)   = 0.000000000e+00_wp !506
        w(186)   = 0.000000000e+00_wp !524
        w(187)   = 0.000000000e+00_wp !542
        w(188)   = 0.000000000e+00_wp !560
        w(189)   = 0.000000000e+00_wp !614
        w(190)   = 0.000000000e+00_wp !632
        w(191)   = 0.000000000e+00_wp !650
        w(192)   = 0.000000000e+00_wp !704
        w(193)   = 0.000000000e+00_wp !722
        w(194)   = 0.000000000e+00_wp !740
        w(195)   = 0.000000000e+00_wp !812
        w(196)   = 0.000000000e+00_wp !830
        w(197)   = 0.000000000e+00_wp !902
        w(198)   = 0.000000000e+00_wp !920
        w(199)   = 0.000000000e+00_wp !1010
        w(200)   = 0.000000000e+00_wp !1100
        w(201)   = -0.00004245e+00_wp !0012
        w(202)   = 0.000000000e+00_wp !0210
        w(203)   = -0.00935219e+00_wp !048
        w(204)   = 0.000000000e+00_wp !066
        w(205)   = 0.000000000e+00_wp !084
        w(206)   = 0.000000000e+00_wp !0102
        w(207)   = 0.000000000e+00_wp !0120
        w(208)   = 0.000000000e+00_wp !1110
        w(209)   = 0.001070210e+00_wp !138
        w(210)   = 0.000000000e+00_wp !156
        w(211)   = 0.000000000e+00_wp !174
        w(212)   = 0.000000000e+00_wp !192
        w(213)   = 0.000000000e+00_wp !1110
        w(214)   = 0.000000000e+00_wp !2010
        w(215)   = 0.045224820e+00_wp !228
        w(216)   = 0.000000000e+00_wp !246
        w(217)   = 0.000000000e+00_wp !264
        w(218)   = 0.000000000e+00_wp !282
        w(219)   = 0.000000000e+00_wp !2100
        w(220)   = 0.001070210e+00_wp !318
        w(221)   = 0.000000000e+00_wp !336
        w(222)   = 0.000000000e+00_wp !354
        w(223)   = 0.000000000e+00_wp !372
        w(224)   = 0.000000000e+00_wp !390
        w(225)   = -0.00935219e+00_wp !408
        w(226)   = 0.000000000e+00_wp !426
        w(227)   = 0.000000000e+00_wp !444
        w(228)   = 0.000000000e+00_wp !462
        w(229)   = 0.000000000e+00_wp !480
        w(230)   = 0.000000000e+00_wp !516
        w(231)   = 0.000000000e+00_wp !534
        w(232)   = 0.000000000e+00_wp !552
        w(233)   = 0.000000000e+00_wp !570
        w(234)   = 0.000000000e+00_wp !606
        w(235)   = 0.000000000e+00_wp !624
        w(236)   = 0.000000000e+00_wp !642
        w(237)   = 0.000000000e+00_wp !660
        w(238)   = 0.000000000e+00_wp !714
        w(239)   = 0.000000000e+00_wp !732
        w(240)   = 0.000000000e+00_wp !750
        w(241)   = 0.000000000e+00_wp !804
        w(242)   = 0.000000000e+00_wp !822
        w(243)   = 0.000000000e+00_wp !840
        w(244)   = 0.000000000e+00_wp !912
        w(245)   = 0.000000000e+00_wp !930
        w(246)   = 0.000000000e+00_wp !1002
        w(247)   = 0.000000000e+00_wp !1020
        w(248)   = 0.000000000e+00_wp !1110
        w(249)   = 0.000000000e+00_wp !1200
        w(250)   = 0.000000000e+00_wp !0112
        w(251)   = 0.000000000e+00_wp !0310
        w(252)   = 0.000000000e+00_wp !058
        w(253)   = 0.000000000e+00_wp !076
        w(254)   = 0.000000000e+00_wp !094
        w(255)   = 0.000000000e+00_wp !0112
        w(256)   = 0.000000000e+00_wp !0130
        w(257)   = 0.000000000e+00_wp !1012
        w(258)   = 0.000000000e+00_wp !1210
        w(259)   = 0.000000000e+00_wp !148
        w(260)   = 0.000000000e+00_wp !166
        w(261)   = 0.000000000e+00_wp !184
        w(262)   = 0.000000000e+00_wp !1102
        w(263)   = 0.000000000e+00_wp !1120
        w(264)   = 0.000000000e+00_wp !2110
        w(265)   = 0.000000000e+00_wp !238
        w(266)   = 0.000000000e+00_wp !256
        w(267)   = 0.000000000e+00_wp !274
        w(268)   = 0.000000000e+00_wp !292
        w(269)   = 0.000000000e+00_wp !2110
        w(270)   = 0.000000000e+00_wp !3010
        w(271)   = 0.000000000e+00_wp !328
        w(272)   = 0.000000000e+00_wp !346
        w(273)   = 0.000000000e+00_wp !364
        w(274)   = 0.000000000e+00_wp !382
        w(275)   = 0.000000000e+00_wp !3100
        w(276)   = 0.000000000e+00_wp !418
        w(277)   = 0.000000000e+00_wp !436
        w(278)   = 0.000000000e+00_wp !454
        w(279)   = 0.000000000e+00_wp !472
        w(280)   = 0.000000000e+00_wp !490
        w(281)   = 0.000000000e+00_wp !508
        w(282)   = 0.000000000e+00_wp !526
        w(283)   = 0.000000000e+00_wp !544
        w(284)   = 0.000000000e+00_wp !562
        w(285)   = 0.000000000e+00_wp !580
        w(286)   = 0.000000000e+00_wp !616
        w(287)   = 0.000000000e+00_wp !634
        w(288)   = 0.000000000e+00_wp !652
        w(289)   = 0.000000000e+00_wp !670
        w(290)   = 0.000000000e+00_wp !706
        w(291)   = 0.000000000e+00_wp !724
        w(292)   = 0.000000000e+00_wp !742
        w(293)   = 0.000000000e+00_wp !760
        w(294)   = 0.000000000e+00_wp !814
        w(295)   = 0.000000000e+00_wp !832
        w(296)   = 0.000000000e+00_wp !850
        w(297)   = 0.000000000e+00_wp !904
        w(298)   = 0.000000000e+00_wp !922
        w(299)   = 0.000000000e+00_wp !940
        w(300)   = 0.000000000e+00_wp !1012
        w(301)   = 0.000000000e+00_wp !1030
        w(302)   = 0.000000000e+00_wp !1102
        w(303)   = 0.000000000e+00_wp !1120
        w(304)   = 0.000000000e+00_wp !1210
        w(305)   = 0.000000000e+00_wp !1300
        w(306)   = 0.000006440e+00_wp !0014
        w(307)   = 0.000000000e+00_wp !0212
        w(308)   = 0.000000000e+00_wp !0410
        w(309)   = 0.000000000e+00_wp !068
        w(310)   = 0.000000000e+00_wp !086
        w(311)   = 0.000000000e+00_wp !0104
        w(312)   = 0.000000000e+00_wp !0122
        w(313)   = 0.000000000e+00_wp !0140
        w(314)   = 0.000000000e+00_wp !1112
        w(315)   = 0.000000000e+00_wp !1310
        w(316)   = 0.000000000e+00_wp !158
        w(317)   = 0.000000000e+00_wp !176
        w(318)   = 0.000000000e+00_wp !194
        w(319)   = 0.000000000e+00_wp !1112
        w(320)   = 0.000000000e+00_wp !1130
        w(321)   = 0.000000000e+00_wp !2012
        w(322)   = 0.000000000e+00_wp !2210
        w(323)   = 0.000000000e+00_wp !248
        w(324)   = 0.000000000e+00_wp !266
        w(325)   = 0.000000000e+00_wp !284
        w(326)   = 0.000000000e+00_wp !2102
        w(327)   = 0.000000000e+00_wp !2120
        w(328)   = 0.000000000e+00_wp !3110
        w(329)   = 0.000000000e+00_wp !338
        w(330)   = 0.000000000e+00_wp !356
        w(331)   = 0.000000000e+00_wp !374
        w(332)   = 0.000000000e+00_wp !392
        w(333)   = 0.000000000e+00_wp !3110
        w(334)   = 0.000000000e+00_wp !4010
        w(335)   = 0.000000000e+00_wp !428
        w(336)   = 0.000000000e+00_wp !446
        w(337)   = 0.000000000e+00_wp !464
        w(338)   = 0.000000000e+00_wp !482
        w(339)   = 0.000000000e+00_wp !4100
        w(340)   = 0.000000000e+00_wp !518
        w(341)   = 0.000000000e+00_wp !536
        w(342)   = 0.000000000e+00_wp !554
        w(343)   = 0.000000000e+00_wp !572
        w(344)   = 0.000000000e+00_wp !590
        w(345)   = 0.000000000e+00_wp !608
        w(346)   = 0.000000000e+00_wp !626
        w(347)   = 0.000000000e+00_wp !644
        w(348)   = 0.000000000e+00_wp !662
        w(349)   = 0.000000000e+00_wp !680
        w(350)   = 0.000000000e+00_wp !716
        w(351)   = 0.000000000e+00_wp !734
        w(352)   = 0.000000000e+00_wp !752
        w(353)   = 0.000000000e+00_wp !770
        w(354)   = 0.000000000e+00_wp !806
        w(355)   = 0.000000000e+00_wp !824
        w(356)   = 0.000000000e+00_wp !842
        w(357)   = 0.000000000e+00_wp !860
        w(358)   = 0.000000000e+00_wp !914
        w(359)   = 0.000000000e+00_wp !932
        w(360)   = 0.000000000e+00_wp !950
        w(361)   = 0.000000000e+00_wp !1004
        w(362)   = 0.000000000e+00_wp !1022
        w(363)   = 0.000000000e+00_wp !1040
        w(364)   = 0.000000000e+00_wp !1112
        w(365)   = 0.000000000e+00_wp !1130
        w(366)   = 0.000000000e+00_wp !1202
        w(367)   = 0.000000000e+00_wp !1220
        w(368)   = 0.000000000e+00_wp !1310
        w(369)   = 0.000000000e+00_wp !1400
        do l=ordermin, ordermax
            do i=0, l
                do j=0, (l-i)
                    k = l-i-j
                    if( mod(k, 2) == 0 )then
                        nparam = nparam+1
                        v      = v+w(nparam)*(dd1**(i))*(dd2**(j))*(dtheta**(k))
                    endif
                enddo
            enddo
        enddo
        if( dtheta > (angmax*PI/deg) )then
            lp = v+vref                                                 ! LP=WALL FOR DVR VIBRATIONAL CALCULATIONS
        else
            lp = v+vref
        endif
    end subroutine ssc3

    ! C3 DMBE II GROUND-STATE GLOBAL SURFACE OF C. M. R. ROCHA. AND A. J. C. VARANDAS   #
    ! Phys. Chem. Chem. Phys. (2018); doi: 10.1039/c7cp06656b                           #
    ! COORDINATES R1, R2 AND R3 IN BOHRS                                                #
    ! ENERGY IN A.U                                                                     #
    !> @brief Evaluate the global singlet C3 DMBE-II energy.
    subroutine evaluate_dmbe_internal( r, gp )
        implicit none
        real(wp), parameter   :: dd = 0.2323414039409390507984199e+00_wp
        real(wp), intent(in)  :: r(3)
        real(wp), intent(out) :: gp
        real(wp)              :: ehfd3h, ehfc2v, ehftot
        real(wp)              :: scaledpot23
        real(wp)              :: onebody
        call scaleddynpot23(r(1), r(2), r(3), scaledpot23)
        call thrbodytot(r(1), r(2), r(3), ehfd3h, ehfc2v, ehftot)
        onebody = dd
        gp      = scaledpot23+ehftot+onebody
    end subroutine evaluate_dmbe_internal

    !> @brief Combine the D3h and C2v three-body contributions.
    subroutine thrbodytot( d1, d2, d3, ehfd3h, ehfc2v, ehftot )
        implicit none
        real(wp), intent(in)  :: d1, d2, d3
        real(wp), intent(out) :: ehfd3h, ehfc2v, ehftot
        real(wp)              :: c(144), ehfc2v1, ehfc2v2
        c(  1) = 0.939419642867667104e-01_wp
        c(  2) = 0.814094356965121627e-02_wp
        c(  3) = -0.137991765583622972e+00_wp
        c(  4) = -0.120752320819536626e-01_wp
        c(  5) = -0.526762995195253561e-01_wp
        c(  6) = 0.344140515403429492e+00_wp
        c(  7) = -0.144177778289186331e-01_wp
        c(  8) = -0.216556741282060983e+00_wp
        c(  9) = -0.118516399062917804e+00_wp
        c( 10) = 0.194334439638676221e+00_wp
        c( 11) = -0.672855804010018006e-02_wp
        c( 12) = 0.445640961467239749e+00_wp
        c( 13) = 0.210270114680647513e+01_wp
        c( 14) = -0.473015437845383593e-01_wp
        c( 15) = 0.424675612328713759e-01_wp
        c( 16) = -0.142313896757015378e-02_wp
        c( 17) = 0.922426072159836935e-02_wp
        c( 18) = 0.779262046319446761e-01_wp
        c( 19) = -0.430756618506507479e-03_wp
        c( 20) = 0.101106392051225646e+01_wp
        c( 21) = 0.168776997019681810e-01_wp
        c( 22) = 0.310076807579411050e-01_wp
        c( 23) = -0.555669706556694617e-03_wp
        c( 24) = 0.189073348055313062e+00_wp
        c( 25) = 0.531839785809717306e-02_wp
        c( 26) = 0.659753281861308993e+00_wp
        c( 27) = -0.405365137471814449e-01_wp
        c( 28) = 0.187354019661505999e+00_wp
        c( 29) = 0.813305566580927765e-02_wp
        c( 30) = 0.782028657391569890e-02_wp
        c( 31) = -0.102320710237646184e-03_wp
        c( 32) = 0.139389147527451004e-02_wp
        c( 33) = 0.551339890164715286e-02_wp
        c( 34) = 0.871095286063372325e-02_wp
        c( 35) = 0.142558452764864302e-02_wp
        c( 36) = 0.982099724137223407e-01_wp
        c( 37) = 0.766319032385726507e-02_wp
        c( 38) = 0.253278266783274787e-01_wp
        c( 39) = 0.815312358197797056e-03_wp
        c( 40) = 0.920746721066789567e-03_wp
        c( 41) = 0.437428583519401120e-04_wp
        c( 42) = -0.381045127804672845e-04_wp
        c( 43) = 0.175798202807236079e-02_wp
        c( 44) = -0.466517441974516019e-03_wp
        c( 45) = 0.351449350549256755e-02_wp
        c( 46) = -0.235648639269382502e-02_wp
        c( 47) = 0.672025193130964838e-04_wp
        c( 48) = -0.212710137098015605e-02_wp
        c( 49) = 0.215021725683087460e-03_wp
        c( 50) = 0.134146357895935923e-03_wp
        c( 51) = 0.641835269147592122e-04_wp
        c( 52) = -0.113967961247292232e-04_wp
        c( 53) = 0.102605859070874463e-04_wp
        c( 54) = 0.552705799921816565e-01_wp
        c( 55) = 0.867056281944996593e-01_wp
        c( 56) = -0.292061509407157527e+00_wp
        c( 57) = 0.340031286778664996e-01_wp
        c( 58) = 0.127723520264307916e+00_wp
        c( 59) = 0.126702812674413323e+01_wp
        c( 60) = -0.153752772318713638e-01_wp
        c( 61) = -0.253399962637563180e-02_wp
        c( 62) = -0.121847965474670805e+00_wp
        c( 63) = 0.762417017494457006e+00_wp
        c( 64) = -0.102626123630331217e-01_wp
        c( 65) = 0.439870788773157273e+00_wp
        c( 66) = 0.168735339849976040e+01_wp
        c( 67) = -0.593511612131693914e-01_wp
        c( 68) = 0.207750399009005826e+00_wp
        c( 69) = -0.884966701418230949e-03_wp
        c( 70) = 0.722406868036933741e-02_wp
        c( 71) = 0.380312893499337584e-01_wp
        c( 72) = 0.340641951855910896e-01_wp
        c( 73) = 0.535047684436933180e+00_wp
        c( 74) = 0.262522419438343813e-01_wp
        c( 75) = 0.643720125996914139e-01_wp
        c( 76) = 0.101519265922605704e-02_wp
        c( 77) = 0.341658750722979229e-01_wp
        c( 78) = 0.149953120015734655e-02_wp
        c( 79) = 0.108240178322483449e+00_wp
        c( 80) = -0.157367215202812889e-01_wp
        c( 81) = 0.438820536029984748e-01_wp
        c( 82) = 0.583518008253752166e-02_wp
        c( 83) = 0.679892780345060874e-02_wp
        c( 84) = 0.138470992549592043e-03_wp
        c( 85) = 0.326796638933332995e+01_wp
        c( 86) = 0.609999999999999987e+00_wp
        c( 87) = -0.818307840867775037e-03_wp
        c( 88) = -0.763963412105609719e-03_wp
        c( 89) = -0.585126332145601002e-03_wp
        c( 90) = -0.254858222399380373e-02_wp
        c( 91) = -0.507353537340084482e-01_wp
        c( 92) = 0.246576863041835619e-01_wp
        c( 93) = -0.891309408429813476e-03_wp
        c( 94) = 0.850094949972518971e-01_wp
        c( 95) = 0.400507858455017435e-01_wp
        c( 96) = 0.272964768595807573e-01_wp
        c( 97) = -0.901669218460573541e-03_wp
        c( 98) = -0.117434181088866413e+00_wp
        c( 99) = -0.157822962081838825e+00_wp
        c(100) = -0.144728632687294745e+01_wp
        c(101) = -0.354159905365007022e+00_wp
        c(102) = -0.278247474532728756e+01_wp
        c(103) = -0.221459200604135731e+01_wp
        c(104) = -0.107676338335859406e+00_wp
        c(105) = -0.136264888251007368e-01_wp
        c(106) = -0.160230674075789725e-01_wp
        c(107) = 0.789401227026172853e-01_wp
        c(108) = -0.469425271984457021e-01_wp
        c(109) = 0.892272218467323429e-02_wp
        c(110) = 0.354883893697421487e-01_wp
        c(111) = -0.139408714066350751e-01_wp
        c(112) = 0.260960999999999999e+01_wp
        c(113) = 0.261999637999999990e+01_wp
        c(114) = 0.260440127999999982e+01_wp
        c(115) = 0.329751996671108705e+01_wp
        c(116) = 0.323232707276617127e-05_wp
        c(117) = 0.486143040388596260e-04_wp
        c(118) = -0.212510693796359815e-02_wp
        c(119) = 0.213367046321904380e-03_wp
        c(120) = -0.128324510130825532e-02_wp
        c(121) = -0.573522106229466290e-02_wp
        c(122) = 0.357905162584196482e-03_wp
        c(123) = 0.197085359974491720e-02_wp
        c(124) = -0.178597719776261250e-02_wp
        c(125) = 0.215027561383702992e-03_wp
        c(126) = 0.219562598118572434e-03_wp
        c(127) = -0.135147884296237010e-01_wp
        c(128) = -0.541527773071893911e-01_wp
        c(129) = 0.197689938834732071e+00_wp
        c(130) = -0.851429167298263928e-01_wp
        c(131) = 0.323164050737253100e-01_wp
        c(132) = 0.288432405228098654e+00_wp
        c(133) = -0.478502565254514192e-01_wp
        c(134) = 0.512262982168152151e-02_wp
        c(135) = 0.117985605912901449e-01_wp
        c(136) = -0.244890509588525018e-02_wp
        c(137) = 0.745602598096316554e-02_wp
        c(138) = 0.641217471119934646e-04_wp
        c(139) = -0.782019372756585958e-02_wp
        c(140) = -0.534177225704332440e-03_wp
        c(141) = 0.331976404999999986e+01_wp
        c(142) = 0.331120610000000015e+01_wp
        c(143) = 0.332404301999999996e+01_wp
        c(144) = 0.430430404981779002e+01_wp
        call thrbodyd3h(d1, d2, d3, c, ehfd3h)
        call thrbodyc2v1(d1, d2, d3, c, ehfc2v1)
        call thrbodyc2v2(d1, d2, d3, c, ehfc2v2)
        ehfc2v = ehfc2v1+ehfc2v2
        ehftot = ehfd3h+ehfc2v
    end subroutine thrbodytot

    !> @brief Evaluate the D3h three-body contribution.
    subroutine thrbodyd3h( d1, d2, d3, c, ehfd3h )
        implicit none
        integer, parameter    :: order1 = 9
        integer, parameter    :: order2 = 7
        real(wp), intent(in)  :: d1, d2, d3, c(144)
        real(wp), intent(out) :: ehfd3h
        integer               :: i, j, k, l, num
        real(wp)              :: r(3)
        real(wp)              :: q(3)
        real(wp)              :: a(3,3)
        real(wp)              :: tau1, tau2, tau3
        real(wp)              :: g1p1, g2p1, g3p1
        real(wp)              :: g1p2, g2p2, g3p2
        real(wp)              :: rdisp
        real(wp)              :: gam
        real(wp)              :: pol1, pol2
        real(wp)              :: lin
        rdisp  = c(85)
        gam    = c(86)
        r(1)   = d1
        r(2)   = d2
        r(3)   = d3
        a(1,1) = sqrt(1.000e+00_wp/3.00e+00_wp)
        a(1,2) = a(1,1)
        a(1,3) = a(1,1)
        a(2,1) = 0.000e+00_wp
        a(2,2) = sqrt(1.000e+00_wp/2.000e+00_wp)
        a(2,3) = -a(2,2)
        a(3,1) = sqrt(2.000e+00_wp/3.000e+00_wp)
        a(3,2) = -sqrt(1.000e+00_wp/6.000e+00_wp)
        a(3,3) = a(3,2)
        num    = 0
        pol1   = 0.000e+00_wp
        pol2   = 0.000e+00_wp
        ehfd3h = 0.000e+00_wp
        do i=1, 3
            q(i) = 0.00e+00_wp
            do j=1, 3
                q(i) = q(i)+a(i,j)*disp(r(j), rdisp)
            enddo
        enddo
        tau1 = q(1)
        tau2 = q(2)**2+q(3)**2
        tau3 = q(3)**3-3.00e+00_wp*q(3)*q(2)**2
        do l=0, order1
            do i=0, l
                if( i == 0 )then
                    g1p1 = 1.0000e+00_wp
                else
                    g1p1 = tau1**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p1 = 1.0000e+00_wp
                    else
                        g2p1 = tau2**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p1 = 1.0000e+00_wp
                        else
                            g3p1 = tau3**(k/3)
                        endif
                        num  = num+1
                        pol1 = pol1+c(num)*g1p1*g2p1*g3p1
                    endif
                enddo
            enddo
        enddo
        num = 53
        do l=0, order2
            do i=0, l
                if( i == 0 )then
                    g1p2 = 1.0000e+00_wp
                else
                    g1p2 = tau1**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p2 = 1.0000e+00_wp
                    else
                        g2p2 = tau2**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p2 = 1.0000e+00_wp
                        else
                            g3p2 = tau3**(k/3)
                        endif
                        num  = num+1
                        pol2 = pol2+c(num)*g1p2*g2p2*g3p2
                    endif
                enddo
            enddo
        enddo
        lin    = sqrt(tau2)*rangjt(d1, d2, d3)
        ehfd3h = (pol1-lin*pol2)*rang(d1,d2,d3,rdisp,gam)
    end subroutine thrbodyd3h

    !> @brief Evaluate the first C2v three-body contribution.
    subroutine thrbodyc2v1( d1, d2, d3, c, ehfc2v1 )
        implicit none
        integer, parameter    :: order1c2v = 4
        integer, parameter    :: order2c2v = 3
        integer, parameter    :: order3c2v = 3
        real(wp), intent(in)  :: d1, d2, d3, c(144)
        real(wp), intent(out) :: ehfc2v1
        integer               :: i, j, k, l, numc2v
        real(wp)              :: rc2v(3)
        real(wp)              :: qc2v(3)
        real(wp)              :: a(3,3)
        real(wp)              :: tau1c2v, tau2c2v, tau3c2v
        real(wp)              :: g1p1c2v, g2p1c2v, g3p1c2v
        real(wp)              :: g1p2c2v, g2p2c2v, g3p2c2v
        real(wp)              :: g1p3c2v, g2p3c2v, g3p3c2v
        real(wp)              :: pol1c2v, pol2c2v, pol3c2v
        real(wp)              :: rdispc2v, x1, x2
        real(wp)              :: gam1
        real(wp)              :: s1, s2, s3
        real(wp)              :: deltas, rho0, q1abs, q2abs, q3abs
        real(wp)              :: delta(3), theta(3)
        real(wp)              :: q3seam(3), q2seam(3)
        real(wp)              :: zero
        integer               :: phase
        real(wp)              :: lin
        rdispc2v = c(112)
        x1       = c(113)
        x2       = c(114)
        gam1     = c(115)
        rc2v(1)  = d1
        rc2v(2)  = d2
        rc2v(3)  = d3
        a(1,1)   = sqrt(1.000e+00_wp/3.00e+00_wp)
        a(1,2)   = a(1,1)
        a(1,3)   = a(1,1)
        a(2,1)   = 0.000e+00_wp
        a(2,2)   = sqrt(1.000e+00_wp/2.000e+00_wp)
        a(2,3)   = -a(2,2)
        a(3,1)   = sqrt(2.000e+00_wp/3.000e+00_wp)
        a(3,2)   = -sqrt(1.000e+00_wp/6.000e+00_wp)
        a(3,3)   = a(3,2)
        numc2v   = 86
        pol1c2v  = 0.000e+00_wp
        pol2c2v  = 0.000e+00_wp
        pol3c2v  = 0.000e+00_wp
        ehfc2v1  = 0.000e+00_wp
        do i=1, 3
            qc2v(i) = 0.00e+00_wp
            do j=1, 3
                qc2v(i) = qc2v(i)+a(i,j)*disp(rc2v(j), rdispc2v)
            enddo
        enddo
        tau1c2v = qc2v(1)
        tau2c2v = qc2v(2)**2+qc2v(3)**2
        tau3c2v = qc2v(3)**3-3.00e+00_wp*qc2v(3)*qc2v(2)**2
        do l=0, order1c2v
            do i=0, l
                if( i == 0 )then
                    g1p1c2v = 1.0000e+00_wp
                else
                    g1p1c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p1c2v = 1.0000e+00_wp
                    else
                        g2p1c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p1c2v = 1.0000e+00_wp
                        else
                            g3p1c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol1c2v = pol1c2v+c(numc2v)*g1p1c2v*g2p1c2v*g3p1c2v
                    endif
                enddo
            enddo
        enddo
        numc2v = 97
        do l=0, order2c2v
            do i=0, l
                if( i == 0 )then
                    g1p2c2v = 1.0000e+00_wp
                else
                    g1p2c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p2c2v = 1.0000e+00_wp
                    else
                        g2p2c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p2c2v = 1.0000e+00_wp
                        else
                            g3p2c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol2c2v = pol2c2v+c(numc2v)*g1p2c2v*g2p2c2v*g3p2c2v
                    endif
                enddo
            enddo
        enddo
        numc2v = 104
        do l=0, order3c2v
            do i=0, l
                if( i == 0 )then
                    g1p3c2v = 1.0000e+00_wp
                else
                    g1p3c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p3c2v = 1.0000e+00_wp
                    else
                        g2p3c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p3c2v = 1.0000e+00_wp
                        else
                            g3p3c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol3c2v = pol3c2v+c(numc2v)*g1p3c2v*g2p3c2v*g3p3c2v
                    endif
                enddo
            enddo
        enddo
        q1abs = a(1,1)*(d1+d2+d3)
        q2abs = a(2,2)*d2+a(2,3)*d3
        q3abs = a(3,1)*d1+a(3,2)*d2+a(3,3)*d3
        zero  = 0.00000000000000e+00_wp
        phase = 0
        theta = (/(PI/2.00e+00_wp), (7.00e+00_wp*PI/6.00e+00_wp), (11.00e+00_wp*PI/6.00e+00_wp)/)
        rho0  = abs(q31(q1abs))
        if( q31(q1abs) >= zero )then
            phase = 0
        elseif( q31(q1abs) < zero )then
            phase = 1
        endif
        q3seam(1) = rho0*sin(theta(1)+real(phase, kind=wp)*PI)
        q2seam(1) = rho0*cos(theta(1)+real(phase, kind=wp)*PI)
        q3seam(2) = rho0*sin(theta(2)+real(phase, kind=wp)*PI)
        q2seam(2) = rho0*cos(theta(2)+real(phase, kind=wp)*PI)
        q3seam(3) = rho0*sin(theta(3)+real(phase, kind=wp)*PI)
        q2seam(3) = rho0*cos(theta(3)+real(phase, kind=wp)*PI)
        delta(1)  = sqrt((q2abs-q2seam(1))**2+ (q3abs-q3seam(1))**2)
        delta(2)  = sqrt((q2abs-q2seam(2))**2+ (q3abs-q3seam(2))**2)
        delta(3)  = sqrt((q2abs-q2seam(3))**2+ (q3abs-q3seam(3))**2)
        s1        = a(1,1)*(delta(1)+delta(2)+delta(3))
        s2        = a(2,2)*delta(2)+a(2,3)*delta(3)
        s3        = a(3,1)*delta(1)+a(3,2)*delta(2)+a(3,3)*delta(3)
        deltas    = sqrt(s2**2+s3**2)
        lin       = sqrt(tau2c2v)*rangjt(d1, d2, d3)
        ehfc2v1   = (pol1c2v-deltas*pol2c2v- lin*pol3c2v)* rangc2v(d1, d2, d3, x1, x2, gam1)
    end subroutine thrbodyc2v1

    !> @brief Evaluate the second C2v three-body contribution.
    subroutine thrbodyc2v2( d1, d2, d3, c, ehfc2v2 )
        implicit none
        integer, parameter    :: order1c2v = 4
        integer, parameter    :: order2c2v = 3
        integer, parameter    :: order3c2v = 3
        real(wp), intent(in)  :: d1, d2, d3, c(144)
        real(wp), intent(out) :: ehfc2v2
        integer               :: i, j, k, l, numc2v
        real(wp)              :: rc2v(3)
        real(wp)              :: qc2v(3)
        real(wp)              :: a(3,3)
        real(wp)              :: tau1c2v, tau2c2v, tau3c2v
        real(wp)              :: g1p1c2v, g2p1c2v, g3p1c2v
        real(wp)              :: g1p2c2v, g2p2c2v, g3p2c2v
        real(wp)              :: g1p3c2v, g2p3c2v, g3p3c2v
        real(wp)              :: pol1c2v, pol2c2v, pol3c2v
        real(wp)              :: rdispc2v, x1, x2
        real(wp)              :: gam1
        real(wp)              :: s1, s2, s3
        real(wp)              :: deltas, rho0, q1abs, q2abs, q3abs
        real(wp)              :: delta(3), theta(3)
        real(wp)              :: q3seam(3), q2seam(3)
        real(wp)              :: zero
        integer               :: phase
        real(wp)              :: lin
        rdispc2v = c(141)
        x1       = c(142)
        x2       = c(143)
        gam1     = c(144)
        rc2v(1)  = d1
        rc2v(2)  = d2
        rc2v(3)  = d3
        a(1,1)   = sqrt(1.000e+00_wp/3.00e+00_wp)
        a(1,2)   = a(1,1)
        a(1,3)   = a(1,1)
        a(2,1)   = 0.000e+00_wp
        a(2,2)   = sqrt(1.000e+00_wp/2.000e+00_wp)
        a(2,3)   = -a(2,2)
        a(3,1)   = sqrt(2.000e+00_wp/3.000e+00_wp)
        a(3,2)   = -sqrt(1.000e+00_wp/6.000e+00_wp)
        a(3,3)   = a(3,2)
        numc2v   = 115
        pol1c2v  = 0.000e+00_wp
        pol2c2v  = 0.000e+00_wp
        pol3c2v  = 0.000e+00_wp
        ehfc2v2  = 0.000e+00_wp
        do i=1, 3
            qc2v(i) = 0.00e+00_wp
            do j=1, 3
                qc2v(i) = qc2v(i)+a(i,j)*disp(rc2v(j), rdispc2v)
            enddo
        enddo
        tau1c2v = qc2v(1)
        tau2c2v = qc2v(2)**2+qc2v(3)**2
        tau3c2v = qc2v(3)**3-3.00e+00_wp*qc2v(3)*qc2v(2)**2
        do l=0, order1c2v
            do i=0, l
                if( i == 0 )then
                    g1p1c2v = 1.0000e+00_wp
                else
                    g1p1c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p1c2v = 1.0000e+00_wp
                    else
                        g2p1c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p1c2v = 1.0000e+00_wp
                        else
                            g3p1c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol1c2v = pol1c2v+c(numc2v)*g1p1c2v*g2p1c2v*g3p1c2v
                    endif
                enddo
            enddo
        enddo
        numc2v = 126
        do l=0, order2c2v
            do i=0, l
                if( i == 0 )then
                    g1p2c2v = 1.0000e+00_wp
                else
                    g1p2c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p2c2v = 1.0000e+00_wp
                    else
                        g2p2c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p2c2v = 1.0000e+00_wp
                        else
                            g3p2c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol2c2v = pol2c2v+c(numc2v)*g1p2c2v*g2p2c2v*g3p2c2v
                    endif
                enddo
            enddo
        enddo
        numc2v = 133
        do l=0, order3c2v
            do i=0, l
                if( i == 0 )then
                    g1p3c2v = 1.0000e+00_wp
                else
                    g1p3c2v = tau1c2v**i
                endif
                do j=0, (l-i), 2
                    if( j == 0 )then
                        g2p3c2v = 1.0000e+00_wp
                    else
                        g2p3c2v = tau2c2v**(j/2)
                    endif
                    k = l-i-j
                    if( mod(k, 3) == 0 )then
                        if( k == 0 )then
                            g3p3c2v = 1.0000e+00_wp
                        else
                            g3p3c2v = tau3c2v**(k/3)
                        endif
                        numc2v  = numc2v+1
                        pol3c2v = pol3c2v+c(numc2v)*g1p3c2v*g2p3c2v*g3p3c2v
                    endif
                enddo
            enddo
        enddo
        q1abs = a(1,1)*(d1+d2+d3)
        q2abs = a(2,2)*d2+a(2,3)*d3
        q3abs = a(3,1)*d1+a(3,2)*d2+a(3,3)*d3
        zero  = 0.0_wp
        phase = 0
        theta = (/(PI/2.00e+00_wp), (7.00e+00_wp*PI/6.00e+00_wp), (11.00e+00_wp*PI/6.00e+00_wp)/)
        rho0  = abs(q31(q1abs))
        if( q31(q1abs) >= zero )then
            phase = 0
        elseif( q31(q1abs) < zero )then
            phase = 1
        endif
        q3seam(1) = rho0*sin(theta(1)+real(phase, kind=wp)*PI)
        q2seam(1) = rho0*cos(theta(1)+real(phase, kind=wp)*PI)
        q3seam(2) = rho0*sin(theta(2)+real(phase, kind=wp)*PI)
        q2seam(2) = rho0*cos(theta(2)+real(phase, kind=wp)*PI)
        q3seam(3) = rho0*sin(theta(3)+real(phase, kind=wp)*PI)
        q2seam(3) = rho0*cos(theta(3)+real(phase, kind=wp)*PI)
        delta(1)  = sqrt((q2abs-q2seam(1))**2+ (q3abs-q3seam(1))**2)
        delta(2)  = sqrt((q2abs-q2seam(2))**2+ (q3abs-q3seam(2))**2)
        delta(3)  = sqrt((q2abs-q2seam(3))**2+ (q3abs-q3seam(3))**2)
        s1        = a(1,1)*(delta(1)+delta(2)+delta(3))
        s2        = a(2,2)*delta(2)+a(2,3)*delta(3)
        s3        = a(3,1)*delta(1)+a(3,2)*delta(2)+a(3,3)*delta(3)
        deltas    = sqrt(s2**2+s3**2)
        lin       = sqrt(tau2c2v)*rangjt(d1, d2, d3)
        ehfc2v2   = (pol1c2v-deltas*pol2c2v- lin*pol3c2v)* rangc2v(d1, d2, d3, x1, x2, gam1)
    end subroutine thrbodyc2v2

    !> @brief Evaluate the scaled two-body dynamical contribution.
    subroutine scaleddynpot23( r1, r2, r3, scaledpot23 )
        implicit none
        real(wp), intent(in)  :: r1, r2, r3
        real(wp), intent(out) :: scaledpot23
        real(wp)              :: twobodydyn, twobodyhf, vdc3
        real(wp)              :: dee_diatomic
        real(wp)              :: ehf(3), dyn(3), v2(3), twobody(3)
        dee_diatomic = 0.000000000e+00_wp
        call pot2body(r1, ehf(1), dyn(1), v2(1))
        call pot2body(r2, ehf(2), dyn(2), v2(2))
        call pot2body(r3, ehf(3), dyn(3), v2(3))
        twobody(1) = dyn(1)*(1-swit(r2, r3, r1))*(1-swit(r3, r1, r2))
        twobody(2) = dyn(2)*(1-swit(r1, r2, r3))*(1-swit(r3, r1, r2))
        twobody(3) = dyn(3)*(1-swit(r1, r2, r3))*(1-swit(r2, r3, r1))
        twobodydyn = sum(twobody)
        twobodyhf  = sum(ehf)
        call pot3dc(r1, r2, r3, vdc3)
        scaledpot23 = twobodyhf+twobodydyn+3*dee_diatomic+vdc3
    end subroutine scaleddynpot23

    !> @brief Evaluate the three-body dispersion correction.
    subroutine pot3dc( r1, r2, r3, vdc3 )
        implicit none
        real(wp), parameter   :: r0_atom_diatom = 10.983323302739e+00_wp   !! LEE ROY RADIUS (R0) OF C-Mg
        real(wp), parameter   :: r0             = 7.89107343775231e+00_wp
        real(wp), intent(in)  :: r1, r2, r3
        real(wp), intent(out) :: vdc3
        real(wp)              :: dc3
        real(wp)              :: re(3), rjac(3), cosgamma(3), rb(3), rc(3)
        real(wp)              :: dm(10,3), rm(10,3)
        real(wp)              :: a(3,10,3), b(3,10,3)
        real(wp)              :: plegend(3,3)
        real(wp)              :: c_disp_diatom(10)
        real(wp)              :: c_re(10,3,3)
        real(wp)              :: c_re_gamma(10,3)
        integer               :: lmax
        integer               :: n, l, channel, poli
        real(wp)              :: r
        real(wp)              :: poli_a(10,3), poli_b(10,3)
        real(wp)              :: jabobi_radius_exp, damp_part, swit_part
        call triang2jacobi(r1, r2, r3, re, rjac, cosgamma, rb, rc)
        rm(6,1)   = 4.5000e+00_wp;       dm(6,1) = 27.5279e+00_wp;
        a(1,6,1)  = 0.99499999e+00_wp;  a(2,6,1) = 0.25778783e+00_wp;
        a(3,6,1)  = 0.00139584e+00_wp;  b(1,6,1) = a(1,6,1);
        b(2,6,1)  = 0.27435311e+00_wp;  b(3,6,1) = 0.02546246e+00_wp;
        rm(6,2)   = 4.5000e+00_wp;       dm(6,2) = 28.5233e+00_wp;
        a(1,6,2)  = 0.76362610e+00_wp;  a(2,6,2) = 0.21435356e+00_wp;
        a(3,6,2)  = -0.00008571e+00_wp; b(1,6,2) = a(1,6,2);
        b(2,6,2)  = 0.24930236e+00_wp;  b(3,6,2) = 0.00676850e+00_wp;
        rm(8,1)   = 4.4711e+00_wp;       dm(8,1) = 1037.6370e+00_wp
        a(1,8,1)  = 0.93135973e+00_wp;  a(2,8,1) = 0.23731725e+00_wp;
        a(3,8,1)  = -0.00013049e+00_wp; b(1,8,1) = a(1,8,1);
        b(2,8,1)  = 0.24399061e+00_wp;  b(3,8,1)= 0.02486857958137989044189453125_wp;
        rm(8,2)   = 4.4823e+00_wp;       dm(8,2) = 2941.9456e+00_wp;
        a(1,8,2)  = 0.79819039e+00_wp;  a(2,8,2) = 0.22589941e+00_wp;
        a(3,8,2)  = -0.00082011e+00_wp; b(1,8,2) = a(1,8,2);
        b(2,8,2)  = 0.29644898e+00_wp;  b(3,8,2) = 0.02109793e+00_wp;
        rm(8,3)   = 4.4873e+00_wp;       dm(8,3) = 452.6876e+00_wp;
        a(1,8,3)  = 1.23539671e+00_wp;  a(2,8,3) = 0.57644149e+00_wp;
        a(3,8,3)  = 0.07460865e+00_wp;  b(1,8,3) = a(1,8,3);
        b(2,8,3)  = 0.58644002e+00_wp;  b(3,8,3) = 0.07326621e+00_wp;
        rm(10,1)  = 4.4525e+00_wp;      dm(10,1) = 46263.4796e+00_wp;
        a(1,10,1) = 0.89618614e+00_wp; a(2,10,1) = 0.22325495e+00_wp;
        a(3,10,1) = -0.00182731e+00_wp; b(1,10,1) = a(1,10,1);
        b(2,10,1) = 0.23140031e+00_wp;  b(3,10,1) = 0.02681374e+00_wp;
        do channel=1, 3  !! LOOP FOR EACH CHANNEL
            plegend(1,channel) = 1.0e+00_wp
            plegend(2,channel) = 0.5e+00_wp*(3.0e+00_wp*cosgamma(channel)**2 &
                !23456
                & - 1.0e+00_wp)
            plegend(3,channel) = (35.0e+00_wp*cosgamma(channel)**4 &
                !23456
                & - 30.0e+00_wp*cosgamma(channel)**2 + 3.0e+00_wp)/8.0e+00_wp
        enddo
        c_disp_diatom(6)  = 40.9e+00_wp
        c_disp_diatom(8)  = c_disp_diatom(6)*r0**(1.53999996185302734375_wp)
        c_disp_diatom(10) = c_disp_diatom(6)*1.31e+00_wp*r0**(3.0799999237060546875_wp)
        do channel=1, 3
            do n=6, 10, 2
                if( n == 6 )then
                    lmax = 2
                elseif( n == 8 )then
                    lmax = 3
                elseif( n == 10 )then
                    lmax = 1
                endif
                do l=1, lmax
                    r           = re(channel) - rm(n,l)
                    poli_a(n,l) = 0.0e+00_wp
                    poli_b(n,l) = 0.0e+00_wp
                    do poli = 1, 3
                        poli_a(n,l) = poli_a(n,l) + a(poli,n,l)*r**(poli)
                        poli_b(n,l) = poli_b(n,l) - b(poli,n,l)*r**(poli)
                    enddo
                    if( l == 1 )then
                        c_re(n,l,channel) = c_disp_diatom(n) + c_disp_diatom(n) &
                            !23456
                            & + dm(n,l)*(1.0e+00_wp + poli_a(n,l))*exp(poli_b(n,l))
                    else
                        c_re(n,l,channel) = &
                            !23456
                            & dm(n,l)*(1.0e+00_wp + poli_a(n,l))*exp(poli_b(n,l))
                    endif
                enddo
            enddo
        enddo
        do channel=1, 3
            do n=6, 10, 2
                if( n == 6 )then
                    lmax = 2
                elseif( n == 8 )then
                    lmax = 3
                elseif( n == 10 )then
                    lmax = 1
                endif
                c_re_gamma(n,channel) = 0.0e+00_wp
                do l=1, lmax
                    c_re_gamma(n,channel) = c_re_gamma(n,channel) &
                        !23456
                        & + c_re(n,l,channel)*plegend(l,channel)
                enddo
            enddo
        enddo
        dc3               = 0.0e+00_wp
        jabobi_radius_exp = 0.0e+00_wp
        damp_part         = 0.0e+00_wp
        swit_part         = 0.0e+00_wp
        do channel = 1, 3
            do n=6, 10, 2
                jabobi_radius_exp = rjac(channel)**(-n)
                damp_part         = damp(rjac(channel), r0_atom_diatom, n)
                swit_part         = swit(re(channel), rb(channel), rc(channel))
                dc3 = dc3 + &
                    !23456
                    & swit_part*c_re_gamma(n,channel)*damp_part*jabobi_radius_exp
            enddo
        enddo
        vdc3 = - dc3
    end subroutine pot3dc

    !> @brief Transform three bond lengths to Jacobi coordinates.
    subroutine triang2jacobi( r1, r2, r3, re, rjac, cosgamma, rb, rc )
        implicit none
        real(wp), parameter   :: zero = 1.0e-12_wp
        real(wp), intent(in)  :: r1, r2, r3
        real(wp), intent(out) :: re(3), rjac(3), cosgamma(3), rb(3), rc(3)
        real(wp)              :: squaredrjac(3)
        integer               :: i
        do i=1, 3                !! CYCLIC PERMUTATIONS OF 1,2,3
            if( i == 1 )then!! CHANNEL 1
                re(i) = r1
                rb(i) = r2
                rc(i) = r3
            elseif( i == 2 )then!! CHANNEL 2
                re(i) = r2
                rb(i) = r3
                rc(i) = r1
            elseif( i == 3 )then!! CHANNEL 3
                re(i) = r3
                rb(i) = r1
                rc(i) = r2
            endif
            rjac(i)        = zero
            squaredrjac(i) = 0.5e+00_wp*(rb(i)**2+rc(i)**2-0.5e+00_wp*re(i)**2)
            if( squaredrjac(i) > 0 )then
                rjac(i) = sqrt(squaredrjac(i))
            endif
            cosgamma(i) = (0.5e+00_wp*(rc(i)**2-rb(i)**2))/(rjac(i)*re(i))
            if( cosgamma(i) > 1.0e+00_wp )then
                cosgamma(i) = 1.0e+00_wp
            elseif( cosgamma(i) < -1.0e+00_wp )then
                cosgamma(i) = -1.0e+00_wp
            endif
        enddo
    end subroutine triang2jacobi

    !> @brief Evaluate the C2 two-body potential.
    subroutine pot2body( r, vehf, vdc, vcc )
        implicit none
        integer, parameter    :: id(4) = [5, 6, 8, 10]
        real(wp), intent(in)  :: r
        real(wp), intent(out) :: vehf, vdc, vcc
        real(wp)              :: a(4), b(4), qui(4), cn(4), dc(4)
        real(wp)              :: coef(10), poli(10)
        integer               :: i
        real(wp)              :: re, x, r0, rho, rho_linha
        real(wp)              :: d, gamma, g0, g1, g2, dee
        re       = 2.47932e+00_wp
        x        = r-re
        d        = 0.467489e+00_wp
        g0       = 0.286063e+00_wp
        g1       = 15.5532e+00_wp
        g2       = 0.0736335e+00_wp
        dee      = 0.000000000e+00_wp
        gamma    = g0*(1.0e+00_wp+g1*tanh(g2*x))
        coef(1)  = 0.850571e+00_wp
        coef(2)  = -1.07115e+00_wp
        coef(3)  = 0.969122e+00_wp
        coef(4)  = -0.612554e+00_wp
        coef(5)  = 0.310833e+00_wp
        coef(6)  = -0.0944244e+00_wp
        coef(7)  = -0.00736976e+00_wp
        coef(8)  = 0.0137852e+00_wp
        coef(9)  = -0.00333289e+00_wp
        coef(10) = 0.000257898e+00_wp
        do i=1, 10
            poli(i) = coef(i)*x**i
        enddo
        vehf      = -(d/r)*(1.0e+00_wp+sum(poli))*exp(-gamma*x)
        r0        = 7.89107343775231e+00_wp
        rho       = 5.5e+00_wp+1.25e+00_wp*r0
        rho_linha = r/rho
        cn(1)     = 14.5404e+00_wp
        cn(2)     = 40.9e+00_wp
        cn(3)     = cn(2)*r0**(1.53999996185302734375_wp)
        cn(4)     = cn(2)*1.31e+00_wp*r0**(3.0799999237060546875_wp)
        do i=1, 4
            a(i) = an(id(i))
        enddo
        do i=1, 4
            b(i) = bn(id(i))
        enddo
        do i=1, 4
            qui(i) = (1.0e+00_wp-exp(-a(i)*rho_linha-b(i)*rho_linha**2))**(id(i))
        enddo
        do i=1, 4
            dc(i) = -cn(i)*qui(i)/r**(id(i))
        enddo
        vdc = sum(dc)
        vcc = vehf+vdc+dee
    end subroutine pot2body

    !> @brief Evaluate the DMBE symmetry coordinate Q3.
    real(wp) function q31( q1 )
        implicit none
        real(wp), intent(in) :: q1
        real(wp)             :: a, b, c, d, e, f, g, h
        a   = 0.00454872897741226e+00_wp
        b   = 0.02509103210095290e+00_wp
        c   = 1.05938652067574000e+00_wp
        d   = 4.78291330706927000e+00_wp
        e   = -0.9261734635796440e+00_wp
        f   = -0.2164776500990330e+00_wp
        g   = 0.17221936619583700e+00_wp
        h   = 0.68281911615943100e+00_wp
        q31 = a-b*tanh(c*(q1-d)+e*(q1-d)**2+ f*(q1-d)**3+g*(q1-d)**4+h*(q1-d)**5)
    end function q31

    !> @brief Evaluate the Jahn--Teller angular factor.
    real(wp) function rangjt( r1, r2, r3 )
        implicit none
        real(wp), parameter  :: x0   = 2.885169410e+00_wp
        real(wp), parameter  :: gam1 = 10000.00e+00_wp
        real(wp), intent(in) :: r1, r2, r3
        rangjt = (1.00e+00_wp-exp(-gam1*((r1-x0)**2+(r2-x0)**2+(r3-x0)**2)))
    end function rangjt

    !> @brief Evaluate the damped dispersion radial factor.
    real(wp) function disp( r, rdisp )
        implicit none
        real(wp), intent(in) :: r, rdisp
        disp = (r-rdisp)
    end function disp

    !> @brief Evaluate the D3h angular switching factor.
    real(wp) function rang( r1, r2, r3, x0, gam1 )
        implicit none
        real(wp), intent(in) :: r1, r2, r3, x0, gam1
        rang = (1.00e+00_wp-tanh(gam1*(r1-x0)))* (1.00e+00_wp-tanh(gam1*(r2-x0)))* (1.00e+00_wp-tanh(gam1*(r3-x0)))
    end function rang

    !> @brief Evaluate the C2v angular switching factor.
    real(wp) function rangc2v( r1, r2, r3, x1, x2, gam1 )
        implicit none
        real(wp), intent(in) :: r1, r2, r3, x1, x2, gam1
        real(wp)             :: rang(3)
        rang(1) = (1.00e+00_wp-tanh(gam1*(r1-x1)))* (1.00e+00_wp-tanh(gam1*(r2-x2)))* (1.00e+00_wp-tanh(gam1*(r3-x2)))
        rang(2) = (1.00e+00_wp-tanh(gam1*(r3-x1)))* (1.00e+00_wp-tanh(gam1*(r1-x2)))* (1.00e+00_wp-tanh(gam1*(r2-x2)))
        rang(3) = (1.00e+00_wp-tanh(gam1*(r2-x1)))* (1.00e+00_wp-tanh(gam1*(r3-x2)))* (1.00e+00_wp-tanh(gam1*(r1-x2)))
        rangc2v = rang(1)+rang(2)+rang(3)
    end function rangc2v

    !> @brief Evaluate the long-range damping function.
    real(wp) function damp( rjac, r0, n )
        implicit none
        real(wp), intent(in) :: rjac, r0
        integer, intent(in)  :: n
        real(wp)             :: rho, rho_linha
        real(wp)             :: a(10), b(10)
        rho       = 5.5e+00_wp + 1.25e+00_wp*r0
        rho_linha = rjac/rho
        a(n)      = an(n)
        b(n)      = bn(n)
        damp      = (1.0e+00_wp-exp(-a(n)*rho_linha-b(n)*rho_linha**2))**n
    end function damp

    !> @brief Evaluate the first damping polynomial coefficient.
    real(wp) function an( n )
        implicit none
        real(wp), parameter :: alfa0 = 16.36606000e+00_wp
        real(wp), parameter :: alfa1 = 0.70172000e+00_wp
        integer, intent(in) :: n
        an = alfa0/real(n, kind=wp)**alfa1
    end function an

    !> @brief Evaluate the second damping polynomial coefficient.
    real(wp) function bn( n )
        implicit none
        real(wp), parameter :: beta0 = 17.19338e+00_wp
        real(wp), parameter :: beta1 = 0.09574e+00_wp
        integer, intent(in) :: n
        bn = beta0*exp(-beta1*real(n, kind=wp))
    end function bn

    !> @brief Evaluate the three-distance switching function.
    real(wp) function swit( ra, rb, rc )
        implicit none
        real(wp), parameter  :: eta = 6.0e+00_wp, csi=1.0e+00_wp
        real(wp), intent(in) :: ra, rb, rc
        swit = 0.5e+00_wp*(1.0e+00_wp-tanh(csi*(eta*ra-rb-rc)))
    end function swit
    !C####################################################################################
end module chempeslib_c3_rocha_dmbe_support
