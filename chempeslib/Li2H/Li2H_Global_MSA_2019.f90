! System:                        Li2H
! Functional form:               permutationally invariant monomial symmetrization polynomial
! Common name:                   Li2H global MSA ground-state surface
! Reference:                     M. A. Furudate, D. Hagebaum-Reignier and G.-H. Jeung, Molecules 24, 26 (2019).
! Number of derivatives:         1 (analytic Cartesian gradient)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; 252 published global-fit coefficients embedded below
! Notes:                         Neutral Li + LiH and H + Li2 channels; absolute electronic energy.
! DOI:                           10.3390/molecules24010026

!> @brief Evaluate the symmetry-adapted global ground-state MRCI fit for neutral Li2H.
module chempeslib_li2h_global_msa_2019_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: morse_length_bohr   = 3.0_wp
    real(wp), parameter :: coefficients(0:251) = [ &
        & -15.4484122145016_wp, 3.395684313249572e-002_wp, 8.832870452802144e-002_wp, &
        & 0.590172525415948_wp, -1.13837533255446_wp, -6.25323593116839_wp, &
        & -0.392223143716666_wp, -5.50484492350025_wp, -5.39768284147153_wp, &
        & 9.79516113223828_wp, 6.69567510309362_wp, 48.5370036715962_wp, &
        & -27.6511635625086_wp, -131.850779283745_wp, 10.1710184213608_wp, &
        & -13.8361924446697_wp, 101.883539627329_wp, 80.8843362464700_wp, &
        & -77.1296427986651_wp, -16.6975864146128_wp, -185.119623550430_wp, &
        & 173.054072576116_wp, 1581.03276140107_wp, -1097.44480777992_wp, &
        & -295.006929077934_wp, 825.319055233506_wp, 80.6675160462246_wp, &
        & -230.728442042619_wp, 61.0998171553060_wp, -91.7325132037715_wp, &
        & -17.0023583917151_wp, -294.957907986132_wp, 490.319283465749_wp, &
        & -376.183291589122_wp, -3359.99293729084_wp, 744.110339052496_wp, &
        & -1819.23053271488_wp, 4554.69161798893_wp, 559.782514774968_wp, &
        & -3124.98111084492_wp, -275.205092941018_wp, -451.726659319851_wp, &
        & 388.919611758069_wp, 1532.33149020534_wp, -1200.77415073727_wp, &
        & -1173.94125572458_wp, 862.124579633429_wp, 1423.71660071353_wp, &
        & -744.047267564728_wp, 199.512993348341_wp, 1695.89522841604_wp, &
        & 309.885407523395_wp, 5063.30420440481_wp, -5370.95197656171_wp, &
        & -1412.30002516377_wp, -402.927587191070_wp, -2231.07133496529_wp, &
        & -582.850723019549_wp, 3170.57228710077_wp, 714.218382969407_wp, &
        & 1383.07013014883_wp, 1081.04075163557_wp, -506.543623684343_wp, &
        & 428.327486529594_wp, 1330.04890765788_wp, 752.925066710647_wp, &
        & -1243.29438155967_wp, -1190.77880045822_wp, 312.729272679038_wp, &
        & 187.366630139915_wp, 1969.43453957450_wp, -393.962462939203_wp, &
        & 3608.51698643666_wp, -1612.64932059619_wp, -37.4653778389224_wp, &
        & -1163.27953757114_wp, -502.320247726861_wp, 2784.38100461357_wp, &
        & -280.378177343584_wp, -1319.84986659799_wp, 885.859216373764_wp, &
        & 814.744302922082_wp, -608.429369819134_wp, -785.869154221270_wp, &
        & -1149.05067633212_wp, 1335.74129446107_wp, 3784.79064886251_wp, &
        & -24.1183339025374_wp, -5649.87359476797_wp, 1184.20009595314_wp, &
        & 2953.23223779741_wp, -870.506295709586_wp, -1714.80555726327_wp, &
        & 418.476859658683_wp, 196.131957194780_wp, -297.247095196909_wp, &
        & -1252.00323886112_wp, 2177.51909218744_wp, -796.609954471633_wp, &
        & -627.358408198387_wp, -2726.66359515753_wp, 1703.95148677157_wp, &
        & 300.821291431863_wp, -291.779596934645_wp, 737.993827900456_wp, &
        & 3511.95641065177_wp, 3800.42554041026_wp, -580.108052096641_wp, &
        & -1930.74713703669_wp, 214.676434867189_wp, -2084.15572078155_wp, &
        & -577.118910314961_wp, -805.306601869246_wp, -1265.72963893053_wp, &
        & -257.835583136228_wp, -351.368060843484_wp, 2131.23597086558_wp, &
        & 77.1425782365995_wp, -2372.14562465780_wp, -703.421084695987_wp, &
        & 832.866080417455_wp, 1231.98110287573_wp, 640.660002498887_wp, &
        & -105.294008309198_wp, -226.298466286552_wp, -1287.64455551344_wp, &
        & -666.471653507915_wp, 1628.73237637696_wp, -640.255031773073_wp, &
        & 608.978918912652_wp, -2219.47293132599_wp, 722.061228558646_wp, &
        & -1188.85985638567_wp, -3827.10544017632_wp, 200.443006225960_wp, &
        & 2462.14249983569_wp, 1106.22208143795_wp, 465.517279740964_wp, &
        & 1357.38743201899_wp, 2213.84848654899_wp, 1471.68153412385_wp, &
        & -2330.15649344034_wp, -2260.44505038153_wp, 151.067709869547_wp, &
        & -1514.80771959906_wp, 567.845976194647_wp, 593.200911668207_wp, &
        & 1255.47058448339_wp, 604.167209565911_wp, -839.943232562089_wp, &
        & 1059.15253899597_wp, -1608.81641500924_wp, -564.468811292357_wp, &
        & -21.0566266926216_wp, 1585.27586812454_wp, -1314.04075338408_wp, &
        & -1730.52913652114_wp, 1831.77078138585_wp, 2100.61183534791_wp, &
        & -353.844063042908_wp, -612.294625202277_wp, -706.310936688034_wp, &
        & 695.068887207898_wp, 1212.76234190445_wp, -1051.08252138879_wp, &
        & 1610.23916034892_wp, -280.267407749626_wp, -334.354051995784_wp, &
        & -124.304404807433_wp, -2270.47752779377_wp, -608.606186750426_wp, &
        & 331.897332068496_wp, -532.897860669688_wp, -1016.94289377675_wp, &
        & 1674.99439240311_wp, 1257.41364610154_wp, 499.744257921566_wp, &
        & 38.7661439070052_wp, -503.478656617643_wp, -598.252495295021_wp, &
        & -22.7727966375962_wp, -574.573871106859_wp, -3321.99326612226_wp, &
        & -956.244593931224_wp, 1642.58558009551_wp, 799.005835159663_wp, &
        & 822.596968663836_wp, 827.691392215116_wp, 1802.07332891260_wp, &
        & 1310.44630132159_wp, 998.299760636116_wp, -1045.22166078805_wp, &
        & 545.843081770309_wp, -1502.21012923264_wp, -1619.55948180904_wp, &
        & 960.488290365155_wp, 4060.90920794977_wp, -608.844811138952_wp, &
        & -2960.29589330938_wp, 140.672217475316_wp, 1064.92119148800_wp, &
        & -135.024416751885_wp, -251.820958870314_wp, 367.747581752730_wp, &
        & 1636.23871872942_wp, 524.659344079598_wp, -2654.40566481808_wp, &
        & 737.354978371439_wp, 858.015146703278_wp, -2344.39589670469_wp, &
        & 570.306951661387_wp, 1259.65304532716_wp, 789.427899829559_wp, &
        & -999.068866780646_wp, 94.9350486075020_wp, 811.249541351996_wp, &
        & 2326.90568286335_wp, 1839.60151360534_wp, -793.615449277206_wp, &
        & -496.851889777453_wp, 302.427786866662_wp, 1683.79332640123_wp, &
        & 1663.23906543674_wp, -1134.74139291272_wp, -1120.92315434917_wp, &
        & -1505.84027871820_wp, -2357.36954227674_wp, -821.488245294293_wp, &
        & -1041.70681735313_wp, -2838.20353065807_wp, 1103.96171866329_wp, &
        & 3569.13477045560_wp, 2722.72927204742_wp, -698.959157790652_wp, &
        & -866.931085549683_wp, -1113.44878624485_wp, -1567.75880235445_wp, &
        & 1017.59374350317_wp, 1422.54142484330_wp, 278.728792325205_wp, &
        & -130.482493990273_wp, -1443.83851883828_wp, 31.8750942214993_wp, &
        & -1663.95687557455_wp, 2643.45539937332_wp, 5302.07677692601_wp, &
        & 359.590149048676_wp, -3196.89878722066_wp, -2659.22724772268_wp, &
        & -1533.96565703079_wp, 309.275874506360_wp, 950.113228465987_wp]
    ! For each remaining basis term, the release multiplies two earlier terms and subtracts a third.
    ! The index -1 denotes zero. The order fixes the correspondence to the fitted coefficients.
    integer, parameter :: left_term(7:251) = [ &
        & 1, 1, 1, 4, 1, 2, 1, 1, 1, 1, 4, 1, 4, 1, 2, 1, 1, 1, 1, 1, &
        & 1, 1, 4, 1, 4, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 4, 1, &
        & 4, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 4, 1, &
        & 4, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, &
        & 1, 4, 1, 4, 1, 4, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
        & 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 4, 1, 4, 1, 4, 1, 2, 1, 1, &
        & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
        & 1, 1, 1, 4, 1, 4, 1, 4, 1, 4, 1, 4, 1, 2, 1, 1, 1, 1, 1, 1, &
        & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
        & 1, 1, 1, 1, 1, 4, 1, 4, 1, 4, 1, 4, 1, 4, 1, 2, 1, 1, 1, 1, &
        & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
        & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 4, 1, 4, 1, 4, 1, &
        & 4, 1, 4, 1, 2]
    integer, parameter :: right_term(7:251) = [ &
        & 4, 3, 6, 2, 5, 6, 7, 10, 8, 9, 4, 12, 6, 11, 12, 13, 14, 17, 19, 15, &
        & 16, 18, 10, 21, 12, 20, 21, 22, 23, 24, 25, 29, 31, 26, 27, 28, 17, 30, 19, 33, &
        & 21, 32, 33, 34, 35, 36, 37, 38, 43, 39, 45, 47, 40, 41, 42, 44, 29, 46, 31, 49, &
        & 33, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 63, 58, 65, 67, 59, 60, 61, 62, 43, &
        & 64, 45, 66, 47, 69, 49, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78, 86, 79, 80, &
        & 88, 81, 90, 92, 82, 83, 84, 85, 87, 63, 89, 65, 91, 67, 94, 69, 93, 94, 95, 96, &
        & 97, 98, 99, 100, 101, 102, 103, 104, 105, 106, 107, 116, 108, 109, 118, 110, 120, 122, 111, 112, &
        & 113, 114, 115, 86, 117, 88, 119, 90, 121, 92, 124, 94, 123, 124, 125, 126, 127, 128, 129, 130, &
        & 131, 132, 133, 134, 135, 136, 137, 138, 150, 139, 140, 141, 152, 142, 143, 154, 144, 156, 158, 145, &
        & 146, 147, 148, 149, 151, 116, 153, 118, 155, 120, 157, 122, 160, 124, 159, 160, 161, 162, 163, 164, &
        & 165, 166, 167, 168, 169, 170, 171, 172, 173, 174, 175, 176, 177, 178, 179, 192, 180, 181, 182, 194, &
        & 183, 184, 196, 185, 198, 200, 186, 187, 188, 189, 190, 191, 150, 193, 152, 195, 154, 197, 156, 199, &
        & 158, 202, 160, 201, 202]
    integer, parameter :: subtracted_term(7:251) = [ &
        & -1, -1, -1, -1, -1, 10, -1, -1, -1, -1, -1, -1, -1, -1, 19, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, 31, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, 47, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, 67, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, 92, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 122, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 158, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 200, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, &
        & -1, -1, -1, -1, 249]

    contains

    !> @brief Return absolute energy and, on request, the analytic gradient in H, Li, Li Cartesian order.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry, only: all_pair_distances, all_pair_distance_jacobian, &
            & transform_internal_gradient_to_cartesian
        use chempeslib_status, only: chempeslib_status_t, status_derivative_unavailable, status_invalid_input
        use chempeslib_units,  only: bohr_to_angstrom, hartree_to_electronvolt
        implicit none
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        real(wp) :: distance(3), morse(3), basis(-1:251), jacobian(3,9), pair_gradient(1,3)
        real(wp) :: morse_gradient(3)
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( present(status) ) call status%clear()
        if( igrad < 0 .or. igrad > 1 )then
            if( present(status) ) call status%set(status_derivative_unavailable, &
                & 'Li2H provides energy and first derivatives')
            return
        endif
        call all_pair_distances(x, distance)
        if( any(distance <= 0.0_wp) )then
            if( present(status) ) call status%set(status_invalid_input, 'Li2H requires three distinct nuclei')
            return
        endif
        morse = exp(-distance/(morse_length_bohr*bohr_to_angstrom))
        call polynomial_basis(morse, basis)
        p(1) = dot_product(basis(0:251), coefficients)*hartree_to_electronvolt
        if( igrad == 1 )then
            call differentiate_polynomial(morse, basis, morse_gradient)
            pair_gradient(1,:) = -morse_gradient*morse*hartree_to_electronvolt/(morse_length_bohr*bohr_to_angstrom)
            call all_pair_distance_jacobian(x, distance, jacobian)
            call transform_internal_gradient_to_cartesian(pair_gradient, jacobian, g)
        endif
    end subroutine evaluate

    !> @brief Build the 252 published invariant polynomials from Li-H, Li-H and Li-Li Morse coordinates.
    pure subroutine polynomial_basis( morse, basis )
        implicit none
        real(wp), intent(in)  :: morse(3)
        real(wp), intent(out) :: basis(-1:251)
        integer               :: term
        basis(-1) = 0.0_wp
        basis(0)  = 1.0_wp
        basis(1)  = morse(3)
        basis(2)  = morse(2)+morse(1)
        basis(3)  = basis(1)*basis(2)
        basis(4)  = morse(2)*morse(1)
        basis(5)  = basis(1)*basis(1)
        basis(6)  = basis(2)*basis(2)-basis(4)-basis(4)
        do term=7, 251
            basis(term) = basis(left_term(term))*basis(right_term(term))-basis(subtracted_term(term))
        enddo
    end subroutine polynomial_basis

    !> @brief Differentiate each invariant by the product rule and contract with the fitted coefficients.
    pure subroutine differentiate_polynomial( morse, basis, gradient )
        implicit none
        real(wp), intent(in)  :: morse(3), basis(-1:251)
        real(wp), intent(out) :: gradient(3)
        real(wp)              :: derivative(3,-1:251)
        integer               :: term, left, right
        derivative(:,-1:0) = 0.0_wp
        derivative(:,1)    = [0.0_wp, 0.0_wp, 1.0_wp]
        derivative(:,2)    = [1.0_wp, 1.0_wp, 0.0_wp]
        derivative(:,3)    = derivative(:,1)*basis(2)+basis(1)*derivative(:,2)
        derivative(:,4)    = [morse(2), morse(1), 0.0_wp]
        derivative(:,5)    = 2.0_wp*basis(1)*derivative(:,1)
        derivative(:,6)    = 2.0_wp*(basis(2)*derivative(:,2)-derivative(:,4))
        do term=7, 251
            left  = left_term(term)
            right = right_term(term)
            derivative(:,term) = derivative(:,left)*basis(right)+basis(left)*derivative(:,right)- derivative(:, &
                & subtracted_term(term))
        enddo
        gradient = matmul(derivative(:,0:251), coefficients)
    end subroutine differentiate_polynomial
end module chempeslib_li2h_global_msa_2019_pes

!> @brief Expose the neutral Li2H global MSA surface through the public Cartesian PES interface.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                    only: wp
    use chempeslib_li2h_global_msa_2019_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
