!> @brief Store the immutable released one- and two-body PIP model for He--CO2.
! Generated from the released supporting data associated with Zenodo record 22911016.
! x1b.h SHA-256: e3dfba063f5bec6e0cd6e774ceb9873ca3280278fda5b6c72e7d28f635842827
! x2b.h SHA-256: 6af27732f78bd5f285e12210091c5b7a75598fe02283199151f9e710141103c5
! poly-1b.cpp SHA-256: 72981beba9a13498847235b9cdf84a91d1188a7612c8e11e74015ca341c94271
! poly-2b.cpp SHA-256: a48c3114aa75a5c6dd7af0000ac2b53061b987ba0c875a474af9f031ee792a83
module chempeslib_heco2_mb_pip_2026_parameters
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_one_body_basis, evaluate_two_body_basis
    public :: one_body_coefficients, one_body_d0_co, one_body_d0_oo, one_body_k_co, one_body_k_oo
    public :: two_body_coefficients, two_body_d0_co, two_body_d0_hec, two_body_d0_heo, two_body_d0_oo
    public :: two_body_k_co, two_body_k_hec, two_body_k_heo, two_body_k_oo
    real(wp), parameter :: one_body_k_oo             = 5.640303274294849e-01_wp
    real(wp), parameter :: one_body_k_co             = 1.069946028125781e+00_wp
    real(wp), parameter :: one_body_d0_co            = 1.180200000000000e+00_wp
    real(wp), parameter :: one_body_d0_oo            = 2.360500000000000e+00_wp
    real(wp), parameter :: two_body_k_oo             = +6.225486115136307e-01_wp
    real(wp), parameter :: two_body_k_co             = +1.199997790803693e+00_wp
    real(wp), parameter :: two_body_k_hec            = +5.575412685648851e-01_wp
    real(wp), parameter :: two_body_k_heo            = +9.999997818999973e-01_wp
    real(wp), parameter :: two_body_d0_co            = 1.180200000000000e+00_wp
    real(wp), parameter :: two_body_d0_oo            = 2.360500000000000e+00_wp
    real(wp), parameter :: two_body_d0_heo           = 4.000000000000000e+00_wp
    real(wp), parameter :: two_body_d0_hec           = 4.000000000000000e+00_wp
    real(wp), parameter :: one_body_coefficients(49) = [ &
        4.841047260763718e+02_wp, 1.103704424372119e+03_wp, -1.726487379953372e+03_wp, &
        -1.175337123599199e+03_wp, -7.704321594500650e+02_wp, -4.342418290868871e+02_wp, &
        9.433902933745533e+02_wp, 7.564456845015286e+02_wp, 5.466618184056481e+02_wp, &
        5.293320525004016e+02_wp, 9.103036646183365e+02_wp, 5.077662303188253e+02_wp, &
        -1.787389532900472e+02_wp, -5.483753559133519e+02_wp, -2.165023480076572e+02_wp, &
        -2.490311524226809e+02_wp, -3.044961325101216e+02_wp, -9.652464155252865e+01_wp, &
        -1.988149822981667e+02_wp, -7.212001300041976e+02_wp, -3.042230786757059e+02_wp, &
        5.774080649144697e-01_wp, 2.837087168278449e+02_wp, -6.576189589495336e+02_wp, &
        1.550222591772852e+02_wp, 1.963371917892080e+02_wp, 1.013382096364843e+02_wp, &
        7.219126905144130e+02_wp, 2.787472041668694e+02_wp, 2.675176029393922e+02_wp, &
        -2.085107761403887e+02_wp, -1.151966030998639e+02_wp, -2.030500932024477e+02_wp, &
        1.230450996655730e+01_wp, 1.263265724273545e+02_wp, -1.120934993674255e+02_wp, &
        7.332216255906052e+01_wp, -2.477239661081954e+02_wp, -4.066954312204908e+01_wp, &
        8.278566564168167e+01_wp, -1.871193788121291e+02_wp, -9.398392506237796e+01_wp, &
        -1.811701251916488e+02_wp, 2.696902141450475e+02_wp, -5.990246468460447e+01_wp, &
        3.218389600386994e+02_wp, -8.632605197101314e+01_wp, -6.185292238375930e+01_wp, &
        7.296517459265571e+01_wp &
        ]
    real(wp), parameter :: two_body_coefficients(222) = [ &
        +3.015861951806785e-01_wp, -3.563900359785347e-01_wp, +3.255697381280396e-03_wp, &
        -2.967387376381835e-02_wp, -7.509398912186331e-01_wp, -3.821597948260428e-02_wp, &
        -2.869362423262466e-02_wp, +1.440325087901353e-01_wp, +3.053506062792239e-01_wp, &
        -4.694633164233840e-01_wp, +1.402748176735699e-01_wp, +1.878848140376954e-01_wp, &
        +3.067985350497640e-01_wp, +3.925623359059363e-01_wp, +3.118532991886289e-02_wp, &
        -1.751235578047289e-01_wp, +1.510229742750040e-01_wp, +1.059752892759906e-01_wp, &
        -2.885201171483278e-01_wp, -2.698862451678633e-03_wp, +1.454704728323759e-01_wp, &
        -1.049967914156181e+00_wp, +2.016739509842154e-01_wp, -3.892629337787157e-02_wp, &
        +5.660484278495075e-01_wp, +1.870886062510875e-01_wp, +1.278072452255021e+00_wp, &
        +6.517960636179929e-02_wp, +1.102174733439863e-01_wp, +1.409476847571453e-01_wp, &
        +5.440244100033019e-01_wp, -1.569022119157685e-01_wp, -4.575486659988370e-01_wp, &
        -2.262018887075022e-02_wp, -4.816775453266937e-01_wp, -1.590688374404421e-01_wp, &
        +1.358899546703081e-01_wp, -3.939001555031143e-02_wp, -1.957105169173718e-01_wp, &
        -1.500132936011161e-01_wp, -1.762728195945098e-02_wp, -1.550104237475501e-01_wp, &
        -2.345379598513069e-01_wp, -8.225246371042533e-02_wp, -3.501500905629008e-01_wp, &
        -1.333063801594276e-02_wp, +1.378073433498987e-01_wp, +8.643618985272378e-02_wp, &
        -2.860673828201146e-01_wp, +1.061323974896379e-01_wp, -1.042670143900879e+00_wp, &
        +1.140333718124574e-01_wp, +3.467070567034340e-01_wp, +6.837447257265426e-02_wp, &
        -2.076712689881256e-01_wp, +3.080248019831265e-01_wp, +3.010726768673341e-01_wp, &
        -1.710692607722467e-03_wp, -1.599414982305284e-01_wp, +1.479185970460861e-01_wp, &
        +1.655480229798880e-01_wp, +3.621097692974285e-01_wp, +3.811726348869774e-01_wp, &
        +1.393764837109760e+00_wp, +2.655169998215965e-01_wp, -9.854523311015685e-02_wp, &
        -2.218563906025575e+00_wp, +4.836679339778663e-01_wp, +6.442154078711182e-02_wp, &
        -4.638651451932480e-01_wp, +9.091975445784219e-02_wp, +3.970935895512042e-01_wp, &
        +8.152236799846396e-02_wp, -2.463703601752501e-01_wp, -2.538892339633081e-01_wp, &
        -4.790633025749306e-01_wp, +2.522039112873998e-02_wp, +8.890793322608240e-01_wp, &
        -1.566172150610664e-01_wp, -3.742565201941078e-01_wp, +5.877426093200594e-02_wp, &
        +1.947525186959496e-01_wp, +6.714540492151844e-02_wp, -1.412470186181333e+00_wp, &
        -5.469230173815853e-03_wp, -3.669680917131862e-01_wp, +1.372028166982616e-01_wp, &
        -1.288353531394844e-01_wp, -1.635750971391430e-01_wp, -5.112540479798887e-01_wp, &
        +4.191383226042231e-01_wp, -7.029243408032698e-02_wp, -1.405772302678976e-02_wp, &
        +7.655058672213327e-01_wp, +6.641193906127131e-01_wp, -3.717686820689230e-02_wp, &
        +1.127685069883602e+00_wp, -1.964927676347382e-01_wp, -1.736258306199364e-01_wp, &
        -4.322386596005548e-01_wp, -2.080601711542300e-01_wp, +1.137382909142789e-01_wp, &
        +1.609175599886031e-01_wp, -2.395064534715884e-01_wp, +1.026753743530774e-01_wp, &
        -3.040374171065996e-01_wp, +4.093133322914544e-01_wp, +1.484219327664326e-01_wp, &
        -4.254556445812879e-02_wp, -8.042473426481996e-01_wp, -2.169265958439041e-01_wp, &
        -2.692257890750395e-01_wp, -1.169030418207361e-01_wp, -3.182891937519618e+00_wp, &
        -1.942345197854995e-02_wp, +3.217820777569031e-01_wp, -6.509196407656963e-02_wp, &
        -1.894470055581036e-01_wp, -8.378436886953684e-01_wp, -3.061096382235567e-01_wp, &
        -8.435335565280928e-02_wp, -1.283883566075057e+00_wp, +6.088854873570965e-02_wp, &
        +8.566174588219730e-02_wp, -3.630331315259417e-01_wp, -5.758000613544027e-02_wp, &
        -1.244998170971655e+00_wp, +1.674721230210744e-03_wp, -5.687892995495279e-01_wp, &
        +1.279015947504280e-01_wp, +4.136998752090476e-01_wp, -1.718678737050065e-01_wp, &
        +1.441698546966334e-02_wp, -1.751331376273368e-01_wp, -1.426646887963743e-01_wp, &
        -7.817960399838648e-01_wp, +4.643754342737656e-02_wp, -6.586646270025099e-01_wp, &
        +9.773136790337075e-02_wp, +1.490041485878676e-01_wp, +3.197469418791024e-03_wp, &
        +8.016363421180823e-01_wp, +8.013770516821689e-02_wp, -7.451386227181754e-01_wp, &
        +6.819242794915238e-01_wp, +2.047604769947113e-01_wp, +3.948529331141448e-01_wp, &
        -1.783106372175358e-01_wp, -5.171733963651242e-01_wp, -1.557705865058304e-01_wp, &
        -7.084297384826055e-03_wp, +1.676527404498890e+00_wp, +2.604068164552447e-02_wp, &
        +1.635675663717277e-01_wp, -7.140426506729970e-01_wp, +3.416802050646391e-01_wp, &
        +5.208202742349083e-01_wp, +1.272514458761089e-01_wp, +9.755086743639919e-02_wp, &
        +4.880072361688926e-05_wp, +3.089689794798121e-01_wp, +1.613068597264938e-01_wp, &
        -8.962986192532324e-02_wp, +3.017774990870429e-01_wp, -4.272220875534988e-01_wp, &
        -1.662880741026593e-01_wp, -3.188921473001021e-01_wp, -1.640550288959895e-01_wp, &
        +4.031890430642375e-01_wp, +1.657166421017167e-01_wp, +2.178189050486385e-01_wp, &
        +7.545921867689610e-01_wp, +6.115826981004815e-01_wp, -2.037793430275049e-02_wp, &
        +2.757188716908877e-01_wp, +6.672907863688883e-01_wp, +2.827662987237005e-02_wp, &
        +4.438117441105004e-02_wp, -2.882197449767834e-02_wp, +4.210958332384201e-01_wp, &
        -2.211628032837754e-01_wp, -3.460504010713943e-02_wp, -2.308691501006609e-01_wp, &
        +1.190182753407054e-01_wp, +5.409256337614077e-01_wp, +4.811482305138121e-01_wp, &
        +3.093656074687084e-01_wp, -1.094723622280783e-01_wp, +5.579019642634200e-01_wp, &
        -2.360189059248898e-01_wp, -6.631476138086037e-02_wp, -1.066439619280280e-01_wp, &
        +2.291359196495971e-01_wp, -9.949623085757758e-01_wp, -1.769030875088654e-01_wp, &
        +2.790666099039743e-01_wp, +2.806645415783704e+00_wp, -5.547664184339183e-01_wp, &
        +1.932346292931823e-01_wp, +1.011711566474011e-01_wp, +9.826251801102952e-01_wp, &
        +3.061448189595383e-02_wp, +4.398719452897301e-01_wp, +2.696262525790831e-01_wp, &
        +5.315297191342118e-02_wp, -1.706742598003537e-01_wp, -1.237103780211418e+00_wp, &
        +4.940512408867604e-01_wp, -5.621029086976415e-01_wp, -4.152391227140743e-01_wp, &
        +1.958554238600755e+00_wp, +6.996135328426347e-01_wp, +4.437422103122499e-01_wp, &
        +8.596934162590773e-03_wp, -3.622913022167999e-01_wp, +9.689458762055846e-01_wp, &
        +1.537036347917126e-01_wp, +6.339980347684103e-01_wp, -1.514436608563225e-01_wp, &
        -5.267948179463670e-01_wp, -2.412116683777140e-01_wp, -5.548094968840522e-02_wp &
        ]

    contains

    !> @brief Evaluate the released 49-term CO2 monomer invariant basis.
    pure subroutine evaluate_one_body_basis( variables, basis )
        real(wp), intent(in)  :: variables(3)
        real(wp), intent(out) :: basis(49)
        basis(1)  = variables(3)
        basis(2)  = variables(2) + variables(1)
        basis(3)  = variables(1)*variables(1) + variables(2)*variables(2)
        basis(4)  = variables(1)*variables(3) + variables(2)*variables(3)
        basis(5)  = variables(1)*variables(2)
        basis(6)  = variables(3)*variables(3)
        basis(7)  = variables(1)*variables(1)*variables(3) + variables(2)*variables(2)*variables(3)
        basis(8)  = variables(1)*variables(1)*variables(1) + variables(2)*variables(2)*variables(2)
        basis(9)  = variables(1)*variables(2)*variables(2) + variables(1)*variables(1)*variables(2)
        basis(10) = variables(1)*variables(2)*variables(3)
        basis(11) = variables(2)*variables(3)*variables(3) + variables(1)*variables(3)*variables(3)
        basis(12) = variables(3)*variables(3)*variables(3)
        basis(13) = variables(1)*variables(1)*variables(1)*variables(2) + variables(1)*variables(2)*variables(2)* &
            & variables(2)
        basis(14) = variables(1)*variables(1)*variables(2)*variables(2)
        basis(15) = variables(1)*variables(1)*variables(3)*variables(3) + variables(2)*variables(2)*variables(3)* &
            & variables(3)
        basis(16) = variables(3)*variables(3)*variables(3)*variables(3)
        basis(17) = variables(2)*variables(2)*variables(2)*variables(3) + variables(1)*variables(1)*variables(1)* &
            & variables(3)
        basis(18) = variables(2)*variables(2)*variables(2)*variables(2) + variables(1)*variables(1)*variables(1)* &
            & variables(1)
        basis(19) = variables(1)*variables(2)*variables(2)*variables(3) + variables(1)*variables(1)*variables(2)* &
            & variables(3)
        basis(20) = variables(1)*variables(3)*variables(3)*variables(3) + variables(2)*variables(3)*variables(3)* &
            & variables(3)
        basis(21) = variables(1)*variables(2)*variables(3)*variables(3)
        basis(22) = variables(1)*variables(3)*variables(3)*variables(3)*variables(3) + variables(2)*variables(3)* &
            & variables(3)*variables(3)*variables(3)
        basis(23) = variables(1)*variables(1)*variables(3)*variables(3)*variables(3) + variables(2)*variables(2)* &
            & variables(3)*variables(3)*variables(3)
        basis(24) = variables(2)*variables(2)*variables(2)*variables(2)*variables(3) + variables(1)*variables(1)* &
            & variables(1)*variables(1)*variables(3)
        basis(25) = variables(1)*variables(1)*variables(1)*variables(1)*variables(2) + variables(1)*variables(2)* &
            & variables(2)*variables(2)*variables(2)
        basis(26) = variables(1)*variables(1)*variables(1)*variables(1)*variables(1) + variables(2)*variables(2)* &
            & variables(2)*variables(2)*variables(2)
        basis(27) = variables(1)*variables(1)*variables(2)*variables(3)*variables(3) + variables(1)*variables(2)* &
            & variables(2)*variables(3)*variables(3)
        basis(28) = variables(1)*variables(2)*variables(2)*variables(2)*variables(3) + variables(1)*variables(1)* &
            & variables(1)*variables(2)*variables(3)
        basis(29) = variables(2)*variables(2)*variables(2)*variables(3)*variables(3) + variables(1)*variables(1)* &
            & variables(1)*variables(3)*variables(3)
        basis(30) = variables(3)*variables(3)*variables(3)*variables(3)*variables(3)
        basis(31) = variables(1)*variables(1)*variables(1)*variables(2)*variables(2) + variables(1)*variables(1)* &
            & variables(2)*variables(2)*variables(2)
        basis(32) = variables(1)*variables(2)*variables(3)*variables(3)*variables(3)
        basis(33) = variables(1)*variables(1)*variables(2)*variables(2)*variables(3)
        basis(34) = variables(2)*variables(3)*variables(3)*variables(3)*variables(3)*variables(3) + variables(1)* &
            & variables(3)*variables(3)*variables(3)*variables(3)*variables(3)
        basis(35) = variables(1)*variables(2)*variables(3)*variables(3)*variables(3)*variables(3)
        basis(36) = variables(2)*variables(2)*variables(2)*variables(2)*variables(3)*variables(3) + variables(1)* &
            & variables(1)*variables(1)*variables(1)*variables(3)*variables(3)
        basis(37) = variables(1)*variables(1)*variables(1)*variables(2)*variables(3)*variables(3) + variables(1)* &
            & variables(2)*variables(2)*variables(2)*variables(3)*variables(3)
        basis(38) = variables(1)*variables(1)*variables(2)*variables(2)*variables(2)*variables(3) + variables(1)* &
            & variables(1)*variables(1)*variables(2)*variables(2)*variables(3)
        basis(39) = variables(1)*variables(1)*variables(1)*variables(1)*variables(1)*variables(1) + variables(2)* &
            & variables(2)*variables(2)*variables(2)*variables(2)*variables(2)
        basis(40) = variables(1)*variables(1)*variables(1)*variables(2)*variables(2)*variables(2)
        basis(41) = variables(1)*variables(1)*variables(1)*variables(1)*variables(1)*variables(2) + variables(1)* &
            & variables(2)*variables(2)*variables(2)*variables(2)*variables(2)
        basis(42) = variables(1)*variables(2)*variables(2)*variables(2)*variables(2)*variables(3) + variables(1)* &
            & variables(1)*variables(1)*variables(1)*variables(2)*variables(3)
        basis(43) = variables(1)*variables(1)*variables(2)*variables(2)*variables(3)*variables(3)
        basis(44) = variables(1)*variables(1)*variables(2)*variables(2)*variables(2)*variables(2) + variables(1)* &
            & variables(1)*variables(1)*variables(1)*variables(2)*variables(2)
        basis(45) = variables(3)*variables(3)*variables(3)*variables(3)*variables(3)*variables(3)
        basis(46) = variables(1)*variables(1)*variables(1)*variables(1)*variables(1)*variables(3) + variables(2)* &
            & variables(2)*variables(2)*variables(2)*variables(2)*variables(3)
        basis(47) = variables(2)*variables(2)*variables(2)*variables(3)*variables(3)*variables(3) + variables(1)* &
            & variables(1)*variables(1)*variables(3)*variables(3)*variables(3)
        basis(48) = variables(2)*variables(2)*variables(3)*variables(3)*variables(3)*variables(3) + variables(1)* &
            & variables(1)*variables(3)*variables(3)*variables(3)*variables(3)
        basis(49) = variables(1)*variables(2)*variables(2)*variables(3)*variables(3)*variables(3) + variables(1)* &
            & variables(1)*variables(2)*variables(3)*variables(3)*variables(3)
    end subroutine evaluate_one_body_basis

    !> @brief Evaluate the released 222-term He--CO2 dimer invariant basis.
    pure subroutine evaluate_two_body_basis( variables, basis )
        real(wp), intent(in)  :: variables(6)
        real(wp), intent(out) :: basis(222)
        basis(1)  = variables(4)
        basis(2)  = variables(6) + variables(5)
        basis(3)  = variables(1)*variables(4) + variables(2)*variables(4)
        basis(4)  = variables(3)*variables(5) + variables(3)*variables(6)
        basis(5)  = variables(4)*variables(4)
        basis(6)  = variables(2)*variables(6) + variables(1)*variables(5)
        basis(7)  = variables(1)*variables(6) + variables(2)*variables(5)
        basis(8)  = variables(3)*variables(4)
        basis(9)  = variables(6)*variables(6) + variables(5)*variables(5)
        basis(10) = variables(5)*variables(6)
        basis(11) = variables(4)*variables(6) + variables(4)*variables(5)
        basis(12) = variables(2)*variables(2)*variables(5) + variables(1)*variables(1)*variables(6)
        basis(13) = variables(5)*variables(6)*variables(6) + variables(5)*variables(5)*variables(6)
        basis(14) = variables(3)*variables(6)*variables(6) + variables(3)*variables(5)*variables(5)
        basis(15) = variables(2)*variables(3)*variables(4) + variables(1)*variables(3)*variables(4)
        basis(16) = variables(2)*variables(6)*variables(6) + variables(1)*variables(5)*variables(5)
        basis(17) = variables(1)*variables(4)*variables(6) + variables(2)*variables(4)*variables(5)
        basis(18) = variables(1)*variables(2)*variables(5) + variables(1)*variables(2)*variables(6)
        basis(19) = variables(1)*variables(5)*variables(6) + variables(2)*variables(5)*variables(6)
        basis(20) = variables(2)*variables(3)*variables(6) + variables(1)*variables(3)*variables(5)
        basis(21) = variables(1)*variables(3)*variables(6) + variables(2)*variables(3)*variables(5)
        basis(22) = variables(1)*variables(4)*variables(4) + variables(2)*variables(4)*variables(4)
        basis(23) = variables(4)*variables(5)*variables(6)
        basis(24) = variables(1)*variables(4)*variables(5) + variables(2)*variables(4)*variables(6)
        basis(25) = variables(4)*variables(6)*variables(6) + variables(4)*variables(5)*variables(5)
        basis(26) = variables(1)*variables(1)*variables(5) + variables(2)*variables(2)*variables(6)
        basis(27) = variables(4)*variables(4)*variables(4)
        basis(28) = variables(3)*variables(5)*variables(6)
        basis(29) = variables(3)*variables(4)*variables(5) + variables(3)*variables(4)*variables(6)
        basis(30) = variables(1)*variables(1)*variables(4) + variables(2)*variables(2)*variables(4)
        basis(31) = variables(4)*variables(4)*variables(6) + variables(4)*variables(4)*variables(5)
        basis(32) = variables(1)*variables(2)*variables(4)
        basis(33) = variables(3)*variables(4)*variables(4)
        basis(34) = variables(3)*variables(3)*variables(5) + variables(3)*variables(3)*variables(6)
        basis(35) = variables(5)*variables(5)*variables(5) + variables(6)*variables(6)*variables(6)
        basis(36) = variables(1)*variables(6)*variables(6) + variables(2)*variables(5)*variables(5)
        basis(37) = variables(3)*variables(3)*variables(4)
        basis(38) = variables(4)*variables(4)*variables(5)*variables(5) + variables(4)*variables(4)*variables(6)* &
            & variables(6)
        basis(39) = variables(3)*variables(3)*variables(4)*variables(4)
        basis(40) = variables(1)*variables(5)*variables(6)*variables(6) + variables(2)*variables(5)*variables(5)* &
            & variables(6)
        basis(41) = variables(6)*variables(6)*variables(6)*variables(6) + variables(5)*variables(5)*variables(5)* &
            & variables(5)
        basis(42) = variables(1)*variables(1)*variables(3)*variables(5) + variables(2)*variables(2)*variables(3)* &
            & variables(6)
        basis(43) = variables(3)*variables(5)*variables(6)*variables(6) + variables(3)*variables(5)*variables(5)* &
            & variables(6)
        basis(44) = variables(1)*variables(1)*variables(4)*variables(4) + variables(2)*variables(2)*variables(4)* &
            & variables(4)
        basis(45) = variables(3)*variables(4)*variables(5)*variables(6)
        basis(46) = variables(1)*variables(3)*variables(3)*variables(6) + variables(2)*variables(3)*variables(3)* &
            & variables(5)
        basis(47) = variables(1)*variables(1)*variables(1)*variables(4) + variables(2)*variables(2)*variables(2)* &
            & variables(4)
        basis(48) = variables(1)*variables(4)*variables(4)*variables(6) + variables(2)*variables(4)*variables(4)* &
            & variables(5)
        basis(49) = variables(1)*variables(1)*variables(1)*variables(5) + variables(2)*variables(2)*variables(2)* &
            & variables(6)
        basis(50) = variables(1)*variables(4)*variables(6)*variables(6) + variables(2)*variables(4)*variables(5)* &
            & variables(5)
        basis(51) = variables(1)*variables(2)*variables(6)*variables(6) + variables(1)*variables(2)*variables(5)* &
            & variables(5)
        basis(52) = variables(1)*variables(2)*variables(3)*variables(6) + variables(1)*variables(2)*variables(3)* &
            & variables(5)
        basis(53) = variables(3)*variables(4)*variables(5)*variables(5) + variables(3)*variables(4)*variables(6)* &
            & variables(6)
        basis(54) = variables(1)*variables(3)*variables(4)*variables(6) + variables(2)*variables(3)*variables(4)* &
            & variables(5)
        basis(55) = variables(3)*variables(3)*variables(3)*variables(6) + variables(3)*variables(3)*variables(3)* &
            & variables(5)
        basis(56) = variables(3)*variables(6)*variables(6)*variables(6) + variables(3)*variables(5)*variables(5)* &
            & variables(5)
        basis(57) = variables(1)*variables(2)*variables(2)*variables(5) + variables(1)*variables(1)*variables(2)* &
            & variables(6)
        basis(58) = variables(1)*variables(3)*variables(6)*variables(6) + variables(2)*variables(3)*variables(5)* &
            & variables(5)
        basis(59) = variables(4)*variables(4)*variables(4)*variables(5) + variables(4)*variables(4)*variables(4)* &
            & variables(6)
        basis(60) = variables(2)*variables(6)*variables(6)*variables(6) + variables(1)*variables(5)*variables(5)* &
            & variables(5)
        basis(61) = variables(3)*variables(3)*variables(3)*variables(4)
        basis(62) = variables(4)*variables(5)*variables(5)*variables(5) + variables(4)*variables(6)*variables(6)* &
            & variables(6)
        basis(63) = variables(3)*variables(3)*variables(5)*variables(6)
        basis(64) = variables(5)*variables(5)*variables(6)*variables(6)
        basis(65) = variables(2)*variables(2)*variables(4)*variables(5) + variables(1)*variables(1)*variables(4)* &
            & variables(6)
        basis(66) = variables(1)*variables(1)*variables(3)*variables(6) + variables(2)*variables(2)*variables(3)* &
            & variables(5)
        basis(67) = variables(4)*variables(4)*variables(5)*variables(6)
        basis(68) = variables(1)*variables(6)*variables(6)*variables(6) + variables(2)*variables(5)*variables(5)* &
            & variables(5)
        basis(69) = variables(2)*variables(3)*variables(6)*variables(6) + variables(1)*variables(3)*variables(5)* &
            & variables(5)
        basis(70) = variables(1)*variables(1)*variables(6)*variables(6) + variables(2)*variables(2)*variables(5)* &
            & variables(5)
        basis(71) = variables(2)*variables(2)*variables(6)*variables(6) + variables(1)*variables(1)*variables(5)* &
            & variables(5)
        basis(72) = variables(1)*variables(1)*variables(5)*variables(6) + variables(2)*variables(2)*variables(5)* &
            & variables(6)
        basis(73) = variables(1)*variables(1)*variables(3)*variables(4) + variables(2)*variables(2)*variables(3)* &
            & variables(4)
        basis(74) = variables(1)*variables(3)*variables(3)*variables(5) + variables(2)*variables(3)*variables(3)* &
            & variables(6)
        basis(75) = variables(2)*variables(4)*variables(6)*variables(6) + variables(1)*variables(4)*variables(5)* &
            & variables(5)
        basis(76) = variables(2)*variables(5)*variables(6)*variables(6) + variables(1)*variables(5)*variables(5)* &
            & variables(6)
        basis(77) = variables(5)*variables(5)*variables(5)*variables(6) + variables(5)*variables(6)*variables(6)* &
            & variables(6)
        basis(78) = variables(4)*variables(4)*variables(4)*variables(4)
        basis(79) = variables(1)*variables(1)*variables(1)*variables(6) + variables(2)*variables(2)*variables(2)* &
            & variables(5)
        basis(80) = variables(3)*variables(4)*variables(4)*variables(6) + variables(3)*variables(4)*variables(4)* &
            & variables(5)
        basis(81) = variables(3)*variables(3)*variables(5)*variables(5) + variables(3)*variables(3)*variables(6)* &
            & variables(6)
        basis(82) = variables(1)*variables(1)*variables(2)*variables(5) + variables(1)*variables(2)*variables(2)* &
            & variables(6)
        basis(83) = variables(1)*variables(3)*variables(3)*variables(4) + variables(2)*variables(3)*variables(3)* &
            & variables(4)
        basis(84) = variables(4)*variables(5)*variables(6)*variables(6) + variables(4)*variables(5)*variables(5)* &
            & variables(6)
        basis(85) = variables(3)*variables(3)*variables(4)*variables(5) + variables(3)*variables(3)*variables(4)* &
            & variables(6)
        basis(86) = variables(2)*variables(3)*variables(4)*variables(4) + variables(1)*variables(3)*variables(4)* &
            & variables(4)
        basis(87) = variables(1)*variables(3)*variables(5)*variables(6) + variables(2)*variables(3)*variables(5)* &
            & variables(6)
        basis(88) = variables(1)*variables(2)*variables(3)*variables(4)
        basis(89) = variables(1)*variables(2)*variables(2)*variables(4) + variables(1)*variables(1)*variables(2)* &
            & variables(4)
        basis(90) = variables(2)*variables(4)*variables(4)*variables(6) + variables(1)*variables(4)*variables(4)* &
            & variables(5)
        basis(91) = variables(2)*variables(2)*variables(4)*variables(6) + variables(1)*variables(1)*variables(4)* &
            & variables(5)
        basis(92) = variables(1)*variables(2)*variables(5)*variables(6)
        basis(93) = variables(1)*variables(3)*variables(4)*variables(5) + variables(2)*variables(3)*variables(4)* &
            & variables(6)
        basis(94) = variables(2)*variables(4)*variables(4)*variables(4) + variables(1)*variables(4)*variables(4)* &
            & variables(4)
        basis(95) = variables(1)*variables(4)*variables(5)*variables(6) + variables(2)*variables(4)*variables(5)* &
            & variables(6)
        basis(96) = variables(1)*variables(2)*variables(4)*variables(5) + variables(1)*variables(2)*variables(4)* &
            & variables(6)
        basis(97) = variables(3)*variables(4)*variables(4)*variables(4)
        basis(98) = variables(1)*variables(2)*variables(4)*variables(4)
        basis(99) = variables(2)*variables(2)*variables(3)*variables(3)*variables(5) + variables(1)*variables(1)* &
            & variables(3)*variables(3)*variables(6)
        basis(100) = variables(2)*variables(2)*variables(2)*variables(6)*variables(6) + variables(1)*variables(1)* &
            & variables(1)*variables(5)*variables(5)
        basis(101) = variables(1)*variables(3)*variables(5)*variables(5)*variables(6) + variables(2)*variables(3)* &
            & variables(5)*variables(6)*variables(6)
        basis(102) = variables(2)*variables(2)*variables(2)*variables(2)*variables(6) + variables(1)*variables(1)* &
            & variables(1)*variables(1)*variables(5)
        basis(103) = variables(3)*variables(3)*variables(5)*variables(6)*variables(6) + variables(3)*variables(3)* &
            & variables(5)*variables(5)*variables(6)
        basis(104) = variables(3)*variables(3)*variables(3)*variables(4)*variables(5) + variables(3)*variables(3)* &
            & variables(3)*variables(4)*variables(6)
        basis(105) = variables(2)*variables(2)*variables(2)*variables(5)*variables(5) + variables(1)*variables(1)* &
            & variables(1)*variables(6)*variables(6)
        basis(106) = variables(2)*variables(2)*variables(2)*variables(2)*variables(4) + variables(1)*variables(1)* &
            & variables(1)*variables(1)*variables(4)
        basis(107) = variables(2)*variables(2)*variables(3)*variables(5)*variables(5) + variables(1)*variables(1)* &
            & variables(3)*variables(6)*variables(6)
        basis(108) = variables(2)*variables(2)*variables(2)*variables(2)*variables(5) + variables(1)*variables(1)* &
            & variables(1)*variables(1)*variables(6)
        basis(109) = variables(5)*variables(5)*variables(6)*variables(6)*variables(6) + variables(5)*variables(5)* &
            & variables(5)*variables(6)*variables(6)
        basis(110) = variables(4)*variables(4)*variables(4)*variables(4)*variables(5) + variables(4)*variables(4)* &
            & variables(4)*variables(4)*variables(6)
        basis(111) = variables(2)*variables(2)*variables(5)*variables(6)*variables(6) + variables(1)*variables(1)* &
            & variables(5)*variables(5)*variables(6)
        basis(112) = variables(2)*variables(2)*variables(4)*variables(4)*variables(5) + variables(1)*variables(1)* &
            & variables(4)*variables(4)*variables(6)
        basis(113) = variables(1)*variables(1)*variables(3)*variables(4)*variables(6) + variables(2)*variables(2)* &
            & variables(3)*variables(4)*variables(5)
        basis(114) = variables(2)*variables(4)*variables(4)*variables(4)*variables(4) + variables(1)*variables(4)* &
            & variables(4)*variables(4)*variables(4)
        basis(115) = variables(1)*variables(1)*variables(2)*variables(3)*variables(5) + variables(1)*variables(2)* &
            & variables(2)*variables(3)*variables(6)
        basis(116) = variables(1)*variables(2)*variables(5)*variables(5)*variables(5) + variables(1)*variables(2)* &
            & variables(6)*variables(6)*variables(6)
        basis(117) = variables(4)*variables(4)*variables(5)*variables(5)*variables(5) + variables(4)*variables(4)* &
            & variables(6)*variables(6)*variables(6)
        basis(118) = variables(3)*variables(4)*variables(5)*variables(5)*variables(6) + variables(3)*variables(4)* &
            & variables(5)*variables(6)*variables(6)
        basis(119) = variables(3)*variables(3)*variables(4)*variables(5)*variables(6)
        basis(120) = variables(1)*variables(1)*variables(1)*variables(2)*variables(5) + variables(1)*variables(2)* &
            & variables(2)*variables(2)*variables(6)
        basis(121) = variables(1)*variables(2)*variables(3)*variables(3)*variables(6) + variables(1)*variables(2)* &
            & variables(3)*variables(3)*variables(5)
        basis(122) = variables(1)*variables(3)*variables(4)*variables(4)*variables(5) + variables(2)*variables(3)* &
            & variables(4)*variables(4)*variables(6)
        basis(123) = variables(1)*variables(3)*variables(3)*variables(4)*variables(4) + variables(2)*variables(3)* &
            & variables(3)*variables(4)*variables(4)
        basis(124) = variables(1)*variables(2)*variables(2)*variables(4)*variables(5) + variables(1)*variables(1)* &
            & variables(2)*variables(4)*variables(6)
        basis(125) = variables(2)*variables(2)*variables(4)*variables(4)*variables(4) + variables(1)*variables(1)* &
            & variables(4)*variables(4)*variables(4)
        basis(126) = variables(1)*variables(2)*variables(3)*variables(4)*variables(6) + variables(1)*variables(2)* &
            & variables(3)*variables(4)*variables(5)
        basis(127) = variables(3)*variables(3)*variables(4)*variables(4)*variables(5) + variables(3)*variables(3)* &
            & variables(4)*variables(4)*variables(6)
        basis(128) = variables(3)*variables(3)*variables(3)*variables(6)*variables(6) + variables(3)*variables(3)* &
            & variables(3)*variables(5)*variables(5)
        basis(129) = variables(2)*variables(4)*variables(4)*variables(6)*variables(6) + variables(1)*variables(4)* &
            & variables(4)*variables(5)*variables(5)
        basis(130) = variables(1)*variables(2)*variables(3)*variables(4)*variables(4)
        basis(131) = variables(1)*variables(3)*variables(4)*variables(6)*variables(6) + variables(2)*variables(3)* &
            & variables(4)*variables(5)*variables(5)
        basis(132) = variables(3)*variables(4)*variables(4)*variables(4)*variables(4)
        basis(133) = variables(3)*variables(5)*variables(5)*variables(5)*variables(6) + variables(3)*variables(5)* &
            & variables(6)*variables(6)*variables(6)
        basis(134) = variables(2)*variables(2)*variables(2)*variables(4)*variables(5) + variables(1)*variables(1)* &
            & variables(1)*variables(4)*variables(6)
        basis(135) = variables(1)*variables(3)*variables(3)*variables(4)*variables(6) + variables(2)*variables(3)* &
            & variables(3)*variables(4)*variables(5)
        basis(136) = variables(1)*variables(1)*variables(2)*variables(6)*variables(6) + variables(1)*variables(2)* &
            & variables(2)*variables(5)*variables(5)
        basis(137) = variables(1)*variables(1)*variables(3)*variables(3)*variables(5) + variables(2)*variables(2)* &
            & variables(3)*variables(3)*variables(6)
        basis(138) = variables(4)*variables(4)*variables(5)*variables(5)*variables(6) + variables(4)*variables(4)* &
            & variables(5)*variables(6)*variables(6)
        basis(139) = variables(2)*variables(5)*variables(5)*variables(5)*variables(5) + variables(1)*variables(6)* &
            & variables(6)*variables(6)*variables(6)
        basis(140) = variables(1)*variables(1)*variables(3)*variables(4)*variables(5) + variables(2)*variables(2)* &
            & variables(3)*variables(4)*variables(6)
        basis(141) = variables(4)*variables(6)*variables(6)*variables(6)*variables(6) + variables(4)*variables(5)* &
            & variables(5)*variables(5)*variables(5)
        basis(142) = variables(1)*variables(2)*variables(4)*variables(5)*variables(6)
        basis(143) = variables(1)*variables(3)*variables(5)*variables(6)*variables(6) + variables(2)*variables(3)* &
            & variables(5)*variables(5)*variables(6)
        basis(144) = variables(1)*variables(5)*variables(5)*variables(6)*variables(6) + variables(2)*variables(5)* &
            & variables(5)*variables(6)*variables(6)
        basis(145) = variables(1)*variables(2)*variables(2)*variables(4)*variables(4) + variables(1)*variables(1)* &
            & variables(2)*variables(4)*variables(4)
        basis(146) = variables(1)*variables(2)*variables(5)*variables(5)*variables(6) + variables(1)*variables(2)* &
            & variables(5)*variables(6)*variables(6)
        basis(147) = variables(4)*variables(4)*variables(4)*variables(6)*variables(6) + variables(4)*variables(4)* &
            & variables(4)*variables(5)*variables(5)
        basis(148) = variables(2)*variables(3)*variables(3)*variables(4)*variables(6) + variables(1)*variables(3)* &
            & variables(3)*variables(4)*variables(5)
        basis(149) = variables(1)*variables(4)*variables(4)*variables(6)*variables(6) + variables(2)*variables(4)* &
            & variables(4)*variables(5)*variables(5)
        basis(150) = variables(1)*variables(1)*variables(1)*variables(5)*variables(6) + variables(2)*variables(2)* &
            & variables(2)*variables(5)*variables(6)
        basis(151) = variables(5)*variables(6)*variables(6)*variables(6)*variables(6) + variables(5)*variables(5)* &
            & variables(5)*variables(5)*variables(6)
        basis(152) = variables(1)*variables(4)*variables(4)*variables(4)*variables(5) + variables(2)*variables(4)* &
            & variables(4)*variables(4)*variables(6)
        basis(153) = variables(2)*variables(6)*variables(6)*variables(6)*variables(6) + variables(1)*variables(5)* &
            & variables(5)*variables(5)*variables(5)
        basis(154) = variables(4)*variables(5)*variables(5)*variables(5)*variables(6) + variables(4)*variables(5)* &
            & variables(6)*variables(6)*variables(6)
        basis(155) = variables(1)*variables(3)*variables(4)*variables(4)*variables(6) + variables(2)*variables(3)* &
            & variables(4)*variables(4)*variables(5)
        basis(156) = variables(1)*variables(1)*variables(5)*variables(5)*variables(5) + variables(2)*variables(2)* &
            & variables(6)*variables(6)*variables(6)
        basis(157) = variables(2)*variables(4)*variables(4)*variables(5)*variables(6) + variables(1)*variables(4)* &
            & variables(4)*variables(5)*variables(6)
        basis(158) = variables(3)*variables(4)*variables(5)*variables(5)*variables(5) + variables(3)*variables(4)* &
            & variables(6)*variables(6)*variables(6)
        basis(159) = variables(1)*variables(2)*variables(2)*variables(2)*variables(5) + variables(1)*variables(1)* &
            & variables(1)*variables(2)*variables(6)
        basis(160) = variables(5)*variables(5)*variables(5)*variables(5)*variables(5) + variables(6)*variables(6)* &
            & variables(6)*variables(6)*variables(6)
        basis(161) = variables(2)*variables(2)*variables(2)*variables(3)*variables(6) + variables(1)*variables(1)* &
            & variables(1)*variables(3)*variables(5)
        basis(162) = variables(1)*variables(3)*variables(3)*variables(3)*variables(4) + variables(2)*variables(3)* &
            & variables(3)*variables(3)*variables(4)
        basis(163) = variables(3)*variables(5)*variables(5)*variables(6)*variables(6)
        basis(164) = variables(1)*variables(2)*variables(3)*variables(6)*variables(6) + variables(1)*variables(2)* &
            & variables(3)*variables(5)*variables(5)
        basis(165) = variables(1)*variables(2)*variables(4)*variables(4)*variables(4)
        basis(166) = variables(2)*variables(5)*variables(5)*variables(5)*variables(6) + variables(1)*variables(5)* &
            & variables(6)*variables(6)*variables(6)
        basis(167) = variables(1)*variables(2)*variables(2)*variables(6)*variables(6) + variables(1)*variables(1)* &
            & variables(2)*variables(5)*variables(5)
        basis(168) = variables(1)*variables(1)*variables(1)*variables(2)*variables(4) + variables(1)*variables(2)* &
            & variables(2)*variables(2)*variables(4)
        basis(169) = variables(1)*variables(1)*variables(1)*variables(4)*variables(5) + variables(2)*variables(2)* &
            & variables(2)*variables(4)*variables(6)
        basis(170) = variables(1)*variables(1)*variables(5)*variables(6)*variables(6) + variables(2)*variables(2)* &
            & variables(5)*variables(5)*variables(6)
        basis(171) = variables(1)*variables(3)*variables(4)*variables(5)*variables(5) + variables(2)*variables(3)* &
            & variables(4)*variables(6)*variables(6)
        basis(172) = variables(1)*variables(1)*variables(4)*variables(5)*variables(6) + variables(2)*variables(2)* &
            & variables(4)*variables(5)*variables(6)
        basis(173) = variables(1)*variables(3)*variables(4)*variables(4)*variables(4) + variables(2)*variables(3)* &
            & variables(4)*variables(4)*variables(4)
        basis(174) = variables(1)*variables(3)*variables(3)*variables(3)*variables(6) + variables(2)*variables(3)* &
            & variables(3)*variables(3)*variables(5)
        basis(175) = variables(1)*variables(3)*variables(3)*variables(5)*variables(5) + variables(2)*variables(3)* &
            & variables(3)*variables(6)*variables(6)
        basis(176) = variables(1)*variables(3)*variables(3)*variables(6)*variables(6) + variables(2)*variables(3)* &
            & variables(3)*variables(5)*variables(5)
        basis(177) = variables(1)*variables(1)*variables(4)*variables(6)*variables(6) + variables(2)*variables(2)* &
            & variables(4)*variables(5)*variables(5)
        basis(178) = variables(2)*variables(3)*variables(6)*variables(6)*variables(6) + variables(1)*variables(3)* &
            & variables(5)*variables(5)*variables(5)
        basis(179) = variables(1)*variables(1)*variables(2)*variables(5)*variables(6) + variables(1)*variables(2)* &
            & variables(2)*variables(5)*variables(6)
        basis(180) = variables(1)*variables(2)*variables(2)*variables(4)*variables(6) + variables(1)*variables(1)* &
            & variables(2)*variables(4)*variables(5)
        basis(181) = variables(1)*variables(2)*variables(3)*variables(5)*variables(6)
        basis(182) = variables(1)*variables(3)*variables(3)*variables(5)*variables(6) + variables(2)*variables(3)* &
            & variables(3)*variables(5)*variables(6)
        basis(183) = variables(2)*variables(2)*variables(2)*variables(3)*variables(5) + variables(1)*variables(1)* &
            & variables(1)*variables(3)*variables(6)
        basis(184) = variables(2)*variables(2)*variables(4)*variables(6)*variables(6) + variables(1)*variables(1)* &
            & variables(4)*variables(5)*variables(5)
        basis(185) = variables(1)*variables(1)*variables(2)*variables(2)*variables(5) + variables(1)*variables(1)* &
            & variables(2)*variables(2)*variables(6)
        basis(186) = variables(1)*variables(5)*variables(5)*variables(5)*variables(6) + variables(2)*variables(5)* &
            & variables(6)*variables(6)*variables(6)
        basis(187) = variables(2)*variables(2)*variables(3)*variables(4)*variables(4) + variables(1)*variables(1)* &
            & variables(3)*variables(4)*variables(4)
        basis(188) = variables(3)*variables(5)*variables(5)*variables(5)*variables(5) + variables(3)*variables(6)* &
            & variables(6)*variables(6)*variables(6)
        basis(189) = variables(3)*variables(3)*variables(4)*variables(6)*variables(6) + variables(3)*variables(3)* &
            & variables(4)*variables(5)*variables(5)
        basis(190) = variables(1)*variables(1)*variables(6)*variables(6)*variables(6) + variables(2)*variables(2)* &
            & variables(5)*variables(5)*variables(5)
        basis(191) = variables(1)*variables(2)*variables(4)*variables(6)*variables(6) + variables(1)*variables(2)* &
            & variables(4)*variables(5)*variables(5)
        basis(192) = variables(2)*variables(4)*variables(5)*variables(5)*variables(5) + variables(1)*variables(4)* &
            & variables(6)*variables(6)*variables(6)
        basis(193) = variables(1)*variables(1)*variables(3)*variables(5)*variables(5) + variables(2)*variables(2)* &
            & variables(3)*variables(6)*variables(6)
        basis(194) = variables(3)*variables(3)*variables(5)*variables(5)*variables(5) + variables(3)*variables(3)* &
            & variables(6)*variables(6)*variables(6)
        basis(195) = variables(1)*variables(2)*variables(3)*variables(3)*variables(4)
        basis(196) = variables(4)*variables(5)*variables(5)*variables(6)*variables(6)
        basis(197) = variables(3)*variables(4)*variables(4)*variables(4)*variables(5) + variables(3)*variables(4)* &
            & variables(4)*variables(4)*variables(6)
        basis(198) = variables(2)*variables(4)*variables(6)*variables(6)*variables(6) + variables(1)*variables(4)* &
            & variables(5)*variables(5)*variables(5)
        basis(199) = variables(2)*variables(3)*variables(5)*variables(5)*variables(5) + variables(1)*variables(3)* &
            & variables(6)*variables(6)*variables(6)
        basis(200) = variables(2)*variables(2)*variables(3)*variables(3)*variables(4) + variables(1)*variables(1)* &
            & variables(3)*variables(3)*variables(4)
        basis(201) = variables(3)*variables(3)*variables(4)*variables(4)*variables(4)
        basis(202) = variables(3)*variables(4)*variables(4)*variables(5)*variables(6)
        basis(203) = variables(2)*variables(2)*variables(2)*variables(4)*variables(4) + variables(1)*variables(1)* &
            & variables(1)*variables(4)*variables(4)
        basis(204) = variables(3)*variables(3)*variables(3)*variables(3)*variables(4)
        basis(205) = variables(1)*variables(2)*variables(2)*variables(3)*variables(5) + variables(1)*variables(1)* &
            & variables(2)*variables(3)*variables(6)
        basis(206) = variables(1)*variables(3)*variables(3)*variables(3)*variables(5) + variables(2)*variables(3)* &
            & variables(3)*variables(3)*variables(6)
        basis(207) = variables(1)*variables(1)*variables(4)*variables(4)*variables(5) + variables(2)*variables(2)* &
            & variables(4)*variables(4)*variables(6)
        basis(208) = variables(1)*variables(4)*variables(5)*variables(6)*variables(6) + variables(2)*variables(4)* &
            & variables(5)*variables(5)*variables(6)
        basis(209) = variables(1)*variables(2)*variables(4)*variables(4)*variables(6) + variables(1)*variables(2)* &
            & variables(4)*variables(4)*variables(5)
        basis(210) = variables(1)*variables(1)*variables(2)*variables(3)*variables(4) + variables(1)*variables(2)* &
            & variables(2)*variables(3)*variables(4)
        basis(211) = variables(2)*variables(4)*variables(4)*variables(4)*variables(5) + variables(1)*variables(4)* &
            & variables(4)*variables(4)*variables(6)
        basis(212) = variables(2)*variables(4)*variables(5)*variables(6)*variables(6) + variables(1)*variables(4)* &
            & variables(5)*variables(5)*variables(6)
        basis(213) = variables(3)*variables(3)*variables(3)*variables(5)*variables(6)
        basis(214) = variables(3)*variables(3)*variables(3)*variables(3)*variables(5) + variables(3)*variables(3)* &
            & variables(3)*variables(3)*variables(6)
        basis(215) = variables(2)*variables(3)*variables(4)*variables(5)*variables(6) + variables(1)*variables(3)* &
            & variables(4)*variables(5)*variables(6)
        basis(216) = variables(4)*variables(4)*variables(4)*variables(5)*variables(6)
        basis(217) = variables(1)*variables(1)*variables(1)*variables(3)*variables(4) + variables(2)*variables(2)* &
            & variables(2)*variables(3)*variables(4)
        basis(218) = variables(4)*variables(4)*variables(4)*variables(4)*variables(4)
        basis(219) = variables(1)*variables(1)*variables(2)*variables(2)*variables(4)
        basis(220) = variables(3)*variables(4)*variables(4)*variables(5)*variables(5) + variables(3)*variables(4)* &
            & variables(4)*variables(6)*variables(6)
        basis(221) = variables(2)*variables(2)*variables(3)*variables(5)*variables(6) + variables(1)*variables(1)* &
            & variables(3)*variables(5)*variables(6)
        basis(222) = variables(3)*variables(3)*variables(3)*variables(4)*variables(4)
    end subroutine evaluate_two_body_basis
end module chempeslib_heco2_mb_pip_2026_parameters
