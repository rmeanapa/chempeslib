!> @brief Spin-coupled Valero–Truhlar bromochloromethane photodissociation Hamiltonian.
module chempeslib_ch2brcl_vt
    use chempeslib_geometry,           only: cartesian_distance, bond_angle, cross_product_3d
    use chempeslib_kinds,              only: wp
    use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_numerical_error
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: sp => real32
    implicit none
    private
    public :: matrix_values, energy_values
    ! The release assigns default-real decimals to double-precision coefficients.
    real(wp), parameter :: state_1(30) = [ &
        & -4.97648_sp, -15.5277_sp, 21.3448_sp, 10.5668_sp, -17.7611_sp, &
        & 7.88359_sp, 7.69588_sp, -49.1233_sp, 39.5952_sp, -0.16196_sp, &
        & 8.88545_sp, -6.45483_sp, 3.26032_sp, 1267.14_sp, -781.365_sp, &
        & 152.34_sp, 180.097_sp, -80.5936_sp, -1992.26_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_2(30) = [ &
        & 0.372685_sp, 2.26181_sp, 0.328415_sp, 1.8518_sp, 3.10873_sp, &
        & 1.17251_sp, -0.651064_sp, 0.534599_sp, 0.560248_sp, 1.40721_sp, &
        & 2.96308_sp, -0.400972_sp, 1.60522_sp, 2.90042_sp, 2.08477_sp, &
        & 1.84003_sp, 1.81715_sp, 1.0579_sp, 1.46378_sp, 2.92418_sp, &
        & 3.01746_sp, 1.79419_sp, 3.41591_sp, 1.68517_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_3(30) = [ &
        & -2.1847_sp, 1.94228_sp, 3.32394_sp, 2.17526_sp, 2.13759_sp, &
        & 3.13505_sp, -0.36265_sp, 1.65285_sp, -1.41251_sp, 1.21964_sp, &
        & 3.60423_sp, -1.26285_sp, 1.82097_sp, 1.94298_sp, 2.22895_sp, &
        & 1.74454_sp, 2.13729_sp, 0.831087_sp, 1.92722_sp, 4.78401_sp, &
        & 3.69373_sp, -0.615937_sp, 1.59511_sp, 1.52863_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_4(30) = [ &
        & 0.370991_sp, 2.26053_sp, 0.320671_sp, 1.58595_sp, 2.35761_sp, &
        & 0.204235_sp, -1.40437_sp, 0.388325_sp, -0.612892_sp, 1.21826_sp, &
        & 3.60909_sp, -1.26891_sp, 1.80141_sp, 2.21131_sp, 2.07548_sp, &
        & 1.68672_sp, 2.03221_sp, 0.972503_sp, 1.33657_sp, 2.67572_sp, &
        & 4.38152_sp, 1.79588_sp, 4.63046_sp, 1.67824_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_5(30) = [ &
        & 0.529323_sp, 2.41416_sp, 0.472033_sp, 1.85246_sp, 2.32066_sp, &
        & 1.25651_sp, -1.36519_sp, 0.495922_sp, -0.764081_sp, 1.2181_sp, &
        & 3.60915_sp, -1.26963_sp, 1.8005_sp, 2.30857_sp, 2.06741_sp, &
        & 2.00026_sp, 2.02799_sp, 0.941258_sp, 1.35419_sp, 4.29304_sp, &
        & 1.35898_sp, 1.7313_sp, 5.31545_sp, 1.66596_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_6(30) = [ &
        & 0.538514_sp, 2.5138_sp, 0.490549_sp, 1.88447_sp, 7.86695_sp, &
        & 1.4808_sp, -2.05834_sp, 1.04038_sp, 2.14576_sp, 2.15075_sp, &
        & 1.32819_sp, 1.90696_sp, 1.63744_sp, 2.56957_sp, 2.10287_sp, &
        & 1.52754_sp, 1.85963_sp, 0.495479_sp, 1.64246_sp, 2.76796_sp, &
        & 3.51625_sp, 1.78414_sp, 3.99417_sp, 1.67289_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_7(30) = [ &
        & 0.572729_sp, 2.13885_sp, 0.505904_sp, 1.70752_sp, 2.38417_sp, &
        & 0.656167_sp, -0.926278_sp, 0.395308_sp, 0.281199_sp, 1.29212_sp, &
        & 3.3016_sp, -0.90593_sp, 1.76898_sp, 2.27854_sp, 2.07934_sp, &
        & 1.636_sp, 1.98212_sp, 1.10681_sp, 1.23724_sp, 2.66301_sp, &
        & 4.06229_sp, 1.80027_sp, 4.71961_sp, 1.67801_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_8(30) = [ &
        & 0.426713_sp, 2.43702_sp, 0.370503_sp, 1.85462_sp, 2.50002_sp, &
        & 1.22804_sp, -1.91563_sp, 1.05696_sp, 1.71912_sp, 1.99563_sp, &
        & 1.51834_sp, 1.60496_sp, 1.80322_sp, 2.46341_sp, 2.0766_sp, &
        & 1.85114_sp, 2.01769_sp, 0.340308_sp, 1.40283_sp, 4.01502_sp, &
        & 1.60435_sp, 1.7316_sp, 4.83562_sp, 1.66672_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_9(30) = [ &
        & -0.565805_sp, 0.721093_sp, 0.425629_sp, 1.8913_sp, 7.03787_sp, &
        & 1.59148_sp, -0.667749_sp, 0.517288_sp, 0.685594_sp, 1.41936_sp, &
        & 2.67541_sp, -0.34556_sp, 1.64758_sp, 2.44065_sp, 2.10222_sp, &
        & 1.73742_sp, 1.86951_sp, 0.630381_sp, 1.63418_sp, 2.77325_sp, &
        & 3.37718_sp, 1.7583_sp, 3.93305_sp, 1.67476_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_10(30) = [ &
        & -0.908964_sp, 0.756647_sp, 0.293706_sp, 1.79853_sp, 6.43907_sp, &
        & 0.477258_sp, 1.3008_sp, 2.00013_sp, 0.980076_sp, 1.28479_sp, &
        & 3.26967_sp, -0.870344_sp, 1.72344_sp, 2.6992_sp, 2.11017_sp, &
        & 2.09259_sp, 1.95412_sp, 1.00041_sp, 1.4356_sp, 3.39135_sp, &
        & 4.61853_sp, 1.78888_sp, 2.32106_sp, 1.70359_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_11(30) = [ &
        & -0.676149_sp, 0.853719_sp, 0.315167_sp, 1.87255_sp, 3.60006_sp, &
        & 1.4173_sp, -0.743177_sp, 0.515331_sp, 0.177698_sp, 1.28235_sp, &
        & 3.27428_sp, -0.880583_sp, 1.69443_sp, 2.71444_sp, 2.03596_sp, &
        & 1.85936_sp, 1.88435_sp, 0.893536_sp, 1.35854_sp, 2.90894_sp, &
        & 3.12213_sp, 1.78375_sp, 3.49795_sp, 1.68004_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_12(30) = [ &
        & -1.44693_sp, 0.648613_sp, 1.13407_sp, 1.9001_sp, 6.84065_sp, &
        & 1.7083_sp, -0.996482_sp, 0.383232_sp, 0.337666_sp, 1.28296_sp, &
        & 3.27978_sp, -0.878004_sp, 1.72484_sp, 1.61072_sp, 2.14536_sp, &
        & 1.58461_sp, 1.9755_sp, 1.05705_sp, 0.929777_sp, 3.10717_sp, &
        & 4.47061_sp, 1.74063_sp, 5.10664_sp, 1.6661_sp, 0.0_sp, &
        & 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp, 0.0_sp]
    real(wp), parameter :: state_13(30) = [ &
        & 5.80668_sp, 3.52838_sp, 1.66621_sp, 2.92569_sp, -1.23956_sp, &
        & -10.2334_sp, 0.394592_sp, 2.68817_sp, 2.76216_sp, -0.535215_sp, &
        & 6.14876_sp, 1.79489_sp, 1.98342_sp, 6.89011_sp, 1.21961_sp, &
        & 0.779861_sp, 3.10235_sp, -0.805582_sp, 1.51618_sp, 1.14603_sp, &
        & 2.12735_sp, 9.84272_sp, 1.55452_sp, 2.32945_sp, 1.67557_sp, &
        & 0.597493_sp, 0.202074_sp, 2.54969_sp, 1.93004_sp, -1.47786_sp]
    real(wp), parameter :: state_14(30) = [ &
        & 5.28963_sp, 5.23291_sp, 1.21799_sp, 2.72763_sp, -1.10042_sp, &
        & -8.35407_sp, 2.17522_sp, 1.49086_sp, 1.84747_sp, 0.130364_sp, &
        & 5.49606_sp, 1.92141_sp, 2.01389_sp, 6.56742_sp, 1.19136_sp, &
        & 0.109629_sp, 3.64398_sp, -0.477971_sp, 0.752162_sp, 2.18828_sp, &
        & 3.85207_sp, 3.13483_sp, 0.943247_sp, 2.07117_sp, 1.70841_sp, &
        & 0.0016219_sp, 0.350858_sp, 5.45774_sp, 5.91528_sp, 0.945366_sp]
    real(wp), parameter :: state_15(30) = [ &
        & 5.45456_sp, 5.22658_sp, 0.933162_sp, 2.72673_sp, -1.09893_sp, &
        & -8.21999_sp, 2.12654_sp, 1.5405_sp, 1.90988_sp, 0.179629_sp, &
        & 4.60304_sp, 1.87853_sp, 2.04912_sp, 6.56788_sp, 1.11973_sp, &
        & 0.145688_sp, 3.64426_sp, -0.47604_sp, 0.629422_sp, 2.20468_sp, &
        & 3.74986_sp, 3.24556_sp, 0.968026_sp, 1.85448_sp, 1.59188_sp, &
        & 0.00189756_sp, 0.327494_sp, 5.63924_sp, 5.96583_sp, 0.735378_sp]
    real(wp), parameter :: state_16(30) = [ &
        & -0.506345_sp, 5.88857_sp, 1.25781_sp, 2.74154_sp, -1.09841_sp, &
        & -12.5873_sp, 1.28215_sp, 3.33118_sp, 1.03218_sp, -4.18819_sp, &
        & 12.6271_sp, 2.907_sp, 1.82374_sp, 14.0317_sp, 1.37757_sp, &
        & 0.000402254_sp, 3.52842_sp, -0.168341_sp, 0.516963_sp, 6.13201_sp, &
        & 3.65381_sp, 8.78858_sp, 1.56773_sp, 3.32578_sp, 1.60787_sp, &
        & 0.193305_sp, 0.499163_sp, 4.02419_sp, 6.01877_sp, -0.447922_sp]
    real(wp), parameter :: state_17(30) = [ &
        & 4.03759_sp, 1.20359_sp, 2.39046_sp, 3.10727_sp, -0.21348_sp, &
        & 0.0688376_sp, 9.68899_sp, 1.63275_sp, 1.04182_sp, 4.90716_sp, &
        & 5.40439_sp, 2.79607_sp, -0.6022_sp, 2.82777_sp, 1.63553_sp, &
        & -3.30656_sp, 3.45202_sp, 1.61667_sp, 0.987536_sp, 1.79345_sp, &
        & 3.86037_sp, 2.84376_sp, 1.54555_sp, 2.46915_sp, 1.64807_sp, &
        & 0.321041_sp, 1.84759_sp, 1.72726_sp, 0.89449_sp, 1.19675_sp]
    real(wp), parameter :: state_18(30) = [ &
        & 2.97437_sp, 1.56781_sp, 3.89803_sp, 2.30726_sp, -0.566332_sp, &
        & -1.23246_sp, 2.04449_sp, 4.00461_sp, 3.09291_sp, -0.817288_sp, &
        & 0.725457_sp, 0.992482_sp, 4.1807_sp, 2.28508_sp, -1.43929_sp, &
        & 0.74773_sp, 2.41864_sp, -0.145721_sp, 2.96776_sp, -0.0420151_sp, &
        & 3.04096_sp, 1.77803_sp, 0.662408_sp, 1.30634_sp, 1.55235_sp, &
        & 1.48678_sp, 0.898852_sp, 2.75803_sp, 2.44102_sp, -0.58067_sp]
    real(wp), parameter :: state_19(30) = [ &
        & -0.483582_sp, 5.88871_sp, 1.25905_sp, 2.74153_sp, -1.0984_sp, &
        & -12.5529_sp, 1.39233_sp, 3.22918_sp, 1.09192_sp, -4.16402_sp, &
        & 12.6296_sp, 2.76768_sp, 1.82134_sp, 14.0293_sp, 1.37111_sp, &
        & 0.00041422_sp, 3.52911_sp, -0.169774_sp, 0.512937_sp, 6.12608_sp, &
        & 3.66159_sp, 8.78507_sp, 1.48385_sp, 3.25166_sp, 1.65311_sp, &
        & 0.257498_sp, 0.550786_sp, 3.71706_sp, 6.01847_sp, -0.446971_sp]
    real(wp), parameter :: state_20(30) = [ &
        & 2.16017_sp, 1.48202_sp, 2.02722_sp, 2.279_sp, -0.361681_sp, &
        & -1.11374_sp, 0.00696942_sp, -0.434709_sp, 2.03021_sp, -0.302203_sp, &
        & 1.80967_sp, 2.33494_sp, -0.300491_sp, 0.880217_sp, 1.70594_sp, &
        & 1.31155_sp, 0.952322_sp, -0.773575_sp, 0.680266_sp, 0.576082_sp, &
        & 3.94099_sp, 2.73389_sp, -0.820817_sp, 2.52617_sp, 1.67144_sp, &
        & 1.56888_sp, 2.66896_sp, -0.0950293_sp, 2.7803_sp, -0.26118_sp]
    real(wp), parameter :: state_21(30) = [ &
        & 2.30723_sp, 5.66137_sp, 1.6442_sp, 3.17998_sp, -1.54096_sp, &
        & -9.15115_sp, 2.7691_sp, -1.54288_sp, 3.04096_sp, -1.4812_sp, &
        & 2.95226_sp, 2.0066_sp, 1.99801_sp, 12.7978_sp, 1.46124_sp, &
        & -8.09071_sp, 3.70789_sp, -0.690485_sp, 3.59091_sp, -1.15246_sp, &
        & 3.34637_sp, 3.46043_sp, -1.59768_sp, 2.33639_sp, 1.57731_sp, &
        & 14.5571_sp, 1.27391_sp, -0.906658_sp, 2.67119_sp, 0.379509_sp]
    real(wp), parameter :: state_22(30) = [ &
        & 2.41709_sp, 1.25673_sp, 2.6361_sp, 2.43497_sp, 0.876346_sp, &
        & -2.77849_sp, 2.09188_sp, -0.509211_sp, 2.46882_sp, -0.3954_sp, &
        & 4.28709_sp, 3.37806_sp, 1.85391_sp, 2.86188_sp, -1.31444_sp, &
        & -1.94506_sp, 3.03209_sp, 1.56727_sp, 3.24815_sp, -0.922973_sp, &
        & 2.88972_sp, 2.36385_sp, -0.323682_sp, 2.12184_sp, 1.68861_sp, &
        & 2.13012_sp, 0.961817_sp, 0.186959_sp, 1.4239_sp, 0.114758_sp]
    real(wp), parameter :: state_23(30) = [ &
        & 5.40152_sp, 5.17176_sp, 1.24739_sp, 2.74619_sp, -1.11235_sp, &
        & -8.31073_sp, 2.18731_sp, 1.46557_sp, 1.88599_sp, 0.140851_sp, &
        & 5.46308_sp, 1.91932_sp, 2.01379_sp, 6.36806_sp, 1.16801_sp, &
        & 0.135126_sp, 3.62698_sp, -0.461691_sp, 0.777104_sp, 2.02557_sp, &
        & 3.72548_sp, 3.13307_sp, 0.928752_sp, 2.04984_sp, 1.71033_sp, &
        & 0.00126476_sp, 0.342246_sp, 5.67071_sp, 5.95334_sp, 0.963032_sp]
    real(wp), parameter :: state_24(30) = [ &
        & 2.68636_sp, 2.65098_sp, 1.11651_sp, 3.82835_sp, 1.99687_sp, &
        & 1.35734_sp, 0.729143_sp, -0.645923_sp, 3.99214_sp, 1.91683_sp, &
        & 0.82578_sp, 0.782643_sp, 2.71559_sp, 2.72825_sp, -0.584434_sp, &
        & 2.23556_sp, 1.58721_sp, 0.703051_sp, 5.70682_sp, 1.71431_sp, &
        & 2.52509_sp, 1.45211_sp, 1.914_sp, 3.04791_sp, 1.56821_sp, &
        & -2.27912_sp, 1.51151_sp, 0.195232_sp, 4.27526_sp, 1.63138_sp]
    real(wp), parameter :: c(24,30) = transpose(reshape([ &
        & state_1, state_2, state_3, state_4, state_5, &
        & state_6, state_7, state_8, state_9, state_10, &
        & state_11, state_12, state_13, state_14, state_15, &
        & state_16, state_17, state_18, state_19, state_20, &
        & state_21, state_22, state_23, state_24], [30, 24]))
    integer, parameter :: pairs(2,26) = reshape([ &
        & 1, 3, 2, 14, 3, 14, 3, 15, 4, 5, 4, 16, 5, 6, 6, 16, &
        & 6, 18, 7, 8, 7, 19, 7, 20, 8, 9, 9, 21, 10, 12, 11, 23, &
        & 12, 24, 13, 15, 16, 17, 16, 18, 19, 20, 19, 21, 20, 21, 22, 23, &
        & 22, 24, 23, 24], [2, 26])
    real(wp), parameter :: gaussian(5,26) = reshape([ &
        & 1.94646_sp, 3.85286_sp, 0.665365_sp, 2.21746_sp, 2.32283_sp, &
        & 0.709579_sp, 0.296416_sp, 0.967806_sp, -0.341857_sp, 1.68987_sp, &
        & 0.188204_sp, 0.406081_sp, 7.35376_sp, 1.9652_sp, 2.32265_sp, &
        & 2.98779_sp, 0.111832_sp, 10.1374_sp, -3.11858_sp, 2.18158_sp, &
        & 0.22366_sp, 4.53037_sp, 0.570027_sp, 2.21102_sp, 1.57673_sp, &
        & 22.3827_sp, 0.262441_sp, 0.313824_sp, -1.81839_sp, -0.173108_sp, &
        & 0.447982_sp, 3.78878_sp, 2.19955_sp, 2.26661_sp, 2.46879_sp, &
        & -8.00492_sp, 0.109597_sp, 5.08297_sp, -4.03321_sp, 2.37611_sp, &
        & 2.97186_sp, 0.0983659_sp, 13.193_sp, -3.38952_sp, 2.17912_sp, &
        & -0.326703_sp, 5.75856_sp, 0.979584_sp, 2.28698_sp, 2.53743_sp, &
        & 161.519_sp, 0.496321_sp, 0.642031_sp, -1.68637_sp, 0.746784_sp, &
        & -0.19385_sp, 26.2201_sp, 5.60421_sp, 1.65028_sp, 2.22626_sp, &
        & 0.311042_sp, 2.23659_sp, 2.8117_sp, 2.0966_sp, 2.26611_sp, &
        & 1.45958_sp, 1.24816_sp, 0.179202_sp, 1.84712_sp, -1.41404_sp, &
        & 0.496784_sp, 3.57014_sp, 1.66934_sp, 2.18817_sp, 2.32002_sp, &
        & 1.39692_sp, 0.220072_sp, 0.987532_sp, -1.28587_sp, 1.71988_sp, &
        & 38.2165_sp, 89.0397_sp, 2.41021_sp, 1.37086_sp, 1.71781_sp, &
        & -1.0304_sp, 2.32858_sp, 0.504797_sp, 2.35465_sp, 2.4579_sp, &
        & 2.0261_sp, 0.409127_sp, 0.488274_sp, 3.10129_sp, 3.27251_sp, &
        & 2.34245_sp, 0.456898_sp, 0.502407_sp, 3.41075_sp, 3.60962_sp, &
        & -1.54259_sp, 1.06465_sp, 0.908972_sp, 2.64858_sp, 2.82784_sp, &
        & -1.11829_sp, 0.785718_sp, 0.966377_sp, 2.77373_sp, 2.90411_sp, &
        & -1.9627_sp, 5.58307_sp, 8.04729_sp, 3.10895_sp, 1.26306_sp, &
        & 0.634976_sp, 0.253553_sp, 0.958028_sp, 3.14498_sp, 3.05295_sp, &
        & 1.10508_sp, 1.06669_sp, 0.960063_sp, 2.5504_sp, 2.68722_sp, &
        & -0.31106_sp, 0.180991_sp, 0.694719_sp, 2.76398_sp, 2.99635_sp], [5, 26])
    real(wp), parameter :: rch10        = 1.0864_sp
    real(wp), parameter :: akch1        = 4.74_sp
    real(wp), parameter :: rch20        = 1.0864_sp
    real(wp), parameter :: akch2        = 4.74_sp
    real(wp), parameter :: rcbr0        = 1.934_sp
    real(wp), parameter :: rccl0        = 1.7625_sp
    real(wp), parameter :: brccl0       = 113.5_sp
    real(wp), parameter :: akbrccl      = 0.74_sp
    real(wp), parameter :: brch10       = 107.3000_sp
    real(wp), parameter :: akbrch1      = 0.51_sp
    real(wp), parameter :: brch20       = 107.3000_sp
    real(wp), parameter :: akbrch2      = 0.51_sp
    real(wp), parameter :: clch10       = 108.9000_sp
    real(wp), parameter :: akclch1      = 0.75_sp
    real(wp), parameter :: clch20       = 108.9000_sp
    real(wp), parameter :: akclch2      = 0.75_sp
    real(wp), parameter :: hch0         = 111.1000_sp
    real(wp), parameter :: akhch        = 0.55_sp
    real(wp), parameter :: aksbbrccl    = 0.13_sp
    real(wp), parameter :: aksbbrch1    = 0.08_sp
    real(wp), parameter :: aksbbrch2    = 0.08_sp
    real(wp), parameter :: aksbclch1    = 0.08_sp
    real(wp), parameter :: aksbclch2    = 0.08_sp
    real(wp), parameter :: akangang1    = 0.072_sp
    real(wp), parameter :: akangang2    = 0.09_sp
    real(wp), parameter :: pr1rcbr0     = 1.8900_sp
    real(wp), parameter :: pr1akcbr     = 2.5_sp
    real(wp), parameter :: pr1brch10    = 118.0_sp
    real(wp), parameter :: pr1akbrch1   = 0.56_sp
    real(wp), parameter :: pr1brch20    = 118.0_sp
    real(wp), parameter :: pr1akbrch2   = 0.56_sp
    real(wp), parameter :: pr1hch0      = 125.0_sp
    real(wp), parameter :: pr1akhch     = 0.45_sp
    real(wp), parameter :: pr1aksbbrch1 = 0.08_sp
    real(wp), parameter :: pr1aksbbrch2 = 0.08_sp
    real(wp), parameter :: pr1akangang1 = 0.09_sp
    real(wp), parameter :: pr1akoopang1 = 0.11_sp
    real(wp), parameter :: pr1akoopang2 = 0.11_sp
    real(wp), parameter :: pr1akoopang3 = 0.10_sp
    real(wp), parameter :: pr2rccl0     = 1.7910_sp
    real(wp), parameter :: pr2akccl     = 2.8_sp
    real(wp), parameter :: pr2clch10    = 118.0_sp
    real(wp), parameter :: pr2akclch1   = 0.75_sp
    real(wp), parameter :: pr2clch20    = 118.0_sp
    real(wp), parameter :: pr2akclch2   = 0.75_sp
    real(wp), parameter :: pr2hch0      = 125.0_sp
    real(wp), parameter :: pr2akhch     = 0.45_sp
    real(wp), parameter :: pr2aksbclch1 = 0.08_sp
    real(wp), parameter :: pr2aksbclch2 = 0.08_sp
    real(wp), parameter :: pr2akangang1 = 0.09_sp
    real(wp), parameter :: pr2akoopang1 = 0.11_sp
    real(wp), parameter :: pr2akoopang2 = 0.11_sp
    real(wp), parameter :: pr2akoopang3 = 0.40_sp

    contains

    !> @brief Evaluate the two-stretch diabatic fits in eV at fixed C–Br and C–Cl lengths in angstrom.
    pure subroutine dissociation( rcbr, rccl, vdissoc )
        real(wp), intent(in)  :: rcbr, rccl
        real(wp), intent(out) :: vdissoc(24)
        integer               :: i
        vdissoc(1) = c(1,1)*exp(-1.3_sp*(rcbr-1.4_sp)) + c(1,2)*exp(-1.3_sp*1.5_sp*(rcbr-1.4_sp)) + c(1,3)*exp(- &
            & 1.3_sp*1.5_sp**2*(rcbr-1.4_sp)) + c(1,4)*exp(-2.0_sp*(rcbr-1.8_sp)**2) + c(1,5)*exp(-3.0_sp*(rcbr- &
            & 1.8_sp)**2) + c(1,6)*exp(-4.0_sp*(rcbr-1.8_sp)**2) + c(1,7)*exp(-1.3_sp*(rccl-1.4_sp)) + c(1,8)*exp(- &
            & 1.3_sp*1.5_sp*(rccl-1.4_sp)) + c(1,9)*exp(-1.3_sp*1.5_sp**2*(rccl-1.4_sp)) + c(1,10)*exp(-2.0_sp*(rccl- &
            & 1.8_sp)**2) + c(1,11)*exp(-3.0_sp*(rccl-1.8_sp)**2) + c(1,12)*exp(-4.0_sp*(rccl-1.8_sp)**2) + c(1,13) + &
            & c(1,14)*exp(-1.5_sp*rcbr*rccl) + c(1,15)*exp(-1.0_sp*rcbr*rccl) + c(1,16)*rcbr*exp(-1.0_sp*rcbr*rccl) + &
            & c(1,17)*rccl*exp(-1.0_sp*rcbr*rccl) + c(1,18)*rcbr**2*exp(-1.5_sp*rcbr*rccl) + c(1,19)*rccl**2*exp(- &
            & 3.0_sp*rcbr*rccl)
        do i=2, 12
            vdissoc(i) = c(i,1)*exp(-c(i,2)*(rcbr-c(i,3))) + c(i,4)*exp(-c(i,5)*(rcbr-c(i,6))) + c(i,7)*exp(-c(i,8)* &
                & (rccl- c(i,9))) + c(i,10)*exp(-c(i,11)*(rccl-c(i,12))) + c(i,13)*exp(-c(i,14)*(rcbr-c(i,15)))* exp(- &
                & c(i,16)* (rccl-c(i,17))) + c(i,18)*exp(-c(i,19)*rcbr*rccl) + c(i,20)*(1.e0_wp-exp(-c(i,21)*(rcbr- &
                & c(i,22))))**2 * (1.e0_wp-exp(-c(i,23)*(rccl-c(i,24))))**2
        enddo
        do i=13, 24
            vdissoc(i) = c(i,1)*(1.e0_wp-exp(-c(i,2)*(rcbr-c(i,3))))**2* (1.e0_wp-exp(-c(i,4)*(rccl-c(i,5))))**2 + &
                & c(i,6)* (1.e0_wp+exp(-c(i,7)*(rcbr-c(i,8))))**2* (1.e0_wp+exp(-c(i,9)*(rccl-c(i,10))))**2 + c(i,11)* &
                & (1.e0_wp- exp(-c(i,12)*(rcbr-c(i,13))))**4* (1.e0_wp-exp(-c(i,14)*(rccl-c(i,15))))**4 + c(i,16)* &
                & (1.e0_wp+exp(-c(i,17)*(rcbr-c(i,18))))**4* (1.e0_wp+exp(-c(i,19)*(rccl-c(i,20))))**4 + c(i,21)* &
                & (1.e0_wp-exp(-c(i,22)* (rcbr-c(i,23))))**6* (1.e0_wp-exp(-c(i,24)*(rccl-c(i,25))))**6 + c(i,26)* &
                & (1.e0_wp+exp(-c(i,27)*(rcbr- c(i,28))))**6* (1.e0_wp+exp(-c(i,29)*(rccl-c(i,30))))**6
        enddo
    end subroutine dissociation

    !> @brief Evaluate the MM3 in-plane or out-of-plane bend in a dissociating CH2-halogen fragment.
    function fragment_bend( a, b, csite, dsite, reference, stiffness, projected, status ) result(value)
        real(wp), intent(in) :: a(3), b(3), csite(3), dsite(3), reference, stiffness
        logical, intent(in)  :: projected
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: value, normal(3), unit(3), center(3), angle, height, length
        value = 0.0_wp
        if( status%failed() ) return
        normal = cross_product_3d(a-dsite, csite-dsite)
        length = norm2(normal)
        if( length <= tiny(length) )then
            call status%set(status_invalid_input, 'CH2BrCl fragment bend has a collinear reference plane')
            return
        endif
        unit   = normal/length
        height = dot_product(b-dsite, unit)
        if( projected )then
            center = b-height*unit
            if( min(norm2(a-center), norm2(csite-center)) <= tiny(length) )then
                call status%set(status_invalid_input, 'CH2BrCl projected angle has a zero bond')
                return
            endif
            angle = bond_angle(a, center, csite)
        else
            angle = asin(min(1.0_wp, abs(height)/norm2(b-dsite)))
        endif
        angle = angle*57.29577951308232088_wp-reference
        value = 0.02191418_sp*stiffness*angle**2*(1.0_wp-0.014_sp*angle+5.6_sp*1.e-5_wp*angle**2 -7.0_sp*1.e-7_wp* &
            & angle**3+2.2_sp*1.e-8_wp*angle**4)/23.06035_wp
    end function fragment_bend

    !> @brief Return the released symmetric Hamiltonian in the spin-coupled diabatic basis (eV).
    subroutine matrix_values( x, values, status )
        real(wp), intent(in)  :: x(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: akcaltoev = 23.06035_wp
        integer             :: i, j, k
        real(wp)            :: matrix(24,24), vdissoc(24), vdis(24), ui(24)
        real(wp)            :: akbrccltr, akbrch1tr, akbrch2tr, akclch1tr, akclch2tr, akhchtr, aksbbrccltr
        real(wp)            :: aksbbrch1tr, aksbbrch2tr, aksbclch1tr, aksbclch2tr, brccl, brch1, brch1tr, brch2
        real(wp)            :: brch2tr, clch1, clch1tr, clch2, clch2tr, hch, rcbr, rcbrtr, rccl, rccltr, rch1
        real(wp)            :: rch2, t1, t2, t3, vangang1, vangang10, vangang2, vangang3, vangang4, vangang5
        real(wp)            :: vangang6, vangang7, vangang8, vangang9, vbendbrccl, vbendbrch1, vbendbrch2
        real(wp)            :: vbendclch1, vbendclch2, vbendhch, vinp1pr1, vinp1pr2, vinp2pr1, vinp2pr2, vinp3pr1
        real(wp)            :: vinp3pr2, voop1pr1, voop1pr2, voop2pr1, voop2pr2, voop3pr1, voop3pr2, vrep
        real(wp)            :: vstrbendbrccl, vstrbendbrch1, vstrbendbrch2, vstrbendclch1, vstrbendclch2
        real(wp)            :: vstretchcbrpr1, vstretchcclpr2, vstretchch1, vstretchch2
        values = 0.0_wp
        if( .not.all(ieee_is_finite(x)) )then
            call status%set(status_invalid_input, 'CH2BrCl requires finite Cartesian coordinates')
            return
        endif
        do i=1, 5
            do j=1, i-1
                if( cartesian_distance(x(i,:), x(j,:)) <= tiny(1.0_wp) )then
                    call status%set(status_invalid_input, 'CH2BrCl requires distinct atom positions')
                    return
                endif
            enddo
        enddo
        rcbr  = cartesian_distance(x(2,:), x(1,:))
        rccl  = cartesian_distance(x(2,:), x(3,:))
        rch1  = cartesian_distance(x(2,:), x(4,:))
        rch2  = cartesian_distance(x(2,:), x(5,:))
        brccl = bond_angle(x(1,:), x(2,:), x(3,:))*(180.0_wp/3.1415926536_wp)
        brch1 = bond_angle(x(1,:), x(2,:), x(4,:))*(180.0_wp/3.1415926536_wp)
        brch2 = bond_angle(x(1,:), x(2,:), x(5,:))*(180.0_wp/3.1415926536_wp)
        clch1 = bond_angle(x(3,:), x(2,:), x(4,:))*(180.0_wp/3.1415926536_wp)
        clch2 = bond_angle(x(3,:), x(2,:), x(5,:))*(180.0_wp/3.1415926536_wp)
        hch   = bond_angle(x(4,:), x(2,:), x(5,:))*(180.0_wp/3.1415926536_wp)
        ! Match the ANT asymptote shifts, including the different treatment of state 18.
        call dissociation(rcbr, rccl, vdissoc)
        call dissociation(10.0_wp, rccl, vdis)
        t1          = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(5.e0_wp-rcbr)))
        vdissoc(2)  = vdissoc(2) + (vdis(1) - vdis(2))*t1
        vdissoc(4)  = vdissoc(4) + (vdis(1) - vdis(4))*t1
        vdissoc(6)  = vdissoc(6) + (vdis(1) - vdis(6))*t1
        vdissoc(7)  = vdissoc(7) + (vdis(1) - vdis(7))*t1
        vdissoc(9)  = vdissoc(9) + (vdis(1) - vdis(9))*t1
        vdissoc(11) = vdissoc(11) + (vdis(1) - vdis(11))*t1
        vdissoc(12) = vdissoc(12) + (vdis(1) - vdis(12))*t1
        vdissoc(3)  = vdissoc(3) + (vdis(1) + 0.4569_sp - vdis(3))*t1
        vdissoc(5)  = vdissoc(5) + (vdis(1) + 0.4569_sp - vdis(5))*t1
        vdissoc(8)  = vdissoc(8) + (vdis(1) + 0.4569_sp - vdis(8))*t1
        vdissoc(10) = vdissoc(10) + (vdis(1) + 0.4569_sp - vdis(10))*t1
        vdissoc(14) = vdissoc(14) + (vdis(13) - vdis(14))*t1
        vdissoc(16) = vdissoc(16) + (vdis(13) - vdis(16))*t1
        vdissoc(18) = vdissoc(18) + (vdis(13) - vdis(18))*t1
        vdissoc(19) = vdissoc(19) + (vdis(13) - vdis(19))*t1
        vdissoc(21) = vdissoc(21) + (vdis(13) - vdis(21))*t1
        vdissoc(23) = vdissoc(23) + (vdis(13) - vdis(23))*t1
        vdissoc(24) = vdissoc(24) + (vdis(13) - vdis(24))*t1
        vdissoc(15) = vdissoc(15) + (vdis(13) + 0.4569_sp - vdis(15))*t1
        vdissoc(17) = vdissoc(17) + (vdis(13) +0.4569_sp - vdis(17))*t1
        vdissoc(20) = vdissoc(20) + (vdis(13) +0.4569_sp - vdis(20))*t1
        vdissoc(22) = vdissoc(22) + (vdis(13) +0.4569_sp - vdis(22))*t1
        call dissociation(rcbr, 10.0_wp, vdis)
        t1          = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(5.e0_wp-rccl)))
        vdissoc(2)  = vdissoc(2) + (vdis(1) - vdis(2))*t1
        vdissoc(4)  = vdissoc(4) + (vdis(1) - vdis(4))*t1
        vdissoc(6)  = vdissoc(6) + (vdis(1) - vdis(6))*t1
        vdissoc(7)  = vdissoc(7) + (vdis(1) - vdis(7))*t1
        vdissoc(9)  = vdissoc(9) + (vdis(1) - vdis(9))*t1
        vdissoc(11) = vdissoc(11) + (vdis(1) - vdis(11))*t1
        vdissoc(12) = vdissoc(12) + (vdis(1) - vdis(12))*t1
        vdissoc(3)  = vdissoc(3) + (vdis(1) + 0.1092_sp - vdis(3))*t1
        vdissoc(5)  = vdissoc(5) + (vdis(1) + 0.1092_sp - vdis(5))*t1
        vdissoc(8)  = vdissoc(8) + (vdis(1) + 0.1092_sp - vdis(8))*t1
        vdissoc(10) = vdissoc(10) + (vdis(1) + 0.1092_sp - vdis(10))*t1
        vdissoc(14) = vdissoc(14) + (vdis(13) - vdis(14))*t1
        vdissoc(16) = vdissoc(16) + (vdis(13) - vdis(16))*t1
        vdissoc(13) = vdissoc(13) + (vdis(13) - vdis(13))*t1
        vdissoc(19) = vdissoc(19) + (vdis(13) - vdis(19))*t1
        vdissoc(21) = vdissoc(21) + (vdis(13) - vdis(21))*t1
        vdissoc(23) = vdissoc(23) + (vdis(13) - vdis(23))*t1
        vdissoc(24) = vdissoc(24) + (vdis(13) - vdis(24))*t1
        vdissoc(15) = vdissoc(15) + (vdis(13) + 0.1092_sp - vdis(15))*t1
        vdissoc(17) = vdissoc(17) + (vdis(13) +0.1092_sp - vdis(17))*t1
        vdissoc(20) = vdissoc(20) + (vdis(13) +0.1092_sp - vdis(20))*t1
        vdissoc(22) = vdissoc(22) + (vdis(13) +0.1092_sp - vdis(22))*t1
        vstretchch1 = 71.94_sp * akch1 * (rch1 - rch10)**2 * (1.e0_wp - 2.55_sp*(rch1 - rch10) + (7.e0_wp/12.e0_wp)* &
            & 2.55_sp**2 * (rch1 - rch10)**2)/akcaltoev
        vstretchch2 = 71.94_sp * akch2 * (rch2 - rch20)**2 * (1.e0_wp - 2.55_sp*(rch2 - rch20) + (7.e0_wp/12.e0_wp)* &
            & 2.55_sp**2 * (rch2 - rch20)**2)/akcaltoev
        t2 = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rccl-5.e0_wp)))
        vstretchcbrpr1 = 71.94_sp * pr1akcbr * (rcbr - pr1rcbr0)**2 * (1.e0_wp - 2.55_sp*(rcbr - pr1rcbr0) + (7.e0_wp/ &
            & 12.e0_wp)*2.55_sp**2 * (rcbr - pr1rcbr0)**2)/akcaltoev
        vstretchcbrpr1 = (1.e0_wp - t2) * vstretchcbrpr1
        t3             = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rcbr-5.e0_wp)))
        vstretchcclpr2 = 71.94_sp * pr2akccl * (rccl - pr2rccl0)**2 * (1.e0_wp - 2.55_sp*(rccl - pr2rccl0) + (7.e0_wp/ &
            & 12.e0_wp)*2.55_sp**2 * (rccl - pr2rccl0)**2)/akcaltoev
        vstretchcclpr2 = (1.e0_wp - t3) * vstretchcclpr2
        t1             = exp(-2.0_sp*(rcbr - rcbr0)) *exp(-2.0_sp*(rccl-rccl0))
        akbrccltr      = t1 * akbrccl
        vbendbrccl = 0.021914_sp * akbrccltr * (brccl - brccl0)**2 * (1.e0_wp - 0.014_sp*(brccl - brccl0) + 5.6_sp* &
            & 1.e-5_wp*(brccl - brccl0)**2 - 7.0_sp*1.e-7_wp*(brccl - brccl0)**3 + 2.2_sp*1.e-8_wp* (brccl - brccl0)** &
            & 4)/akcaltoev
        vinp1pr1  = fragment_bend(x(1,:), x(2,:), x(4,:), x(5,:), pr1brch10, pr1akbrch1, .true., status)
        vinp2pr1  = fragment_bend(x(1,:), x(2,:), x(5,:), x(4,:), pr1brch20, pr1akbrch2, .true., status)
        vinp3pr1  = fragment_bend(x(4,:), x(2,:), x(5,:), x(1,:), pr1hch0, pr1akhch, .true., status)
        vinp1pr2  = fragment_bend(x(3,:), x(2,:), x(4,:), x(5,:), pr2clch10, pr2akclch1, .true., status)
        vinp2pr2  = fragment_bend(x(3,:), x(2,:), x(5,:), x(4,:), pr2clch20, pr2akclch2, .true., status)
        vinp3pr2  = fragment_bend(x(4,:), x(2,:), x(5,:), x(3,:), pr2hch0, pr2akhch, .true., status)
        t2        = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rccl-5.e0_wp)))
        t3        = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rcbr-5.e0_wp)))
        vinp1pr1  = (1.e0_wp - t2) * vinp1pr1
        vinp2pr1  = (1.e0_wp - t2) * vinp2pr1
        vinp3pr1  = (1.e0_wp - t2) * vinp3pr1
        vinp1pr2  = (1.e0_wp - t3) * vinp1pr2
        vinp2pr2  = (1.e0_wp - t3) * vinp2pr2
        vinp3pr2  = (1.e0_wp - t3) * vinp3pr2
        voop1pr1  = fragment_bend(x(5,:), x(2,:), x(1,:), x(4,:), 0.0_wp, pr1akoopang1, .false., status)
        voop2pr1  = fragment_bend(x(4,:), x(2,:), x(1,:), x(5,:), 0.0_wp, pr1akoopang2, .false., status)
        voop3pr1  = fragment_bend(x(4,:), x(5,:), x(2,:), x(1,:), 0.0_wp, pr1akoopang3, .false., status)
        voop1pr2  = fragment_bend(x(5,:), x(2,:), x(3,:), x(4,:), 0.0_wp, pr2akoopang1, .false., status)
        voop2pr2  = fragment_bend(x(4,:), x(2,:), x(3,:), x(5,:), 0.0_wp, pr2akoopang2, .false., status)
        voop3pr2  = fragment_bend(x(4,:), x(5,:), x(2,:), x(3,:), 0.0_wp, pr2akoopang3, .false., status)
        t2        = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rccl-5.e0_wp)))
        t3        = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rcbr-5.e0_wp)))
        voop1pr1  = (1.e0_wp - t2) * voop1pr1
        voop2pr1  = (1.e0_wp - t2) * voop2pr1
        voop3pr1  = (1.e0_wp - t2) * voop3pr1
        voop1pr2  = (1.e0_wp - t3) * voop1pr2
        voop2pr2  = (1.e0_wp - t3) * voop2pr2
        voop3pr2  = (1.e0_wp - t3) * voop3pr2
        t1        = exp(-2.0e0_wp*(rcbr-rcbr0)) * exp(-2.0e0_wp*(rccl-rccl0))
        akbrch1tr = akbrch1 * t1
        akbrch2tr = akbrch2 * t1
        vbendbrch1=0.021914_sp*akbrch1tr*(brch1-brch10)**2 * (1.e0_wp - 0.014_sp*(brch1 - brch10) + 5.6_sp*1.e-5_wp* &
            & (brch1 - brch10)**2 - 7.0_sp*1.e-7_wp*(brch1 - brch10)**3 + 2.2_sp*1.e-8_wp* (brch1 - brch10)**4)/ &
            & akcaltoev
        vbendbrch2=0.021914_sp*akbrch2tr*(brch2-brch20)**2 * (1.e0_wp - 0.014_sp*(brch2 - brch20) + 5.6_sp*1.e-5_wp* &
            & (brch2 - brch20)**2 - 7.0_sp*1.e-7_wp*(brch2 - brch20)**3 + 2.2_sp*1.e-8_wp* (brch2 - brch20)**4)/ &
            & akcaltoev
        t1        = exp(-2.0e0_wp*(rcbr-rcbr0)) * exp(-2.0e0_wp*(rccl-rccl0))
        akclch1tr = akclch1 * t1
        akclch2tr = akclch2 * t1
        vbendclch1=0.021914_sp*akclch1tr*(clch1-clch10)**2 * (1.e0_wp - 0.014_sp*(clch1 - clch10) + 5.6_sp*1.e-5_wp* &
            & (clch1 - clch10)**2 - 7.0_sp*1.e-7_wp*(clch1 - clch10)**3 + 2.2_sp*1.e-8_wp* (clch1 - clch10)**4)/ &
            & akcaltoev
        vbendclch2=0.021914_sp*akclch2tr*(clch2-clch20)**2 * (1.e0_wp - 0.014_sp*(clch2 - clch20) + 5.6_sp*1.e-5_wp* &
            & (clch2 - clch20)**2 - 7.0_sp*1.e-7_wp*(clch2 - clch20)**3 + 2.2_sp*1.e-8_wp* (clch2 - clch20)**4)/ &
            & akcaltoev
        t1      = exp(-2.0e0_wp*(rcbr-rcbr0)) * exp(-2.0e0_wp*(rccl-rccl0))
        akhchtr = akhch * t1
        vbendhch = 0.021914_sp * akhchtr * (hch - hch0)**2 * (1.e0_wp - 0.014_sp*(hch - hch0) + 5.6_sp*1.e-5_wp*(hch - &
            & hch0)**2 - 7.0_sp*1.e-7_wp*(hch - hch0)**3 + 2.2_sp*1.e-8_wp* (hch - hch0)**4)/akcaltoev
        t1            = exp(-2.0e0_wp*(rccl-rccl0)) * exp(-2.0e0_wp*(rcbr-rcbr0))
        aksbbrccltr   = aksbbrccl * t1
        vstrbendbrccl = 2.51118_sp*aksbbrccltr*((rcbr - rcbr0) + (rccl - rccl0) )* (brccl - brccl0) / akcaltoev
        t1            = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rccl-5.e0_wp)))
        t2            = exp(-2.0e0_wp*(rcbr-rcbr0))
        aksbbrch1tr   = (aksbbrch1*t1 + (1.e0_wp-t1)*pr1aksbbrch1)*t2
        rcbrtr        = (rcbr0 * t1 + (1.e0_wp-t1)*pr1rcbr0)
        brch1tr       = (brch10 * t1 + (1.e0_wp-t1)*pr1brch10)
        vstrbendbrch1 = 2.51118_sp*aksbbrch1tr*((rcbr - rcbrtr) + (rch1 - rch10) )* (brch1 - brch1tr) / akcaltoev
        aksbbrch2tr   = (aksbbrch2*t1 + (1.e0_wp-t1)*pr1aksbbrch2)*t2
        brch2tr       = (brch20 * t1 + (1.e0_wp-t1)*pr1brch20)
        vstrbendbrch2 = 2.51118_sp*aksbbrch2tr*((rcbr - rcbrtr) + (rch2 - rch20) )* (brch2 - brch2tr) / akcaltoev
        t1            = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rcbr-5.e0_wp)))
        t2            = exp(-2.0e0_wp*(rccl-rccl0))
        aksbclch1tr   = (aksbclch1*t1 + (1.e0_wp-t1)*pr2aksbclch1) * t2
        rccltr        = (rccl0*t1 + (1.e0_wp-t1)*pr2rccl0)
        clch1tr       = (clch10 * t1 + (1.e0_wp-t1)*pr2clch10)
        vstrbendclch1 = 2.51118_sp*aksbclch1tr*((rccl - rccltr) + (rch1 - rch10) )* (clch1 - clch1tr) / akcaltoev
        aksbclch2tr   = (aksbclch2*t1 + (1.e0_wp-t1)*pr2aksbclch2) * t2
        clch2tr       = (clch20 * t1 + (1.e0_wp-t1)*pr2clch20)
        vstrbendclch2 = 2.51118_sp*aksbclch2tr*((rccl - rccltr) + (rch2 - rch20) )* (clch2 - clch2tr) / akcaltoev
        t1            = exp(-2.0e0_wp*(rccl-rccl0)) * exp(-2.0e0_wp*(rcbr-rcbr0))
        vangang1      = -0.021914_sp * akangang1 * (brccl - brccl0)* (brch1 - brch10) / akcaltoev
        vangang1      = vangang1 * t1
        vangang2      = -0.021914_sp * akangang1 * (brccl - brccl0)* (brch2 - brch20) / akcaltoev
        vangang2      = vangang2 * t1
        vangang3      = -0.021914_sp * akangang1 * (brccl - brccl0)* (clch1 - clch10) / akcaltoev
        vangang3      = vangang3 * t1
        vangang4      = -0.021914_sp * akangang1 * (brccl - brccl0)* (clch2 - clch20) / akcaltoev
        vangang4      = vangang4 * t1
        t2            = exp(-2.0e0_wp*(rcbr-rcbr0))
        t1            = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rccl-5.e0_wp)))
        brch1tr       = (brch10 * t1 + (1.e0_wp-t1)*pr1brch10)
        brch2tr       = (brch20 * t1 + (1.e0_wp-t1)*pr1brch20)
        vangang5      = -0.021914_sp * akangang2 * (brch1 - brch1tr)* (brch2 - brch2tr) / akcaltoev
        vangang5      = vangang5 * t2
        t1            = exp(-2.0e0_wp*(rccl-rccl0)) * exp(-2.0e0_wp*(rcbr-rcbr0))
        vangang6      = -0.021914_sp * akangang2 * (brch1 - brch10)* (clch1 - clch10) / akcaltoev
        vangang6      = vangang6 * t1
        vangang7      = -0.021914_sp * akangang2 * (brch1 - brch10)* (clch2 - clch20) / akcaltoev
        vangang7      = vangang7 * t1
        vangang8      = -0.021914_sp * akangang2 * (brch2 - brch20)* (clch1 - clch10) / akcaltoev
        vangang8      = vangang8 * t1
        vangang9      = -0.021914_sp * akangang2 * (brch2 - brch20)* (clch2 - clch20) / akcaltoev
        vangang9      = vangang9 * t1
        t2            = exp(-2.0e0_wp*(rccl-rccl0))
        t1            = 0.5e0_wp*(1.e0_wp - tanh(3.e0_wp*(rcbr-5.0_sp)))
        clch1tr       = (clch10 * t1 + (1.e0_wp-t1)*pr2clch10)
        clch2tr       = (clch20 * t1 + (1.e0_wp-t1)*pr2clch20)
        vangang10     = -0.021914_sp * akangang2 * (clch1 - clch1tr)* (clch2 - clch2tr) / akcaltoev
        vangang10     = vangang10 * t2
        vrep          = 30000.e0_wp *( exp(-8.0_sp*rcbr)/rcbr + exp(-8.0_sp*rccl)/rccl )
        do i=1, 24
            ui(i) = vdissoc(i) + vstretchch1 + vstretchch2 + vbendbrccl + vbendbrch1 + vbendbrch2 + vbendclch1 + &
                & vbendclch2 + vbendhch + vstrbendbrccl + vstrbendbrch1 + vstrbendbrch2 + vstrbendclch1 + &
                & vstrbendclch2 + vangang1 + vangang2 + vangang3 + vangang4 + vangang5 + vangang6 + vangang7 + &
                & vangang8 + vangang9 + vangang10 + vinp1pr1 + vinp2pr1 + vinp3pr1 + vinp1pr2 + vinp2pr2 + vinp3pr2 + &
                & voop1pr1 + voop2pr1 + voop3pr1 + voop1pr2 + voop2pr2 + voop3pr2 + vstretchcbrpr1 + vstretchcclpr2 + &
                & vrep
        enddo
        if( status%failed() ) return
        matrix = 0.0_wp
        do i=1, 24
            matrix(i,i) = ui(i)
        enddo
        do k=1, size(pairs, 2)
            i = pairs(1,k); j = pairs(2,k)
            matrix(i,j) = gaussian(1,k)*exp(-gaussian(2,k)*(rccl-gaussian(4,k))**2) *exp(-gaussian(3,k)*(rcbr- &
                & gaussian(5,k))**2)
            matrix(j,i) = matrix(i,j)
        enddo
        if( .not.all(ieee_is_finite(matrix)) )then
            call status%set(status_numerical_error, 'CH2BrCl Hamiltonian outside the finite fit domain')
            return
        endif
        values = reshape(matrix, [24*24])
    end subroutine matrix_values

    !> @brief Return the ascending spin–orbit eigenvalues of the complete 24-state Hamiltonian.
    subroutine energy_values( x, values, status )
        use chempeslib_linear_algebra, only: symmetric_eigendecomposition
        real(wp), intent(in)  :: x(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: flat(576)
        integer  :: info
        call matrix_values(x, flat, status)
        if( status%failed() ) return
        call symmetric_eigendecomposition(reshape(flat, [24, 24]), values, info=info)
        if( info /= 0 ) call status%set(status_numerical_error, 'CH2BrCl diagonalization failed')
    end subroutine energy_values
end module chempeslib_ch2brcl_vt
