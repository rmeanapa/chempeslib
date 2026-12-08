! System:                        CNH
! Functional form:               VQZANO+ corrected Morse-Legendre expansion
! Common name:                   HCN-HNC VQZANO+
! Reference:                     T. van Mourik et al., J. Chem. Phys. 115, 3706 (2001), doi:10.1063/1.1383586
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; the ExoMol DVR3D coefficients are embedded
! Notes:                         1H-12C-14N. Cosine +1 is linear H-C-N. Public units are angstrom and eV.

!> @brief Evaluate the corrected VQZANO+ ground-state HCN/HNC isomerization surface.
module chempeslib_cnh_vqzanoplus_2001_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! Isotopic masses from the original HCN/jobs/dvr.job, in unified atomic mass units.
    real(wp), parameter :: cn_masses(2) = [12.0_wp, 14.003074002_wp]
    ! Conversion and angular center used to parameterize the published corrections.
    real(wp), parameter :: fit_wavenumbers_per_hartree = 219474.624_wp
    real(wp), parameter :: morph_angle_radians         = 3.1415927_wp
    real(wp), parameter :: fit_coefficient(252)        = [ &
        & 0.1494042105e+00_wp, 0.2179006487e+00_wp, -0.3273920417e+00_wp, 0.8351497054e+00_wp, &
        & -0.6619144082e+00_wp, 0.4599713087e+00_wp, -0.2738662958e+00_wp, -0.4440119743e+01_wp, &
        & 0.1109277630e+02_wp, -0.1395244884e+02_wp, 0.1101296234e+02_wp, -0.7263133526e+01_wp, &
        & 0.2224483967e+01_wp, -0.5673184395e+00_wp, -0.1196408272e+02_wp, 0.3286537933e+02_wp, &
        & -0.3404040527e+02_wp, 0.2647031593e+02_wp, -0.1024488163e+02_wp, 0.4328814983e+01_wp, &
        & 0.6302400827e+00_wp, -0.1281658459e+02_wp, 0.3501254654e+02_wp, -0.2787051392e+02_wp, &
        & 0.2416838074e+02_wp, -0.3077708721e+01_wp, 0.2183263779e+01_wp, 0.2461140633e+01_wp, &
        & -0.5094871998e+01_wp, 0.1759796333e+02_wp, -0.7992774963e+01_wp, 0.1048842525e+02_wp, &
        & 0.2663014174e+01_wp, 0.9967646599e+00_wp, 0.2099469662e+01_wp, -0.7037402391e+00_wp, &
        & 0.3279056072e+01_wp, -0.3060762286e+00_wp, 0.1875680566e+01_wp, 0.9339466095e+00_wp, &
        & 0.2784251571e+00_wp, 0.6579222083e+00_wp, 0.4796701431e+01_wp, -0.1318006039e+02_wp, &
        & 0.1348409176e+02_wp, -0.1195808506e+02_wp, 0.6425770760e+01_wp, -0.2491237164e+01_wp, &
        & 0.6074722409e+00_wp, -0.7898491383e+01_wp, 0.2515898132e+02_wp, -0.2228882599e+02_wp, &
        & 0.2319293022e+02_wp, -0.7300096512e+01_wp, 0.4186582088e+01_wp, 0.1468366385e+01_wp, &
        & -0.5053308105e+02_wp, 0.1144061890e+03_wp, -0.1330410309e+03_wp, 0.8062403107e+02_wp, &
        & -0.4143428802e+02_wp, 0.5329541683e+01_wp, -0.1057870984e+01_wp, -0.6028519058e+02_wp, &
        & 0.1080324249e+03_wp, -0.1445681915e+03_wp, 0.5222629547e+02_wp, -0.3854883575e+02_wp, &
        & -0.6430528164e+01_wp, -0.2470804155e+00_wp, -0.2972009659e+02_wp, 0.2486521339e+02_wp, &
        & -0.6844873810e+02_wp, -0.2519468404e-01_wp, -0.2420088196e+02_wp, -0.9852017403e+01_wp, &
        & 0.1558390141e+01_wp, -0.5004767895e+01_wp, -0.3438580275e+01_wp, -0.1220398617e+02_wp, &
        & -0.2258141041e+01_wp, -0.8132832527e+01_wp, -0.3991177797e+01_wp, 0.1252798915e+01_wp, &
        & 0.2080360413e+02_wp, -0.4752796173e+02_wp, 0.6023006439e+02_wp, -0.4397934341e+02_wp, &
        & 0.2710381699e+02_wp, -0.9402210236e+01_wp, 0.3134345770e+01_wp, -0.1111633492e+02_wp, &
        & 0.1177921772e+02_wp, -0.3666366196e+02_wp, 0.1091868973e+02_wp, -0.2032316589e+02_wp, &
        & -0.1134070456e+00_wp, -0.3911679745e+01_wp, -0.1083814926e+03_wp, 0.2490106964e+03_wp, &
        & -0.2849703674e+03_wp, 0.1854083252e+03_wp, -0.1098742905e+03_wp, 0.3372972488e+02_wp, &
        & -0.1911353683e+02_wp, -0.9813106537e+02_wp, 0.2571860962e+03_wp, -0.2505248108e+03_wp, &
        & 0.1899570007e+03_wp, -0.1025988770e+03_wp, 0.2444090652e+02_wp, -0.2244192505e+02_wp, &
        & -0.4234691143e+01_wp, 0.8552397156e+02_wp, -0.4999621201e+02_wp, 0.1141592178e+03_wp, &
        & -0.4533333969e+02_wp, -0.1452669501e+01_wp, -0.1024097919e+02_wp, 0.1400469303e+02_wp, &
        & 0.2283895761e+00_wp, 0.5921393037e+00_wp, 0.3907504272e+02_wp, -0.9498566628e+01_wp, &
        & -0.6402152061e+01_wp, -0.4512357712e+00_wp, 0.1556770229e+02_wp, -0.4285261154e+02_wp, &
        & 0.3758481216e+02_wp, -0.2836553383e+02_wp, 0.5195811749e+01_wp, -0.2380146027e+01_wp, &
        & -0.2525846958e+01_wp, -0.6172574234e+02_wp, 0.1954359741e+03_wp, -0.1905524139e+03_wp, &
        & 0.1957860260e+03_wp, -0.9298155975e+02_wp, 0.5106489563e+02_wp, -0.1235393524e+02_wp, &
        & -0.2260525818e+03_wp, 0.6543347168e+03_wp, -0.5629700317e+03_wp, 0.5343278198e+03_wp, &
        & -0.2099469452e+03_wp, 0.1321243896e+03_wp, -0.1978376007e+02_wp, -0.1678566437e+03_wp, &
        & 0.5674368286e+03_wp, -0.4264934082e+03_wp, 0.5247149048e+03_wp, -0.1254009094e+03_wp, &
        & 0.1368169861e+03_wp, -0.1946393394e+02_wp, 0.6929652691e+01_wp, 0.1203537521e+03_wp, &
        & -0.1582188873e+03_wp, 0.2871345215e+03_wp, -0.1572170830e+02_wp, 0.5963705826e+02_wp, &
        & -0.9650691986e+01_wp, 0.3750868607e+02_wp, -0.1728201675e+02_wp, -0.4348765564e+02_wp, &
        & 0.8167091370e+02_wp, 0.7986162663e+01_wp, 0.3591517687e+01_wp, -0.1310849667e+01_wp, &
        & -0.8493385315e+01_wp, 0.2844993019e+02_wp, -0.3800553131e+02_wp, 0.4474219894e+02_wp, &
        & -0.2850215530e+02_wp, 0.1646527290e+02_wp, -0.3970207691e+01_wp, -0.1542687836e+03_wp, &
        & 0.3372832642e+03_wp, -0.4464781494e+03_wp, 0.2951505432e+03_wp, -0.1816697998e+03_wp, &
        & 0.5316984558e+02_wp, -0.6686333179e+01_wp, -0.3925593567e+03_wp, 0.6971489258e+03_wp, &
        & -0.9502923584e+03_wp, 0.4538467407e+03_wp, -0.3279503174e+03_wp, 0.6674200439e+02_wp, &
        & -0.5604239941e+01_wp, -0.3418550720e+03_wp, 0.4356850586e+03_wp, -0.8969200439e+03_wp, &
        & 0.2099159241e+03_wp, -0.2829770813e+03_wp, 0.5536326981e+02_wp, -0.5499388218e+01_wp, &
        & -0.6700291443e+02_wp, 0.1543539429e+02_wp, -0.4875061340e+03_wp, 0.2664015007e+02_wp, &
        & -0.1126098557e+03_wp, 0.2384203148e+02_wp, -0.3890762568e+01_wp, 0.2440213394e+02_wp, &
        & -0.5005599213e+02_wp, -0.1430028381e+03_wp, 0.8150361061e+01_wp, -0.6253750801e+01_wp, &
        & 0.1309172034e+01_wp, -0.1360354185e+01_wp, -0.1142237091e+02_wp, 0.3025738716e+02_wp, &
        & -0.3869804764e+02_wp, 0.3254767227e+02_wp, -0.1961404419e+02_wp, 0.7705432892e+01_wp, &
        & -0.2599303424e+00_wp, -0.7386426544e+02_wp, 0.2132664490e+03_wp, -0.1990179596e+03_wp, &
        & 0.1671524963e+03_wp, -0.6041564560e+02_wp, 0.1448185158e+02_wp, 0.1541442037e+01_wp, &
        & -0.1405283356e+03_wp, 0.4659133911e+03_wp, -0.2857222900e+03_wp, 0.2609895935e+03_wp, &
        & -0.6865476227e+02_wp, 0.1467753887e+02_wp, 0.5323611736e+01_wp, -0.6710372162e+02_wp, &
        & 0.4675559082e+03_wp, -0.1301919403e+03_wp, 0.1887061920e+03_wp, -0.4263847733e+02_wp, &
        & 0.1578407860e+02_wp, 0.6043389320e+01_wp, 0.4931479263e+02_wp, 0.2340046234e+03_wp, &
        & -0.2837063980e+02_wp, 0.7166375732e+02_wp, -0.9170268059e+01_wp, 0.9936111450e+01_wp, &
        & 0.2666974306e+01_wp, 0.4050671005e+02_wp, 0.5192458344e+02_wp, -0.1643330765e+02_wp, &
        & 0.1117124939e+02_wp, 0.3955295801e+01_wp, 0.1787165642e+01_wp, 0.7089445740e-01_wp ]
    real(wp), parameter :: adiabatic_coefficient(60) = [ &
        & 61300.7135899e0_wp, 895.886162423e0_wp, -70565.8990549e0_wp, 4773.9817209e0_wp, &
        & 8856.65590136e0_wp, -80797.3926551e0_wp, -1682.1616785e0_wp, 92565.9091745e0_wp, &
        & -5602.42892746e0_wp, -9198.09369058e0_wp, 35939.9687435e0_wp, 929.150781931e0_wp, &
        & -40169.8574301e0_wp, 2130.09338513e0_wp, 2704.67838662e0_wp, -5313.95221068e0_wp, &
        & -157.566257215e0_wp, 5780.36035164e0_wp, -260.350322598e0_wp, -167.44015843e0_wp, &
        & -55370.316994e0_wp, 4754.39164204e0_wp, 83030.3122802e0_wp, -8281.26766355e0_wp, &
        & -26969.0665816e0_wp, 74094.2408883e0_wp, -5925.76456913e0_wp, -110370.495912e0_wp, &
        & 10527.0804951e0_wp, 34834.6549419e0_wp, -33001.6947725e0_wp, 2471.70897939e0_wp, &
        & 48649.3467107e0_wp, -4437.80010694e0_wp, -14790.4934647e0_wp, 4887.37761221e0_wp, &
        & -345.374981145e0_wp, -7117.25664686e0_wp, 620.415816354e0_wp, 2062.69994319e0_wp, &
        & 12554.0937029e0_wp, -1936.70511436e0_wp, -21736.5239009e0_wp, 2472.52194725e0_wp, &
        & 9092.30843229e0_wp, -16808.5214793e0_wp, 2498.58479994e0_wp, 29077.903879e0_wp, &
        & -3205.61349595e0_wp, -12071.3921973e0_wp, 7489.67926539e0_wp, -1077.32941536e0_wp, &
        & -12914.6546977e0_wp, 1383.34822742e0_wp, 5304.19453882e0_wp, -1109.80874249e0_wp, &
        & 155.135287705e0_wp, 1905.01555022e0_wp, -198.680122409e0_wp, -771.435653363e0_wp ]
    real(wp), parameter :: relativistic_coefficient(80) = [ &
        & -0.0805585205815292e0_wp, 0.0950673303720766e0_wp, -0.253364906126069e0_wp, -0.084129451710227e0_wp, &
        & -0.0745419772100667e0_wp, 0.0477227356064123e0_wp, -0.130026022694324e0_wp, 0.335629886457965e0_wp, &
        & 0.107905706720457e0_wp, 0.0993733461559782e0_wp, -0.0237612599129882e0_wp, 0.0595297964464055e0_wp, &
        & -0.149509867823676e0_wp, -0.0460734392042994e0_wp, -0.0439643487346239e0_wp, 0.00388436986158473e0_wp, &
        & -0.00906898001283882e0_wp, 0.0221602015192701e0_wp, 0.0065691932071385e0_wp, 0.00645621168784551e0_wp, &
        & 0.0266090487964399e0_wp, -0.115552391578968e0_wp, 0.252922948126617e0_wp, 0.0870075200551087e0_wp, &
        & 0.0506809331899964e0_wp, -0.041492313771614e0_wp, 0.156584563160005e0_wp, -0.332335667002259e0_wp, &
        & -0.111669707104665e0_wp, -0.06770235689405e0_wp, 0.0220056679462455e0_wp, -0.0710958741686161e0_wp, &
        & 0.146735654274853e0_wp, 0.047768960584727e0_wp, 0.0298863818957252e0_wp, -0.00375993578145236e0_wp, &
        & 0.0107485671294735e0_wp, -0.021583118481192e0_wp, -0.00682587066702194e0_wp, -0.00437935957298068e0_wp, &
        & -0.0131085901581377e0_wp, 0.0460835147852451e0_wp, -0.0826635630451006e0_wp, -0.0312833158935659e0_wp, &
        & -0.00904915849992159e0_wp, 0.0193658221974871e0_wp, -0.0618956123071639e0_wp, 0.107774673538991e0_wp, &
        & 0.040184308696244e0_wp, 0.0123015451000135e0_wp, -0.00973451656341789e0_wp, 0.0278651342014908e0_wp, &
        & -0.0471541574047327e0_wp, -0.0172250650594388e0_wp, -0.00546984649469844e0_wp, 0.001602231058765e0_wp, &
        & -0.00418032677019256e0_wp, 0.00687897584843289e0_wp, 0.00246635113824095e0_wp, 0.000805450828032454e0_wp, &
        & 0.00229338173792963e0_wp, -0.00610190383854349e0_wp, 0.00863846660156985e0_wp, 0.00393643841031911e0_wp, &
        & 0.000202814342030121e0_wp, -0.00323246774517316e0_wp, 0.00812760212687042e0_wp, -0.011178025856714e0_wp, &
        & -0.00505844398525825e0_wp, -0.000330146921869386e0_wp, 0.00154631457145571e0_wp, -0.0036279978431523e0_wp, &
        & 0.00484658611284714e0_wp, 0.00217108938922934e0_wp, 0.000160901000351014e0_wp, -0.000244921320434022e0_wp, &
        & 0.000539999643014766e0_wp, -0.000700947801549237e0_wp, -0.000311210335395826e0_wp, -2.53086031415751e-5_wp ]

    contains

    !> @brief Return the VQZANO+ energy and optional numerical Cartesian gradient in eV and eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(cartesian_energy, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Map C,N,H Cartesian coordinates to the isotopologue-specific Jacobi fit.
    subroutine cartesian_energy( coordinates, values, status )
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: cn, radius, cosine
        logical  :: valid
        values = 0.0_wp
        if( status%failed() ) return
        call rigid_diatom_jacobi_coordinates(coordinates([3,1,2],:), cn_masses, radius, cosine, valid)
        cn = cartesian_distance(coordinates(1,:), coordinates(2,:))*angstrom_to_bohr
        if( .not. valid .or. radius <= epsilon(1.0_wp)*cn )then
            call status%set(status_invalid_input, 'Undefined CN axis or H at the CN center of mass')
            return
        endif
        values(1) = potential_hartree(cn, radius, cosine)*hartree_to_electronvolt
    end subroutine cartesian_energy

    !> @brief Apply the critical-point maps, HNC morphing, energy patches and additive corrections.
    pure function potential_hartree( cn, radius, jacobi_cosine ) result(energy)
        use chempeslib_special_functions, only: associated_legendre_polynomial
        real(wp), intent(in) :: cn, radius, jacobi_cosine
        real(wp), parameter  :: path(0:4) = [2.06021279535746_wp, 0.206149293036705_wp, 1.38850960996447_wp, &
            & -0.0678082821258994_wp, -0.412935160444408_wp]
        real(wp), parameter :: morph(0:8) = [-0.000303673553151895_wp, 0.00435465925587477_wp, 0.00402462914869603_wp, &
            & 0.0139187573949336_wp, 0.0416697727891190_wp, 0.0264801392783952_wp, -0.0216034082004957_wp, &
            & -0.0493168970474053_wp, -0.0297172762227854_wp]
        real(wp), parameter :: radius_cutoff(5) = [6.5_wp, 6.0_wp, 5.5_wp, 5.0_wp, 4.8_wp]
        real(wp), parameter :: cosine_cutoff(5) = [0.35_wp, 0.30_wp, 0.23173_wp, 0.12945_wp, -0.12944_wp]
        real(wp)            :: energy, angle, bend, cosine, legendre(0:6), mapped_cn, mapped_radius, path_radius
        real(wp)            :: shift, cn_eq, radius_eq, beta_radius, cn_morse, radius_morse, patch_radius
        integer             :: i, j, k, index
        logical             :: apply_wall
        angle         = acos(jacobi_cosine)
        bend          = sin(angle)+0.131325005_wp*sin(2.0_wp*angle)
        mapped_cn     = cn+0.001635_wp+0.0018646949949_wp*bend**4
        mapped_radius = radius+0.002205_wp-0.014287178436_wp*bend**4
        angle         = angle+0.0105990601023_wp*bend**16
        cosine        = cos(angle)
        patch_radius  = 2.113058664103_wp+cosine*0.1544661511693_wp+cosine*cosine*0.9706585547594_wp
        apply_wall    = cn <= 1.7_wp .or. cn >= 3.5_wp .or. radius <= 1.0_wp .or. radius >= 7.0_wp
        apply_wall    = apply_wall .or. (cosine <= 0.969_wp .and. cosine > 0.071_wp .and. radius <= patch_radius-0.8_wp)
        apply_wall    = apply_wall .or. any(radius >= radius_cutoff .and. cosine <= cosine_cutoff)
        if( apply_wall )then
            energy = 100.0_wp
        else
            path_radius = 0.0_wp
            do j=0, 4
                path_radius = path_radius+path(j)*cosine**j
            enddo
            shift = 0.0_wp
            do i=0, 2
                do j=0, 2
                    shift = shift+morph(3*i+j)*(mapped_radius-path_radius)**i*cosine**j
                enddo
            enddo
            mapped_radius = mapped_radius+shift*exp(-(0.6_wp*(acos(cosine)-morph_angle_radians))**6)
            radius_eq     = 3.30884099158515088_wp-2.45634163220171997_wp*cosine-1.0989512458800641_wp*cosine**2 + &
                & 0.88049730604354981_wp*cosine**2*mapped_cn
            cn_eq        = 2.253505169974654_wp-0.891025354333305986_wp*cosine+2.22802201493595842_wp*cosine**2
            beta_radius  = 0.833894529530727957_wp-0.0635504047336145489_wp*cosine+0.284315972604355038_wp*cosine**2
            radius_morse = 1.0_wp-exp(-beta_radius*((mapped_radius-radius_eq)/radius_eq))
            cn_morse     = 1.0_wp-exp(-1.66063327384055204_wp*((mapped_cn-cn_eq)/cn_eq))
            do k=0, 6
                legendre(k) = associated_legendre_polynomial(k, 0, cosine)
            enddo
            energy = 0.0_wp
            index  = 0
            do i=0, 5
                do j=0, 5
                    do k=0, 6
                        index  = index+1
                        energy = energy+fit_coefficient(index)*radius_morse**i*cn_morse**j*legendre(k)
                    enddo
                enddo
            enddo
            bend   = sin(angle)+0.131325005_wp*sin(2.0_wp*angle)
            energy = energy-1.2381427e-7_wp*(atan(15.0_wp*(angle-1.2_wp))+1.5708_wp)+1.2115228e-4_wp*bend**16
        endif
        energy = energy-4.250289e-5_wp
        energy = energy+correction(relativistic_coefficient, 0.0472411971073_wp, cn, radius, cosine)
        energy = energy+correction(adiabatic_coefficient, -840.6019631_wp, cn, radius, cosine)/ &
            & fit_wavenumbers_per_hartree
    end function potential_hartree

    !> @brief Sum a published correction in powers of H-CN radius, CN distance and mapped angle cosine.
    pure function correction( coefficient, offset, cn, radius, cosine ) result(value)
        real(wp), intent(in) :: coefficient(:), offset, cn, radius, cosine
        real(wp)             :: value
        integer              :: i, j, k, index
        value = offset; index = 0
        do i=0, size(coefficient)/20-1
            do j=0, 3
                do k=0, 4
                    index = index+1
                    value = value+coefficient(index)*radius**i*cn**j*cosine**k
                enddo
            enddo
        enddo
    end function correction
end module chempeslib_cnh_vqzanoplus_2001_pes

!> @brief Expose CNH_VQZANOplus_2001 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_cnh_vqzanoplus_2001_pes, only: evaluate
    use chempeslib_kinds,                   only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
