! System:                        PO2
! Functional form:               combined hyperbolic inverse-power representation
! Common name:                   PO2 CHIPR 2023
! Reference:                     G. Chen, Z. Qin, X. Li, and L. Liu,
!                                Atmos. Chem. Phys. 23, 10643-10659 (2023)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable parameters are embedded
! Notes:                         P + O2(X3Sigma-g) <-> O(3P) + PO(X2Pi), PO2(X2A1).

!> @brief Evaluate the global ground-state CHIPR surface for reactive PO2.
module chempeslib_po2_chipr_2023_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    integer, parameter  :: polynomial_coefficient_count                          = 227
    real(wp), parameter :: polynomial_coefficients(polynomial_coefficient_count) = [ &
        -0.15039922008343279458131291903555393e+03_wp, &
        -0.18924924819959045407813391648232937e+03_wp, &
        0.10061143262959127241629175841808319e+05_wp, &
        0.68990189199559797998517751693725586e+05_wp, &
        0.35008516177237484953366219997406006e+05_wp, &
        -0.32706547760698533238610252737998962e+05_wp, &
        -0.55983842944719048682600259780883789e+06_wp, &
        0.11887655133183146826922893524169922e+07_wp, &
        -0.40551451206762627698481082916259766e+07_wp, &
        -0.43554777238958422094583511352539062e+07_wp, &
        -0.31640354275758815929293632507324219e+07_wp, &
        -0.73899861288392916321754455566406250e+06_wp, &
        0.39863201095361229963600635528564453e+07_wp, &
        0.47195802618081800639629364013671875e+08_wp, &
        -0.11316059575081752240657806396484375e+09_wp, &
        0.11131509909644570946693420410156250e+09_wp, &
        0.75219830213952973484992980957031250e+08_wp, &
        0.79555497393760994076728820800781250e+08_wp, &
        0.25694068731404763460159301757812500e+09_wp, &
        0.16814330430663785338401794433593750e+09_wp, &
        -0.18792385802355483174324035644531250e+08_wp, &
        -0.36446305096120186150074005126953125e+08_wp, &
        -0.17263536930811345577239990234375000e+09_wp, &
        -0.20087030369152812957763671875000000e+10_wp, &
        0.18044063844573352336883544921875000e+10_wp, &
        0.26530101447463150024414062500000000e+10_wp, &
        -0.20984391135144870281219482421875000e+10_wp, &
        0.95872136012749958038330078125000000e+09_wp, &
        -0.40551738907283334732055664062500000e+10_wp, &
        -0.70829873057174568176269531250000000e+10_wp, &
        -0.32521251149973936080932617187500000e+10_wp, &
        -0.44566417739906936883926391601562500e+09_wp, &
        -0.46641200408242845535278320312500000e+10_wp, &
        -0.51850092592032938003540039062500000e+10_wp, &
        0.35075293829755020141601562500000000e+10_wp, &
        0.33352751340989694595336914062500000e+10_wp, &
        0.40142144835177111625671386718750000e+10_wp, &
        0.42258696308628387451171875000000000e+11_wp, &
        0.72610147588369607925415039062500000e+10_wp, &
        -0.98268799711548233032226562500000000e+11_wp, &
        0.40374619505021362304687500000000000e+11_wp, &
        -0.65137190796352294921875000000000000e+11_wp, &
        0.54203652618748405456542968750000000e+11_wp, &
        0.36708133143719215393066406250000000e+11_wp, &
        0.94808531549722946166992187500000000e+11_wp, &
        0.32137671189011844635009765625000000e+11_wp, &
        0.25790046551666053771972656250000000e+11_wp, &
        0.14778744172596337890625000000000000e+12_wp, &
        0.73981204373486892700195312500000000e+11_wp, &
        -0.29002145566956715583801269531250000e+10_wp, &
        0.14923995964709192276000976562500000e+11_wp, &
        0.11018545675529035949707031250000000e+12_wp, &
        -0.92825617818357315063476562500000000e+11_wp, &
        -0.11322850188715907287597656250000000e+12_wp, &
        -0.54530529057227951049804687500000000e+11_wp, &
        -0.42193380931544921875000000000000000e+12_wp, &
        -0.84660032392099182128906250000000000e+12_wp, &
        0.12095370731922551269531250000000000e+13_wp, &
        0.60977828604289648437500000000000000e+12_wp, &
        -0.76072741456013403320312500000000000e+12_wp, &
        0.13247226573479619140625000000000000e+13_wp, &
        -0.25086349365969244384765625000000000e+12_wp, &
        -0.78273524165257434082031250000000000e+12_wp, &
        -0.52166452885098248291015625000000000e+12_wp, &
        -0.13797677980066351318359375000000000e+12_wp, &
        -0.61428637649826916503906250000000000e+12_wp, &
        -0.14023315807146374511718750000000000e+12_wp, &
        -0.22310613143345844726562500000000000e+13_wp, &
        -0.41357697227122760009765625000000000e+12_wp, &
        0.11521419779187867736816406250000000e+12_wp, &
        -0.10219601132752954101562500000000000e+13_wp, &
        -0.14066054156377507324218750000000000e+13_wp, &
        0.96789108032278106689453125000000000e+11_wp, &
        0.40586145533856860351562500000000000e+12_wp, &
        -0.14462992889533056640625000000000000e+13_wp, &
        0.13307860136823090820312500000000000e+13_wp, &
        0.21316274963151811523437500000000000e+13_wp, &
        0.41148999873937756347656250000000000e+12_wp, &
        0.10782630200361719970703125000000000e+13_wp, &
        0.15473832313998683593750000000000000e+14_wp, &
        -0.10043380032991767578125000000000000e+14_wp, &
        -0.97296387166473769531250000000000000e+13_wp, &
        0.10136586191987707031250000000000000e+14_wp, &
        -0.16211446046524716796875000000000000e+14_wp, &
        -0.19075862824060339355468750000000000e+13_wp, &
        0.51008341175636718750000000000000000e+13_wp, &
        0.24975087512357124023437500000000000e+13_wp, &
        -0.12892505786390961914062500000000000e+13_wp, &
        0.28510700345994565429687500000000000e+13_wp, &
        0.74585477878474287109375000000000000e+13_wp, &
        0.38970266804020800781250000000000000e+13_wp, &
        0.17944717597586019531250000000000000e+14_wp, &
        -0.49763922950915527343750000000000000e+13_wp, &
        -0.20953226319376103515625000000000000e+13_wp, &
        -0.11524005781934221191406250000000000e+13_wp, &
        0.15720319601187095703125000000000000e+14_wp, &
        0.11935722365012285156250000000000000e+14_wp, &
        0.18055587503551333007812500000000000e+13_wp, &
        0.14764667564177705078125000000000000e+13_wp, &
        0.12397615890184730468750000000000000e+14_wp, &
        -0.35560458075591342773437500000000000e+13_wp, &
        -0.63199400214797304687500000000000000e+13_wp, &
        0.13685036138133914062500000000000000e+14_wp, &
        -0.11629630862225810546875000000000000e+14_wp, &
        -0.24450776953576695312500000000000000e+14_wp, &
        -0.11759906155037465820312500000000000e+13_wp, &
        0.14361644111803193359375000000000000e+14_wp, &
        -0.13512923108855210937500000000000000e+15_wp, &
        0.47805982270120328125000000000000000e+14_wp, &
        0.60293497199422460937500000000000000e+14_wp, &
        0.18004465225370207031250000000000000e+14_wp, &
        -0.80937216457048671875000000000000000e+14_wp, &
        0.13073517320596692187500000000000000e+15_wp, &
        0.25414296731485144531250000000000000e+14_wp, &
        -0.29686326841531527343750000000000000e+14_wp, &
        -0.12062330138139062500000000000000000e+14_wp, &
        0.28986852819837246093750000000000000e+14_wp, &
        -0.67201957674185664062500000000000000e+14_wp, &
        -0.97378461181740097656250000000000000e+13_wp, &
        -0.22745429074522855468750000000000000e+14_wp, &
        -0.18876381206303539062500000000000000e+14_wp, &
        -0.62152875984022132812500000000000000e+14_wp, &
        0.98500952422985812500000000000000000e+14_wp, &
        -0.61251852203794921875000000000000000e+14_wp, &
        0.11038845670554638671875000000000000e+14_wp, &
        -0.13925277260417092187500000000000000e+15_wp, &
        -0.45719369752763710937500000000000000e+14_wp, &
        0.70329490357078390625000000000000000e+14_wp, &
        0.12930290597942187500000000000000000e+14_wp, &
        -0.12531405004088625000000000000000000e+14_wp, &
        -0.85156236026255546875000000000000000e+14_wp, &
        -0.72384917562214484375000000000000000e+14_wp, &
        -0.62517526382337900390625000000000000e+13_wp, &
        -0.58775492911019390625000000000000000e+14_wp, &
        0.62789530910098828125000000000000000e+14_wp, &
        0.55605105872919757812500000000000000e+14_wp, &
        -0.96238913416486984375000000000000000e+14_wp, &
        0.58358832681067835937500000000000000e+14_wp, &
        0.17077892438953081250000000000000000e+15_wp, &
        -0.49821367416390273437500000000000000e+13_wp, &
        -0.12307856534669607812500000000000000e+15_wp, &
        0.59536729077800137500000000000000000e+15_wp, &
        -0.11498475015349715625000000000000000e+15_wp, &
        -0.22037114546776709375000000000000000e+15_wp, &
        -0.10447200112620257812500000000000000e+15_wp, &
        0.34605198587574600000000000000000000e+15_wp, &
        -0.61709185953110525000000000000000000e+15_wp, &
        -0.11550220412552685937500000000000000e+15_wp, &
        0.27638743102192062500000000000000000e+15_wp, &
        -0.27539822070915090625000000000000000e+15_wp, &
        0.16811548499147471875000000000000000e+15_wp, &
        -0.11075969238942700000000000000000000e+15_wp, &
        0.50692928113485900000000000000000000e+15_wp, &
        -0.30898244435670368750000000000000000e+15_wp, &
        0.15814268863452803125000000000000000e+15_wp, &
        0.60819280185404562500000000000000000e+14_wp, &
        -0.73653821389077871093750000000000000e+13_wp, &
        -0.41378711548399275000000000000000000e+15_wp, &
        0.60673799163899500000000000000000000e+15_wp, &
        -0.17546009809796700000000000000000000e+15_wp, &
        0.16706118820994543750000000000000000e+15_wp, &
        0.57259513921031675000000000000000000e+15_wp, &
        -0.33752190793440893750000000000000000e+15_wp, &
        -0.23948077766574246875000000000000000e+15_wp, &
        -0.20894119300592834375000000000000000e+15_wp, &
        0.22192343341928453125000000000000000e+15_wp, &
        0.67183441873667125000000000000000000e+15_wp, &
        -0.64944083222140921875000000000000000e+14_wp, &
        0.26227217033232343750000000000000000e+14_wp, &
        -0.14355654454019878125000000000000000e+15_wp, &
        -0.37242012470837679687500000000000000e+14_wp, &
        0.36071665204652475000000000000000000e+15_wp, &
        0.12773805352907154687500000000000000e+15_wp, &
        0.30163677046841606250000000000000000e+15_wp, &
        -0.40562196727217031250000000000000000e+15_wp, &
        -0.30447277231636181250000000000000000e+15_wp, &
        0.38496329093028593750000000000000000e+15_wp, &
        -0.13615607090324450000000000000000000e+15_wp, &
        -0.66400264013145762500000000000000000e+15_wp, &
        0.45212779828586898437500000000000000e+14_wp, &
        0.29572140149670825000000000000000000e+15_wp, &
        -0.11045539185795787500000000000000000e+16_wp, &
        0.19803248344473478125000000000000000e+15_wp, &
        0.24015562849177406250000000000000000e+15_wp, &
        0.16729990253495212500000000000000000e+15_wp, &
        0.78207926539181265625000000000000000e+14_wp, &
        -0.60985095405531375000000000000000000e+15_wp, &
        0.12265627291409567500000000000000000e+16_wp, &
        0.37718267393182343750000000000000000e+15_wp, &
        -0.13730497607909762500000000000000000e+16_wp, &
        0.15702734142786057500000000000000000e+16_wp, &
        -0.72059129603900025000000000000000000e+15_wp, &
        0.95781802473306093750000000000000000e+14_wp, &
        -0.11921280679069150000000000000000000e+16_wp, &
        0.95297583102605987500000000000000000e+15_wp, &
        0.93676834017374093750000000000000000e+14_wp, &
        -0.10161181724675146250000000000000000e+16_wp, &
        0.62153468579732250000000000000000000e+15_wp, &
        0.35095132935869343750000000000000000e+15_wp, &
        0.36849011250128643750000000000000000e+15_wp, &
        -0.84330194233086975000000000000000000e+15_wp, &
        0.12902869023686721875000000000000000e+15_wp, &
        -0.30961479619896725000000000000000000e+15_wp, &
        -0.69177536376606112500000000000000000e+15_wp, &
        0.10950700238702368750000000000000000e+16_wp, &
        -0.90006894263515087500000000000000000e+15_wp, &
        0.71068438026185937500000000000000000e+15_wp, &
        -0.33566580663919893750000000000000000e+15_wp, &
        -0.98262759657729337500000000000000000e+15_wp, &
        0.13923005903768609375000000000000000e+15_wp, &
        0.11344237823582880000000000000000000e+16_wp, &
        0.65853908880752487500000000000000000e+15_wp, &
        0.42195307376624343750000000000000000e+15_wp, &
        -0.21238084521398615000000000000000000e+16_wp, &
        -0.84000595614684075000000000000000000e+15_wp, &
        -0.44162802078638862500000000000000000e+15_wp, &
        0.11287202865208868750000000000000000e+15_wp, &
        0.14781458119406907500000000000000000e+16_wp, &
        -0.11811539664734587500000000000000000e+15_wp, &
        -0.38227361172261318750000000000000000e+15_wp, &
        -0.12164261850980157500000000000000000e+16_wp, &
        0.81975172577987062500000000000000000e+15_wp, &
        0.71900419528185362500000000000000000e+15_wp, &
        -0.52076576006861087500000000000000000e+15_wp, &
        0.62182235189527835937500000000000000e+14_wp, &
        0.10886756452991636250000000000000000e+16_wp, &
        -0.91755319870027781250000000000000000e+14_wp &
        ]
    real(wp), parameter :: oxygen_basis(6) = [ &
        0.46554846512780856393476369703421369e-1_wp, &
        0.15781332266186996093892958015203476e4_wp, &
        0.86600521547266984256907562667038292e0_wp, &
        0.15671434487167557741971180007567455e-1_wp, &
        0.75306620552818125807759130907470535e-2_wp, &
        0.24162944487366200263522841851226985e1_wp &
        ]
    real(wp), parameter :: phosphorus_oxygen_basis(6) = [ &
        0.30199024226609017668154777425115753e-1_wp, &
        0.19528469604725362387398490682244301e4_wp, &
        0.13895264834385914198833233967889100e1_wp, &
        0.31917781464201189223217625112738460e0_wp, &
        0.61795400375260634007190674310550094e0_wp, &
        0.26363289288580875613376974797574803e1_wp &
        ]
    real(wp), parameter :: oxygen_diatomic_coefficients(18) = [ &
        -0.13300166578940587295415420854283184e-2_wp, &
        0.56542260053978185205258988332843728e-2_wp, &
        -0.21503398249186050222858668234948709e-1_wp, &
        0.24065543388051585660392106547078583e-1_wp, &
        -0.13511335800146701685564565309505269e-1_wp, &
        0.41517883436838418087511115572851850e-2_wp, &
        -0.65481734065055868018040419187286716e-3_wp, &
        0.41380347860898215341367983866049940e-4_wp, &
        0.45153733543889849499919364461675286e2_wp, &
        -0.10780755522621436881536283181048930e2_wp, &
        -0.28076072203793060566567874047905207e2_wp, &
        -0.49407444253879817551933228969573975e5_wp, &
        0.32065767410079465404848519938241225e0_wp, &
        0.78699470552401928902241934338235296e0_wp, &
        0.32007128040061766371948692722071428e0_wp, &
        0.51185205279665002553457497924682684e0_wp, &
        0.22000297224141323049195761996088549e1_wp, &
        0.38045229058726731663497844238008838e0_wp   &
        ]
    real(wp), parameter :: phosphorus_oxygen_diatomic_coefficients(18) = [ &
        -0.13921521885916574978042659083143917e-3_wp, &
        0.21473995577522301744788357780180377e-2_wp, &
        -0.16845647763439872135471375713677844e-1_wp, &
        0.21366229062655790749136741624170099e-1_wp, &
        -0.12967870491261549933947883062046458e-1_wp, &
        0.42994035087634439526449448010225751e-2_wp, &
        -0.73220989714741055616464837640933183e-3_wp, &
        0.49994109376612343588041492692397583e-4_wp, &
        0.46775014834989370626772142713889480e2_wp, &
        -0.16115875271719055206176562933251262e2_wp, &
        -0.24886487600430964306497116922400892e2_wp, &
        0.72332217264324117422802373766899109e3_wp, &
        0.34534300017000890692386860791884828e0_wp, &
        0.65365556855440354322439588941051625e0_wp, &
        0.33804790165236392462944081671594176e0_wp, &
        0.19362918986665169640559724939521402e1_wp, &
        0.24252707779935320786535157822072506e1_wp, &
        0.31197990075241321950016981645603664e0_wp   &
        ]

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,9)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step, p, flat_gradient, evaluation_status)
            if( .not. evaluation_status%failed() )then
                do atom=1, natoms
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                'PO2_CHIPR_2023 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one Cartesian geometry in the CHEMPESLIB electronvolt contract.
    pure subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_internal_coordinates, only: prepare_legacy_triatomic_coordinates
        use chempeslib_status,               only: chempeslib_status_t
        use chempeslib_units,                only: hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distance_jacobian(3,9), distances(3), pair_distances(3)
        if( status%failed() ) return
        call prepare_legacy_triatomic_coordinates(coordinates, pair_distances, distance_jacobian)
        distances = [pair_distances(2), pair_distances(1), pair_distances(3)]
        values(1) = chipr_energy_hartree(distances)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the released CHIPR fit in bohr and hartree.
    pure function chipr_energy_hartree( distances ) result(energy)
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy
        energy = diatomic_energy(distances(1), oxygen_diatomic_coefficients, 64.0_wp) + diatomic_energy(distances(2), &
            & phosphorus_oxygen_diatomic_coefficients, 120.0_wp) + diatomic_energy(distances(3), &
            & phosphorus_oxygen_diatomic_coefficients, 120.0_wp) + three_body_energy(distances)
    end function chipr_energy_hartree

    !> @brief Evaluate one fourth-order contracted CHIPR diatomic term.
    pure function diatomic_energy( distance, coefficients, nuclear_charge_product ) result(energy)
        real(wp), intent(in) :: distance, coefficients(18), nuclear_charge_product
        real(wp)             :: basis_value, energy
        integer              :: order
        basis_value = contracted_basis(distance, coefficients(9:18))
        energy      = 0.0_wp
        do order=1, 8
            energy = energy+nuclear_charge_product*coefficients(order)*basis_value**order/distance
        enddo
    end function diatomic_energy

    !> @brief Evaluate the symmetric AB2 three-body CHIPR expansion.
    pure function three_body_energy( distances ) result(energy)
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, monomial, variables(3)
        integer              :: first_power, second_power, third_power, coefficient, total_order
        variables(1) = contracted_basis(distances(1), oxygen_basis)
        variables(2) = contracted_basis(distances(2), phosphorus_oxygen_basis)
        variables(3) = contracted_basis(distances(3), phosphorus_oxygen_basis)
        coefficient  = 0; energy = 0.0_wp
        do total_order=0, 12
            do first_power=0, total_order
                do second_power=0, total_order-first_power
                    third_power = total_order-first_power-second_power
                    if( total_order == first_power .or. total_order == second_power .or. &
                        total_order == third_power ) cycle
                    if( second_power > third_power ) cycle
                    coefficient = coefficient+1
                    monomial = 0.5_wp*variables(1)**first_power* ( variables(2)**second_power*variables(3)** &
                        & third_power + variables(2)**third_power*variables(3)**second_power)
                    energy = energy+polynomial_coefficients(coefficient)*monomial
                enddo
            enddo
        enddo
        energy = energy*repulsive_damping(distances)
    end function three_body_energy

    !> @brief Evaluate one contracted hyperbolic-secant basis.
    pure function contracted_basis( distance, coefficients ) result(value)
        real(wp), intent(in) :: distance, coefficients(:)
        real(wp)             :: gamma, reference, value
        integer              :: basis_order, term
        basis_order = (size(coefficients)-2)/2
        reference   = coefficients(2*basis_order+1)
        value       = 0.0_wp
        do term=1, basis_order-1
            gamma = coefficients(basis_order+term)
            value = value+coefficients(term)/cosh(gamma* ( distance-coefficients(2*basis_order+2)*reference**(term-1)))
        enddo
        term  = basis_order
        gamma = coefficients(basis_order+term)
        value = value+coefficients(term)*(tanh(0.2_wp*distance)/distance)**6 /cosh(gamma* ( distance-coefficients(2* &
            & basis_order+2)*reference**(term-1)))
    end function contracted_basis

    !> @brief Suppress the fitted three-body term at unphysically short distances.
    pure function repulsive_damping( distances ) result(value)
        real(wp), intent(in) :: distances(3)
        real(wp)             :: value
        value = product(0.5_wp*(1.0_wp+tanh(100.0_wp*(distances-0.5_wp))))**10
    end function repulsive_damping
end module chempeslib_po2_chipr_2023_pes

!> @brief Expose PO2_CHIPR_2023 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_po2_chipr_2023_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
