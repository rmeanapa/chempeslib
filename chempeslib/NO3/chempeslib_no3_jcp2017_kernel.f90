! QuantumModelLib revision: 64d14d724dc5c5fc6350c837d93c3b2c35bca4ee
! Released two-state NO3 E'' diabatic model used in J. Chem. Phys. 146, 034303 (2017).

!> @brief Provide the immutable two-state NO3 vibronic-coupling kernel.
module chempeslib_no3_jcp2017_kernel
    use chempeslib_constants,      only: PI
    use chempeslib_kinds,          only: wp
    use chempeslib_linear_algebra, only: symmetric_eigendecomposition
    implicit none
    private
    public :: evaluate_no3_diabatic_hartree
    integer, parameter  :: iref   = 1
    real(wp), parameter :: e0ref  = -0.279402540e3_wp+0.279544420e3_wp
    real(wp), parameter :: e0rho  = 0.0800000000_wp
    real(wp), parameter :: p(337) = [ &
        & -0.123440260e+00_wp, 0.231012750e+01_wp, -0.131815690e+01_wp, &
        & 0.505372680e+01_wp, -0.202745100e+02_wp, 0.123400003e+00_wp, &
        & 0.556995241e+00_wp, 0.505947070e+01_wp, -0.840552473e+02_wp, &
        & 0.303348770e+01_wp, 0.915482720e+00_wp, 0.597447070e+01_wp, &
        & 0.129964090e+01_wp, 0.923982010e+01_wp, 0.123400003e+00_wp, &
        & 0.537126740e+01_wp, -0.528341500e+01_wp, 0.662076740e+02_wp, &
        & 0.833679770e+01_wp, 0.286309010e+02_wp, 0.123400003e+00_wp, &
        & -0.304431280e+01_wp, 0.748191810e+01_wp, -0.448249980e+01_wp, &
        & 0.206854010e+02_wp, -0.172197980e+02_wp, -0.642527480e+02_wp, &
        & 0.565738800e+02_wp, 0.303284550e+02_wp, 0.302292120e+02_wp, &
        & 0.792999760e+02_wp, -0.711077690e+02_wp, 0.575018080e+02_wp, &
        & -0.347775870e+02_wp, 0.930777310e+01_wp, -0.145823480e+02_wp, &
        & 0.520607240e+03_wp, -0.123662040e+04_wp, 0.125896900e+04_wp, &
        & -0.681959190e+03_wp, 0.181199110e+03_wp, -0.419560080e+03_wp, &
        & 0.105702100e+04_wp, -0.607165880e+03_wp, -0.640175490e+03_wp, &
        & 0.701414450e+03_wp, 0.237988350e+03_wp, -0.595329960e+03_wp, &
        & 0.202039810e+03_wp, -0.872841948e+01_wp, -0.409836740e+00_wp, &
        & 0.801472910e+01_wp, 0.526269750e+02_wp, 0.227930150e+02_wp, &
        & -0.349545650e+02_wp, 0.380465090e+02_wp, -0.744954770e+02_wp, &
        & 0.959469230e+01_wp, 0.123400003e+00_wp, -0.531160440e+01_wp, &
        & -0.872510030e+01_wp, 0.254766890e+02_wp, 0.545690110e+03_wp, &
        & -0.234308810e+03_wp, -0.676611530e+01_wp, -0.131862020e+04_wp, &
        & 0.385114210e+00_wp, -0.162871150e+03_wp, 0.123400003e+00_wp, &
        & -0.487582430e-01_wp, -0.493363570e-01_wp, 0.493413080e+00_wp, &
        & -0.786792930e+00_wp, 0.148580440e+01_wp, 0.275701800e+01_wp, &
        & -0.235189530e+01_wp, 0.147278820e+02_wp, 0.123400003e+00_wp, &
        & -0.238514350e+00_wp, 0.297004000e+00_wp, -0.120273480e+00_wp, &
        & 0.191271270e+01_wp, -0.226871020e+01_wp, -0.114691680e+02_wp, &
        & -0.897240320e+02_wp, 0.147408570e+02_wp, 0.123400003e+00_wp, &
        & -0.624627310e+00_wp, 0.984178850e-02_wp, -0.212520820e+01_wp, &
        & -0.127773090e+01_wp, 0.408838780e+01_wp, 0.310835790e+01_wp, &
        & -0.787746700e+01_wp, 0.572379100e+01_wp, -0.883120710e-01_wp, &
        & -0.845179740e+01_wp, -0.923696170e+01_wp, 0.150396360e+02_wp, &
        & 0.129763030e+02_wp, -0.127820180e+02_wp, 0.724479130e+01_wp, &
        & -0.226340140e+02_wp, 0.193995670e+02_wp, -0.101918030e+02_wp, &
        & 0.120124630e+03_wp, -0.195995920e+02_wp, -0.821429710e+01_wp, &
        & -0.146887710e+02_wp, -0.731600850e+02_wp, 0.673921420e+02_wp, &
        & 0.150943880e+02_wp, -0.867078970e+01_wp, 0.147406530e+03_wp, &
        & -0.260872930e+02_wp, -0.840659750e+03_wp, 0.504515730e+03_wp, &
        & 0.621689150e+03_wp, -0.524583500e+03_wp, -0.382318100e+02_wp, &
        & 0.201076520e+03_wp, -0.733776780e+02_wp, -0.296733560e+02_wp, &
        & -0.211305860e+03_wp, -0.382490340e+03_wp, (0.626682910e+03_wp+0.648222640e+03_wp)/2.0_wp, &
        & (0.626682910e+03_wp+0.648222640e+03_wp)/2.0_wp, 0.510189060e+02_wp, -0.300347270e+03_wp, &
        & -0.131928350e+04_wp, -0.902324530e+01_wp, -0.121951920e+01_wp, &
        & 0.617623300e+03_wp, 0.307972350e+03_wp, -0.228997370e+02_wp, &
        & -0.163914390e+03_wp, -0.169780300e+00_wp, 0.125500700e+01_wp, &
        & 0.482992570e+00_wp, 0.317988550e+01_wp, -0.436770420e+01_wp, &
        & 0.356941810e+00_wp, 0.900703840e+01_wp, -0.282621440e+02_wp, &
        & -0.137130480e+02_wp, 0.604692600e+01_wp, -0.276681540e+02_wp, &
        & -0.564288980e+02_wp, 0.279994500e+02_wp, -0.750562690e+02_wp, &
        & -0.802644670e+02_wp, 0.511596150e+02_wp, -0.274657630e+02_wp, &
        & 0.885353980e+02_wp, 0.203854730e+00_wp, 0.343485190e+01_wp, &
        & 0.115761950e+01_wp, -0.108960670e+02_wp, 0.810512110e+01_wp, &
        & -0.149700950e+01_wp, -0.632516450e+02_wp, -0.182788980e+03_wp, &
        & -0.607637350e+02_wp, 0.796587110e+02_wp, -0.325214470e+02_wp, &
        & 0.246171810e+03_wp, -0.139468350e+02_wp, 0.659294940e+03_wp, &
        & -0.142032340e+01_wp, 0.418184160e+03_wp, 0.151015790e+00_wp, &
        & -0.796880880e+01_wp, 0.217108089e+00_wp, -0.232760231e+02_wp, &
        & 0.269121775e+03_wp, -0.365601790e+03_wp, 0.245177337e+02_wp, &
        & 0.737181669e+02_wp, 0.230068180e+04_wp, -0.919786868e+03_wp, &
        & 0.203758567e+01_wp, 0.125347943e+02_wp, -0.240018368e+02_wp, &
        & 0.315636912e+02_wp, -0.586391234e+03_wp, -0.541519483e+02_wp, &
        & 0.541543516e+02_wp, -0.110047897e+01_wp, -0.984270831e+01_wp, &
        & 0.176431382e+02_wp, 0.619129772e+03_wp, -0.309888310e+02_wp, &
        & 0.516577868e+03_wp, 0.763453420e+03_wp, 0.476767245e+00_wp, &
        & 0.396602201e+00_wp, -0.157742464e+02_wp, -0.345412065e+02_wp, &
        & 0.106966811e+02_wp, 0.685088030e+03_wp, 0.673178507e+03_wp, &
        & -0.106366340e+04_wp, -0.332883674e+04_wp, 0.481034455e+04_wp, &
        & -0.189700034e+02_wp, 0.152614812e+03_wp, -0.709471913e+03_wp, &
        & 0.126748116e+03_wp, -0.240266010e+03_wp, 0.148598985e+04_wp, &
        & 0.115713133e+04_wp, -0.897094470e+03_wp, -0.834863905e+03_wp, &
        & 0.545372351e+02_wp, 0.317678018e+03_wp, 0.899708039e+02_wp, &
        & 0.461995866e+03_wp, -0.657237461e+03_wp, -0.129355471e+04_wp, &
        & -0.139661058e+03_wp, -0.189084040e+03_wp, -0.209609912e+02_wp, &
        & 0.312119590e+02_wp, -0.875470382e+02_wp, -0.578320555e+02_wp, &
        & 0.819108852e+01_wp, 0.120109292e+03_wp, 0.207725902e+03_wp, &
        & -0.220092259e+03_wp, -0.219373924e+03_wp, -0.104377843e+04_wp, &
        & 0.188456908e+03_wp, -0.187745233e+02_wp, 0.115501296e+03_wp, &
        & -0.680341930e+02_wp, 0.135039895e+03_wp, -0.286175591e+03_wp, &
        & -0.150033749e+02_wp, 0.642889917e+03_wp, 0.496437690e+01_wp, &
        & 0.579415330e+01_wp, 0.819178020e+00_wp, -0.641777110e+01_wp, &
        & 0.162797280e+03_wp, -0.180520690e+03_wp, -0.536904030e+03_wp, &
        & 0.604811650e+03_wp, 0.284787840e+03_wp, -0.135967270e+03_wp, &
        & 0.153868400e+02_wp, -0.240188550e+03_wp, 0.314345890e+03_wp, &
        & 0.664042750e+03_wp, -0.120296430e+04_wp, 0.296121720e+03_wp, &
        & -0.123934530e+03_wp, -0.652689590e+02_wp, 0.147837820e+04_wp, &
        & -0.532670070e+04_wp, -0.202987460e+04_wp, 0.272007950e+04_wp, &
        & 0.454035570e+04_wp, -0.174507240e+04_wp, 0.259475430e+03_wp, &
        & 0.640285120e+03_wp, -0.489340180e+01_wp, -0.180109170e+01_wp, &
        & 0.214753300e+02_wp, -0.103364920e+02_wp, 0.336812050e+01_wp, &
        & 0.331311770e+01_wp, -0.184333060e+02_wp, 0.363236360e+02_wp, &
        & -0.733841910e+02_wp, 0.733114270e+02_wp, -0.103140980e+03_wp, &
        & 0.643779480e+02_wp, -0.300323700e+03_wp, 0.116331260e+02_wp, &
        & 0.333795200e+03_wp, 0.151003270e+02_wp, -0.294676480e+02_wp, &
        & 0.137832210e+02_wp, -0.150401300e+02_wp, 0.128243380e+03_wp, &
        & 0.515344760e+03_wp, -0.104975170e+04_wp, 0.696065160e+03_wp, &
        & -0.850704770e+02_wp, 0.552233050e+03_wp, -0.126727650e+03_wp, &
        & 0.553415220e+03_wp, -0.532309150e+02_wp, -0.112746260e+04_wp, &
        & 0.186326010e+03_wp, -0.364935110e+03_wp, 0.207343810e+03_wp, &
        & -0.293492870e+03_wp, -0.922632000e+01_wp, -0.199198270e+03_wp, &
        & 0.302964050e+03_wp, -0.278387770e+03_wp, 0.140546710e+03_wp, &
        & 0.529782740e+03_wp, -0.273028890e+03_wp, -0.149698510e+03_wp, &
        & -0.142095790e+04_wp, 0.748850490e+03_wp, 0.925607750e+03_wp, &
        & -0.460069010e+03_wp, -0.206325460e+03_wp, 0.857738680e-02_wp, &
        & 0.0_wp, 0.000000000e+00_wp, 0.109055120e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.696349180e-01_wp, &
        & 0.000000000e+00_wp, 0.281557390e+00_wp, -0.827685040e-01_wp, &
        & 0.156327730e-01_wp, -0.416376780e-03_wp, 0.630990090e-04_wp, &
        & 0.000000000e+00_wp, 0.750000000e+00_wp, 0.000000000e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.000000000e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.000000000e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.953536010e+01_wp, &
        & 0.103373110e+01_wp ]
    integer, parameter :: pst(2,30) = reshape([ &
        & 1, 6, 7, 3, 10, 6, 16, 6, &
        & 22, 28, 50, 10, 60, 10, 70, 9, &
        & 79, 9, 88, 49, 137, 18, 155, 18, &
        & 173, 4, 177, 4, 181, 7, 188, 7, &
        & 195, 2, 197, 8, 205, 15, 220, 3, &
        & 223, 3, 226, 7, 233, 7, 240, 26, &
        & 266, 46, 312, 1, 313, 1, 314, 11, &
        & 325, 11, 336, 2 ], [2, 30])
    real(wp), parameter :: tmc_a(21) = [ &
        & 0.000000000e+00_wp, 0.10905512_wp, 0.000000000e+00_wp, &
        & 0.0_wp, 0.069634918_wp, 0.000000000e+00_wp, &
        & 0.281557390e+00_wp, -0.827685040e-01_wp, 0.156327730e-01_wp, &
        & -0.416376780e-03_wp, 0.630990090e-04_wp, 0.000000000e+00_wp, &
        & 0.750000000e+00_wp, 0.000000000e+00_wp, 0.000000000e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.000000000e+00_wp, &
        & 0.000000000e+00_wp, 0.000000000e+00_wp, 0.000000000e+00_wp ]
    type :: tmc_t
    integer  :: npoly(2)
    real(wp) :: a(21)
    end type tmc_t
    type :: transform_coordinates_t
    real(wp) :: phi_ref, le_ref, beta_ref
    end type transform_coordinates_t
    type :: acoord_vjt_vee_t
    real(wp) :: pa(8), pb(4)
    real(wp) :: va(6), vb(6), wa(9), wb(9), za(9), zb(9)
    real(wp) :: vee(28), wee(49), zee(49)
    end type acoord_vjt_vee_t
    type(tmc_t), parameter :: tmc = tmc_t([5, 5], tmc_a)
    type(transform_coordinates_t), parameter :: transform_coordinates = transform_coordinates_t( &
        & 2.0_wp*PI/3.0_wp, 2.344419_wp, 0.5_wp*PI)

    contains

    !> @brief Evaluate the released NO3 diabatic matrix.
    subroutine evaluate_no3_diabatic_hartree( x, vdia )
        implicit none
        real (kind=wp), intent(in)    :: x(0:3,3)  ! DML erreur x(0-3,3)
        real (kind=wp), intent(inout) :: vdia(2,2)
        integer                       :: itemp
        real (kind=wp)                :: qinter(7), e, damp
        real (kind=wp)                :: eref, w, z, damplow
        real (kind=wp)                :: dum
        real (kind=wp)                :: eloworder(2,2), vloworder(2), uloworder(2,2)
        type(acoord_vjt_vee_t), target  :: avv
        real(kind=wp), pointer :: pa(:), pb(:)
        real(kind=wp), pointer :: va(:), vb(:)
        real(kind=wp), pointer :: wa(:), wb(:)
        real(kind=wp), pointer :: za(:), zb(:)
        real(kind=wp), pointer :: vee(:), wee(:), zee(:)
        pa => avv%pa
        pb => avv%pb
        va => avv%va
        vb => avv%vb
        wa => avv%wa
        wb => avv%wb
        za => avv%za
        zb => avv%zb
        vee => avv%vee
        wee => avv%wee
        zee => avv%zee
        call qml_no3_trans_coord(x, qinter)
        e    = 0.0_wp
        damp = exp(-abs(p(pst(1,26))*qinter(7)))       !damping of pure umbrella mode
        call qml_no3_vwzprec(qinter, avv)
        itemp          = 0
        eref           = p(pst(1,27))
        dum            = pa(1) * p(pst(1,1))+pa(2) * p(pst(1,1)+1)
        eref           = eref+dum
        dum            = pb(1) * p(pst(1,2))
        eref           = eref+dum*damp
        dum            = p(pst(1,3)) * va(1)
        eref           = eref + dum
        dum            = p(pst(1,4)) * vb(1)
        eref           = eref + dum
        dum            = (p(pst(1,6))*pa(1)*va(1))
        eref           = eref + dum
        dum            = (p(pst(1,7))*pa(1)*vb(1))
        eref           = eref + dum
        dum            = p(pst(1,13))*pb(1)*va(1)
        eref           = eref + dum*damp
        dum            = p(pst(1,14))*pb(1)*vb(1)
        eref           = eref + dum*damp
        dum            = p(pst(1,17)) * pa(1) * pb(1)
        eref           = eref + dum*damp
        dum            = p(pst(1,5)) * vee(1)
        eref           = eref + dum
        dum            = p(pst(1,18)) * pb(1) * vee(1)
        eref           = eref + dum*damp
        dum            = (p(pst(1,20)) * pa(1) * pb(1) * va(1))
        eref           = eref + dum*damp
        dum            = (p(pst(1,21)) * pa(1) * pb(1) * vb(1))
        eref           = eref + dum*damp
        dum            = p(pst(1,24)) * pa(1) * vee(1)
        eref           = eref + dum
        eloworder(1,1) = eref
        eloworder(2,2) = eref
        dum            = p(pst(1,8)) * wa(1)
        w              = dum
        dum            = p(pst(1,8)) * za(1)
        z              = dum
        dum            = p(pst(1,9)) * wb(1)
        w              = w+dum
        dum            = p(pst(1,9)) * zb(1)
        z              = z+dum
        dum            = p(pst(1,10)) * wee(1)
        w              = w+dum
        dum            = p(pst(1,10)) * zee(1)
        z              = z+dum
        dum            = p(pst(1,11))*pa(1)*wa(1)
        w              = w+dum
        dum            = p(pst(1,11))*pa(1)*za(1)
        z              = z+dum
        dum            = p(pst(1,12))*pa(1)*wb(1)
        w              = w+dum
        dum            = p(pst(1,12))*pa(1)*zb(1)
        z              = z+dum
        dum            = p(pst(1,15)) * pb(1) * wa(1)
        w              = w+dum*damp
        dum            = p(pst(1,15)) * pb(1) * za(1)
        z              = z+dum*damp
        dum            = p(pst(1,16)) * pb(1) * wb(1)
        w              = w+dum*damp
        dum            = p(pst(1,16)) * pb(1) * zb(1)
        z              = z+dum*damp
        dum            = p(pst(1,19)) * pb(1) * wee(1)
        w              = w+dum*damp
        dum            = p(pst(1,19)) * pb(1) * zee(1)
        z              = z+dum*damp
        dum            = p(pst(1,22)) * pa(1) * pb(1) *wa(1)
        w              = w+dum*damp
        dum            = p(pst(1,22)) * pa(1) * pb(1) *za(1)
        z              = z+dum*damp
        dum            = p(pst(1,23)) * pa(1) * pb(1) *wb(1)
        w              = w+dum*damp
        dum            = p(pst(1,23)) * pa(1) * pb(1) *zb(1)
        z              = z+dum*damp
        dum            = p(pst(1,25)) * pa(1) * wee(1)
        w              = w+dum     !*damp
        dum            = p(pst(1,25)) * pa(1) * zee(1)
        z              = z+dum     !*damp
        eloworder(1,1) = eloworder(1,1) + w
        eloworder(2,2) = eloworder(2,2) - w
        eloworder(1,2) = z
        eloworder(2,1) = z
        call symmetric_eigendecomposition(eloworder, vloworder, uloworder)
        dum = (vloworder(1)-e0ref)/e0rho        !shift energy to onset
        if( dum < 0.0_wp )then
            damplow = 1.0_wp
        elseif( dum > 1.0_wp )then
            damplow = 0.0_wp
        else
            damplow = 1.0_wp - dum**2 * (2.0_wp - dum**2)
        endif
        call qml_no3_epolynom(dum, p(pst(1,1):), pst(2,1), avv)
        e = dum
        call qml_no3_epolynom2(dum, p(pst(1,2):), pst(2,2), avv)
        e = e+dum*damp
        call qml_no3_evjt6a(dum, p(pst(1,3):), pst(2,3), avv)
        e = e + dum
        call qml_no3_evjt6b(dum, p(pst(1,4):), pst(2,4), avv)
        e = e + dum
        call qml_no3_evcoup_e1a(dum, p(pst(1,6):), pst(2,6), avv)  ! e-a coupling 1. e mode
        e = e + dum
        call qml_no3_evcoup_e2a(dum, p(pst(1,7):), pst(2,7), avv)  ! e-a coupling 2. e mode
        e = e + dum
        call qml_no3_evcoup_e1a2(dum, p(pst(1,13):), pst(2,13), avv) !  coupling with asym. str.
        e = e + dum*damp
        call qml_no3_evcoup_e2a2(dum, p(pst(1,14):), pst(2,14), avv) !  coupling with asym. bend
        e = e + dum*damp
        call qml_no3_evcoup_aa(dum, p(pst(1,17):), pst(2,17), avv)    !  coupling of a1 and a2
        e = e + dum*damp
        call qml_no3_evcoup_ee(dum, p(pst(1,5):), pst(2,5), avv)        ! e-e coupling
        e = e + dum
        call qml_no3_evcoup_eea2(dum, p(pst(1,18):), pst(2,18), avv)        !  e-e-a2 coupling
        e = e + dum*damp
        call qml_no3_evcoup_e1aa2(dum, p(pst(1,20):), pst(2,20), avv)  !  e-a1-a2 coupling (asym. stretch)
        e = e + dum*damp
        call qml_no3_evcoup_e2aa2(dum, p(pst(1,21):), pst(2,21), avv)  !  e-a1-a2 coupling (asym. bend)
        e = e + dum*damp
        call qml_no3_evcoup_eea1(dum, p(pst(1,24):), pst(2,24), avv)        !  e-e-a1 coupling
        e = e + dum
        w = 0.0_wp
        call qml_no3_ewjt6a(dum, p(pst(1,8):), pst(2,8), avv)
        w = dum
        call qml_no3_ewjt6b(dum, p(pst(1,9):), pst(2,9), avv)
        w = w+dum
        call qml_no3_ewcoup_ee(dum, p(pst(1,10):), pst(2,10), avv)
        w = w+dum
        call qml_no3_ewcoup_e1a(dum, p(pst(1,11):), pst(2,11), avv)
        w = w+dum
        call qml_no3_ewcoup_e2a(dum, p(pst(1,12):), pst(2,12), avv)
        w = w+dum
        call qml_no3_ewcoup_e1a2(dum, p(pst(1,15):), pst(2,15), avv)
        w = w+dum*damp
        call qml_no3_ewcoup_e2a2(dum, p(pst(1,16):), pst(2,16), avv)
        w = w+dum*damp
        call qml_no3_ewcoup_eea2(dum, p(pst(1,19):), pst(2,19), avv)
        w = w+dum*damp
        call qml_no3_ewcoup_e1aa2(dum, p(pst(1,22):), pst(2,22), avv)
        w = w+dum*damp
        call qml_no3_ewcoup_e2aa2(dum, p(pst(1,23):), pst(2,23), avv)
        w = w+dum*damp
        call qml_no3_ewcoup_eea1(dum, p(pst(1,25):), pst(2,25), avv)
        w = w+dum     !*damp
        z = 0.0_wp
        call qml_no3_ezjt6a(dum, p(pst(1,8):), pst(2,8), avv)
        z = dum
        call qml_no3_ezjt6b(dum, p(pst(1,9):), pst(2,9), avv)
        z = z+dum
        call qml_no3_ezcoup_ee(dum, p(pst(1,10):), pst(2,10), avv)
        z = z+dum
        call qml_no3_ezcoup_e1a(dum, p(pst(1,11):), pst(2,11), avv)
        z = z+dum
        call qml_no3_ezcoup_e2a(dum, p(pst(1,12):), pst(2,12), avv)
        z = z+dum
        call qml_no3_ezcoup_e1a2(dum, p(pst(1,15):), pst(2,15), avv)
        z = z+dum*damp
        call qml_no3_ezcoup_e2a2(dum, p(pst(1,16):), pst(2,16), avv)
        z = z+dum*damp
        call qml_no3_ezcoup_eea2(dum, p(pst(1,19):), pst(2,19), avv)
        z = z+dum*damp
        call qml_no3_ezcoup_e1aa2(dum, p(pst(1,22):), pst(2,22), avv)
        z = z+dum*damp
        call qml_no3_ezcoup_e2aa2(dum, p(pst(1,23):), pst(2,23), avv)
        z = z+dum*damp
        call qml_no3_ezcoup_eea1(dum, p(pst(1,25):), pst(2,25), avv)
        z         = z+dum     !*damp
        vdia(1,1) = eloworder(1,1)+damplow*(e+w)
        vdia(2,2) = eloworder(2,2)+damplow*(e-w)
        vdia(1,2) = eloworder(1,2)+damplow*z
        vdia(2,1) = eloworder(1,2)+damplow*z
    end subroutine evaluate_no3_diabatic_hartree

    !> @brief Evaluate QML_NO3_ff for the NO3 vibronic model.
    subroutine qml_no3_ff( x, ii, f )
        implicit none
        real (kind=wp), intent(in)    :: x
        integer, intent(in)           :: ii
        real (kind=wp), intent(inout) :: f
        integer                       :: i
        real (kind=wp)                :: r, gaus, poly, skew
        r    = x-tmc%a(1)
        skew = 0.5_wp * tmc%a(3) *(tanh(tmc%a(4)*(r-tmc%a(6))) + 1.0_wp)
        gaus = exp(-tmc%a(5)*r**2)
        poly = 0.0_wp
        do i=0, tmc%npoly(ii)-1
            poly = poly+tmc%a(7+i)*r**i
        enddo
        f = tmc%a(2)  + skew + gaus*poly
    end subroutine qml_no3_ff

    !> @brief Evaluate QML_NO3_Epolynom for the NO3 vibronic model.
    subroutine qml_no3_epolynom( polynom, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: polynom
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        polynom = sum( avv%pa(3:j) * p(3:j) )
    end subroutine qml_no3_epolynom

    !> @brief Evaluate QML_NO3_Epolynom2 for the NO3 vibronic model.
    subroutine qml_no3_epolynom2( polynom2, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: polynom2
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        polynom2 = sum( avv%pb(2:j) * p(2:j) )
    end subroutine qml_no3_epolynom2

    !> @brief Evaluate QML_NO3_Evjt6a for the NO3 vibronic model.
    subroutine qml_no3_evjt6a( vjt6a, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vjt6a
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        vjt6a = sum(p(2:j)*avv%va(2:j))
    end subroutine qml_no3_evjt6a

    !> @brief Evaluate QML_NO3_Evjt6b for the NO3 vibronic model.
    subroutine qml_no3_evjt6b( vjt6b, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vjt6b
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        vjt6b = sum(p(2:j)*avv%vb(2:j))
    end subroutine qml_no3_evjt6b

    !> @brief Evaluate QML_NO3_Ewjt6a for the NO3 vibronic model.
    subroutine qml_no3_ewjt6a( wjt6a, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wjt6a
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        wjt6a = sum(p(2:j)*avv%wa(2:j))
    end subroutine qml_no3_ewjt6a

    !> @brief Evaluate QML_NO3_Ewjt6b for the NO3 vibronic model.
    subroutine qml_no3_ewjt6b( wjt6b, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wjt6b
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        wjt6b = sum(p(2:j)*avv%wb(2:j))
    end subroutine qml_no3_ewjt6b

    !> @brief Evaluate QML_NO3_Ezjt6a for the NO3 vibronic model.
    subroutine qml_no3_ezjt6a( zjt6a, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zjt6a
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        zjt6a = sum(p(2:j)*avv%za(2:j))
    end subroutine qml_no3_ezjt6a

    !> @brief Evaluate QML_NO3_Ezjt6b for the NO3 vibronic model.
    subroutine qml_no3_ezjt6b( zjt6b, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zjt6b
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        zjt6b = sum(p(2:j)*avv%zb(2:j))
    end subroutine qml_no3_ezjt6b

    !> @brief Evaluate QML_NO3_Evcoup_ee for the NO3 vibronic model.
    subroutine qml_no3_evcoup_ee( vcoup_ee, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_ee
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        vcoup_ee = sum(p(2:j)*avv%vee(2:j))
    end subroutine qml_no3_evcoup_ee

    !> @brief Evaluate QML_NO3_Ewcoup_ee for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_ee( wcoup_ee, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_ee
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        wcoup_ee = sum(p(2:j)*avv%wee(2:j))
    end subroutine qml_no3_ewcoup_ee

    !> @brief Evaluate QML_NO3_Ezcoup_ee for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_ee( zcoup_ee, p, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_ee
        real (kind=wp), intent(in)    :: p(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in)    :: avv
        zcoup_ee = sum(p(2:j)*avv%zee(2:j))
    end subroutine qml_no3_ezcoup_ee

    !> @brief Evaluate QML_NO3_Evcoup_e1a for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e1a( vcoup_e1a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e1a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 10
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), va(:)
        pa => avv%pa
        va => avv%va
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        vcoup_e1a = p(1)*pa(1)*va(1)
        vcoup_e1a = vcoup_e1a + p(2)*pa(1)*va(2)+p(3)*pa(2)*va(1)
        vcoup_e1a = vcoup_e1a + p(4)*pa(1)*va(3)+p(5)*pa(2)*va(2) + p(6)*pa(3)*va(1)
        vcoup_e1a = vcoup_e1a + p(7)*pa(1)*va(4) + p(8)*pa(2)*va(3) + p(9)*pa(3)*va(2) + p(10)*pa(4)*va(1)
    end subroutine qml_no3_evcoup_e1a

    !> @brief Evaluate QML_NO3_Evcoup_e2a for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e2a( vcoup_e2a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e2a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 10
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), vb(:)
        pa => avv%pa
        vb => avv%vb
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        vcoup_e2a = p(1)*pa(1)*vb(1)
        vcoup_e2a = vcoup_e2a + p(2)*pa(1)*vb(2)+p(3)*pa(2)*vb(1)
        vcoup_e2a = vcoup_e2a + p(4)*pa(1)*vb(3) + p(5)*pa(2)*vb(2) + p(6)*pa(3)*vb(1)
        vcoup_e2a = vcoup_e2a + p(7)*pa(1)*vb(4) + p(8)*pa(2)*vb(3) + p(9)*pa(3)*vb(2) + p(10)*pa(4)*vb(1)
    end subroutine qml_no3_evcoup_e2a

    !> @brief Evaluate QML_NO3_Ewcoup_e1a for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e1a( wcoup_e1a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e1a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 18
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), wa(:)
        pa => avv%pa
        wa => avv%wa
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        wcoup_e1a = p(1)*pa(1)*wa(1)
        wcoup_e1a = wcoup_e1a + p(2)*pa(1)*wa(2) + p(3)*pa(2)*wa(1)
        wcoup_e1a = wcoup_e1a + p(4)*pa(1)*wa(3) + p(5)*pa(2)*wa(2) + p(6)*pa(3)*wa(1)
        wcoup_e1a = wcoup_e1a + p(7)*pa(4)*wa(1) + p(8)*pa(3)*wa(2) + p(9)*pa(2)*wa(3) + p(10)*pa(1)*wa(4) + p(11)* &
            & pa(1)* wa(5)
        wcoup_e1a = wcoup_e1a + p(12)*pa(5)*wa(1)+p(13)*pa(4)*wa(2) + p(14)*pa(3)*wa(3) + p(15)*pa(2)*wa(4)+p(16)* &
            & pa(2)* wa(5) + pa(1)*(p(17)*wa(6)+p(18)*wa(7))
    end subroutine qml_no3_ewcoup_e1a

    !> @brief Evaluate QML_NO3_Ewcoup_e2a for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e2a( wcoup_e2a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e2a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 18
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), wb(:)
        pa => avv%pa
        wb => avv%wb
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        wcoup_e2a = p(1)*pa(1)*wb(1)
        wcoup_e2a = wcoup_e2a +(p(2)*pa(1)*wb(2)+p(3)*pa(2)*wb(1))   !/ fact(3)
        wcoup_e2a=wcoup_e2a +(p(4)*pa(1)*wb(3)+p(5)*pa(2)*wb(2)               &
            & + p(6)*pa(3)*wb(1))   !/ fact(4)
        wcoup_e2a = wcoup_e2a                                                         &
            & + (p(7)*pa(4)*wb(1) + p(8)*pa(3)*wb(2)                               &
            & + p(9)*pa(2)*wb(3)+p(10)*pa(1)*wb(4)                                 &
            & + p(11)*pa(1)*wb(5))  !/ fact(5)
        wcoup_e2a = wcoup_e2a + p(12)*pa(5)*wb(1)+p(13)*pa(4)*wb(2) +p(14)*pa(3)*wb(3) + p(15)*pa(2)*wb(4)+p(16)* &
            & pa(2)* wb(5) + pa(1)*(p(17)*wb(6)+p(18)*wb(7))
    end subroutine qml_no3_ewcoup_e2a

    !> @brief Evaluate QML_NO3_Ezcoup_e1a for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e1a( zcoup_e1a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e1a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 18
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), za(:)
        pa => avv%pa
        za => avv%za
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        zcoup_e1a = p(1)*pa(1)*za(1)
        zcoup_e1a = zcoup_e1a+ (p(2)*pa(1)*za(2) + p(3)*pa(2)*za(1))   !/ fact(3)
        zcoup_e1a=zcoup_e1a + (p(4)*pa(1)*za(3) + p(5)*pa(2)*za(2)            &
            & + p(6)*pa(3)*za(1))   !/ fact(4)
        zcoup_e1a=zcoup_e1a + (p(7)*pa(4)*za(1) + p(8)*pa(3)*za(2)            &
            & +p(9)*pa(2)*za(3)+p(10)*pa(1)*za(4)                                  &
            & +p(11)*pa(1)*za(5))  !/ fact(5)
        zcoup_e1a = zcoup_e1a + p(12)*pa(5)*za(1)+p(13)*pa(4)*za(2) +p(14)*pa(3)*za(3) + p(15)*pa(2)*za(4)+p(16)* &
            & pa(2)* za(5) + pa(1)*(p(17)*za(6)+p(18)*za(7))
    end subroutine qml_no3_ezcoup_e1a

    !> @brief Evaluate QML_NO3_Ezcoup_e2a for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e2a( zcoup_e2a, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e2a
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 18
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), zb(:)
        pa => avv%pa
        zb => avv%zb
        p(:)      = 0.0_wp
        p(2:j)    = par(2:j)
        zcoup_e2a = p(1)*pa(1)*zb(1)
        zcoup_e2a = zcoup_e2a +(p(2)*pa(1)*zb(2) + p(3)*pa(2)*zb(1))   !/ fact(3)
        zcoup_e2a = zcoup_e2a + (p(4)*pa(1)*zb(3) + p(5)*pa(2)*zb(2) + p(6)*pa(3)*zb(1))   !/ fact(4)
        zcoup_e2a=zcoup_e2a + (p(7)*pa(4)*zb(1) + p(8)*pa(3)*zb(2)            &
            & +p(9)*pa(2)*zb(3)+p(10)*pa(1)*zb(4) +p(11)*pa(1)*zb(5))  !/ fact(5)
        zcoup_e2a = zcoup_e2a + p(12)*pa(5)*zb(1)+p(13)*pa(4)*zb(2) +p(14)*pa(3)*zb(3) + p(15)*pa(2)*zb(4)+p(16)* &
            & pa(2)* zb(5) + pa(1)*(p(17)*zb(6)+p(18)*zb(7))
    end subroutine qml_no3_ezcoup_e2a

    !> @brief Evaluate QML_NO3_Evcoup_aa for the NO3 vibronic model.
    subroutine qml_no3_evcoup_aa( vcoup_aa, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_aa
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 6
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:)
        pa => avv%pa
        pb => avv%pb
        p(:)     = 0.0_wp
        p(2:j)   = par(2:j)
        vcoup_aa = p(1) * pa(1) * pb(1)
        vcoup_aa = vcoup_aa + p(2) * pa(2) * pb(1)
        vcoup_aa = vcoup_aa + p(3) * pa(1) * pb(2) + p(4) * pa(3) * pb(1)
        vcoup_aa = vcoup_aa + p(5) * pa(2) * pb(2) + p(6) * pa(4) * pb(1)
    end subroutine qml_no3_evcoup_aa

    !> @brief Evaluate QML_NO3_Evcoup_e1a2 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e1a2( vcoup_e1a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e1a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 9
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: va(:), pb(:)
        va => avv%va
        pb => avv%pb
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        vcoup_e1a2 = p(1)*pb(1)*va(1)
        vcoup_e1a2 = vcoup_e1a2 + p(2)*pb(1)*va(2)
        vcoup_e1a2 = vcoup_e1a2 + p(3)*pb(1)*va(3) + p(4)*pb(2)*va(1)
        vcoup_e1a2 = vcoup_e1a2 + p(5)*pb(1)*va(4) + p(6)*pb(2)*va(2)
        vcoup_e1a2 = vcoup_e1a2 + p(7)*pb(1)*va(5) + p(8)*pb(1)*va(6) + p(9)*pb(2)*va(3)
    end subroutine qml_no3_evcoup_e1a2

    !> @brief Evaluate QML_NO3_Evcoup_e2a2 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e2a2( vcoup_e2a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e2a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 9
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: vb(:), pb(:)
        vb => avv%vb
        pb => avv%pb
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        vcoup_e2a2 = p(1)*pb(1)*vb(1)
        vcoup_e2a2 = vcoup_e2a2 + p(2)*pb(1)*vb(2)
        vcoup_e2a2 = vcoup_e2a2 + p(3)*pb(1)*vb(3) + p(4)*pb(2)*vb(1)
        vcoup_e2a2 = vcoup_e2a2 + p(5)*pb(1)*vb(4) + p(6)*pb(2)*vb(2)
        vcoup_e2a2 = vcoup_e2a2 + p(7)*pb(1)*vb(5) + p(8)*pb(1)*vb(6) + p(9)*pb(2)*vb(3)
    end subroutine qml_no3_evcoup_e2a2

    !> @brief Evaluate QML_NO3_Ewcoup_e1a2 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e1a2( wcoup_e1a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e1a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 14
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: wa(:), pb(:)
        wa => avv%wa
        pb => avv%pb
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        wcoup_e1a2 = p(1) * pb(1) * wa(1)
        wcoup_e1a2 = wcoup_e1a2 + p(2) * pb(1) * wa(2)
        wcoup_e1a2 = wcoup_e1a2 + p(3) * pb(2) * wa(1) + p(4) * pb(1) * wa(3)
        wcoup_e1a2 = wcoup_e1a2 + p(5) * pb(2) * wa(2) + p(6) * pb(1) * wa(4) + p(7) * pb(1) * wa(5)
        wcoup_e1a2 = wcoup_e1a2 + p(8) * pb(1) * wa(6) + p(9) * pb(1) * wa(7) + p(10)* pb(2) * wa(3)
        wcoup_e1a2 = wcoup_e1a2 + p(11) * pb(1) * wa(8) + p(12) * pb(1) * wa(9) + p(13) * pb(2) * wa(4) + p(14) * &
            & pb(2) * wa(5)
    end subroutine qml_no3_ewcoup_e1a2

    !> @brief Evaluate QML_NO3_Ewcoup_e2a2 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e2a2( wcoup_e2a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e2a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 14
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: wb(:), pb(:)
        wb => avv%wb
        pb => avv%pb
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        wcoup_e2a2 = p(1) * pb(1) * wb(1)
        wcoup_e2a2 = wcoup_e2a2 + p(2) * pb(1) * wb(2)
        wcoup_e2a2 = wcoup_e2a2 + p(3) * pb(2) * wb(1) + p(4) * pb(1) * wb(3)
        wcoup_e2a2 = wcoup_e2a2 + p(5) * pb(2) * wb(2) + p(6) * pb(1) * wb(4) + p(7) * pb(1) * wb(5)
        wcoup_e2a2 = wcoup_e2a2 + p(8) * pb(1) * wb(6) + p(9) * pb(1) * wb(7) + p(10)* pb(2) * wb(3)
        wcoup_e2a2 = wcoup_e2a2 + p(11) * pb(1) * wb(8) + p(12) * pb(1) * wb(9) + p(13) * pb(2) * wb(4) + p(14) * &
            & pb(2) * wb(5)
    end subroutine qml_no3_ewcoup_e2a2

    !> @brief Evaluate QML_NO3_Ezcoup_e1a2 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e1a2( zcoup_e1a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e1a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 14
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pb(:), za(:)
        pb => avv%pb
        za => avv%za
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        zcoup_e1a2 = p(1) * pb(1) * za(1)
        zcoup_e1a2 = zcoup_e1a2 + p(2) * pb(1) * za(2)
        zcoup_e1a2 = zcoup_e1a2 + p(3) * pb(2) * za(1) + p(4) * pb(1) * za(3)
        zcoup_e1a2 = zcoup_e1a2 + p(5) * pb(2) * za(2) + p(6) * pb(1) * za(4) + p(7) * pb(1) * za(5)
        zcoup_e1a2 = zcoup_e1a2 + p(8) * pb(1) * za(6) + p(9) * pb(1) * za(7) + p(10)* pb(2) * za(3)
        zcoup_e1a2 = zcoup_e1a2 + p(11) * pb(1) * za(8) + p(12) * pb(1) * za(9) + p(13) * pb(2) * za(4) + p(14) * &
            & pb(2) * za(5)
    end subroutine qml_no3_ezcoup_e1a2

    !> @brief Evaluate QML_NO3_Ezcoup_e2a2 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e2a2( zcoup_e2a2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e2a2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 14
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pb(:), zb(:)
        pb => avv%pb
        zb => avv%zb
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        zcoup_e2a2 = p(1) * pb(1) * zb(1)
        zcoup_e2a2 = zcoup_e2a2 + p(2) * pb(1) * zb(2)
        zcoup_e2a2 = zcoup_e2a2 + p(3) * pb(2) * zb(1) + p(4) * pb(1) * zb(3)
        zcoup_e2a2 = zcoup_e2a2 + p(5) * pb(2) * zb(2) + p(6) * pb(1) * zb(4) + p(7) * pb(1) * zb(5)
        zcoup_e2a2 = zcoup_e2a2 + p(8) * pb(1) * zb(6) + p(9) * pb(1) * zb(7) + p(10)* pb(2) * zb(3)
        zcoup_e2a2 = zcoup_e2a2 + p(11) * pb(1) * zb(8) + p(12) * pb(1) * zb(9) + p(13) * pb(2) * zb(4) + p(14) * &
            & pb(2) * zb(5)
    end subroutine qml_no3_ezcoup_e2a2

    !> @brief Evaluate QML_NO3_Evcoup_eea1 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_eea1( vcoup_eea1, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_eea1
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 26
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), vee(:)
        pa  => avv%pa
        vee => avv%vee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        vcoup_eea1 = p(1) * pa(1) * vee(1)
        vcoup_eea1 = vcoup_eea1 + pa(1) * (p(2)*vee(2) + p(3)*vee(3))
        vcoup_eea1 = vcoup_eea1 + p(4) * pa(2) * vee(1)
        vcoup_eea1 = vcoup_eea1 + pa(1)*(p(5)*vee(4) + p(6)*vee(5) + p(7)*vee(6) + p(8)*vee(7)) +pa(2)*(p(9)*vee(2)+ &
            & p(10)*vee(3)) + pa(3)*p(11)*vee(1)
        vcoup_eea1=vcoup_eea1 + pa(2) * (p(12)*vee(4) + p(13)*vee(5) + p(14)*vee(6) + p(15)*vee(7)) +pa(3)*(p(16)* &
            & vee(2)+p(17)*vee(3)) + pa(4)*p(18)*vee(1)
        vcoup_eea1 = vcoup_eea1 + pa(1)*(p(19)*vee(8)+p(20)*vee(9) +p(21)*vee(10) +p(22)*vee(11)+p(23)*vee(12)+ p(24)* &
            & vee(13) +p(25)*vee(14) +p(26)*vee(15) )
    end subroutine qml_no3_evcoup_eea1

    !> @brief Evaluate QML_NO3_Ewcoup_eea1 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_eea1( wcoup_eea1, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_eea1
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 46
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), wee(:)
        pa  => avv%pa
        wee => avv%wee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        wcoup_eea1 = p(1) * pa(1) * wee(1)
        wcoup_eea1 = wcoup_eea1 + pa(1) * (p(2)*wee(2)+p(3)*wee(3) + p(4)*wee(4) + p(5)*wee(5))
        wcoup_eea1 = wcoup_eea1 + pa(2) * p(6)*wee(1)
        wcoup_eea1 = wcoup_eea1 + pa(1) * (p(7)*wee(6)+p(8)*wee(7) + p(9)*wee(8) + p(10)*wee(9) + p(11)*wee(10) + &
            & p(12)*wee(11) + p(13)*wee(12) + p(14)*wee(13) + p(15)*wee(14))
        wcoup_eea1 = wcoup_eea1 + pa(2) * (p(16)*wee(2)+p(17)*wee(3) + p(18)*wee(4)  + p(19)*wee(5))
        wcoup_eea1 = wcoup_eea1 + pa(3) * p(20)*wee(1)
        wcoup_eea1 = wcoup_eea1 + pa(2)*(p(21)*wee(6) + p(22)*wee(7) + p(23)*wee(8) + p(24)*wee(9) + p(25)*wee(10) + &
            & p(26)*wee(11) + p(27)*wee(12) + p(28)*wee(13) + p(29)*wee(14))
        wcoup_eea1 = wcoup_eea1 + pa(3) * (p(30)*wee(2)+p(31)*wee(3) + p(32)*wee(4) + p(33)*wee(5))
        wcoup_eea1 = wcoup_eea1 + pa(4) * p(34)*wee(1)
        wcoup_eea1 = wcoup_eea1 + pa(1)*(p(35)*wee(15)+p(36)*wee(16) + p(37)*wee(17) + p(38)*wee(18) + p(39)* &
            & wee(19) + p(40)*wee(20) + p(41)*wee(21) + p(42)*wee(22) + p(43)*wee(23) + p(44)*wee(24)+ p(45)* &
            & wee(25) + p(46)*wee(26) )
    end subroutine qml_no3_ewcoup_eea1

    !> @brief Evaluate QML_NO3_Ezcoup_eea1 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_eea1( zcoup_eea1, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_eea1
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 46
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), zee(:)
        pa  => avv%pa
        zee => avv%zee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        zcoup_eea1 = p(1) * pa(1) * zee(1)
        zcoup_eea1 = zcoup_eea1 + pa(1) * (p(2)*zee(2)+p(3)*zee(3) + p(4)*zee(4) + p(5)*zee(5))
        zcoup_eea1 = zcoup_eea1 + pa(2) * p(6)*zee(1)
        zcoup_eea1 = zcoup_eea1 + pa(1) * (p(7)*zee(6)+p(8)*zee(7) + p(9)*zee(8) + p(10)*zee(9) + p(11)*zee(10) + &
            & p(12)*zee(11) + p(13)*zee(12) + p(14)*zee(13) + p(15)*zee(14))
        zcoup_eea1 = zcoup_eea1 + pa(2) * (p(16)*zee(2)+p(17)*zee(3) + p(18)*zee(4)  + p(19)*zee(5))
        zcoup_eea1 = zcoup_eea1 + pa(3) * p(20)*zee(1)
        zcoup_eea1 = zcoup_eea1 + pa(2)*(p(21)*zee(6) + p(22)*zee(7) + p(23)*zee(8) + p(24)*zee(9) + p(25)*zee(10) + &
            & p(26)*zee(11) + p(27)*zee(12) + p(28)*zee(13) + p(29)*zee(14))
        zcoup_eea1 = zcoup_eea1 + pa(3) * (p(30)*zee(2)+p(31)*zee(3) + p(32)*zee(4) + p(33)*zee(5))
        zcoup_eea1 = zcoup_eea1 + pa(4) * p(34)*zee(1)
        zcoup_eea1 = zcoup_eea1 + pa(1)*(p(35)*zee(15)+p(36)*zee(16) + p(37)*zee(17) + p(38)*zee(18) + p(39)* &
            & zee(19) + p(40)*zee(20) + p(41)*zee(21) + p(42)*zee(22) + p(43)*zee(23) + p(44)*zee(24)+ p(45)* &
            & zee(25) + p(46)*zee(26) )
    end subroutine qml_no3_ezcoup_eea1

    !> @brief Evaluate QML_NO3_Evcoup_eea2 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_eea2( vcoup_eea2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_eea2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 8
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pb(:), vee(:)
        pb  => avv%pb
        vee => avv%vee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        vcoup_eea2 = p(1) * pb(1) * vee(1)
        vcoup_eea2 = vcoup_eea2 + pb(1)*(vee(2)*p(2)+vee(3)*p(3))
        vcoup_eea2 = vcoup_eea2 + p(4) * pb(2) * vee(1) + pb(1) * (vee(4) * p(5) + vee(5) * p(6) + vee(6) * p(7) + &
            & vee(7) * p(8))
    end subroutine qml_no3_evcoup_eea2

    !> @brief Evaluate QML_NO3_Ewcoup_eea2 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_eea2( wcoup_eea2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_eea2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 15
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pb(:), wee(:)
        pb  => avv%pb
        wee => avv%wee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        wcoup_eea2 = p(1) * pb(1) * wee(1)
        wcoup_eea2 = wcoup_eea2 + pb(1) * (wee(2)*p(2)+wee(3)*p(3) + wee(4) * p(4) + wee(5) * p(5))
        wcoup_eea2 = wcoup_eea2 + p(6) * pb(2) * wee(1) + pb(1)*(wee(6)*p( 7) + wee(7) * p( 8) + wee(8) * p( 9) + &
            & wee(9) * p(10) + wee(10) * p(11) + wee(11) * p(12) + wee(12) * p(13) + wee(13) * p(14) + wee(14) * &
            & p(15)  )
    end subroutine qml_no3_ewcoup_eea2

    !> @brief Evaluate QML_NO3_Ezcoup_eea2 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_eea2( zcoup_eea2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_eea2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 15
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pb(:), zee(:)
        pb  => avv%pb
        zee => avv%zee
        p(:)       = 0.0_wp
        p(2:j)     = par(2:j)
        zcoup_eea2 = p(1) * pb(1) * zee(1)
        zcoup_eea2 = zcoup_eea2 + pb(1) * (zee(2)*p(2)+zee(3)*p(3) + zee(4) * p(4) + zee(5) * p(5))
        zcoup_eea2 = zcoup_eea2 + p(6) * pb(2) * zee(1) + pb(1)*(zee(6)*p( 7) + zee(7) * p( 8) + zee(8) * p( 9) + &
            & zee(9) * p(10) + zee(10) * p(11) + zee(11) * p(12) + zee(12) * p(13) + zee(13) * p(14) + zee(14) * &
            & p(15)  )
    end subroutine qml_no3_ezcoup_eea2

    !> @brief Evaluate QML_NO3_Evcoup_e1aa2 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e1aa2( vcoup_e1aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e1aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 3
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), va(:)
        pa => avv%pa
        pb => avv%pb
        va => avv%va
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        vcoup_e1aa2 = (p(1) * pa(1) * pb(1) * va(1))
        vcoup_e1aa2 = vcoup_e1aa2 + (p(2)*pa(1)*pb(1)*va(2) + p(3)*pa(2)*pb(1)*va(1))
    end subroutine qml_no3_evcoup_e1aa2

    !> @brief Evaluate QML_NO3_Evcoup_e2aa2 for the NO3 vibronic model.
    subroutine qml_no3_evcoup_e2aa2( vcoup_e2aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: vcoup_e2aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 3
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), vb(:)
        pa => avv%pa
        pb => avv%pb
        vb => avv%vb
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        vcoup_e2aa2 = (p(1) * pa(1) * pb(1) * vb(1))
        vcoup_e2aa2 = vcoup_e2aa2 + (p(2)*pa(1)*pb(1)*vb(2) + p(3)*pa(2)*pb(1)*vb(1))
    end subroutine qml_no3_evcoup_e2aa2

    !> @brief Evaluate QML_NO3_Ewcoup_e1aa2 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e1aa2( wcoup_e1aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e1aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 7
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), wa(:)
        pa => avv%pa
        pb => avv%pb
        wa => avv%wa
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        wcoup_e1aa2 = p(1) * pa(1) * pb(1) * wa(1)
        wcoup_e1aa2 = wcoup_e1aa2 + (p(2)*pa(1)*pb(1)*wa(2) + p(3)*pa(2)*pb(1)*wa(1))
        wcoup_e1aa2 = wcoup_e1aa2 + p(4)*pa(1)*pb(1)*wa(3) + p(5)*pa(2)*pb(1)*wa(2) + p(6)*pa(3)*pb(1)*wa(1) + p(7)* &
            & pa(1)* pb(2)*wa(1)
    end subroutine qml_no3_ewcoup_e1aa2

    !> @brief Evaluate QML_NO3_Ewcoup_e2aa2 for the NO3 vibronic model.
    subroutine qml_no3_ewcoup_e2aa2( wcoup_e2aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: wcoup_e2aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 7
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), wb(:)
        pa => avv%pa
        pb => avv%pb
        wb => avv%wb
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        wcoup_e2aa2 = p(1) * pa(1) * pb(1) * wb(1)
        wcoup_e2aa2 = wcoup_e2aa2 + (p(2)*pa(1)*pb(1)*wb(2) + p(3)*pa(2)*pb(1)*wb(1))
        wcoup_e2aa2 = wcoup_e2aa2 + p(4)*pa(1)*pb(1)*wb(3) + p(5)*pa(2)*pb(1)*wb(2) + p(6)*pa(3)*pb(1)*wb(1) + p(7)* &
            & pa(1)* pb(2)*wb(1)
    end subroutine qml_no3_ewcoup_e2aa2

    !> @brief Evaluate QML_NO3_Ezcoup_e1aa2 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e1aa2( zcoup_e1aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e1aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 7
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), za(:)
        pa => avv%pa
        pb => avv%pb
        za => avv%za
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        zcoup_e1aa2 = p(1) * pa(1) * pb(1) * za(1)
        zcoup_e1aa2 = zcoup_e1aa2 + (p(2)*pa(1)*pb(1)*za(2) + p(3)*pa(2)*pb(1)*za(1))
        zcoup_e1aa2 = zcoup_e1aa2 + p(4)*pa(1)*pb(1)*za(3) + p(5)*pa(2)*pb(1)*za(2) + p(6)*pa(3)*pb(1)*za(1) + p(7)* &
            & pa(1)* pb(2)*za(1)
    end subroutine qml_no3_ezcoup_e1aa2

    !> @brief Evaluate QML_NO3_Ezcoup_e2aa2 for the NO3 vibronic model.
    subroutine qml_no3_ezcoup_e2aa2( zcoup_e2aa2, par, j, avv )
        implicit none
        real (kind=wp), intent(inout) :: zcoup_e2aa2
        real (kind=wp), intent(in)    :: par(:)
        integer, intent(in)           :: j
        type(acoord_vjt_vee_t), intent(in), target :: avv
        integer, parameter      :: lnx = 7
        real (kind=wp)          :: p(lnx)
        real (kind=wp), pointer :: pa(:), pb(:), zb(:)
        pa => avv%pa
        pb => avv%pb
        zb => avv%zb
        p(:)        = 0.0_wp
        p(2:j)      = par(2:j)
        zcoup_e2aa2 = p(1) * pa(1) * pb(1) * zb(1)
        zcoup_e2aa2 = zcoup_e2aa2 + (p(2)*pa(1)*pb(1)*zb(2) + p(3)*pa(2)*pb(1)*zb(1))
        zcoup_e2aa2 = zcoup_e2aa2 + p(4)*pa(1)*pb(1)*zb(3) + p(5)*pa(2)*pb(1)*zb(2) + p(6)*pa(3)*pb(1)*zb(1) + p(7)* &
            & pa(1)* pb(2)*zb(1)
    end subroutine qml_no3_ezcoup_e2aa2

    !> @brief Evaluate QML_NO3_vwzprec for the NO3 vibronic model.
    subroutine qml_no3_vwzprec( q, avv )
        implicit none
        real(kind=wp), intent(in) :: q(6)
        type(acoord_vjt_vee_t), intent(inout), target  :: avv
        real(kind=wp)          :: a, b, x3, x4, y3, y4
        real(kind=wp), pointer :: pa(:), pb(:)
        real(kind=wp), pointer :: va(:), vb(:)
        real(kind=wp), pointer :: wa(:), wb(:)
        real(kind=wp), pointer :: za(:), zb(:)
        real(kind=wp), pointer :: vee(:), wee(:), zee(:)
        pa => avv%pa
        pb => avv%pb
        va => avv%va
        vb => avv%vb
        wa => avv%wa
        wb => avv%wb
        za => avv%za
        zb => avv%zb
        vee => avv%vee
        wee => avv%wee
        zee => avv%zee
        a       = q(1)
        b       = q(2)
        x3      = q(3)
        y3      = q(4)
        x4      = q(5)
        y4      = q(6)
        pa(1)   = a
        pa(2)   = a**2
        pa(3)   = a**3
        pa(4)   = a**4
        pa(5)   = a**5
        pa(6)   = a**6
        pa(7)   = a**7
        pa(8)   = a**8
        pb(1)   = b**2
        pb(2)   = b**4
        pb(3)   = b**6
        pb(4)   = b**8
        va(1)   = x3**2 + y3**2
        va(2)   = 2.0_wp * x3**3 - 6.0_wp * x3 * y3**2
        va(3)   = x3**4 + 2.0_wp * x3**2 * y3**2 + y3**4
        va(4)   = 2.0_wp * x3**5 - 4.0_wp * x3**3 * y3**2 - 6.0_wp * x3 * y3**4
        va(5)   = 2.0_wp * x3**6 - 30._wp*x3**4*y3**2 + 30._wp*x3**2*y3**4 -2.0_wp * y3**6
        va(6)   = x3**6 + 3.0_wp * x3**4 * y3**2 + 3.0_wp * x3**2 * y3**4 + y3**6
        vb(1)   = x4**2 + y4**2
        vb(2)   = 2.0_wp * x4**3 - 6.0_wp * x4 * y4**2
        vb(3)   = x4**4 + 2.0_wp * x4**2 * y4**2 + y4**4
        vb(4)   = 2.0_wp * x4**5 - 4.0_wp * x4**3 * y4**2 - 6.0_wp * x4 * y4**4
        vb(5)   = 2.0_wp * x4**6 - 30._wp*x4**4*y4**2 + 30._wp*x4**2*y4**4 -2.0_wp * y4**6
        vb(6)   = x4**6 + 3.0_wp * x4**4 * y4**2 + 3.0_wp * x4**2 * y4**4 + y4**6
        wa(1)   = x3
        wa(2)   = x3**2 - y3**2
        wa(3)   = x3**3 + x3*y3**2
        wa(4)   = x3**4 - 6.0_wp * x3**2 * y3**2 + y3**4
        wa(5)   = x3**4 - y3**4
        wa(6)   = x3**5 - 10.0_wp * x3**3 * y3**2 + 5.0_wp * x3 * y3**4
        wa(7)   = x3**5 + 2.0_wp * x3**3 * y3**2 + x3 * y3**4
        wa(8)   = x3**6 - 5.0_wp * x3**4 * y3**2 - 5.0_wp * x3**2*y3**4+y3**6
        wa(9)   = x3**6 + x3**4 * y3**2 - x3**2 * y3**4 - y3**6
        wb(1)   = x4
        wb(2)   = x4**2 - y4**2
        wb(3)   = x4**3 + x4*y4**2
        wb(4)   = x4**4 - 6.0_wp * x4**2 * y4**2 + y4**4
        wb(5)   = x4**4 - y4**4
        wb(6)   = x4**5 - 10.0_wp * x4**3 * y4**2 + 5.0_wp * x4 * y4**4
        wb(7)   = x4**5 + 2.0_wp * x4**3 * y4**2 + x4 * y4**4
        wb(8)   = x4**6 - 5.0_wp * x4**4 * y4**2 - 5.0_wp * x4**2*y4**4+y4**6
        wb(9)   = x4**6 + x4**4 * y4**2 - x4**2 * y4**4 - y4**6
        za(1)   = y3
        za(2)   = -2.0_wp*x3*y3
        za(3)   = y3**3 + y3*x3**2
        za(4)   = 4.0_wp*x3**3*y3 - 4.0_wp*x3*y3**3
        za(5)   = -2.0_wp*x3**3*y3 - 2.0_wp*x3*y3**3
        za(6)   = -5.0_wp*x3**4*y3 + 10.0_wp*x3**2*y3**3 - y3**5
        za(7)   = x3**4*y3 + 2.0_wp*x3**2*y3**3 + y3**5
        za(8)   = 4.0_wp*x3**5*y3 - 4.0_wp*x3*y3**5
        za(9)   = -2.0_wp*x3**5*y3 - 4.0_wp*x3**3*y3**3 - 2.0_wp*x3*y3**5
        zb(1)   = y4
        zb(2)   = -2.0_wp*x4*y4
        zb(3)   = y4**3 + y4*x4**2
        zb(4)   = 4.0_wp*x4**3*y4 - 4.0_wp*x4*y4**3
        zb(5)   = -2.0_wp*x4**3*y4 - 2.0_wp*x4*y4**3
        zb(6)   = -5.0_wp*x4**4*y4 + 10.0_wp*x4**2*y4**3 - y4**5
        zb(7)   = x4**4*y4 + 2.0_wp*x4**2*y4**3 + y4**5
        zb(8)   = 4.0_wp*x4**5*y4 - 4.0_wp*x4*y4**5
        zb(9)   = -2.0_wp*x4**5*y4 - 4.0_wp*x4**3*y4**3 - 2.0_wp*x4*y4**5
        vee(1)  = 2.0_wp*x3*x4 + 2.0_wp*y3*y4
        vee(2)  = 2.0_wp*x3*x4**2 - 2.0_wp*x3*y4**2 - 4.0_wp*x4*y3*y4
        vee(3)  = 2.0_wp*x3**2*x4 - 2.0_wp*x4*y3**2 - 4.0_wp*x3*y3*y4
        vee(4)  = 2.0_wp*x3**2*x4**2 - 2.0_wp*x3**2*y4**2 - 2.0_wp*x4**2*y3**2 + 2.0_wp*y3**2*y4**2 + 8.0_wp*x3*x4*y3*y4
        vee(5)  = 2.0_wp*x3**3*x4 + 2.0_wp*x3**2*y3*y4 + 2.0_wp*x3*x4*y3**2 + 2.0_wp*y3**3*y4
        vee(6)  = 2.0_wp*x4**3*x3 + 2.0_wp*x3*x4*y4**2 + 2.0_wp*x4**2*y3*y4 + 2.0_wp*y4**3*y3
        vee(7)  = x3**2*x4**2 + x3**2*y4**2 + x4**2*y3**2 + y3**2*y4**2
        vee(8)  = x3*y4**4-4*x4*y3*y4**3-6*x3*x4**2*y4**2+4*x4**3*y3*y4 +x3*x4**4
        vee(9)  = (y4**2+x4**2)*(x3*y4**2+2*x4*y3*y4-x3*x4**2)
        vee(10) = (y3**2+x3**2)*(x3*y4**2+2*x4*y3*y4-x3*x4**2)
        vee(11) = x4*(y3**2+x3**2)*(3.0_wp*y4**2-x4**2)
        vee(12) = (2.0_wp*x3*y3*y4+x4*y3**2-x3**2*x4)*(y4**2+x4**2)
        vee(13) = x3*(3.0_wp*y3**2-x3**2)*(y4**2+x4**2)
        vee(14) = 4.0_wp*x3*y3**3*y4-4.0_wp*x3**3*y3*y4-x4*y3**4 +6.0_wp*x3**2*x4*y3**2-x3**4*x4
        vee(15) = (y3**2+x3**2)*(2.0_wp*x3*y3*y4+x4*y3**2-x3**2*x4)
        vee(16) = (y3*y4**5-5.0_wp*x3*x4*y4**4-10.0_wp*x4**2*y3*y4**3 +10.0_wp*x3*x4**3*y4**2+5.0_wp*x4**4*y3*y4-x3* &
            & x4**5)
        vee(17) = (y3*y4**2-x3*y4**2-2.0_wp*x4*y3*y4-2.0_wp*x3*x4*y4 -x4**2*y3+x3*x4**2)*(y3*y4**2+x3*y4**2+2.0_wp*x4* &
            & y3* y4 -2.0_wp*x3*x4*y4-x4**2*y3-x3*x4**2)
        vee(18) = (y3*y4-x3*x4)*(y3**2*y4**2-3.0_wp*x3**2*y4**2 -8.0_wp*x3*x4*y3*y4-3.0_wp*x4**2*y3**2+x3**2*x4**2)
        vee(19) = (y3**2*y4-2.0_wp*x3*y3*y4-x3**2*y4-x4*y3**2 -2.0_wp*x3*x4*y3+x3**2*x4)*(y3**2*y4+2.0_wp*x3*y3*y4 - &
            & x3**2* y4+x4*y3**2-2.0_wp*x3*x4*y3-x3**2*x4)
        vee(20) = (y3**5*y4-10.0_wp*x3**2*y3**3*y4+5.0_wp*x3**4*y3*y4 -5.0_wp*x3*x4*y3**4+10.0_wp*x3**3*x4*y3**2-x3** &
            & 5*x4)
        vee(21) = (y3*y4+x3*x4)*(y4**2+x4**2)**2
        vee(22) = (y3*y4-x3*y4+x4*y3+x3*x4)*(y3*y4+x3*y4 -x4*y3+x3*x4)*(y4**2+x4**2)
        vee(23) = (y3**2+x3**2)*(y4**2+x4**2)**2
        vee(24) = (y3*y4+x3*x4)*(y3**2*y4**2-3.0_wp*x3**2*y4**2 +8.0_wp*x3*x4*y3*y4-3.0_wp*x4**2*y3**2+x3**2*x4**2)
        vee(25) = (y3**2+x3**2)*(y3*y4+x3*x4)*(y4**2+x4**2)
        vee(26) = (y3**2+x3**2)*(y3*y4-x3*y4+x4*y3+x3*x4) *(y3*y4+x3*y4-x4*y3+x3*x4)
        vee(27) = (y3**2+x3**2)**2*(y4**2+x4**2)
        vee(28) = (y3**2+x3**2)**2*(y3*y4+x3*x4)
        wee(1)  = x3 * x4 - y3 * y4
        wee(2)  = x3**2 * x4 + x4 * y3**2
        wee(3)  = x3 * y4**2 + x3 * x4**2
        wee(4)  = 2.0_wp * x3 * y3 * y4 + x3**2 * x4 - x4 * y3**2
        wee(5)  = x3 * x4**2 + 2.0_wp * x4 * y3*y4 - x3 * y4**2
        wee(6)  = x3**3 * x4 - 3.0_wp * x3**2 *y3*y4 - 3.0_wp*x3*x4*y3**2 + y3**3*y4
        wee(7)  = x3**2*x4**2 - x3**2*y4**2 - x4**2*y3**2 + y3**2*y4**2 - 4.0_wp*x3*x4*y3*y4
        wee(8)  = x4**3*x3 - 3.0_wp*x3*x4*y4**2 - 3.0_wp*x4**2*y3*y4+y4**3*y3
        wee(9)  = x3**3*x4 + 3.0_wp*x3**2*y3*y4 - 3.0_wp*x3*x4*y3**2-y3**3*y4
        wee(10) = x4**3*x3 - 3.0_wp*x3*x4*y4**2 + 3.0_wp*x4**2*y3*y4-y4**3*y3
        wee(11) = x3**3*x4 - x3**2*y3*y4 + x3*x4*y3**2 - y3**3*y4
        wee(12) = x3**2*x4**2 + x3**2*y4**2 - x4**2*y3**2 - y3**2*y4**2
        wee(13) = x3**2*x4**2 - x3**2*y4**2 + x4**2*y3**2 - y3**2*y4**2
        wee(14) = x3*x4**3 + x3*x4*y4**2 - x4**2*y3*y4 - y4**3*y3
        wee(15) = (x3*y4**4+4.0_wp*x4*y3*y4**3-6.0_wp*x3*x4**2*y4**2 -4.0_wp*x4**3*y3*y4+x3*x4**4)
        wee(16) = (2.0_wp*x3*y3*y4**3+3.0_wp*x4*y3**2*y4**2 -3.0_wp*x3**2*x4*y4**2-6.0_wp*x3*x4**2*y3*y4-x4**3*y3**2+ &
            & x3** 2*x4**3)
        wee(17) = (3.0_wp*x3*y3**2*y4**2-x3**3*y4**2+2.0_wp*x4*y3**3*y4 -6.0_wp*x3**2*x4*y3*y4-3.0_wp*x3*x4**2*y3**2+ &
            & x3** 3*x4**2)
        wee(18) = (4.0_wp*x3*y3**3*y4-4.0_wp*x3**3*y3*y4+x4*y3**4 -6.0_wp*x3**2*x4*y3**2+x3**4*x4)
        wee(19) = -(y4**2+x4**2)*(x3*y4**2-2.0_wp*x4*y3*y4-x3*x4**2)
        wee(20) = x3*(y4**2+x4**2)**2
        wee(21) = -(2.0_wp*x3*y3*y4**3-3.0_wp*x4*y3**2*y4**2+3.0_wp*x3**2 *x4*y4**2-6.0_wp*x3*x4**2*y3*y4+x4**3*y3**2- &
            & x3** 2*x4**3)
        wee(22) = x4*(y3**2+x3**2)*(y4**2+x4**2)
        wee(23) = -(y3**2+x3**2)*(x3*y4**2-2.0_wp*x4*y3*y4-x3*x4**2)
        wee(24) = x3*(y3**2+x3**2)*(y4**2+x4**2)
        wee(25) = x4*(y3**2+x3**2)**2
        wee(26) = (y3**2+x3**2)*(2.0_wp*x3*y3*y4-x4*y3**2+x3**2*x4)
        wee(27) = (y3*y4**5+5.0_wp*x3*x4*y4**4-10.0_wp*x4**2*y3*y4**3 -10.0_wp*x3*x4**3*y4**2+5.0_wp*x4**4*y3*y4+x3* &
            & x4**5)
        wee(28) = (y4**2+x4**2)*(y3*y4**3-3.0_wp*x3*x4*y4**2 -3.0_wp*x4**2*y3*y4+x3*x4**3)
        wee(29) = (y3**2+x3**2)*(y4**2-2.0_wp*x4*y4-x4**2) *(y4**2+2.0_wp*x4*y4-x4**2)
        wee(30) = (y3*y4-x3*y4-x4*y3-x3*x4)*(y3*y4+x3*y4 +x4*y3-x3*x4)*(y4**2+x4**2)
        wee(31) = (y3**2+x3**2)*(y3*y4**3-3.0_wp*x3*x4*y4**2 -3.0_wp*x4**2*y3*y4+x3*x4**3)
        wee(32) = (y3**3*y4-3.0_wp*x3**2*y3*y4-3.0_wp*x3*x4*y3**2+x3**3*x4) *(y4**2+x4**2)
        wee(33) = (y3**2+x3**2)*(y3*y4-x3*y4-x4*y3-x3*x4) *(y3*y4+x3*y4+x4*y3-x3*x4)
        wee(34) = (y3**2-2.0_wp*x3*y3-x3**2)*(y3**2+2.0_wp*x3*y3-x3**2) *(y4**2+x4**2)
        wee(35) = (y3**2+x3**2)*(y3**3*y4-3.0_wp*x3**2*y3*y4 -3.0_wp*x3*x4*y3**2+x3**3*x4)
        wee(36) = (y3**5*y4-10.0_wp*x3**2*y3**3*y4+5.0_wp*x3**4*y3*y4 +5.0_wp*x3*x4*y3**4-10.0_wp*x3**3*x4*y3**2+x3** &
            & 5*x4)
        wee(37) = (y3*y4-x3*x4)*(y4**2+x4**2)**2
        wee(38) = (y4**2+x4**2)*(y3*y4**3+3.0_wp*x3*x4*y4**2 -3.0_wp*x4**2*y3*y4-x3*x4**3)
        wee(39) = (y3**2+x3**2)*(y4-x4)*(y4+x4)*(y4**2+x4**2)
        wee(40) = (y3-x3)*(y3+x3)*(y4**2+x4**2)**2
        wee(41) = (y3*y4**2-x3*y4**2+2.0_wp*x4*y3*y4+2.0_wp*x3*x4*y4 -x4**2*y3+x3*x4**2)*(y3*y4**2+x3*y4**2-2.0_wp*x4* &
            & y3* y4 +2.0_wp*x3*x4*y4-x4**2*y3-x3*x4**2)
        wee(42) = (y3**3*y4-3.0_wp*x3**2*y3*y4+3.0_wp*x3*x4*y3**2-x3**3*x4) *(y4**2+x4**2)
        wee(43) = (y3**2+x3**2)*(y3*y4-x3*x4)*(y4**2+x4**2)
        wee(44) = (y3**2+x3**2)*(y3*y4**3+3.0_wp*x3*x4*y4**2 -3.0_wp*x4**2*y3*y4-x3*x4**3)
        wee(45) = (y3**2*y4-2.0_wp*x3*y3*y4-x3**2*y4+x4*y3**2 +2.0_wp*x3*x4*y3-x3**2*x4)*(y3**2*y4+2.0_wp*x3*y3*y4- &
            & x3**2* y4 -x4*y3**2+2.0_wp*x3*x4*y3+x3**2*x4)
        wee(46) = (y3-x3)*(y3+x3)*(y3**2+x3**2)*(y4**2+x4**2)
        wee(47) = (y3**2+x3**2)**2*(y4-x4)*(y4+x4)
        wee(48) = (y3**2+x3**2)*(y3**3*y4-3.0_wp*x3**2*y3*y4 +3.0_wp*x3*x4*y3**2-x3**3*x4)
        wee(49) = (y3**2+x3**2)**2*(y3*y4-x3*x4)
        zee(1)  = -x3*y4 - x4*y3
        zee(2)  = y3**2*y4 + x3**2*y4
        zee(3)  = y3*y4**2 + x4**2*y3
        zee(4)  = y3**2*y4 + 2.0_wp*x3*x4*y3 - x3**2*y4
        zee(5)  = y4**2*y3 + 2.0_wp*x3*x4*y4 - x4**2*y3
        zee(6)  = x3**3*y4 + 3.0_wp*x3**2*x4*y3 - 3.0_wp*x3*y3**2*y4 - x4*y3**3
        zee(7)  = 2.0_wp*x3**2*x4*y4 + 2.0_wp*x3*x4**2*y3 - 2.0_wp*x3*y3*y4**2 - 2.0_wp*x4*y3**2*y4
        zee(8)  = x4**3*y3 +3.0_wp*x3*x4**2*y4 - 3.0_wp*x4*y3*y4**2 - x3*y4**3
        zee(9)  = x3**3*y4 -3.0_wp*x3**2*x4*y3 - 3.0_wp*x3*y3**2*y4 + x4*y3**3
        zee(10) = x4**3*y3 -3.0_wp*x3*x4**2*y4 - 3.0_wp*x4*y3*y4**2 + x3*y4**3
        zee(11) = - x3**3*y4 - x3**2*x4*y3 - x3*y3**2*y4 - x4*y3**3
        zee(12) = - 2.0_wp*x3*x4**2*y3 - 2.0_wp*x3*y3*y4**2
        zee(13) = - 2.0_wp*x3**2*x4*y4 - 2.0_wp*x4*y3**2*y4
        zee(14) = - y4**3*x3 - x3*x4**2*y4 - x4*y3*y4**2 - y3*x4**3
        zee(15) = -(y3*y4**4-4.0_wp*x3*x4*y4**3-6.0_wp*x4**2*y3*y4**2 +4.0_wp*x3*x4**3*y4+x4**4*y3)
        zee(16) = -(y3**2*y4**3-x3**2*y4**3-6.0_wp*x3*x4*y3*y4**2 -3.0_wp*x4**2*y3**2*y4+3.0_wp*x3**2*x4**2*y4+2.0_wp* &
            & x3* x4**3*y3)
        zee(17) = -(y3**3*y4**2-3.0_wp*x3**2*y3*y4**2-6.0_wp*x3*x4*y3**2*y4 +2.0_wp*x3**3*x4*y4-x4**2*y3**3+3.0_wp* &
            & x3**2* x4**2*y3)
        zee(18) = -(y3**4*y4-6.0_wp*x3**2*y3**2*y4+x3**4*y4-4.0_wp*x3*x4*y3**3 +4.0_wp*x3**3*x4*y3)
        zee(19) = (y4**2+x4**2)*(y3*y4**2+2.0_wp*x3*x4*y4-x4**2*y3)
        zee(20) = y3*(y4**2+x4**2)**2
        zee(21) = (y3**2*y4**3-x3**2*y4**3+6.0_wp*x3*x4*y3*y4**2 -3.0_wp*x4**2*y3**2*y4+3.0_wp*x3**2*x4**2*y4-2.0_wp* &
            & x3* x4**3*y3)
        zee(22) = (y3**2+x3**2)*y4*(y4**2+x4**2)
        zee(23) = (y3**2+x3**2)*(y3*y4**2+2.0_wp*x3*x4*y4-x4**2*y3)
        zee(24) = y3*(y3**2+x3**2)*(y4**2+x4**2)
        zee(25) = (y3**2+x3**2)**2*y4
        zee(26) = (y3**2+x3**2)*(y3**2*y4-x3**2*y4+2.0_wp*x3*x4*y3)
        zee(27) = (x3*y4**5-5.0_wp*x4*y3*y4**4-10.0_wp*x3*x4**2*y4**3 +10.0_wp*x4**3*y3*y4**2+5.0_wp*x3*x4**4*y4-x4** &
            & 5*y3)
        zee(28) = -(y4**2+x4**2)*(x3*y4**3+3.0_wp*x4*y3*y4**2 -3.0_wp*x3*x4**2*y4-x4**3*y3)
        zee(29) = -4.0_wp*x4*(y3**2+x3**2)*y4*(y4-x4)*(y4+x4)
        zee(30) = -2.0_wp*(x3*y4+x4*y3)*(y3*y4-x3*x4)*(y4**2+x4**2)
        zee(31) = -(y3**2+x3**2)*(x3*y4**3+3.0_wp*x4*y3*y4**2 -3.0_wp*x3*x4**2*y4-x4**3*y3)
        zee(32) = -(3.0_wp*x3*y3**2*y4-x3**3*y4+x4*y3**3 -3.0_wp*x3**2*x4*y3)*(y4**2+x4**2)
        zee(33) = -2.0_wp*(y3**2+x3**2)*(x3*y4+x4*y3)*(y3*y4-x3*x4)
        zee(34) = -4.0_wp*x3*y3*(y3-x3)*(y3+x3)*(y4**2+x4**2)
        zee(35) = -(y3**2+x3**2)*(3.0_wp*x3*y3**2*y4-x3**3*y4+x4*y3**3 -3.0_wp*x3**2*x4*y3)
        zee(36) = -(5.0_wp*x3*y3**4*y4-10.0_wp*x3**3*y3**2*y4+x3**5*y4 -x4*y3**5+10.0_wp*x3**2*x4*y3**3-5.0_wp*x3**4* &
            & x4*y3)
        zee(37) = (x3*y4+x4*y3)*(y4**2+x4**2)**2
        zee(38) = -(y4**2+x4**2)*(x3*y4**3-3.0_wp*x4*y3*y4**2 -3.0_wp*x3*x4**2*y4+x4**3*y3)
        zee(40) = 2.0_wp*x3*y3*(y4**2+x4**2)**2                 !permutation 39/40 DML 5/10/2021
        zee(39) = 2.0_wp*x4*(y3**2+x3**2)*y4*(y4**2+x4**2)      !permutation 39/40 DML 5/10/2021
        zee(41) = -2.0_wp*(x3*y4**2-2.0_wp*x4*y3*y4-x3*x4**2) *(y3*y4**2+2.0_wp*x3*x4*y4-x4**2*y3)
        zee(42) = (3.0_wp*x3*y3**2*y4-x3**3*y4-x4*y3**3+3.0_wp*x3**2*x4*y3) *(y4**2+x4**2)
        zee(43) = (y3**2+x3**2)*(x3*y4+x4*y3)*(y4**2+x4**2)
        zee(44) = -(y3**2+x3**2)*(x3*y4**3-3.0_wp*x4*y3*y4**2 -3.0_wp*x3*x4**2*y4+x4**3*y3)
        zee(45) = 2.0_wp*(2.0_wp*x3*y3*y4-x4*y3**2+x3**2*x4) *(y3**2*y4-x3**2*y4+2.0_wp*x3*x4*y3)
        zee(46) = 2.0_wp*x3*y3*(y3**2+x3**2)*(y4**2+x4**2)
        zee(47) = 2.0_wp*x4*(y3**2+x3**2)**2*y4
        zee(48) = (y3**2+x3**2)*(3.0_wp*x3*y3**2*y4-x3**3*y4-x4*y3**3 +3.0_wp*x3**2*x4*y3)
        zee(49) = (y3**2+x3**2)**2*(x3*y4+x4*y3)
    end subroutine qml_no3_vwzprec

    !> @brief Evaluate QML_NO3_trans_coord for the NO3 vibronic model.
    subroutine qml_no3_trans_coord( x, qinter )
        implicit none
        real (kind=wp), parameter     :: sq2 = 1.0_wp/sqrt(2.0_wp)
        real (kind=wp), parameter     :: sq3 = 1.0_wp/sqrt(3.0_wp)
        real (kind=wp), parameter     :: sq6 = 1.0_wp/sqrt(6.0_wp)
        real (kind=wp), intent(inout) :: qinter(:)
        real (kind=wp), intent(in)    :: x(0:3,3)
        integer                       :: i
        real (kind=wp)                :: xvec(3,0:2), xvecinvers(3,3)
        real (kind=wp)                :: xintern(0:6) !beta, 3 distances, 3 angles
        real (kind=wp)                :: tnorm, det, t(3)
        real (kind=wp)                :: f  ! function for morse evaluation
        real (kind=wp)                :: rnodist, rnoprod
        real(wp)                      :: le_ref, beta_ref
        le_ref   = transform_coordinates%le_ref
        beta_ref = transform_coordinates%beta_ref
        do i=0, 2
            xvec(:,i) = x(i+1,:)-x(0,:)
        enddo
        do i=0, 2
            xintern(i+1) = sqrt(dot_product(xvec(:,i), xvec(:,i)))
        enddo
        rnodist = sum(xintern(1:3))
        rnoprod = product(xintern(1:3))
        do i=0, 2
            xvec(:,i) = xvec(:,i)/xintern(i+1)
        enddo
        det = qml_no3_det3t3(xvec)
        if( abs(det) < 0.1_wp**13 )then
            call qml_no3_planarnew(xvec, xintern(4), xintern(0))
        else
            call qml_no3_mat_invers(xvec, xvecinvers, det)
            t(1)       = sum(xvecinvers(:,1))
            t(2)       = sum(xvecinvers(:,2))
            t(3)       = sum(xvecinvers(:,3))
            tnorm      = sqrt(t(1)**2+t(2)**2+t(3)**2)
            xintern(0) = acos(1.0_wp/tnorm)
            call qml_no3_proangnew(xvec, t, tnorm, xintern(4))
        endif
        xintern(4)   = xintern(4)/(xintern(2)*xintern(3))
        xintern(5)   = xintern(5)/(xintern(1)*xintern(3))
        xintern(6)   = xintern(6)/(xintern(1)*xintern(2))
        xintern(1:3) = xintern(1:3) -le_ref
        xintern(0)   = xintern(0)   -beta_ref ! planar = 0 for Eisfeld PES
        do i=1, 3
            call qml_no3_ff(xintern(i), 1, f)
            xintern(i) = 1.0_wp - exp(-f*xintern(i))
        enddo
        qinter(1) = (xintern(1)+xintern(2)+xintern(3))*sq3
        qinter(2) = xintern(0)/rnoprod*le_ref**3
        qinter(3) = (2.0_wp*xintern(1)-xintern(2)-xintern(3))*sq6
        qinter(4) = (xintern(2)-xintern(3))*sq2
        qinter(5) = (2.0_wp*xintern(4)-xintern(5)-xintern(6))*sq6
        qinter(6) = (xintern(5)-xintern(6))*sq2
        qinter(7) = rnodist/3.0_wp
    end subroutine qml_no3_trans_coord

    !> @brief Evaluate QML_NO3_det3t3 for the NO3 vibronic model.
    real(wp) function qml_no3_det3t3( m )
        implicit none
        integer, parameter   :: n = 3
        real(wp), intent(in) :: m(n,n)
        qml_no3_det3t3 = m(1,1)*m(2,2)*m(3,3) +m(1,2)*m(2,3)*m(3,1) +m(1,3)*m(2,1)*m(3,2) -m(1,3)*m(2,2)*m(3,1) - m(1, &
            & 1)*m(2,3)*m(3,2) -m(1,2)*m(2,1)*m(3,3)
    end function qml_no3_det3t3

    !> @brief Evaluate QML_NO3_mat_invers for the NO3 vibronic model.
    subroutine qml_no3_mat_invers( m, im, det )
        implicit none
        integer, parameter    :: ma = 3
        real(wp), intent(in)  :: m(ma,ma), det
        real(wp), intent(out) :: im(ma,ma)
        real(wp)              :: a(ma,ma)
        integer               :: i, j
        a(1,1) = m(2,2)*m(3,3)-m(2,3)*m(3,2)
        a(1,2) = -m(2,1)*m(3,3)+m(2,3)*m(3,1)
        a(1,3) = m(2,1)*m(3,2)-m(2,2)*m(3,1)
        a(2,1) = -m(1,2)*m(3,3)+m(1,3)*m(3,2)
        a(2,2) = m(1,1)*m(3,3)-m(3,1)*m(1,3)
        a(2,3) = -m(1,1)*m(3,2)+m(1,2)*m(3,1)
        a(3,1) = m(1,2)*m(2,3)-m(1,3)*m(2,2)
        a(3,2) = -m(1,1)*m(2,3)+m(1,3)*m(2,1)
        a(3,3) = m(1,1)*m(2,2)-m(1,2)*m(2,1)
        do i=1, ma
            do j=1, ma
                im(j,i) = (1.0_wp/det)*a(i,j)
            enddo
        enddo
    end subroutine qml_no3_mat_invers

    !> @brief Evaluate QML_NO3_proangnew for the NO3 vibronic model.
    subroutine qml_no3_proangnew( m, t, tnorm, phi )
        implicit none
        integer, parameter :: n = 3, d = 2
        integer            :: i, j
        real (kind=wp)     :: m(n,*), q(n,n), s(n,n)
        real (kind=wp)     :: t(n), t_z(n), phi(n)
        real (kind=wp)     :: v2(3), v3(3), v4(3), z(3)
        real (kind=wp)     :: tnorm
        real (kind=wp)     :: epsi, alpha, delta, beta2
        real(wp)           :: sia, l, ws
        real (kind=wp)     :: dum
        do i=1, 3
            do j=1, 3
                q(j,i) = 0.0_wp
                s(j,i) = 0.0_wp
            enddo
            phi(i) = 0.0_wp
            v2(i)  = 0.0_wp
            v3(i)  = 0.0_wp
            v4(i)  = 0.0_wp
        enddo
        do i=1, 3
            z(i) = 0.0_wp
        enddo
        z(3)  = 1.0_wp
        alpha = t(3)/tnorm
        sia   = sqrt(1.0_wp-alpha**2)
        alpha = acos(alpha)
        if( alpha < 0.0_wp ) sia=-sia
        if( abs(sia) < 0.1_wp**10 )then
            do i=1, 3
                do j=1, 3
                    s(i,j) = m(i,j)
                enddo
            enddo
        else
            l     = tnorm*sia
            l     = t(1)/l
            l     = max(-1.0_wp, l)
            l     = min(1.0_wp, l)
            delta = acos(l)
            if( delta > (PI*0.5_wp) )then
                delta = PI-delta
            endif
            delta = delta*sign(1.0_wp, t(1))*sign(1.0_wp, t(2))
            epsi  = -delta
            call qml_no3_rotate(m, n, q, n, epsi)
            if( alpha > (PI*0.5_wp) )then
                alpha = PI-alpha
            endif
            call qml_no3_trise(q, beta2, t_z)
            alpha = alpha*sign(1.0_wp, t_z(1))*sign(1.0_wp, t_z(3))
            call qml_no3_rotate(q, n, s, d, alpha)
        endif
        do i=1, 3
            if( i == 3 )then
                v2(i) = 0.0_wp
                v3(i) = 0.0_wp
                v4(i) = 0.0_wp
            else
                v2(i) = s(i,1)
                v3(i) = s(i,2)
                v4(i) = s(i,3)
            endif
        enddo
        dum    = 1.0_wp/sqrt(v2(1)**2+v2(2)**2)
        v2(1)  = v2(1)*dum
        v2(2)  = v2(2)*dum
        dum    = 1.0_wp/sqrt(v3(1)**2+v3(2)**2)
        v3(1)  = v3(1)*dum
        v3(2)  = v3(2)*dum
        dum    = 1.0_wp/sqrt(v4(1)**2+v4(2)**2)
        v4(1)  = v4(1)*dum
        v4(2)  = v4(2)*dum
        phi(1) = v3(1)*v4(1)+v3(2)*v4(2)
        phi(2) = v2(1)*v4(1)+v2(2)*v4(2)
        phi(3) = v2(1)*v3(1)+v2(2)*v3(2)
        do i=1, 3
            if( abs(phi(i)-1.0_wp) < 0.1_wp**10 )then
                phi(i) = 0.0_wp
            elseif( abs(phi(i)+1.0_wp) < 0.1_wp**10 )then
                phi(i) = PI
            else
                phi(i) = acos(phi(i))
            endif
        enddo
        ws = (phi(1)+phi(2)+phi(3))-(2*PI)
        if( abs(ws) > 0.1_wp**10 )then
            if( abs(phi(1)+phi(2)-phi(3)) < 0.1_wp**10 )then
                phi(3) = (2.0_wp*PI)-phi(3)
            elseif( abs(phi(2)+phi(3)-phi(1)) < 0.1_wp**10 )then
                phi(1) = (2.0_wp*PI)-phi(1)
            elseif( abs(phi(1)+phi(3)-phi(2)) < 0.1_wp**10 )then
                phi(2) = (2.0_wp*PI)-phi(2)
            endif
        endif
    end subroutine qml_no3_proangnew

    !> @brief Evaluate QML_NO3_rotate for the NO3 vibronic model.
    subroutine qml_no3_rotate( m1, u, m2, n, theta )
        implicit none
        integer, parameter :: max = 3
        integer            :: i, j, n, u
        real (kind=wp)     :: m1(max,*), m2(max,*), rotmat(max,max)
        real (kind=wp)     :: theta, s, c
        do i=1, 3
            do j=1, 3
                rotmat(j,i) = 0.0_wp
            enddo
        enddo
        if( (n < 1).or.(n > 3) )then
            m2(:,1:u) = m1(:,1:u)
            return
        endif
        s = sin(theta)
        c = cos(theta)
        do i=1, 3
            if( i .ne. n )then
                do j=1, i-1
                    if( j .ne. n )then
                        rotmat(i,j) = s
                        rotmat(j,i) = -s
                    endif
                enddo
            endif
            rotmat(i,i) = c
        enddo
        rotmat(n,n) = 1.0_wp
        m2(:,1:u)   = matmul(rotmat, m1(:,1:u))
    end subroutine qml_no3_rotate

    !> @brief Evaluate QML_NO3_trise for the NO3 vibronic model.
    subroutine qml_no3_trise( m, beta, t )
        implicit none
        integer, parameter :: n = 3
        integer            :: i
        real (kind=wp)     :: m(n,n), im(n,n)
        real (kind=wp)     :: t(3)
        real (kind=wp)     :: beta, betrag
        real(wp)           :: det
        do i=1, 3
            t(i) = 0.0_wp
        enddo
        det = qml_no3_det3t3(m)
        call qml_no3_mat_invers(m, im, det)
        do i=1, 3
            t(1) = t(1)+im(i,1)
            t(2) = t(2)+im(i,2)
            t(3) = t(3)+im(i,3)
        enddo
        betrag = sqrt(t(1)**2+t(2)**2+t(3)**2)
        beta   = acos(1.0_wp/betrag)
    end subroutine qml_no3_trise

    !> @brief Evaluate QML_NO3_planarnew for the NO3 vibronic model.
    subroutine qml_no3_planarnew( m, phi, beta )
        implicit none
        integer, parameter :: n = 3
        integer            :: i
        real (kind=wp)     :: m(n,*), phi(n)
        real (kind=wp)     :: v2(n), v3(n), v4(n)
        real(wp)           :: ws, beta
        real (kind=wp)     :: s1, s2, s3, dum
        do i=1, 3
            v2(i) = m(i,1)
            v3(i) = m(i,2)
            v4(i) = m(i,3)
        enddo
        s1 = v2(1)*v3(1)+v2(2)*v3(2)+v2(3)*v3(3)
        s2 = v2(1)*v4(1)+v2(2)*v4(2)+v2(3)*v4(3)
        s3 = v3(1)*v4(1)+v3(2)*v4(2)+v3(3)*v4(3)
        if ((abs(s1-1.0_wp) < 0.1_wp**07).and.(abs(s2-1.0_wp)       &
            &       < 0.1_wp**07).and.(abs(s3-1.0_wp) < 0.1_wp**07)) then
        beta = 0.0_wp
        phi  = 0.0_wp
    else
        beta   = PI*0.5_wp
        dum    = 1.0_wp/sqrt(v2(1)**2+v2(2)**2+v2(3)**2)
        v2(1)  = v2(1)*dum
        v2(2)  = v2(2)*dum
        v2(3)  = v2(3)*dum
        dum    = 1.0_wp/sqrt(v3(1)**2+v3(2)**2+v3(3)**2)
        v3(1)  = v3(1)*dum
        v3(2)  = v3(2)*dum
        v3(3)  = v3(3)*dum
        dum    = 1.0_wp/sqrt(v4(1)**2+v4(2)**2+v4(3)**2)
        v4(1)  = v4(1)*dum
        v4(2)  = v4(2)*dum
        v4(3)  = v4(3)*dum
        phi(1) = v3(1)*v4(1)+v3(2)*v4(2)+v3(3)*v4(3)
        phi(2) = v2(1)*v4(1)+v2(2)*v4(2)+v2(3)*v4(3)
        phi(3) = v2(1)*v3(1)+v2(2)*v3(2)+v2(3)*v3(3)
        do i=1, 3
            if( abs(phi(i)-1.0_wp) < 0.1_wp**10 )then
                phi(i) = 0.0_wp
            else
                phi(i) = acos(phi(i))
            endif
        enddo
        endif
        ws = (phi(1)+phi(2)+phi(3))-(2.0_wp*PI)
        if( abs(ws) > 0.1_wp**6 )then
            if( abs(phi(1)+phi(2)-phi(3)) < 0.1_wp**10 )then
                phi(3) = (2.0_wp*PI)-phi(3)
            elseif( abs(phi(2)+phi(3)-phi(1)) < 0.1_wp**10 )then
                phi(1) = (2.0_wp*PI)-phi(1)
            elseif( abs(phi(1)+phi(3)-phi(2)) < 0.1_wp**10 )then
                phi(2) = (2.0_wp*PI)-phi(2)
            endif
        endif
    end subroutine qml_no3_planarnew
end module chempeslib_no3_jcp2017_kernel
