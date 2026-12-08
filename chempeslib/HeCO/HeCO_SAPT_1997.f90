! System:                        HeCO
! Functional form:               symmetry-adapted perturbation theory fit
! Common name:                   Heijmen et al. He--CO interaction potential
! Reference:                     T. G. A. Heijmen et al., J. Chem. Phys. 107, 9921 (1997), doi:10.1063/1.475290
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; fit parameters are embedded
! Notes:                         Interaction energy only; zero angle is C--O--He.

!> @brief Evaluate the Heijmen et al. He--CO interaction potential.
module chempeslib_heco_sapt_1997_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! The coefficient names and tensor ordering follow HECOPOT.
    real(wp), parameter :: ael(0:10,0:3) = reshape([ &
        & -1.422150074e+01_wp, -8.113611894e+01_wp, 4.098642011e+00_wp, -3.909194778e+01_wp, &
        & 4.285694244e+00_wp, 1.789254423e+00_wp, 6.384209612e-01_wp, 2.600604469e+00_wp, &
        & -1.593748989e+00_wp, 9.946409878e-01_wp, 1.995676441e-01_wp, -3.750862636e+00_wp, &
        & 6.274075702e+01_wp, -6.881469652e+00_wp, 3.383640008e+01_wp, 4.479472324e-01_wp, &
        & 3.735383535e+00_wp, -6.553060767e+00_wp, 2.375716427e-01_wp, -5.613142927e+00_wp, &
        & 2.716267536e+00_wp, 9.039472910e-02_wp, 3.806821860e+01_wp, 4.776459727e+01_wp, &
        & 2.745587928e+01_wp, 4.628163027e+01_wp, -1.062485746e+01_wp, 8.322695219e+00_wp, &
        & -5.174757095e+00_wp, 4.466351875e+00_wp, -1.416176502e+01_wp, 3.540704425e+00_wp, &
        & 1.197462685e+01_wp, 2.125840902e+01_wp, -1.838526932e+01_wp, 1.111500692e+01_wp, &
        & 3.708575359e+00_wp, 9.875933340e+00_wp, 9.946059532e+00_wp, -5.399378800e+00_wp, &
        & 2.461378977e+01_wp, -3.863862397e+01_wp, 1.104028201e+01_wp, 6.350539295e+01_wp ], [11, 4])
    real(wp), parameter :: bel(0:10,0:3) = reshape([ &
        & -1.525144294e+01_wp, 2.189734856e+01_wp, -3.940969007e+01_wp, 9.550777405e+00_wp, &
        & -1.581730033e+01_wp, -5.369498028e-01_wp, -3.116645538e+00_wp, -4.408545844e-01_wp, &
        & 1.221185602e+00_wp, -4.100215689e-01_wp, -5.861465278e-01_wp, -1.106111500e+01_wp, &
        & -1.665340670e+01_wp, -3.166329430e+01_wp, -4.685731615e+00_wp, -1.924185118e+01_wp, &
        & 1.466660946e+00_wp, -3.346012388e+00_wp, 5.557066250e-01_wp, 9.379975431e-01_wp, &
        & -6.751186507e-01_wp, -2.906711383e-01_wp, -1.198937620e+01_wp, -1.304290495e+01_wp, &
        & -1.891718111e+01_wp, -1.060980485e+01_wp, -8.276449356e+00_wp, 6.656549311e-02_wp, &
        & -2.927879128e+00_wp, 4.369790170e-02_wp, 2.246666547e+00_wp, -5.828377975e-01_wp, &
        & -2.557256393e+00_wp, -5.272647817e+00_wp, 3.538637918e+00_wp, -5.468446373e+00_wp, &
        & -4.833929080e-01_wp, -4.515788416e+00_wp, -1.031221319e+00_wp, -3.591392398e-01_wp, &
        & -4.189280807e+00_wp, 7.181191547e+00_wp, -1.999557096e+00_wp, -1.269547078e+01_wp ], [11, 4])
    real(wp), parameter :: alel(0:10) = [ &
        & 2.192189185e+00_wp, 1.063851301e-01_wp, 1.324275408e-01_wp, 4.489446452e-02_wp, &
        & -1.346001914e-02_wp, -1.441357334e-02_wp, 3.261787106e-02_wp, -8.308586911e-04_wp, &
        & -5.742647714e-02_wp, 1.894947882e-03_wp, 2.655747088e-02_wp ]
    real(wp), parameter :: aex(0:8,0:3) = reshape([ &
        & 2.193469114e+01_wp, 2.910571808e+02_wp, -1.230436992e+00_wp, 1.022904584e+02_wp, &
        & 4.169236610e+01_wp, 2.802621910e+00_wp, 4.764540321e+01_wp, -3.749235807e+01_wp, &
        & 1.393850275e+01_wp, 4.522251381e+01_wp, -2.501388947e+01_wp, 2.032504941e+02_wp, &
        & 1.130755851e+01_wp, 5.990772789e+01_wp, -4.129180045e+01_wp, 7.197878522e+01_wp, &
        & -2.402123733e+01_wp, 1.940306621e+01_wp, -9.588646222e+01_wp, 7.588878575e+01_wp, &
        & 7.823302906e+01_wp, -4.146491020e+01_wp, 4.734945316e+01_wp, -2.737404023e+01_wp, &
        & 6.995798610e+01_wp, -4.398839048e+01_wp, 2.919675686e+01_wp, -6.251382976e+01_wp, &
        & 1.158075503e+02_wp, -8.066734767e+01_wp, 3.074482299e+01_wp, 8.722885778e+00_wp, &
        & -1.297761147e+01_wp, 2.986285602e+01_wp, -3.047256277e+01_wp, 2.957892106e+01_wp ], [9, 4])
    real(wp), parameter :: bex(0:8,0:3) = reshape([ &
        & 4.570413991e+01_wp, -1.172778496e+02_wp, 7.601512390e+01_wp, -5.228258837e+01_wp, &
        & 2.210020478e+01_wp, -6.064856369e+00_wp, -9.153866151e+00_wp, 9.407794857e+00_wp, &
        & -3.316015814e+00_wp, 1.565784049e+01_wp, -2.105309561e+01_wp, 2.124716124e+01_wp, &
        & -3.986667365e+01_wp, 2.737518369e+01_wp, -4.422177305e+00_wp, -6.586933867e+00_wp, &
        & 2.822875470e+00_wp, -3.457190361e+00_wp, 2.710399231e+01_wp, -2.531261892e+01_wp, &
        & 6.343112683e+00_wp, -3.471788168e+00_wp, 1.016326583e+01_wp, -5.761679528e+00_wp, &
        & -5.603806390e+00_wp, 5.890266126e+00_wp, -4.002267518e+00_wp, 1.534933930e+01_wp, &
        & -3.010497605e+01_wp, 2.169417497e+01_wp, -9.460429690e+00_wp, 2.223345839e+00_wp, &
        & -1.279521473e+00_wp, -2.566533773e+00_wp, 4.078157469e+00_wp, -4.211145625e+00_wp ], [9, 4])
    real(wp), parameter :: alex(0:8) = [ &
        & 2.093526578e+00_wp, -3.824816296e-02_wp, -3.718543811e-02_wp, 3.971797035e-02_wp, &
        & 6.333725788e-02_wp, 4.084550947e-03_wp, -3.195372742e-02_wp, -1.838021762e-03_wp, &
        & 5.810388188e-03_wp ]
    real(wp), parameter :: ad(0:8,0:3) = reshape([ &
        & -2.386339070e+00_wp, -3.032199829e-01_wp, -2.371493136e+00_wp, 4.080264389e-01_wp, &
        & -5.789868957e-01_wp, 1.836560139e-01_wp, -8.592822518e-02_wp, -2.836949832e-02_wp, &
        & -1.100291257e-01_wp, -1.108079179e+00_wp, -6.415663400e-01_wp, -1.960450192e+00_wp, &
        & 2.436676543e-01_wp, -6.492876897e-01_wp, 2.551081501e-01_wp, -1.744326136e-01_wp, &
        & -2.842027553e-02_wp, -8.627090151e-02_wp, -3.541934886e-01_wp, 2.295530226e-01_wp, &
        & -1.222351141e+00_wp, 6.970157283e-01_wp, 1.716493755e-01_wp, -2.783338731e+00_wp, &
        & 5.780661330e-01_wp, 2.190863785e+00_wp, -9.416210920e-01_wp, -3.388494010e-01_wp, &
        & 1.294827967e+00_wp, -1.958311593e+00_wp, 3.271068583e+00_wp, 2.189358632e+00_wp, &
        & -1.163779598e+01_wp, 2.690959252e+00_wp, 8.729380951e+00_wp, -3.576097176e+00_wp ], [9, 4])
    real(wp), parameter :: bd(0:8) = [ &
        & 1.547970309e+00_wp, 1.856568345e-01_wp, -3.607900868e-02_wp, -6.377735532e-02_wp, &
        & 3.994100379e-02_wp, 7.685435716e-03_wp, -1.574479951e-02_wp, 2.635401640e-03_wp, &
        & 6.971358777e-03_wp ]
    real(wp), parameter :: bdd(0:8) = [ &
        & 1.479139111e+00_wp, 3.248676448e-01_wp, -1.172032579e-01_wp, -9.052665701e-02_wp, &
        & 9.045032554e-02_wp, 1.502017036e-02_wp, -3.950339016e-02_wp, -1.036799753e-03_wp, &
        & 1.362416006e-02_wp ]
    real(wp), parameter :: ai(0:10,0:3) = reshape([ &
        & -1.213222085e+02_wp, -7.723214191e+01_wp, -2.518672006e+02_wp, -6.652210583e+01_wp, &
        & -1.209231749e+02_wp, -4.716438734e+01_wp, -4.595527257e+01_wp, -2.241708805e+01_wp, &
        & -1.392259492e+01_wp, -9.738891868e+00_wp, -4.426371578e+00_wp, -1.097067889e+02_wp, &
        & -1.141601482e+02_wp, -3.059607528e+02_wp, -9.523719164e+01_wp, -1.885023056e+02_wp, &
        & -5.922373299e+01_wp, -7.753578134e+01_wp, -3.491041785e+01_wp, -2.711222034e+01_wp, &
        & -1.783762895e+01_wp, -8.252757477e+00_wp, -7.524438820e+01_wp, -9.152875027e+01_wp, &
        & -2.132697032e+02_wp, -9.104641121e+01_wp, -1.589654926e+02_wp, -5.073740445e+01_wp, &
        & -7.403703011e+01_wp, -2.976404558e+01_wp, -2.902676284e+01_wp, -1.802009795e+01_wp, &
        & -8.973870200e+00_wp, -3.139555666e+01_wp, -4.094323100e+01_wp, -1.021995990e+02_wp, &
        & -4.466585855e+01_wp, -7.800306122e+01_wp, -2.319257580e+01_wp, -4.037423831e+01_wp, &
        & -1.489538742e+01_wp, -1.762769008e+01_wp, -9.332195404e+00_wp, -5.299965506e+00_wp ], [11, 4])
    real(wp), parameter :: bi(0:8) = [ &
        & 2.409837467e+00_wp, 2.298384968e-01_wp, 7.225805817e-02_wp, -2.014725761e-02_wp, &
        & 1.920183507e-02_wp, 3.634996627e-02_wp, 1.023122438e-02_wp, -4.822596864e-03_wp, &
        & -2.418297929e-03_wp ]
    real(wp), parameter :: cd(6:12,0:6,0:3) = reshape([ &
        & -1.082869054e+01_wp, 0.e+00_wp, -2.544933386e+02_wp, 0.e+00_wp, &
        & -5.682601022e+03_wp, 0.e+00_wp, -5.519872477e+04_wp, 0.e+00_wp, &
        & 2.820276291e+01_wp, 0.e+00_wp, 1.229077289e+03_wp, 0.e+00_wp, &
        & 3.533696995e+04_wp, 0.e+00_wp, -1.276921202e+00_wp, 0.e+00_wp, &
        & -2.717994770e+02_wp, 0.e+00_wp, -9.975314208e+03_wp, 0.e+00_wp, &
        & -1.040533212e+05_wp, 0.e+00_wp, -1.082303500e+00_wp, 0.e+00_wp, &
        & 6.290134020e+02_wp, 0.e+00_wp, 2.861562638e+04_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 1.047517133e+01_wp, 0.e+00_wp, &
        & -2.067893798e+03_wp, 0.e+00_wp, -2.328174525e+04_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, -3.000437654e+01_wp, 0.e+00_wp, &
        & 4.397860625e+03_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 1.060373807e+02_wp, 0.e+00_wp, &
        & 7.652976787e+02_wp, -4.790599969e+00_wp, 0.e+00_wp, -9.223687096e+01_wp, &
        & 0.e+00_wp, -2.630941125e+03_wp, 0.e+00_wp, -2.853155783e+04_wp, &
        & 0.e+00_wp, -1.623651223e+00_wp, 0.e+00_wp, 1.497001596e+02_wp, &
        & 0.e+00_wp, 1.137431652e+04_wp, 0.e+00_wp, -2.770557501e+00_wp, &
        & 0.e+00_wp, -1.536490510e+02_wp, 0.e+00_wp, -6.004409738e+03_wp, &
        & 0.e+00_wp, -6.469059521e+04_wp, 0.e+00_wp, 2.783700032e+00_wp, &
        & 0.e+00_wp, 4.894832849e+02_wp, 0.e+00_wp, 2.236823170e+04_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, -7.900727617e+00_wp, &
        & 0.e+00_wp, -2.528582648e+03_wp, 0.e+00_wp, -2.733795078e+04_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, -9.976853019e+00_wp, &
        & 0.e+00_wp, 8.246118663e+03_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 1.085983993e+02_wp, &
        & 0.e+00_wp, 7.780377042e+02_wp, -2.812347233e+00_wp, 0.e+00_wp, &
        & -3.582162551e+01_wp, 0.e+00_wp, -1.095232589e+03_wp, 0.e+00_wp, &
        & -1.254547786e+04_wp, 0.e+00_wp, 6.379543614e+00_wp, 0.e+00_wp, &
        & 1.246096432e+02_wp, 0.e+00_wp, 5.668012809e+03_wp, 0.e+00_wp, &
        & -2.489109278e+00_wp, 0.e+00_wp, -7.523702495e+01_wp, 0.e+00_wp, &
        & -2.219441506e+03_wp, 0.e+00_wp, -2.261924024e+04_wp, 0.e+00_wp, &
        & 2.475239283e+00_wp, 0.e+00_wp, 7.425967851e+01_wp, 0.e+00_wp, &
        & 6.065395516e+03_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & -1.856218410e+01_wp, 0.e+00_wp, -1.064260554e+03_wp, 0.e+00_wp, &
        & -1.067002097e+04_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 3.247139761e+01_wp, 0.e+00_wp, 4.512684254e+03_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & -3.409171207e+01_wp, 0.e+00_wp, -2.584954054e+02_wp, -1.623728894e+00_wp, &
        & 0.e+00_wp, -2.051573007e+01_wp, 0.e+00_wp, -4.755286796e+02_wp, &
        & 0.e+00_wp, -5.013924376e+03_wp, 0.e+00_wp, 7.209456946e+00_wp, &
        & 0.e+00_wp, 2.426543363e+02_wp, 0.e+00_wp, 7.202616237e+03_wp, &
        & 0.e+00_wp, -1.532387308e+00_wp, 0.e+00_wp, -4.544278301e+01_wp, &
        & 0.e+00_wp, -1.105560127e+03_wp, 0.e+00_wp, -1.041686398e+04_wp, &
        & 0.e+00_wp, 9.558124416e-01_wp, 0.e+00_wp, 9.123860866e+01_wp, &
        & 0.e+00_wp, 3.439411769e+03_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, -1.209421547e+01_wp, 0.e+00_wp, -3.768292554e+02_wp, &
        & 0.e+00_wp, -3.423818340e+03_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 2.461404721e+01_wp, 0.e+00_wp, 1.308525594e+03_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, -7.310999780e+01_wp, 0.e+00_wp, -5.375235405e+02_wp ], [7, 7, 4])
    real(wp), parameter :: ci(6:12,0:6,0:3) = reshape([ &
        & 6.183263214e-02_wp, 0.e+00_wp, -4.729079539e+00_wp, 0.e+00_wp, &
        & -3.887196369e+01_wp, 0.e+00_wp, -3.440241194e+02_wp, 0.e+00_wp, &
        & 1.348572536e+00_wp, 0.e+00_wp, 9.607359944e+00_wp, 0.e+00_wp, &
        & 8.869588146e+01_wp, 0.e+00_wp, 6.183263214e-02_wp, 0.e+00_wp, &
        & -5.404662331e+00_wp, 0.e+00_wp, -1.888141828e+02_wp, 0.e+00_wp, &
        & -5.815676326e+02_wp, 0.e+00_wp, 8.990483574e-01_wp, 0.e+00_wp, &
        & 2.265356846e+00_wp, 0.e+00_wp, 2.136122382e+01_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, -4.053496748e+00_wp, 0.e+00_wp, &
        & -1.190439888e+02_wp, 0.e+00_wp, -2.448956860e+03_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 2.454430223e-01_wp, 0.e+00_wp, &
        & 2.269164379e+00_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, -5.222455175e+01_wp, 0.e+00_wp, &
        & -2.185798610e+03_wp, 6.943366249e-01_wp, 0.e+00_wp, 6.294227341e+00_wp, &
        & 0.e+00_wp, 5.168934484e+01_wp, 0.e+00_wp, -5.230876853e+02_wp, &
        & 0.e+00_wp, -3.564504443e+00_wp, 0.e+00_wp, -1.369005422e+01_wp, &
        & 0.e+00_wp, 1.406700297e+01_wp, 0.e+00_wp, 6.943366249e-01_wp, &
        & 0.e+00_wp, 7.193402677e+00_wp, 0.e+00_wp, 3.802210638e+01_wp, &
        & 0.e+00_wp, -1.115389779e+03_wp, 0.e+00_wp, -2.376336292e+00_wp, &
        & 0.e+00_wp, -3.794139718e+00_wp, 0.e+00_wp, -7.909685824e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 5.395052004e+00_wp, &
        & 0.e+00_wp, 1.884558509e+01_wp, 0.e+00_wp, -2.114946373e+03_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, -1.667198562e-01_wp, &
        & 0.e+00_wp, 1.249598638e-02_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, -4.507312011e+00_wp, &
        & 0.e+00_wp, -2.758588364e+03_wp, 7.594004123e-01_wp, 0.e+00_wp, &
        & 1.535584494e+00_wp, 0.e+00_wp, 1.265681084e+01_wp, 0.e+00_wp, &
        & -1.053005329e+02_wp, 0.e+00_wp, 4.189733395e+00_wp, 0.e+00_wp, &
        & 5.087469493e+00_wp, 0.e+00_wp, -7.294163363e+01_wp, 0.e+00_wp, &
        & 7.594004123e-01_wp, 0.e+00_wp, 1.754953716e+00_wp, 0.e+00_wp, &
        & 1.647658763e+02_wp, 0.e+00_wp, -4.244935083e+02_wp, 0.e+00_wp, &
        & 2.793155620e+00_wp, 0.e+00_wp, 4.300464650e-01_wp, 0.e+00_wp, &
        & -1.515427768e+01_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 1.316215320e+00_wp, 0.e+00_wp, 1.063673863e+02_wp, 0.e+00_wp, &
        & 9.733062476e+02_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & -2.222315248e-01_wp, 0.e+00_wp, -8.888857803e-01_wp, 0.e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 5.317208211e+01_wp, 0.e+00_wp, -1.630521134e+02_wp, 1.356890690e+00_wp, &
        & 0.e+00_wp, -2.087894107e+00_wp, 0.e+00_wp, -1.712747765e+01_wp, &
        & 0.e+00_wp, 1.737984243e+02_wp, 0.e+00_wp, 2.439211487e+00_wp, &
        & 0.e+00_wp, 8.703697201e+00_wp, 0.e+00_wp, -9.580027004e+00_wp, &
        & 0.e+00_wp, 1.356890690e+00_wp, 0.e+00_wp, -2.386164652e+00_wp, &
        & 0.e+00_wp, 4.562167358e+01_wp, 0.e+00_wp, 2.496131260e+02_wp, &
        & 0.e+00_wp, 1.626140960e+00_wp, 0.e+00_wp, 3.773289911e+00_wp, &
        & 0.e+00_wp, 1.661817010e+01_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, -1.789623279e+00_wp, 0.e+00_wp, 3.186336437e+01_wp, &
        & 0.e+00_wp, 1.727827304e+03_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 2.226083618e-01_wp, 0.e+00_wp, 1.807876534e+00_wp, &
        & 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, 0.e+00_wp, &
        & 0.e+00_wp, 2.131138829e+01_wp, 0.e+00_wp, 1.138565305e+03_wp ], [7, 7, 4])

    contains

    !> @brief Evaluate the HeCO energy and optional numerical Cartesian gradient.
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

    !> @brief Convert He,C,O Cartesian coordinates to the published three Jacobi coordinates.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        ! Isotope masses in u, as specified by Heijmen et al., JCP 107, 9925 (1997).
        real(wp), parameter :: co_masses(2) = [12.0_wp, 15.99491_wp]
        real(wp)            :: radius, bond, cosine_theta
        logical             :: valid
        values = 0.0_wp
        if( status%failed() ) return
        call rigid_diatom_jacobi_coordinates(coordinates, co_masses, radius, cosine_theta, valid)
        bond = cartesian_distance(coordinates(2,:), coordinates(3,:))*angstrom_to_bohr
        if( .not. valid .or. radius <= epsilon(1.0_wp)*bond )then
            call status%set(status_invalid_input, 'HeCO_SAPT_1997 requires a nonzero CO bond and He-COM distance')
            return
        endif
        ! The core returns He-to-COM dotted with C-to-O. The published fit uses COM-to-He.
        values(1) = interaction_hartree(radius, bond, -cosine_theta)*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Contract the four SAPT contributions in bohr and hartree as the CO bond stretches.
    pure function interaction_hartree( radius, bond, cosine_theta ) result( energy )
        use chempeslib_dispersion,        only: tang_toennies_damping
        use chempeslib_special_functions, only: associated_legendre_polynomial
        real(wp), intent(in) :: radius, bond, cosine_theta
        real(wp)             :: energy, powers(0:3), legendre(0:10), elongation, electrostatic, exchange, dispersion, induction
        real(wp)             :: induction_exponent, dispersion_damping, dispersion_coefficient, induction_coefficient
        integer              :: degree, order
        elongation = bond-2.132_wp
        powers     = [1.0_wp, elongation, elongation**2, elongation**3]
        do degree=0, 10
            legendre(degree) = associated_legendre_polynomial(degree, 0, cosine_theta)
        enddo
        electrostatic = dot_product(legendre, matmul(ael+radius*bel, powers))*exp(-radius*dot_product(alel, legendre))
        exchange = dot_product(legendre(:8), matmul(aex+radius*bex, powers))*exp(-radius*dot_product(alex, &
            & legendre(:8)))
        dispersion         = dot_product(legendre(:8), matmul(ad, powers))*exp(-radius*dot_product(bd, legendre(:8)))
        induction_exponent = dot_product(bi, legendre(:8))
        induction          = dot_product(legendre, matmul(ai, powers))*exp(-radius*induction_exponent)
        dispersion_damping = dot_product(bdd, legendre(:8))
        do order=6, 12
            dispersion_coefficient = 0.0_wp; induction_coefficient = 0.0_wp
            do degree=mod(order, 2), min(order-4, 6), 2
                dispersion_coefficient = dispersion_coefficient+legendre(degree)*dot_product(cd(order,degree,:), powers)
                induction_coefficient  = induction_coefficient+legendre(degree)*dot_product(ci(order,degree,:), powers)
            enddo
            dispersion = dispersion+dispersion_coefficient*tang_toennies_damping(order, radius*dispersion_damping)/ &
                & radius**order
            induction = induction+induction_coefficient*tang_toennies_damping(order, radius*induction_exponent)/ &
                & radius**order
        enddo
        energy = electrostatic+exchange+dispersion+induction
    end function interaction_hartree
end module chempeslib_heco_sapt_1997_pes

!> @brief Expose HeCO_SAPT_1997 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_heco_sapt_1997_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
