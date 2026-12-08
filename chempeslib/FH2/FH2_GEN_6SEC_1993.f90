!   System:          FH2
!   Functional form: Double many-body expansion
!   Common name:     6SEC
!   Reference:          S. L. Mielke, G. C. Lynch,
!                       diat_d. G. Truhlar, and diat_d. W. Schwenke
!                       Chem. Phys. Lett. 216, 441-446 (1993)
! Number of bodies: 3
! Interface: potlib2001
! Number of electronic states: 1
! Number of derivatives: 1
!   prepare_local_context must be called once before any call to POT.
!   The potential parameters are included through the subprogram
!   BLOCK DATA PTPACM.
!   The coordinates, potential energy for the ground electronic state, a
!   the derivatives of the potential energy for the ground electronic st
!   with respect to the coordinates are passed through the common block
!   The potential energy in the three asymptotic valleys are
!   stored in the common block ASYCM:
!   The potential energy in the AB valley, asycm_easyab, is equal to the poten
!   energy of the H "infinitely" far from the FH diatomic, with the
!   FH diatomic at its equilibrium configuration.  Similarly, the terms
!   asycm_easybc and asycm_easyac represent the H2 and the FH asymptotic valleys,
!   respectively.
!   All the information passed through the common blocks PT1CM and ASYCM
!   is in Hartree atomic units.
!        This potential is written such that:
!                       R(1) = R(F-H)
!                       R(2) = R(H-H)
!                       R(3) = R(H-F)
!   The flags that indicate what calculations should be carried out in
!   the potential routine are passed through the common block PT2CM:
!   where:
!        surface_requests - which electronic states availalble
!                 (1,1) = 1 as only gs state available
!        requested_derivative_order  = 0 => no derivatives should be calculated
!        requested_derivative_order  = 1 => calculate first derivatives
!        usricm_nflag - these integer values can be used to flag options
!                 within the potential;
!   Potential parameters' default settings
!                  Variable            Default value
!                  requested_derivative_order                1
!                  usricm_nflag(18)           6
!   ENERGY  = E(EHF) + E(CORR) + De(H2)
!   E(EHF)  = E(London) + E(3-body)
!   E(CORR) = ECORR(2-body) + ECORR(3-body)
!   Note:  The zero of energy for this surface is F infinitely far
!          from H2 at R(H2) = Re(H2).
!          To get the zero of energy R1 must be at least 50 a.u.

!> @brief Implement FH2_GEN_6SEC_1993, a potential energy surface for FH2.
module chempeslib_fh2_gen_6sec_1993_pes
    use chempeslib_units,     only: hartree_to_kilocalorie_per_mole
    use chempeslib_constants, only: PI
    use chempeslib_kinds,     only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the FH2_GEN_6SEC_1993 potential energy surface for FH2.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status, only: chempeslib_status_t, status_derivative_unavailable, status_invalid_input
        use chempeslib_units,  only: hartree_per_bohr_to_ev_per_angstrom
        use chempeslib_units,  only: bohr_to_angstrom, hartree_to_electronvolt
        use chempeslib_kinds,  only: wp
        implicit none
        type(chempeslib_status_t), intent(out), optional :: status
        ! number of electronic state
        integer, parameter    :: nstates = 1
        integer, parameter    :: natoms  = 3
        integer, parameter    :: natom   = 25
        integer, parameter    :: isurf   = 5
        integer, parameter    :: jsurf   = int(isurf*(isurf+1)/2)
        integer, parameter    :: n3atom  = 75
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        real(wp)              :: asycm_easyab
        real(wp)              :: asycm_easyac
        real(wp)              :: asycm_easybc
        real(wp)              :: atat_chf(10)
        real(wp)              :: atat_chh(10)
        real(wp)              :: coeff_cfhh
        real(wp)              :: coeff_chhf
        real(wp)              :: csi_fcsi
        real(wp)              :: csi_fcsi1
        real(wp)              :: csi_fcsi2
        real(wp)              :: dampc_ad1
        real(wp)              :: dampc_ad2
        real(wp)              :: dampc_ad3
        real(wp)              :: dampc_bd1
        real(wp)              :: dampc_bd2
        real(wp)              :: dampc_bd3
        real(wp)              :: decm_disse(3)
        real(wp)              :: degsdrcm_dcorr2(3)
        real(wp)              :: degsdrcm_dcorr3(3)
        real(wp)              :: degsdrcm_de3c(3)
        real(wp)              :: degsdrcm_dldr(3)
        real(wp)              :: diat_a1(3)
        real(wp)              :: diat_a2(3)
        real(wp)              :: diat_a3(3)
        real(wp)              :: diat_d(3)
        real(wp)              :: diat_gamma(3)
        real(wp)              :: dispc_alph0
        real(wp)              :: dispc_alph1
        real(wp)              :: dispc_bet0
        real(wp)              :: dispc_bet1
        real(wp)              :: dist_r0(3)
        real(wp)              :: dist_rm(3)
        real(wp)              :: dpc_ddp1(3)
        real(wp)              :: dpc_ddp2(3)
        real(wp)              :: dpc_ddp3(3)
        real(wp)              :: dpc_dp1(3)
        real(wp)              :: dpc_dp2(3)
        real(wp)              :: dpc_dp3(3)
        real(wp)              :: engycm_e3c
        real(wp)              :: engycm_ecor2b
        real(wp)              :: engycm_ecor3b
        real(wp)              :: engycm_elond
        real(wp)              :: cartesian_coordinates(natom,3)
        integer               :: coordinate_representation
        integer               :: maximum_derivative_order
        integer               :: maximum_excited_state
        integer               :: atom_count
        character(len=75)     :: infocm_ref(5)
        real(wp)              :: kkp_ck1(10)
        real(wp)              :: kkp_ck2(10)
        real(wp)              :: kkp_ck3(10)
        real(wp)              :: kkp_ckp1(10)
        real(wp)              :: kkp_ckp2(10)
        real(wp)              :: kkp_ckp3(10)
        real(wp)              :: local_alf
        real(wp)              :: local_alfp
        real(wp)              :: local_alft
        real(wp)              :: local_betp
        real(wp)              :: local_c3c
        real(wp)              :: local_p3c
        real(wp)              :: local_q3c
        real(wp)              :: mint_rmt(3)
        real(wp)              :: par_bhf(5)
        real(wp)              :: par_bhh(5)
        real(wp)              :: potdcm_vdum(10)
        real(wp)              :: ground_state_internal_gradient(n3atom)
        real(wp)              :: ground_state_energy
        real(wp)              :: pt1cm_r(n3atom)
        real(wp)              :: pt3cm_ezero(isurf+1)
        real(wp)              :: excited_state_internal_gradients(n3atom,isurf)
        real(wp)              :: excited_state_energies(isurf)
        real(wp)              :: diabatic_internal_gradients(n3atom,jsurf)
        real(wp)              :: diabatic_couplings(jsurf)
        real(wp)              :: ref_ro(3)
        real(wp)              :: swpar_dec(3)
        real(wp)              :: swpar_dsw(3,3)
        real(wp)              :: swpar_rb(3)
        real(wp)              :: swpar_sw(3)
        real(wp)              :: tpar_p(4)
        real(wp)              :: tpar_xhf(3)
        real(wp)              :: tpar_xhh(3)
        real(wp)              :: trial_eta1(10)
        real(wp)              :: trial_eta2(10)
        real(wp)              :: trial_eta3(10)
        real(wp)              :: trial_etap1(10)
        real(wp)              :: trial_etap2(10)
        real(wp)              :: trial_etap3(10)
        real(wp)              :: input_cartesian(natom,3)
        integer               :: surface_requests(isurf+1,isurf+1)
        integer               :: requested_derivative_order
        real(wp)              :: output_excited_state_gradients(natom,3,isurf)
        real(wp)              :: output_ground_state_gradient(natom,3)
        real(wp)              :: output_diabatic_gradients(natom,3,jsurf)
        real(wp)              :: output_excited_state_energies(isurf)
        real(wp)              :: output_ground_state_energy
        real(wp)              :: output_diabatic_couplings(jsurf)
        real(wp)              :: excited_state_cartesian_gradients(natom,3,isurf)
        real(wp)              :: ground_state_cartesian_gradient(natom,3)
        real(wp)              :: diabatic_cartesian_gradients(natom,3,jsurf)
        integer               :: last_requested_excited_state
        integer               :: last_requested_coupling
        integer               :: first_requested_excited_state
        integer               :: first_requested_coupling
        real(wp)              :: vtanh_drtanh(3,10)
        real(wp)              :: vtanh_rtanh(3,10)
        real(wp)              :: v
        integer               :: iatom, idir, istate
        !initialize
        asycm_easyab                      = 0.e0_wp; asycm_easyac = 0.e0_wp; asycm_easybc = 0.e0_wp; atat_chf = 0.e0_wp; atat_chh = 0.e0_wp
        coeff_cfhh                        = 0.e0_wp; coeff_chhf = 0.e0_wp; csi_fcsi = 0.e0_wp; csi_fcsi1 = 0.e0_wp; csi_fcsi2 = 0.e0_wp; dampc_ad1 = 0.e0_wp
        dampc_ad2                         = 0.e0_wp; dampc_ad3 = 0.e0_wp; dampc_bd1 = 0.e0_wp; dampc_bd2 = 0.e0_wp; dampc_bd3 = 0.e0_wp; decm_disse = 0.e0_wp
        degsdrcm_dcorr2                   = 0.e0_wp; degsdrcm_dcorr3 = 0.e0_wp; degsdrcm_de3c = 0.e0_wp; degsdrcm_dldr = 0.e0_wp; diat_a1 = 0.e0_wp
        diat_a2                           = 0.e0_wp; diat_a3 = 0.e0_wp; diat_d = 0.e0_wp; diat_gamma = 0.e0_wp; dispc_alph0 = 0.e0_wp; dispc_alph1 = 0.e0_wp
        dispc_bet0                        = 0.e0_wp; dispc_bet1 = 0.e0_wp; dist_r0 = 0.e0_wp; dist_rm = 0.e0_wp; dpc_ddp1 = 0.e0_wp; dpc_ddp2 = 0.e0_wp
        dpc_ddp3                          = 0.e0_wp; dpc_dp1 = 0.e0_wp; dpc_dp2 = 0.e0_wp; dpc_dp3 = 0.e0_wp; engycm_e3c = 0.e0_wp; engycm_ecor2b = 0.e0_wp
        engycm_ecor3b                     = 0.e0_wp; engycm_elond = 0.e0_wp; cartesian_coordinates = 0.e0_wp; coordinate_representation = 0
        maximum_derivative_order          = 0; maximum_excited_state = 0; atom_count = 0
        infocm_ref                        = ' '
        kkp_ck1                           = 0.e0_wp
        kkp_ck2                           = 0.e0_wp
        kkp_ck3                           = 0.e0_wp
        kkp_ckp1                          = 0.e0_wp
        kkp_ckp2                          = 0.e0_wp
        kkp_ckp3                          = 0.e0_wp
        local_alf                         = 0.e0_wp
        local_alfp                        = 0.e0_wp
        local_alft                        = 0.e0_wp
        local_betp                        = 0.e0_wp
        local_c3c                         = 0.e0_wp
        local_p3c                         = 0.e0_wp
        local_q3c                         = 0.e0_wp
        mint_rmt                          = 0.e0_wp
        par_bhf                           = 0.e0_wp
        par_bhh                           = 0.e0_wp
        potdcm_vdum                       = 0.e0_wp
        ground_state_internal_gradient    = 0.e0_wp
        ground_state_energy               = 0.e0_wp
        pt1cm_r                           = 0.e0_wp
        pt3cm_ezero                       = 0.e0_wp
        excited_state_internal_gradients  = 0.e0_wp
        excited_state_energies            = 0.e0_wp
        diabatic_internal_gradients       = 0.e0_wp
        diabatic_couplings                = 0.e0_wp
        ref_ro                            = 0.e0_wp
        swpar_dec                         = 0.e0_wp
        swpar_dsw                         = 0.e0_wp
        swpar_rb                          = 0.e0_wp
        swpar_sw                          = 0.e0_wp
        tpar_p                            = 0.e0_wp
        tpar_xhf                          = 0.e0_wp
        tpar_xhh                          = 0.e0_wp
        trial_eta1                        = 0.e0_wp
        trial_eta2                        = 0.e0_wp
        trial_eta3                        = 0.e0_wp
        trial_etap1                       = 0.e0_wp
        trial_etap2                       = 0.e0_wp
        trial_etap3                       = 0.e0_wp
        input_cartesian                   = 0.e0_wp
        surface_requests                  = 0
        requested_derivative_order        = 0
        output_excited_state_gradients    = 0.e0_wp
        output_ground_state_gradient      = 0.e0_wp
        output_diabatic_gradients         = 0.e0_wp
        output_excited_state_energies     = 0.e0_wp
        output_ground_state_energy        = 0.e0_wp
        output_diabatic_couplings         = 0.e0_wp
        excited_state_cartesian_gradients = 0.e0_wp
        ground_state_cartesian_gradient   = 0.e0_wp
        diabatic_cartesian_gradients      = 0.e0_wp
        last_requested_excited_state      = 0
        last_requested_coupling           = 0
        first_requested_excited_state     = 0
        first_requested_coupling          = 0
        vtanh_drtanh                      = 0.e0_wp
        vtanh_rtanh                       = 0.e0_wp
        surface_requests = reshape([1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
            & 0, 0, 0, 0, 0, 0, 0, 0, 0], shape(surface_requests))
        requested_derivative_order = 0
        coordinate_representation  = 3
        maximum_excited_state      = 0
        maximum_derivative_order   = 1
        atom_count                 = 3
        decm_disse                 = [0.224989333e0_wp, 0.174472692e0_wp, 0.224989333e0_wp]
        tpar_xhf                   = [2.633449e0_wp, 0.417523e0_wp, -0.090289e0_wp]
        tpar_xhh                   = [-0.393828e0_wp, 0.167810e0_wp, -0.017081e0_wp]
        tpar_p                     = [-0.071547e0_wp, -0.108550e0_wp, 0.050461e0_wp, -0.370255e0_wp]
        local_c3c                  = 0.296668e0_wp
        local_alfp                 = 0.078606e0_wp
        local_alf                  = 0.18e0_wp
        local_alft                 = 2.14e0_wp
        local_p3c                  = 0.95e0_wp
        local_q3c                  = 1.0e0_wp
        local_betp                 = 0.18e0_wp
        swpar_dec                  = [2.0e0_wp, 2.0e0_wp, 2.0e0_wp]
        swpar_rb                   = [6.80e0_wp, 5.00e0_wp, 6.80e0_wp]
        par_bhh                    = [0.448467e0_wp, -0.056687e0_wp, 0.246831e0_wp, -0.018419e0_wp, 0.000598e0_wp]
        par_bhf                    = [0.9149555e0_wp, 0.3222197e0_wp, 0.1273001e0_wp, 0.0e0_wp, 0.0e0_wp]
        atat_chh(6)                = 6.499027e0_wp
        atat_chh(8)                = 1.243991e2_wp
        atat_chh(10)               = 3.2858e3_wp
        atat_chf(6)                = 6.68799e0_wp
        atat_chf(8)                = 1.0289812e2_wp
        atat_chf(10)               = 2.07391451e3_wp
        dist_rm(1)                 = 1.7329e0_wp
        dist_rm(2)                 = 1.4010e0_wp
        dist_rm(3)                 = 1.7329e0_wp
        dist_r0(1)                 = 5.9e0_wp
        dist_r0(2)                 = 6.9283e0_wp
        dist_r0(3)                 = 5.9e0_wp
        ref_ro(1)                  = 1.7329e0_wp
        ref_ro(2)                  = 1.449e0_wp
        ref_ro(3)                  = 1.7329e0_wp
        dispc_alph0                = 2.59528e1_wp
        dispc_alph1                = 1.1868e0_wp
        dispc_bet0                 = 1.57381e1_wp
        dispc_bet1                 = 9.729e-2_wp
        trial_eta1(6)              = 0.9438421608e0_wp
        trial_eta1(8)              = 0.9774440533e0_wp
        trial_eta1(10)             = 0.9452240321e0_wp
        trial_eta2(6)              = 0.1085550150e1_wp
        trial_eta2(8)              = 0.1117269260e1_wp
        trial_eta2(10)             = 0.1138536961e1_wp
        trial_eta3(6)              = 0.9438421608e0_wp
        trial_eta3(8)              = 0.9774440533e0_wp
        trial_eta3(10)             = 0.9452240321e0_wp
        trial_etap1(6)             = 6.0e0_wp
        trial_etap1(8)             = 6.0e0_wp
        trial_etap1(10)            = 6.0e0_wp
        trial_etap2(6)             = 6.0e0_wp
        trial_etap2(8)             = 6.0e0_wp
        trial_etap2(10)            = 6.0e0_wp
        trial_etap3(6)             = 6.0e0_wp
        trial_etap3(8)             = 6.0e0_wp
        trial_etap3(10)            = 6.0e0_wp
        kkp_ck1(6)                 = -0.2610767389e-1_wp
        kkp_ck1(8)                 = -0.3428701964e-1_wp
        kkp_ck1(10)                = -0.4858536634e-1_wp
        kkp_ck2(6)                 = -0.9709847270e-1_wp
        kkp_ck2(8)                 = -0.1248186655e0_wp
        kkp_ck2(10)                = -0.1426680807e0_wp
        kkp_ck3(6)                 = -0.2610767389e-1_wp
        kkp_ck3(8)                 = -0.3428701964e-1_wp
        kkp_ck3(10)                = -0.4858536634e-1_wp
        kkp_ckp1(6)                = 0.9438421608e0_wp
        kkp_ckp1(8)                = 0.9774440533e0_wp
        kkp_ckp1(10)               = 0.9452240321e0_wp
        kkp_ckp2(6)                = 0.1085550150e1_wp
        kkp_ckp2(8)                = 0.1117269260e1_wp
        kkp_ckp2(10)               = 0.1138536961e1_wp
        kkp_ckp3(6)                = 0.9438421608e0_wp
        kkp_ckp3(8)                = 0.9774440533e0_wp
        kkp_ckp3(10)               = 0.9452240321e0_wp
        diat_d(1)                  = 0.19383609e0_wp
        diat_a1(1)                 = 2.4822787e0_wp
        diat_a2(1)                 = 1.5435337e0_wp
        diat_a3(1)                 = 0.83093855e0_wp
        diat_gamma(1)              = 2.3992999e0_wp
        diat_d(2)                  = 0.15796326e0_wp
        diat_a1(2)                 = 2.1977034e0_wp
        diat_a2(2)                 = 1.2932502e0_wp
        diat_a3(2)                 = 0.64375666e0_wp
        diat_gamma(2)              = 2.1835071e0_wp
        diat_d(3)                  = 0.19383609e0_wp
        diat_a1(3)                 = 2.4822787e0_wp
        diat_a2(3)                 = 1.5435337e0_wp
        diat_a3(3)                 = 0.83093855e0_wp
        diat_gamma(3)              = 2.3992999e0_wp
        mint_rmt                   = [1.0e5_wp, 1.0e5_wp, 1.0e5_wp]
        v                          = 0.e0_wp; g = 0.e0_wp; d = 0.e0_wp
        input_cartesian            = 0.e0_wp
        do iatom=1, natoms
            do idir=1, 3
                input_cartesian(iatom,idir) = x(iatom,idir)/bohr_to_angstrom
            enddo
        enddo
        requested_derivative_order = igrad
        call prepare_local_context
        call pot
        if( igrad == 0 )then
            do istate=1, nstates
                p(istate) = output_ground_state_energy*hartree_to_electronvolt
            enddo
        elseif( igrad == 1 )then
            do istate=1, nstates
                p(istate) = output_ground_state_energy*hartree_to_electronvolt
            enddo
            do iatom=1, natoms
                do idir=1, 3
                    g(1,iatom,idir) = output_ground_state_gradient(iatom,idir)*hartree_per_bohr_to_ev_per_angstrom
                enddo
            enddo
        elseif( igrad == 2 )then
            if( present(status) ) call status%set(status_derivative_unavailable, &
                'requested derivatives above first order are unavailable')
        endif

        contains

        !> @brief Evaluate prepare_local_context for the FH2_GEN_6SEC_1993 potential.
        subroutine prepare_local_context
            use chempeslib_kinds, only: wp
            implicit none
            integer :: i
            if( atom_count .gt. 25 )then
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
            !     CONSTANTS NEEDED FOR THE DAMPING FUNCTION
            !     A=dispc_alph0/DBLE(N)**dispc_alph1        N=6,8,10
            !     B=dispc_bet0*EXP(-dispc_bet1*DBLE(N))     N=6,8,10
            dampc_ad1 = dispc_alph0/6.0e0_wp**dispc_alph1
            dampc_ad2 = dispc_alph0/8.0e0_wp**dispc_alph1
            dampc_ad3 = dispc_alph0/10.0e0_wp**dispc_alph1
            dampc_bd1 = dispc_bet0*exp(-dispc_bet1*6.0e0_wp)
            dampc_bd2 = dispc_bet0*exp(-dispc_bet1*8.0e0_wp)
            dampc_bd3 = dispc_bet0*exp(-dispc_bet1*10.0e0_wp)
            !   Initialize the energy in the asymptotic valleys
            asycm_easyab   = decm_disse(1)
            asycm_easybc   = decm_disse(2)
            asycm_easyac   = decm_disse(3)
            pt3cm_ezero(1) = decm_disse(2)
            do i=1, 5
                infocm_ref(i) = ' '
            enddo
            !   Reference:
            !                       diat_d. G. Truhlar, and diat_d. W. Schwenke
            infocm_ref(1) = 'S. L. Mielke, G. C. Lynch,'
            infocm_ref(2) = 'diat_d. G. Truhlar, diat_d. W. Schwenke,'
            infocm_ref(3) = 'Chem. Phys. Lett. 216, 441(1993)'
        end subroutine prepare_local_context

        !> @brief Evaluate POT for the FH2_GEN_6SEC_1993 potential.
        subroutine pot
            !        This potential is written such that:
            !                       pt1cm_r(1) = pt1cm_r(F-H)
            !                       pt1cm_r(2) = pt1cm_r(H-H)
            !                       pt1cm_r(3) = pt1cm_r(H-F)
            !   The potential energy in the AB valley, asycm_easyab, is equal to the poten
            !   energy of the H "infinitely" far from the FH diatomic, with the
            !   FH diatomic at its equilibrium configuration.  Similarly, the terms
            !   asycm_easybc and asycm_easyac represent the H2 and the FH asymptotic valleys,
            !   respectively.
            !   Note:  The zero of energy for this surface is F infinitely far
            !          from H2 at pt1cm_r(H2) = Re(H2).
            !          To get the zero of energy R1 must be at least 50 a.u.
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: rtmp(3), t
            integer  :: i, i1, i2, i3
            cartesian_coordinates(1:atom_count,:) = input_cartesian(1:atom_count,:)
            call carttor
            !   Check the values of surface_requests and requested_derivative_order for validity.
            !   Test the values of Ri
            !   If the values are unrealistic then print Ri and exit
            do i=1, 3
                rtmp(i) = pt1cm_r(i)
            enddo
            do i1=1, 3
                i2 = mod(i1, 3)+1
                i3 = mod(i2, 3)+1
                t  = pt1cm_r(i2) + pt1cm_r(i3)
                if( pt1cm_r(i1) .gt. t )then
                    if( present(status) ) call status%set(status_invalid_input, &
                        'legacy kernel rejected the evaluation request')
                    return
                endif
            enddo
            !   I: Compute the damping function for the N th. dispersion coefficient
            !      and, if requested_derivative_order = 1, compute the derivative of the damping function
            !      w.pt1cm_r.t. pt1cm_r(i)
            call damp(pt1cm_r, dist_rm)
            !   II: Compute the two-body dynamical correlation term and, if requested_derivative_order = 1
            !       compute the derivative of the two-body dynamical correlation ter
            !       w.pt1cm_r.t. pt1cm_r(i)
            call corr2
            !   III: Compute the auxiliary function, hn(pt1cm_r), and, if requested_derivative_order = 1,
            !            compute the derivative of hn(pt1cm_r) w.pt1cm_r.t. pt1cm_r
            call xtanh(1, trial_eta1)
            call xtanh(2, trial_eta2)
            call xtanh(3, trial_eta3)
            !   IV: Compute the three-body dynamical correlation term and, if requested_derivative_order =
            !       compute the derivative of the three-body dynamical correlation t
            !       w.pt1cm_r.t. pt1cm_r(i)
            call corr3
            !   V: Compute the switching function, S(pt1cm_r), which is used in the comput
            !      of the H2 triplet state curves.  If requested_derivative_order = 1, compute the derivat
            !      of S w.pt1cm_r.t. pt1cm_r
            call switch
            !   VI: Compute the lower eigenvalue of the London eq. and, if requested_derivative_order = 1,
            !       compute the derivatives of the London energy w.pt1cm_r.t. pt1cm_r.
            call vlond
            !   VII: Compute the three-body term and, if requested_derivative_order = 1, compute the
            !        the derivatives of the three-body energy w.pt1cm_r.t. pt1cm_r.
            call thcent
            !   IX: Compute the total energy which is a sum of the extended-Hartree-
            !       and the dynamical correlation terms.
            ground_state_energy = engycm_ecor2b + engycm_ecor3b + engycm_elond + engycm_e3c + pt3cm_ezero(1)
            !   Compute the derivatives of the energy with respect to the coordinate
            if( requested_derivative_order .eq. 1 )then
                do i = 1, 3
                    ground_state_internal_gradient(i) = degsdrcm_dcorr2(i) + degsdrcm_dcorr3(i) + degsdrcm_dldr(i) + &
                        & degsdrcm_de3c(i)
                enddo
            endif
            call eunitzero
            if( requested_derivative_order .ne. 0 )then
                call rtocart
                call dedcou
            endif
        end subroutine pot

        !> @brief Evaluate CORR2 for the FH2_GEN_6SEC_1993 potential.
        subroutine corr2
            !   Compute the two-body dynamical energies and derivatives.
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: cor2r1, cor2r2, cor2r3, r1p10, r1p6, r1p8, r2p10, r2p6, r2p8, r3p10, r3p6, r3p8
            r1p6          = pt1cm_r(1)**6
            r1p8          = pt1cm_r(1)**8
            r1p10         = pt1cm_r(1)**10
            r2p6          = pt1cm_r(2)**6
            r2p8          = pt1cm_r(2)**8
            r2p10         = pt1cm_r(2)**10
            r3p6          = pt1cm_r(3)**6
            r3p8          = pt1cm_r(3)**8
            r3p10         = pt1cm_r(3)**10
            cor2r1        = -dpc_dp1(1)*atat_chf(6)/r1p6 -dpc_dp1(2)*atat_chf(8)/r1p8 -dpc_dp1(3)*atat_chf(10)/r1p10
            cor2r2        = -dpc_dp2(1)*atat_chh(6)/r2p6 -dpc_dp2(2)*atat_chh(8)/r2p8 -dpc_dp2(3)*atat_chh(10)/r2p10
            cor2r3        = -dpc_dp3(1)*atat_chf(6)/r3p6 -dpc_dp3(2)*atat_chf(8)/r3p8 -dpc_dp3(3)*atat_chf(10)/r3p10
            engycm_ecor2b = cor2r1 + cor2r2 + cor2r3
            !   Compute the derivatives w.pt1cm_r.t. pt1cm_r(i) if requested_derivative_order = 1
            goto_block_100_655: block
                if( requested_derivative_order .ne. 1 ) exit goto_block_100_655
                degsdrcm_dcorr2(1) = -atat_chf(6)*(dpc_ddp1(1)-6.0e0_wp*dpc_dp1(1)/pt1cm_r(1))/r1p6 -atat_chf(8)* &
                    & (dpc_ddp1(2)-8.0e0_wp*dpc_dp1(2)/pt1cm_r(1))/r1p8 -atat_chf(10)*(dpc_ddp1(3)- 10.0e0_wp* &
                    & dpc_dp1(3)/ pt1cm_r(1))/r1p10
                degsdrcm_dcorr2(2) = -atat_chh(6)*(dpc_ddp2(1)-6.0e0_wp*dpc_dp2(1)/pt1cm_r(2))/r2p6 -atat_chh(8)* &
                    & (dpc_ddp2(2)-8.0e0_wp*dpc_dp2(2)/pt1cm_r(2))/r2p8 -atat_chh(10)*(dpc_ddp2(3)- 10.0e0_wp* &
                    & dpc_dp2(3)/ pt1cm_r(2))/r2p10
                degsdrcm_dcorr2(3) = -atat_chf(6)*(dpc_ddp3(1)-6.0e0_wp*dpc_dp3(1)/pt1cm_r(3))/r3p6 -atat_chf(8)* &
                    & (dpc_ddp3(2)-8.0e0_wp*dpc_dp3(2)/pt1cm_r(3))/r3p8 -atat_chf(10)*(dpc_ddp3(3)- 10.0e0_wp* &
                    & dpc_dp3(3)/ pt1cm_r(3))/r3p10
            end block goto_block_100_655
        end subroutine corr2

        !> @brief Evaluate DAMP for the FH2_GEN_6SEC_1993 potential.
        subroutine damp( rt1, rt2 )
            !   Compute the damping function for the Nth. dispersion coefficient and
            !   derivative w.pt1cm_r.t. pt1cm_r(i)
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: dpol1(3), dpol2(3), dpol3(3), dx(3), pol1(3), pol2(3), pol3(3), rt1(3), rt2(3), x(3)
            x(1)       = 2.0e0_wp*rt1(1)/(rt2(1)+2.5e0_wp*dist_r0(1))
            x(2)       = 2.0e0_wp*rt1(2)/(rt2(2)+2.5e0_wp*dist_r0(2))
            x(3)       = 2.0e0_wp*rt1(3)/(rt2(3)+2.5e0_wp*dist_r0(3))
            pol1(1)    = dampc_ad1*x(1)+dampc_bd1*x(1)**2
            pol2(1)    = dampc_ad2*x(1)+dampc_bd2*x(1)**2
            pol3(1)    = dampc_ad3*x(1)+dampc_bd3*x(1)**2
            pol1(2)    = dampc_ad1*x(2)+dampc_bd1*x(2)**2
            pol2(2)    = dampc_ad2*x(2)+dampc_bd2*x(2)**2
            pol3(2)    = dampc_ad3*x(2)+dampc_bd3*x(2)**2
            pol1(3)    = dampc_ad1*x(3)+dampc_bd1*x(3)**2
            pol2(3)    = dampc_ad2*x(3)+dampc_bd2*x(3)**2
            pol3(3)    = dampc_ad3*x(3)+dampc_bd3*x(3)**2
            dpc_dp1(1) = (1.0e0_wp-exp(-pol1(1)))**6
            dpc_dp1(2) = (1.0e0_wp-exp(-pol2(1)))**8
            dpc_dp1(3) = (1.0e0_wp-exp(-pol3(1)))**10
            dpc_dp2(1) = (1.0e0_wp-exp(-pol1(2)))**6
            dpc_dp2(2) = (1.0e0_wp-exp(-pol2(2)))**8
            dpc_dp2(3) = (1.0e0_wp-exp(-pol3(2)))**10
            dpc_dp3(1) = (1.0e0_wp-exp(-pol1(3)))**6
            dpc_dp3(2) = (1.0e0_wp-exp(-pol2(3)))**8
            dpc_dp3(3) = (1.0e0_wp-exp(-pol3(3)))**10
            if( requested_derivative_order .eq. 1 )then
                dx(1)       = 2.0e0_wp/(rt2(1)+2.5e0_wp*dist_r0(1))
                dx(2)       = 2.0e0_wp/(rt2(2)+2.5e0_wp*dist_r0(2))
                dx(3)       = 2.0e0_wp/(rt2(3)+2.5e0_wp*dist_r0(3))
                dpol1(1)    = dampc_ad1+2.0e0_wp*dampc_bd1*x(1)
                dpol2(1)    = dampc_ad2+2.0e0_wp*dampc_bd2*x(1)
                dpol3(1)    = dampc_ad3+2.0e0_wp*dampc_bd3*x(1)
                dpol1(2)    = dampc_ad1+2.0e0_wp*dampc_bd1*x(2)
                dpol2(2)    = dampc_ad2+2.0e0_wp*dampc_bd2*x(2)
                dpol3(2)    = dampc_ad3+2.0e0_wp*dampc_bd3*x(2)
                dpol1(3)    = dampc_ad1+2.0e0_wp*dampc_bd1*x(3)
                dpol2(3)    = dampc_ad2+2.0e0_wp*dampc_bd2*x(3)
                dpol3(3)    = dampc_ad3+2.0e0_wp*dampc_bd3*x(3)
                dpc_ddp1(1) = 6.0e0_wp*dpc_dp1(1)*exp(-pol1(1))*dpol1(1)*dx(1)/ (1.0e0_wp-exp(-pol1(1)))
                dpc_ddp1(2) = 8.0e0_wp*dpc_dp1(2)*exp(-pol2(1))*dpol2(1)*dx(1)/ (1.0e0_wp-exp(-pol2(1)))
                dpc_ddp1(3) = 10.0e0_wp*dpc_dp1(3)*exp(-pol3(1))*dpol3(1)*dx(1)/ (1.0e0_wp-exp(-pol3(1)))
                dpc_ddp2(1) = 6.0e0_wp*dpc_dp2(1)*exp(-pol1(2))*dpol1(2)*dx(2)/ (1.0e0_wp-exp(-pol1(2)))
                dpc_ddp2(2) = 8.0e0_wp*dpc_dp2(2)*exp(-pol2(2))*dpol2(2)*dx(2)/ (1.0e0_wp-exp(-pol2(2)))
                dpc_ddp2(3) = 10.0e0_wp*dpc_dp2(3)*exp(-pol3(2))*dpol3(2)*dx(2)/ (1.0e0_wp-exp(-pol3(2)))
                dpc_ddp3(1) = 6.0e0_wp*dpc_dp3(1)*exp(-pol1(3))*dpol1(3)*dx(3)/ (1.0e0_wp-exp(-pol1(3)))
                dpc_ddp3(2) = 8.0e0_wp*dpc_dp3(2)*exp(-pol2(3))*dpol2(3)*dx(3)/ (1.0e0_wp-exp(-pol2(3)))
                dpc_ddp3(3) = 10.0e0_wp*dpc_dp3(3)*exp(-pol3(3))*dpol3(3)*dx(3)/ (1.0e0_wp-exp(-pol3(3)))
            endif
        end subroutine damp

        !> @brief Evaluate CORR3 for the FH2_GEN_6SEC_1993 potential.
        subroutine corr3
            !   Compute the three-body dynamical energies and derivatives.
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: co3(3), dc3dr1(3), dc3dr2(3), dc3dr3(3), dg1, dg2, dg3, dh1, dh2, dh3, dt1dr1, dt1dr2, &
                & dt1dr3, dt2dr1, dt2dr2, dt2dr3, dt3dr1, dt3dr2, dt3dr3, fi, g1, g2, g3, h1, h2, h3, r1pi, r2pi, r3pi, t1, t2, t3
            integer :: i, jj
            jj = 0
            do i=6, 10, 2
                jj   = jj+1
                fi   = real(i, wp)
                r1pi = pt1cm_r(1)**i
                r2pi = pt1cm_r(2)**i
                r3pi = pt1cm_r(3)**i
                !   Compute the auxiliary function gn(pt1cm_r)
                g1 = 1.0e0_wp+kkp_ck1(i)*exp(-kkp_ckp1(i)*(pt1cm_r(1)-ref_ro(1)))
                g2 = 1.0e0_wp+kkp_ck2(i)*exp(-kkp_ckp2(i)*(pt1cm_r(2)-ref_ro(2)))
                g3 = 1.0e0_wp+kkp_ck3(i)*exp(-kkp_ckp3(i)*(pt1cm_r(3)-ref_ro(3)))
                !   Compute the auxiliary function hn(pt1cm_r)
                h1      = vtanh_rtanh(1,i)**trial_etap1(i)
                h2      = vtanh_rtanh(2,i)**trial_etap2(i)
                h3      = vtanh_rtanh(3,i)**trial_etap3(i)
                t1      = atat_chf(i)*(1.0e0_wp-0.5e0_wp*(g2*h3+g3*h2)) *dpc_dp1(jj)/r1pi
                t2      = atat_chh(i)*(1.0e0_wp-0.5e0_wp*(g3*h1+g1*h3)) *dpc_dp2(jj)/r2pi
                t3      = atat_chf(i)*(1.0e0_wp-0.5e0_wp*(g1*h2+g2*h1)) *dpc_dp3(jj)/r3pi
                co3(jj) = t1+t2+t3
                if( requested_derivative_order .eq. 1 )then
                    !   Compute the partial derivatives w.pt1cm_r.t. pt1cm_r(i)
                    dg1        = -kkp_ckp1(i)*(g1-1.0e0_wp)
                    dg2        = -kkp_ckp2(i)*(g2-1.0e0_wp)
                    dg3        = -kkp_ckp3(i)*(g3-1.0e0_wp)
                    dh1        = trial_etap1(i)*(vtanh_rtanh(1,i)**(trial_etap1(i)-1))*vtanh_drtanh(1,i)
                    dh2        = trial_etap2(i)*(vtanh_rtanh(2,i)**(trial_etap2(i)-1))*vtanh_drtanh(2,i)
                    dh3        = trial_etap3(i)*(vtanh_rtanh(3,i)**(trial_etap3(i)-1))*vtanh_drtanh(3,i)
                    dt1dr1     = t1*(dpc_ddp1(jj)/dpc_dp1(jj)-fi/pt1cm_r(1))
                    dt1dr2     = -0.5e0_wp*atat_chf(i)*dpc_dp1(jj)*(dg2*h3+g3*dh2)/r1pi
                    dt1dr3     = -0.5e0_wp*atat_chf(i)*dpc_dp1(jj)*(g2*dh3+dg3*h2)/r1pi
                    dt2dr1     = -0.5e0_wp*atat_chh(i)*dpc_dp2(jj)*(g3*dh1+dg1*h3)/r2pi
                    dt2dr2     = t2*dpc_ddp2(jj)/dpc_dp2(jj)-t2*fi/pt1cm_r(2)
                    dt2dr3     = -0.5e0_wp*atat_chh(i)*dpc_dp2(jj)*(dg3*h1+g1*dh3)/r2pi
                    dt3dr1     = -0.5e0_wp*atat_chf(i)*dpc_dp3(jj)*(dg1*h2+g2*dh1)/r3pi
                    dt3dr2     = -0.5e0_wp*atat_chf(i)*dpc_dp3(jj)*(g1*dh2+dg2*h1)/r3pi
                    dt3dr3     = t3*(dpc_ddp3(jj)/dpc_dp3(jj)-fi/pt1cm_r(3))
                    dc3dr1(jj) = dt1dr1+dt2dr1+dt3dr1
                    dc3dr2(jj) = dt1dr2+dt2dr2+dt3dr2
                    dc3dr3(jj) = dt1dr3+dt2dr3+dt3dr3
                endif
            enddo
            !   Compute the three-body dynamical correlation term by summing over al
            !   C6, C8, and C10 terms.
            engycm_ecor3b = co3(1)+co3(2)+co3(3)
            if( requested_derivative_order .eq. 1 )then
                !   Sum all the partial derivatives.
                degsdrcm_dcorr3(1) = dc3dr1(1)+dc3dr1(2)+dc3dr1(3)
                degsdrcm_dcorr3(2) = dc3dr2(1)+dc3dr2(2)+dc3dr2(3)
                degsdrcm_dcorr3(3) = dc3dr3(1)+dc3dr3(2)+dc3dr3(3)
            endif
        end subroutine corr3

        !> @brief Evaluate VLOND for the FH2_GEN_6SEC_1993 potential.
        subroutine vlond
            !   Compute the energy expressed by the lower eignenvalue of the London
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: arg, asc1, asc2, asc3, csi, csip2, csip3, csip4, darg, dcsi(3), dehf(3), dehft(3), &
                & detrip(3, 3), dex(3, 3), dfcsi1(3), dfcsi2(3), dq(3, 3), dr, dri(3), drp2, dscale, dsumq(3), dti(3, 3), dtscle(3, 3), &
                & dx(3), ehf(3), ehft(3), etrip(3), ex(3), exch, fcsi1t, fcsi2t, ff1, ff2, ff3, q(3), r1p2, r2p2, r2p3, r2p4, r3p2, &
                & scale, texch, ti(3), tmp1, tmp1p2, tmp2, tscale(3), x(3), xterm, xterm1, xterm2, xterm3
            integer :: i, j
            !   Initialize the arrays that will be used to store the partial
            !   derivatives w.pt1cm_r.t. pt1cm_r(i)
            do i = 1, 3
                do j = 1, 3
                    detrip(i, j) = 0.0e0_wp
                    dtscle(i, j) = 0.0e0_wp
                enddo
            enddo
            !   Compute the pseudo-angular coordinate
            csi   = (pt1cm_r(1)-pt1cm_r(3))/pt1cm_r(2)
            csip2 = csi**2
            csip3 = csi**3
            csip4 = csi**4
            !    Compute the F1 and F2 terms
            fcsi1t    = 1.0e0_wp+tpar_p(1)*(1.0e0_wp-csip2)+tpar_p(2)*(1.0e0_wp-csip4)
            fcsi2t    = 1.0e0_wp+tpar_p(3)*(1.0e0_wp-csip2)+tpar_p(4)*(1.0e0_wp-csip4)
            csi_fcsi1 = fcsi1t**2
            csi_fcsi2 = fcsi2t**2
            if( requested_derivative_order .eq. 1 )then
                !   Compute the derivatives w.pt1cm_r.t. pt1cm_r of the terms computed to this point
                dcsi(1) = 1.0e0_wp/pt1cm_r(2)
                dcsi(2) = -csi/pt1cm_r(2)
                dcsi(3) = -1.0e0_wp/pt1cm_r(2)
                tmp1    = 2.0e0_wp*fcsi1t*(-2.0e0_wp*tpar_p(1)*csi-4.0e0_wp*tpar_p(2)*csip3)
                tmp2    = 2.0e0_wp*fcsi2t*(-2.0e0_wp*tpar_p(3)*csi-4.0e0_wp*tpar_p(4)*csip3)
                do i=1, 3
                    dfcsi1(i) = tmp1*dcsi(i)
                    dfcsi2(i) = tmp2*dcsi(i)
                enddo
            endif
            r1p2 = pt1cm_r(1)**2
            r2p2 = pt1cm_r(2)**2
            r2p3 = pt1cm_r(2)**3
            r2p4 = pt1cm_r(2)**4
            r3p2 = pt1cm_r(3)**2
            !   Compute the extended-Hartree-Fock curves and the derivatives w.pt1cm_r.t.
            !   for the singlet state of H2 and HF.
            !   infocm_ref: A. J. C. Varandas and J. diat_d. Silva, J. Chem. Soc. Faraday Trans.
            !        82, 593 (1986).
            do i=1, 3
                dr     = pt1cm_r(i)-dist_rm(i)
                drp2   = dr**2
                ehf(i) = -diat_d(i)*(1.0e0_wp+diat_a1(i)*dr+diat_a2(i)*drp2+diat_a3(i)*drp2*dr) *exp(-diat_gamma(i)*dr)
                if( requested_derivative_order .eq. 1 ) &
                    & dehf(i) = -diat_d(i)*(diat_a1(i) + 2.0e0_wp*diat_a2(i)*dr +&
                    &3.0e0_wp*diat_a3(i)*drp2)*exp(-diat_gamma(i)*dr) -&
                    &diat_gamma(i)*ehf(i)
            enddo
            !   Compute the triplet state curve and the derivative of the triplet st
            !   curve w.pt1cm_r.t. pt1cm_r(i) for the H2 diatomic
            !   infocm_ref.: A. J. C. Varandas and J. Brando
            !         Mol. Phys. 45, 857 (1982)
            scale    = 1.0e0_wp+tpar_xhh(1)*pt1cm_r(2)+tpar_xhh(2)*r2p2+tpar_xhh(3)*r2p3
            arg      = par_bhh(2)*pt1cm_r(2)+par_bhh(3)*r2p2+par_bhh(4)*r2p3+par_bhh(5)*r2p4
            ehft(2)  = par_bhh(1)*exp(-arg)/pt1cm_r(2)
            etrip(2) = scale*ehft(2)
            if( requested_derivative_order .eq. 1 )then
                !   Compute the derivatives of the H2 triplet curve w.pt1cm_r.t. pt1cm_r(i)
                dscale = tpar_xhh(1)+2.0e0_wp*tpar_xhh(2)*pt1cm_r(2)+3.0e0_wp*tpar_xhh(3)*r2p2
                darg         = par_bhh(2)+2.0e0_wp*par_bhh(3)*pt1cm_r(2)+3.0e0_wp*par_bhh(4)*r2p2+ 4.0e0_wp* &
                    & par_bhh(5)*r2p3
                dehft(2)     = ehft(2)*(-darg-1.0e0_wp/pt1cm_r(2))
                detrip(2, 2) = dscale*ehft(2)+scale*dehft(2)
                detrip(2, 1) = 0.0e0_wp
                detrip(2, 3) = 0.0e0_wp
            endif
            !   Compute the triplet state curve and the derivatives of the triplet
            !   state curve w.pt1cm_r.t. pt1cm_r(i) for the HF diatomic.
            do i=1, 3, 2
                arg      = par_bhf(2)*pt1cm_r(i)+par_bhf(3)*pt1cm_r(i)**2
                ehft(i)  = par_bhf(1)*exp(-arg)/pt1cm_r(i)
                x(i)     = exp(-tpar_xhf(2)*pt1cm_r(i))
                etrip(i) = tpar_xhf(1)*(csi_fcsi1*x(i)*x(i)+csi_fcsi2*tpar_xhf(3)*x(i))/pt1cm_r(i)
            enddo
            if( requested_derivative_order .eq. 1 )then
                !   Compute the derivatives of the HF triplet state curve w.pt1cm_r.t. pt1cm_r(i)
                do i = 1, 3, 2
                    darg     = par_bhf(2)+2.0e0_wp*par_bhf(3)*pt1cm_r(i)
                    dehft(i) = ehft(i)*(-1.0e0_wp/pt1cm_r(i)-darg)
                    dx(i)    = -tpar_xhf(2)*x(i)
                    dri(i)   = 1.0e0_wp
                    do j = 1, 3
                        if( j .ne. i )then
                            dx(j)  = 0.0e0_wp
                            dri(j) = 0.0e0_wp
                        endif
                        detrip(i, j) = tpar_xhf(1) * (dfcsi1(j)*x(i)*x(i) + 2.0e0_wp*csi_fcsi1*x(i)*dx(j) + dfcsi2(j)* &
                            & tpar_xhf(3)*x(i) + csi_fcsi2* tpar_xhf(3)*dx(j))/pt1cm_r(i) - etrip(i)*dri(j)/pt1cm_r(i)
                    enddo
                enddo
            endif
            !   Compute the scaling factor for the triplet state curves
            do i = 1, 3
                tscale(i) = 1.0e0_wp
            enddo
            asc1      = 1.0e0_wp
            asc2      = 0.103e0_wp
            tmp1      = 1.0e0_wp/0.38e0_wp
            asc3      = tmp1*tmp1*tmp1*tmp1
            tmp1      = (pt1cm_r(2) - 2.e0_wp)
            tmp1p2    = tmp1 * tmp1
            tmp2      = exp(-asc3*tmp1p2*tmp1p2)
            tscale(2) = asc1 + asc2*tmp2
            if( requested_derivative_order .eq. 1 ) &
                & dtscle(2, 2) = asc2*tmp2*(-asc3*4.0e0_wp*tmp1p2*tmp1)
            !   Compute the triplet state curves and combine the triplet and the
            !   singlet state curves to determine the eigenvalue of the
            !   London equation.
            do i = 1, 3
                !   Compute the triplet state curves
                ti(i) = (1.0e0_wp-swpar_sw(i))*etrip(i)+swpar_sw(i)*ehft(i)
                !   Scale the triplet state curves
                ti(i) = ti(i)*tscale(i)
                !   Compute the coulomb integrals
                q(i) = 0.5e0_wp*(ehf(i)+ti(i))
                !   Compute the exchange integrals
                ex(i) = 0.5e0_wp*(ehf(i)-ti(i))
            enddo
            !  Diagnostics
            potdcm_vdum(1) = tscale(2)
            potdcm_vdum(2) = ti(2)
            ff1            = (ex(1) - ex(2)) ** 2
            ff2            = (ex(2) - ex(3)) ** 2
            ff3            = (ex(3) - ex(1)) ** 2
            exch           = sqrt(0.5e0_wp*(ff1+ff2+ff3))
            engycm_elond   = q(1) + q(2) + q(3) - exch
            if( requested_derivative_order .eq. 1 )then
                !   Compute the derivatives of the lowest eignenvalue of the London equa
                !   w.pt1cm_r.t. pt1cm_r(i)
                do i = 1, 3
                    do j = 1, 3
                        dti(i, j)                = swpar_dsw(i,j)*(ehft(i)-etrip(i)) + detrip(i, j)*(1.0e0_wp - &
                            & swpar_sw(i))
                        if( j .eq. i ) dti(i, j) = dti(i, j) + swpar_sw(i)*dehft(i)
                        dti(i, j)                = dti(i, j)*tscale(i) + ti(i)*dtscle(i, j)/tscale(i)
                    enddo
                enddo
                do i = 1, 3
                    do j = 1, 3
                        if( j .eq. i )then
                            dq(i, j)  = 0.5e0_wp*(dehf(j)+dti(i, j))
                            dex(i, j) = 0.5e0_wp*(dehf(j)-dti(i, j))
                        else
                            dq(i, j)  = 0.5e0_wp*dti(i, j)
                            dex(i, j) = -dq(i, j)
                        endif
                    enddo
                enddo
                dsumq(1) = dq(1, 1)+dq(2, 1)+dq(3, 1)
                dsumq(2) = dq(1, 2)+dq(2, 2)+dq(3, 2)
                dsumq(3) = dq(1, 3)+dq(2, 3)+dq(3, 3)
                xterm1   = 2.0e0_wp*ex(1)-ex(2)-ex(3)
                xterm2   = 2.0e0_wp*ex(2)-ex(1)-ex(3)
                xterm3   = 2.0e0_wp*ex(3)-ex(1)-ex(2)
                do i = 1, 3
                    texch = exch
                    if( texch .eq. 0.0e0_wp ) texch = 1.0e0_wp
                    xterm            = 0.5e0_wp*(xterm1*dex(1, i) + xterm2*dex(2, i)+ xterm3*dex(3, i))/texch
                    degsdrcm_dldr(i) = dsumq(i)-xterm
                enddo
            endif
        end subroutine vlond

        !> @brief Evaluate THCENT for the FH2_GEN_6SEC_1993 potential.
        subroutine thcent
            !   Compute the localized three-body term and the derivatives w.pt1cm_r.t. pt1cm_r(i
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: costh, dcos1, dcos2, dcos3, ex1, ex2, ex3, f3, omp3c, omq3c, r12, r1i, r22, r32, r3i, rdif, rdif2, rsum, t, t1, t2, t3, t4, t5
            omp3c = 1.e0_wp - local_p3c
            omq3c = 1.e0_wp - local_q3c
            r12   = pt1cm_r(1) * pt1cm_r(1)
            r22   = pt1cm_r(2) * pt1cm_r(2)
            r32   = pt1cm_r(3) * pt1cm_r(3)
            rsum  = pt1cm_r(1) + pt1cm_r(3)
            rdif  = pt1cm_r(1) - pt1cm_r(3)
            rdif2 = rdif * rdif
            t1    = -local_alfp * rsum
            ex1   = local_c3c * exp(t1 * rsum)
            t2    = -local_alf * rdif
            ex2   = omp3c * exp(t2 * rdif)
            t3    = -local_alft * rdif2
            ex3   = local_p3c * exp(t3 * rdif2)
            r1i   = 1.e0_wp / pt1cm_r(1)
            r3i   = 1.e0_wp / pt1cm_r(3)
            t4    = r1i*r3i
            !   COSTH IS THE ANGLE BETWEEN R1 AND R3
            costh = 0.5e0_wp * (r12 + r32 - r22) * t4
            t5    = omq3c * costh
            !   SET MODIFICATION ...
            t = local_q3c + t5 * costh
            !   engycm_e3c CONTAINS THE THREE CENTER CORRECTION TO V
            engycm_e3c = (ex2 + ex3) * t * ex1
            f3         = exp(-local_betp*(pt1cm_r(1)+pt1cm_r(3)-pt1cm_r(2))**2)
            engycm_e3c = engycm_e3c*f3
            goto_block_280_1158: block
                if( requested_derivative_order .ne. 1 ) exit goto_block_280_1158
                !   COMPUTE DERIVATIVE OF THE 3C TERM
                !   FIRST, DERIVATIVE OF COSTH
                dcos1 = r3i - costh*r1i
                dcos2 = - pt1cm_r(2)*t4
                dcos3 = r1i - costh*r3i
                t4    = ex2 + ex3
                t5    = t4 * t5
                !   NOW, DERIVATIVES OF engycm_e3c
                degsdrcm_de3c(1) = 2.e0_wp*((t2 * ex2 + 2.e0_wp * t3 * rdif * ex3 + t1 * t4) * t + t5 * dcos1) * ex1* &
                    & f3+ 2.0e0_wp* engycm_e3c*(-local_betp*(pt1cm_r(1)+ pt1cm_r(3)-pt1cm_r(2)))
                degsdrcm_de3c(2) = 2.e0_wp * t5 * dcos2 * ex1*f3+ 2.0e0_wp*engycm_e3c*(local_betp*(pt1cm_r(1)+ &
                    & pt1cm_r(3)- pt1cm_r(2)))
                degsdrcm_de3c(3) = 2.e0_wp*((-t2 * ex2 - 2.e0_wp * t3 * rdif * ex3 + t1 * t4) * t + t5 * dcos3) * ex1* &
                    & f3+ 2.0e0_wp* engycm_e3c*(-local_betp*(pt1cm_r(1)+ pt1cm_r(3)-pt1cm_r(2)))
            end block goto_block_280_1158
        end subroutine thcent

        !> @brief Evaluate XTANH for the FH2_GEN_6SEC_1993 potential.
        subroutine xtanh( i, a )
            !   Compute the auxiliary function, hn, and the derivatives of hn w.pt1cm_r.t.
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: a(10), ex, rval, sgn, t, th
            integer  :: i, j
            do j = 6, 10, 2
                rval = pt1cm_r(i) * a(j)
                if( rval .gt. 0.0e0_wp )then
                    ex  = exp( -2.0e0_wp * rval)
                    sgn = 1.0e0_wp
                else
                    ex  = exp( 2.0e0_wp * rval)
                    sgn = -1.0e0_wp
                endif
                t                                                         = 1.0e0_wp + ex
                th                                                        = 1.0e0_wp/t
                if( requested_derivative_order .eq. 1 ) vtanh_drtanh(i,j) = 4.0e0_wp * a(j) * ex * th * th
                vtanh_rtanh(i,j)                                          = sgn * th * (1.0e0_wp - ex)
            enddo
        end subroutine xtanh

        !> @brief Evaluate SWITCH for the FH2_GEN_6SEC_1993 potential.
        subroutine switch
            !   Compute the switching function, S, and the derivatives of S w.pt1cm_r.t. pt1cm_r
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: ex2u, exu, hysec, hytan, rmrb, rval, sgn, temp1, temp2
            integer  :: i, j
            !   Initialize the array that will be used to store the derivatives of
            !   the switching function w.pt1cm_r.t. pt1cm_r(i)
            do i = 1, 3
                do j = 1, 3
                    swpar_dsw(i,j) = 0.0e0_wp
                enddo
            enddo
            !   Compute the switching function.
            do i=1, 3
                rmrb = pt1cm_r(i)-swpar_rb(i)
                rval = rmrb*swpar_dec(i)
                if( rval .gt. 0.0e0_wp )then
                    ex2u = exp(-2.0e0_wp*rval)
                    exu  = exp(-rval)
                    sgn  = 1.0e0_wp
                else
                    ex2u = exp(2.0e0_wp*rval)
                    exu  = exp(rval)
                    sgn  = -1.0e0_wp
                endif
                temp1       = 1.0e0_wp + ex2u
                hytan       = sgn*(1.0e0_wp - ex2u)/temp1
                swpar_sw(i) = 0.5e0_wp*(1.0e0_wp + hytan)
            enddo
            goto_block_100_1267: block
                if( requested_derivative_order .ne. 1 ) exit goto_block_100_1267
                do i = 1, 3
                    rmrb = pt1cm_r(i)-swpar_rb(i)
                    rval = rmrb*swpar_dec(i)
                    if( rval .gt. 0.0e0_wp )then
                        exu = exp(-rval)
                        sgn = 1.0e0_wp
                    else
                        exu = exp(rval)
                        sgn = -1.0e0_wp
                    endif
                    temp2          = 1.0e0_wp + exu*exu
                    hysec          = sgn*2.0e0_wp*exu/temp2
                    swpar_dsw(i,i) = 0.5e0_wp*swpar_dec(i)*hysec*hysec
                enddo
            end block goto_block_100_1267
        end subroutine switch

        !> @brief Evaluate POTINFO for the FH2_GEN_6SEC_1993 potential.
        subroutine potinfo
            implicit none
            integer            :: i, j, k, kmax
            integer, parameter :: isurf = 5
            do i =1, 5
            enddo
            kmax = 0
            do i = 1, isurf+1
                do j = 1, isurf+1
                    if( surface_requests(i,j) .ne. 0.and.kmax .lt. max(i, j) ) kmax = max(i, j)
                enddo
            enddo
            if( kmax-1 .gt. maximum_excited_state )then
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
            first_requested_excited_state = 0
            last_requested_excited_state  = 0
            do i = 2, isurf+1
                if( surface_requests(i,i) .ne. 0 )then
                    last_requested_excited_state = i-1
                    if( first_requested_excited_state .eq. 0 ) first_requested_excited_state = i-1
                endif
            enddo
            first_requested_coupling = 0
            last_requested_coupling  = 0
            k                        = 0
            do i = 1, isurf
                do j = i+1, isurf+1
                    k = k+1
                    if( surface_requests(i,j)+surface_requests(j,i) .ne. 0 )then
                        last_requested_coupling = k
                        if( first_requested_coupling .eq. 0 ) first_requested_coupling = k
                    endif
                enddo
            enddo
            if( requested_derivative_order .gt. maximum_derivative_order )then
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
        end subroutine potinfo

        !> @brief Evaluate CARTTOR for the FH2_GEN_6SEC_1993 potential.
        subroutine carttor
            use chempeslib_legacy_coordinates, only: cartesian_to_potlib_coordinates
            implicit none
            integer :: coordinate_status
            call cartesian_to_potlib_coordinates(cartesian_coordinates, atom_count, coordinate_representation, pt1cm_r, coordinate_status)
            if( coordinate_status /= 0 )then
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
        end subroutine carttor

        !> @brief Evaluate EUNITZERO for the FH2_GEN_6SEC_1993 potential.
        subroutine eunitzero
            implicit none
            integer :: i, j
            output_ground_state_energy = ground_state_energy
            if( first_requested_excited_state .ne. 0 )then
                do i=first_requested_excited_state, last_requested_excited_state
                    output_excited_state_energies(i) = excited_state_energies(i)
                enddo
            endif
            if( first_requested_coupling .ne. 0 )then
                do j=first_requested_coupling, last_requested_coupling
                    output_diabatic_couplings(j) = diabatic_couplings(j)
                enddo
            endif
        end subroutine eunitzero

        !> @brief Evaluate RTOCART for the FH2_GEN_6SEC_1993 potential.
        subroutine rtocart
            use chempeslib_kinds, only: wp
            implicit none
            integer, parameter :: n3atom = 75
            integer, parameter :: isurf  = 5
            integer, parameter :: jsurf  = isurf*(isurf+1)/2
            real(wp)           :: eps, epsp, phi, r1, r2, rcm, rff, ss1, ss2, ss3, sum, t0, t1, term12, term13, term23, termx, &
                & termy, termz, theta1, theta2, u1, u2, u3, wf, wh, xa, xbb, xc, xd, y, ya, yb, yc, yd, yes(n3atom, isurf), &
                & ygs(n3atom), yij(n3atom, jsurf), za, zb, zc, zd
            integer :: i, ind, j, j1, j2, k, m1
            if( coordinate_representation .eq. 1 )then
                do i = 1, atom_count
                    ind                                  = 3*i-2
                    ground_state_cartesian_gradient(i,1) = ground_state_internal_gradient(ind)
                    ground_state_cartesian_gradient(i,2) = ground_state_internal_gradient(ind+1)
                    ground_state_cartesian_gradient(i,3) = ground_state_internal_gradient(ind+2)
                    if( first_requested_excited_state .ne. 0 )then
                        do j = first_requested_excited_state, last_requested_excited_state
                            excited_state_cartesian_gradients(i,1,j) = excited_state_internal_gradients(ind,j)
                            excited_state_cartesian_gradients(i,2,j) = excited_state_internal_gradients(ind+1,j)
                            excited_state_cartesian_gradients(i,3,j) = excited_state_internal_gradients(ind+2,j)
                        enddo
                    endif
                    if( last_requested_coupling .ne. 0 )then
                        do k = first_requested_coupling, last_requested_coupling
                            diabatic_cartesian_gradients(i,1,k) = diabatic_internal_gradients(ind,k)
                            diabatic_cartesian_gradients(i,2,k) = diabatic_internal_gradients(ind+1,k)
                            diabatic_cartesian_gradients(i,3,k) = diabatic_internal_gradients(ind+2,k)
                        enddo
                    endif
                enddo
            elseif( coordinate_representation .eq. 2 )then
                do i = 1, atom_count
                    ground_state_cartesian_gradient(i,1) = 0.e0_wp
                    ground_state_cartesian_gradient(i,2) = 0.e0_wp
                    ground_state_cartesian_gradient(i,3) = 0.e0_wp
                    if( first_requested_excited_state .ne. 0 )then
                        do j1=first_requested_excited_state, last_requested_excited_state
                            excited_state_cartesian_gradients(i,1,j1) = 0.e0_wp
                            excited_state_cartesian_gradients(i,2,j1) = 0.e0_wp
                            excited_state_cartesian_gradients(i,3,j1) = 0.e0_wp
                        enddo
                    endif
                    if( first_requested_coupling .ne. 0 )then
                        do j2=first_requested_coupling, last_requested_coupling
                            diabatic_cartesian_gradients(i,1,j2) = 0.e0_wp
                            diabatic_cartesian_gradients(i,2,j2) = 0.e0_wp
                            diabatic_cartesian_gradients(i,3,j2) = 0.e0_wp
                        enddo
                    endif
                    do j = 1, atom_count
                        if( j .lt. i )then
                            m1 = atom_count*(j-1) - (j*(j-1))/2 + i-j
                        elseif( j .gt. i )then
                            m1 = atom_count*(i-1) - (i*(i-1))/2 + j-i
                        else
                            cycle
                        endif
                        y = ground_state_internal_gradient(m1)
                        termx                                = (cartesian_coordinates(i,1)-cartesian_coordinates(j, &
                            & 1))/pt1cm_r(m1)
                        termy                                = (cartesian_coordinates(i,2)-cartesian_coordinates(j, &
                            & 2))/pt1cm_r(m1)
                        termz                                = (cartesian_coordinates(i,3)-cartesian_coordinates(j, &
                            & 3))/pt1cm_r(m1)
                        ground_state_cartesian_gradient(i,1) = ground_state_cartesian_gradient(i,1) + termx*y
                        ground_state_cartesian_gradient(i,2) = ground_state_cartesian_gradient(i,2) + termy*y
                        ground_state_cartesian_gradient(i,3) = ground_state_cartesian_gradient(i,3) + termz*y
                        if( first_requested_excited_state .gt. 0 )then
                            y = excited_state_internal_gradients(m1,j1)
                            do j1=first_requested_excited_state, last_requested_excited_state
                                excited_state_cartesian_gradients(i,1,j1) = excited_state_cartesian_gradients(i,1, &
                                    & j1) + termx*y
                                excited_state_cartesian_gradients(i,2,j1) = excited_state_cartesian_gradients(i,2, &
                                    & j1) + termy*y
                                excited_state_cartesian_gradients(i,3,j1) = excited_state_cartesian_gradients(i,3, &
                                    & j1) + termz*y
                            enddo
                        elseif( first_requested_coupling .gt. 0 )then
                            do j2=first_requested_coupling, last_requested_coupling
                                y                                    = diabatic_internal_gradients(m1,j2)
                                diabatic_cartesian_gradients(i,1,j2) = diabatic_cartesian_gradients(i,1,j2) + termx*y
                                diabatic_cartesian_gradients(i,2,j2) = diabatic_cartesian_gradients(i,2,j2) + termy*y
                                diabatic_cartesian_gradients(i,3,j2) = diabatic_cartesian_gradients(i,3,j2) + termz*y
                            enddo
                        endif
                    enddo
                enddo
            elseif( coordinate_representation .eq. 3 )then
                do i = 1, atom_count
                    ygs(i) = ground_state_internal_gradient(i)/pt1cm_r(i)
                    if( first_requested_excited_state .ne. 0 )then
                        do j=first_requested_excited_state, last_requested_excited_state
                            yes(i, j) = excited_state_internal_gradients(i,j)/pt1cm_r(i)
                        enddo
                    endif
                    if( first_requested_coupling .ne. 0 )then
                        do k=first_requested_coupling, last_requested_coupling
                            yij(i, k) = diabatic_internal_gradients(i,k)/pt1cm_r(i)
                        enddo
                    endif
                enddo
                do k = 1, 3
                    term12                               = cartesian_coordinates(1,k)-cartesian_coordinates(2,k)
                    term23                               = cartesian_coordinates(2,k)-cartesian_coordinates(3,k)
                    term13                               = cartesian_coordinates(1,k)-cartesian_coordinates(3,k)
                    ground_state_cartesian_gradient(1,k) = term12*ygs(1) + term13*ygs(3)
                    ground_state_cartesian_gradient(2,k) = -term12*ygs(1) + term23*ygs(2)
                    ground_state_cartesian_gradient(3,k) = -term13*ygs(3) - term23*ygs(2)
                    if( first_requested_excited_state .ne. 0 )then
                        do j1=first_requested_excited_state, last_requested_excited_state
                            excited_state_cartesian_gradients(1,k,j1) = term12*yes(1, j1) + term13*yes(3, j1)
                            excited_state_cartesian_gradients(2,k,j1) = -term12*yes(1, j1) + term23*yes(2, j1)
                            excited_state_cartesian_gradients(3,k,j1) = -term13*yes(3, j1) - term23*yes(2, j1)
                        enddo
                    endif
                    if( first_requested_coupling .ne. 0 )then
                        do j2=first_requested_coupling, last_requested_coupling
                            diabatic_cartesian_gradients(1,k,j2) = term12*yij(1, j2) + term13*yij(3, j2)
                            diabatic_cartesian_gradients(2,k,j2) = -term12*yij(1, j2) + term23*yij(2, j2)
                            diabatic_cartesian_gradients(3,k,j2) = -term13*yij(3, j2) - term23*yij(2, j2)
                        enddo
                    endif
                enddo
            elseif( coordinate_representation .eq. 4 )then
                wh   = 1.007825e0_wp
                wf   = 18.99840e0_wp
                sum  = wh+wf
                eps  = wf/sum
                epsp = wh/sum
                u1   = cos(theta1)
                u2   = cos(theta2)
                u3   = cos(phi)
                ss1  = sin(theta1)
                ss2  = sin(theta2)
                ss3  = sin(phi)
                ya   = 0.0e0_wp
                yb   = 0.0e0_wp
                t0   = r1*u1
                za   = -epsp*t0
                zb   = eps*t0
                t0   = r1*ss1
                xa   = -epsp*t0
                xbb  = eps*t0
                t0   = r2*ss2
                t1   = t0*u3
                xc   = -epsp*t1
                xd   = eps*t1
                t1   = t0*ss3
                yc   = -epsp*t1
                yd   = eps*t1
                t0   = r2*u2
                zc   = -epsp*t0+rcm
                zd   = eps*t0+rcm
                rff  = sqrt((xa-xc)**2+yc**2+(za-zc)**2)
            else
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
        end subroutine rtocart

        !> @brief Evaluate DEDCOU for the FH2_GEN_6SEC_1993 potential.
        subroutine dedcou
            implicit none
            integer :: i, j, k
            do i = 1, atom_count
                output_ground_state_gradient(i,1) = ground_state_cartesian_gradient(i,1)
                output_ground_state_gradient(i,2) = ground_state_cartesian_gradient(i,2)
                output_ground_state_gradient(i,3) = ground_state_cartesian_gradient(i,3)
                if( first_requested_excited_state .ne. 0 )then
                    do j=first_requested_excited_state, last_requested_excited_state
                        output_excited_state_gradients(i,1,j) = excited_state_cartesian_gradients(i,1,j)
                        output_excited_state_gradients(i,2,j) = excited_state_cartesian_gradients(i,2,j)
                        output_excited_state_gradients(i,3,j) = excited_state_cartesian_gradients(i,3,j)
                    enddo
                endif
                if( first_requested_coupling .ne. 0 )then
                    do k=first_requested_coupling, last_requested_coupling
                        output_diabatic_gradients(i,1,k) = diabatic_cartesian_gradients(i,1,k)
                        output_diabatic_gradients(i,2,k) = diabatic_cartesian_gradients(i,2,k)
                        output_diabatic_gradients(i,3,k) = diabatic_cartesian_gradients(i,3,k)
                    enddo
                endif
            enddo
        end subroutine dedcou
    end subroutine evaluate
end module chempeslib_fh2_gen_6sec_1993_pes

!> @brief Expose FH2_GEN_6SEC_1993 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_fh2_gen_6sec_1993_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms  = 3
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
