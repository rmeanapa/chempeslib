!   System:                        C2H6F
!   Common name:                   C2H6+F
!   Number of derivatives:         1
!   Number of bodies:              9
!   Number of electronic surfaces: 1
!   Interface:                     potlib2001
!   References:: J. Espinosa-Garcia, J. C. Corchado, M. Garcia-Chamorro,
!                and C. Rangel, Phys. Chem. Chem. Phys. 2018, 20, 19860
!                (original fit)
!                J. Espinosa-Garcia, M. Garcia-Chamorro, J. C. Corchado,
!                S. Bhowmick, and Y. V. Suleimanov, Phys. Chem. Chem.
!                Phys. 2020, 22, 13790 (revised fit)

!> @brief Implement C2H6F_VBMM, a potential energy surface for C2H6F.
module chempeslib_c2h6f_vbmm_pes
    use chempeslib_geometry,  only: cross_product_3d
    use chempeslib_units,     only: hartree_to_kilocalorie_per_mole
    use chempeslib_constants, only: PI
    use chempeslib_kinds,     only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the C2H6F_VBMM potential energy surface for C2H6F.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status, only: chempeslib_status_t, status_derivative_unavailable, status_invalid_input
        use chempeslib_units,  only: hartree_to_electronvolt
        use chempeslib_kinds,  only: wp
        implicit none
        type(chempeslib_status_t), intent(out), optional :: status
        ! number of electronic state
        integer, parameter    :: nstates = 1
        integer, parameter    :: natoms  = 9
        integer, parameter    :: natom   = 25
        integer, parameter    :: isurf   = 5
        integer, parameter    :: jsurf   = int(isurf*(isurf+1)/2)
        integer, parameter    :: n3atom  = 75
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        real(wp)              :: angles_dtheta0(8,8,8)
        real(wp)              :: angles_theta0(8,8)
        real(wp)              :: bonds2_rbh(6)
        real(wp)              :: bonds2_rc1h(3)
        real(wp)              :: bonds2_rc2h(3)
        real(wp)              :: bonds2_rhh(3,6)
        real(wp)              :: bonds3_rc1b
        real(wp)              :: bonds3_rc2b
        real(wp)              :: bonds_r0c1h
        real(wp)              :: bonds_r0c2h
        real(wp)              :: coords1_tbh(6,3)
        real(wp)              :: coords1_tc1h(3,3)
        real(wp)              :: coords1_tc2h(3,3)
        real(wp)              :: coords1_tcb(3)
        real(wp)              :: coords2_tcc(3)
        real(wp)              :: coords2_thh(3,6,3)
        real(wp)              :: coords3_tc1b(3)
        real(wp)              :: coords3_tc2b(3)
        real(wp)              :: delta1_fdelta(8)
        real(wp)              :: delta1_hdelta(8)
        real(wp)              :: delta2_dfdelta(8,8)
        real(wp)              :: delta2_dhdelta(8,8)
        real(wp)              :: force1_dfdc(8,8,8)
        real(wp)              :: force1_dfdh(8,8,8)
        real(wp)              :: force1_f1(8)
        real(wp)              :: force1_fk0(8,8)
        real(wp)              :: cartesian_coordinates(natom,3)
        integer               :: coordinate_representation
        integer               :: maximum_derivative_order
        integer               :: maximum_excited_state
        integer               :: atom_count
        character(len=75)     :: infocm_ref(5)
        real(wp)              :: ip1_ds1(8)
        real(wp)              :: ip1_ds2(8)
        real(wp)              :: ip1_s1(8)
        real(wp)              :: ip1_s2(8)
        integer               :: ndx2_nc1(3)
        integer               :: ndx2_nc2(3)
        integer               :: ndx2_nnh(6)
        integer               :: ndx_nc(3)
        integer               :: ndx_nh(8,3)
        integer               :: ndx_nhb(3)
        real(wp)              :: op1_ds3(8)
        real(wp)              :: op1_s3(8)
        real(wp)              :: potcm_a1c
        real(wp)              :: potcm_a1c1h
        real(wp)              :: potcm_a1c2h
        real(wp)              :: potcm_a1s
        real(wp)              :: potcm_a1scc
        real(wp)              :: potcm_a2c
        real(wp)              :: potcm_a2s
        real(wp)              :: potcm_a2scc
        real(wp)              :: potcm_a3s
        real(wp)              :: potcm_a3scc
        real(wp)              :: potcm_aa1
        real(wp)              :: potcm_aa2
        real(wp)              :: potcm_aa3
        real(wp)              :: potcm_aa4
        real(wp)              :: potcm_acb
        real(wp)              :: potcm_acc
        real(wp)              :: potcm_ahh
        real(wp)              :: potcm_ak
        real(wp)              :: potcm_aphi
        real(wp)              :: potcm_atheta
        real(wp)              :: potcm_b1c1h
        real(wp)              :: potcm_b1c2h
        real(wp)              :: potcm_b1s
        real(wp)              :: potcm_b1scc
        real(wp)              :: potcm_b2s
        real(wp)              :: potcm_b2scc
        real(wp)              :: potcm_b3s
        real(wp)              :: potcm_b3scc
        real(wp)              :: potcm_bk
        real(wp)              :: potcm_bphi
        real(wp)              :: potcm_btheta
        real(wp)              :: potcm_c1c1h
        real(wp)              :: potcm_c1c2h
        real(wp)              :: potcm_chfsw
        real(wp)              :: potcm_cphi
        real(wp)              :: potcm_ctheta
        real(wp)              :: potcm_d1c1h
        real(wp)              :: potcm_d1c2h
        real(wp)              :: potcm_d1cb
        real(wp)              :: potcm_d1cc
        real(wp)              :: potcm_d1hh
        real(wp)              :: potcm_d3c1h
        real(wp)              :: potcm_d3c2h
        real(wp)              :: potcm_d3cb
        real(wp)              :: potcm_d3hh
        real(wp)              :: potcm_fch3
        real(wp)              :: potcm_fk0chf
        real(wp)              :: potcm_fkinf
        real(wp)              :: potcm_hch3
        integer               :: potcm_nnb
        integer               :: potcm_nnc1
        integer               :: potcm_nnc2
        real(wp)              :: potcm_r0c1hp
        real(wp)              :: potcm_r0c1hr
        real(wp)              :: potcm_r0c2hp
        real(wp)              :: potcm_r0c2hr
        real(wp)              :: potcm_r0cb
        real(wp)              :: potcm_r0cc
        real(wp)              :: potcm_r0hh
        real(wp)              :: potcm_rcc
        real(wp)              :: potcm_rchfsp
        real(wp)              :: potcm_v3
        real(wp)              :: potcm_w1
        real(wp)              :: potcm_w2
        real(wp)              :: potcm_w3
        real(wp)              :: potcm_w4
        real(wp)              :: potcm_w5
        real(wp)              :: potcm_w6
        real(wp)              :: ground_state_internal_gradient(n3atom)
        real(wp)              :: ground_state_energy
        real(wp)              :: pt1cm_r(n3atom)
        real(wp)              :: pt3cm_ezero(isurf+1)
        real(wp)              :: excited_state_internal_gradients(n3atom,isurf)
        real(wp)              :: excited_state_energies(isurf)
        real(wp)              :: diabatic_internal_gradients(n3atom,jsurf)
        real(wp)              :: diabatic_couplings(jsurf)
        real(wp)              :: qpdot_pdot(27)
        real(wp)              :: qpdot_q(0:27)
        real(wp)              :: stret1_a1cc
        real(wp)              :: stret1_b1cc
        real(wp)              :: stret1_c1cc
        real(wp)              :: stret1_d1ch
        real(wp)              :: stret1_d3ch
        real(wp)              :: switch1_dsphi(8)
        real(wp)              :: switch1_dstheta(8)
        real(wp)              :: switch1_sphi(8)
        real(wp)              :: switch1_stheta(8)
        real(wp)              :: thetahcch_thetahcch(9)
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
        real(wp)              :: v
        integer               :: iatom, idir, istate
        !initialize
        angles_dtheta0                    = 0.e0_wp; angles_theta0 = 0.e0_wp; bonds2_rbh = 0.e0_wp; bonds2_rc1h = 0.e0_wp; bonds2_rc2h = 0.e0_wp
        bonds2_rhh                        = 0.e0_wp; bonds3_rc1b = 0.e0_wp; bonds3_rc2b = 0.e0_wp; bonds_r0c1h = 0.e0_wp; bonds_r0c2h = 0.e0_wp
        coords1_tbh                       = 0.e0_wp; coords1_tc1h = 0.e0_wp; coords1_tc2h = 0.e0_wp; coords1_tcb = 0.e0_wp; coords2_tcc = 0.e0_wp
        coords2_thh                       = 0.e0_wp; coords3_tc1b = 0.e0_wp; coords3_tc2b = 0.e0_wp; delta1_fdelta = 0.e0_wp; delta1_hdelta = 0.e0_wp
        delta2_dfdelta                    = 0.e0_wp; delta2_dhdelta = 0.e0_wp; force1_dfdc = 0.e0_wp; force1_dfdh = 0.e0_wp; force1_f1 = 0.e0_wp
        force1_fk0                        = 0.e0_wp; cartesian_coordinates = 0.e0_wp; coordinate_representation = 0
        maximum_derivative_order          = 0; maximum_excited_state = 0; atom_count = 0
        infocm_ref                        = ' '
        ip1_ds1                           = 0.e0_wp
        ip1_ds2                           = 0.e0_wp
        ip1_s1                            = 0.e0_wp
        ip1_s2                            = 0.e0_wp
        ndx2_nc1                          = 0
        ndx2_nc2                          = 0
        ndx2_nnh                          = 0
        ndx_nc                            = 0
        ndx_nh                            = 0
        ndx_nhb                           = 0
        op1_ds3                           = 0.e0_wp
        op1_s3                            = 0.e0_wp
        potcm_a1c                         = 0.e0_wp
        potcm_a1c1h                       = 0.e0_wp
        potcm_a1c2h                       = 0.e0_wp
        potcm_a1s                         = 0.e0_wp
        potcm_a1scc                       = 0.e0_wp
        potcm_a2c                         = 0.e0_wp
        potcm_a2s                         = 0.e0_wp
        potcm_a2scc                       = 0.e0_wp
        potcm_a3s                         = 0.e0_wp
        potcm_a3scc                       = 0.e0_wp
        potcm_aa1                         = 0.e0_wp
        potcm_aa2                         = 0.e0_wp
        potcm_aa3                         = 0.e0_wp
        potcm_aa4                         = 0.e0_wp
        potcm_acb                         = 0.e0_wp
        potcm_acc                         = 0.e0_wp
        potcm_ahh                         = 0.e0_wp
        potcm_ak                          = 0.e0_wp
        potcm_aphi                        = 0.e0_wp
        potcm_atheta                      = 0.e0_wp
        potcm_b1c1h                       = 0.e0_wp
        potcm_b1c2h                       = 0.e0_wp
        potcm_b1s                         = 0.e0_wp
        potcm_b1scc                       = 0.e0_wp
        potcm_b2s                         = 0.e0_wp
        potcm_b2scc                       = 0.e0_wp
        potcm_b3s                         = 0.e0_wp
        potcm_b3scc                       = 0.e0_wp
        potcm_bk                          = 0.e0_wp
        potcm_bphi                        = 0.e0_wp
        potcm_btheta                      = 0.e0_wp
        potcm_c1c1h                       = 0.e0_wp
        potcm_c1c2h                       = 0.e0_wp
        potcm_chfsw                       = 0.e0_wp
        potcm_cphi                        = 0.e0_wp
        potcm_ctheta                      = 0.e0_wp
        potcm_d1c1h                       = 0.e0_wp
        potcm_d1c2h                       = 0.e0_wp
        potcm_d1cb                        = 0.e0_wp
        potcm_d1cc                        = 0.e0_wp
        potcm_d1hh                        = 0.e0_wp
        potcm_d3c1h                       = 0.e0_wp
        potcm_d3c2h                       = 0.e0_wp
        potcm_d3cb                        = 0.e0_wp
        potcm_d3hh                        = 0.e0_wp
        potcm_fch3                        = 0.e0_wp
        potcm_fk0chf                      = 0.e0_wp
        potcm_fkinf                       = 0.e0_wp
        potcm_hch3                        = 0.e0_wp
        potcm_nnb                         = 0
        potcm_nnc1                        = 0
        potcm_nnc2                        = 0
        potcm_r0c1hp                      = 0.e0_wp
        potcm_r0c1hr                      = 0.e0_wp
        potcm_r0c2hp                      = 0.e0_wp
        potcm_r0c2hr                      = 0.e0_wp
        potcm_r0cb                        = 0.e0_wp
        potcm_r0cc                        = 0.e0_wp
        potcm_r0hh                        = 0.e0_wp
        potcm_rcc                         = 0.e0_wp
        potcm_rchfsp                      = 0.e0_wp
        potcm_v3                          = 0.e0_wp
        potcm_w1                          = 0.e0_wp
        potcm_w2                          = 0.e0_wp
        potcm_w3                          = 0.e0_wp
        potcm_w4                          = 0.e0_wp
        potcm_w5                          = 0.e0_wp
        potcm_w6                          = 0.e0_wp
        ground_state_internal_gradient    = 0.e0_wp
        ground_state_energy               = 0.e0_wp
        pt1cm_r                           = 0.e0_wp
        pt3cm_ezero                       = 0.e0_wp
        excited_state_internal_gradients  = 0.e0_wp
        excited_state_energies            = 0.e0_wp
        diabatic_internal_gradients       = 0.e0_wp
        diabatic_couplings                = 0.e0_wp
        qpdot_pdot                        = 0.e0_wp
        qpdot_q                           = 0.e0_wp
        stret1_a1cc                       = 0.e0_wp
        stret1_b1cc                       = 0.e0_wp
        stret1_c1cc                       = 0.e0_wp
        stret1_d1ch                       = 0.e0_wp
        stret1_d3ch                       = 0.e0_wp
        switch1_dsphi                     = 0.e0_wp
        switch1_dstheta                   = 0.e0_wp
        switch1_sphi                      = 0.e0_wp
        switch1_stheta                    = 0.e0_wp
        thetahcch_thetahcch               = 0.e0_wp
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
        surface_requests = reshape([1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, &
            & 0, 0, 0, 0, 0, 0, 0, 0, 0], shape(surface_requests))
        requested_derivative_order = 1
        coordinate_representation  = 1
        maximum_excited_state      = 0
        maximum_derivative_order   = 1
        atom_count                 = 9
        potcm_nnc1                 = 1
        potcm_nnc2                 = 2
        potcm_nnb                  = 9
        ndx2_nnh                   = [3, 4, 5, 6, 7, 8]
        potcm_r0c1hr               = 1.08897e0_wp
        potcm_r0c1hp               = 1.07577e0_wp
        potcm_w3                   = 1.00000e0_wp
        potcm_w4                   = 1.08897e0_wp
        potcm_d1c1h                = 109.23000e0_wp
        potcm_d3c1h                = 29.00400e0_wp
        potcm_a1c1h                = 1.65300e0_wp
        potcm_b1c1h                = 0.12500e0_wp
        potcm_c1c1h                = 3.51404e0_wp
        potcm_r0c2hr               = 1.08897e0_wp
        potcm_r0c2hp               = 1.07577e0_wp
        potcm_w5                   = 1.00000e0_wp
        potcm_w6                   = 1.08897e0_wp
        potcm_d1c2h                = 109.23000e0_wp
        potcm_d3c2h                = 29.00400e0_wp
        potcm_a1c2h                = 1.65300e0_wp
        potcm_b1c2h                = 0.12500e0_wp
        potcm_c1c2h                = 3.51404e0_wp
        potcm_r0cc                 = 1.50007e0_wp
        potcm_d1cc                 = 117.94900e0_wp
        potcm_acc                  = 1.93400e0_wp
        potcm_a1c                  = 0.90007e0_wp
        potcm_a2c                  = 0.94900e0_wp
        potcm_r0hh                 = 0.91660e0_wp
        potcm_d1hh                 = 141.24500e0_wp
        potcm_d3hh                 = 45.96400e0_wp
        potcm_ahh                  = 2.20570e0_wp
        potcm_r0cb                 = 1.35397e0_wp
        potcm_d1cb                 = 69.60900e0_wp
        potcm_d3cb                 = 22.50000e0_wp
        potcm_acb                  = 1.4890285e0_wp
        potcm_a3s                  = 1.8419147e0_wp
        potcm_b3s                  = 1.0889300e0_wp
        potcm_aphi                 = 1.0087903e0_wp
        potcm_bphi                 = 1.2006638e0_wp
        potcm_cphi                 = 1.0889937e0_wp
        potcm_atheta               = 1.2078714e0_wp
        potcm_btheta               = 0.3548859e0_wp
        potcm_ctheta               = 1.8915497e0_wp
        potcm_fch3                 = 0.1357500e0_wp
        potcm_hch3                 = 0.2615000e0_wp
        potcm_fkinf                = 0.2977000e0_wp
        potcm_ak                   = 0.3060000e0_wp
        potcm_bk                   = 0.2032000e0_wp
        potcm_aa1                  = 0.470952e0_wp
        potcm_aa2                  = 0.499963e0_wp
        potcm_aa3                  = 6.465953e0_wp
        potcm_aa4                  = 1.569977e0_wp
        potcm_v3                   = 13.730000e0_wp
        potcm_w1                   = 9.3548859e0_wp
        potcm_w2                   = 0.913970e0_wp
        potcm_a1s                  = 2.5313681e0_wp
        potcm_b1s                  = 1.088625e0_wp
        potcm_a2s                  = 2.0147402e0_wp
        potcm_b2s                  = 1.088980e0_wp
        potcm_a1scc                = 2.5313681e0_wp
        potcm_b1scc                = 1.550070e0_wp
        potcm_a2scc                = 2.0147402e0_wp
        potcm_b2scc                = 1.550070e0_wp
        potcm_a3scc                = 0.531368e0_wp
        potcm_b3scc                = 1.550070e0_wp
        potcm_fk0chf               = 0.100000e0_wp
        potcm_chfsw                = 2.000000e0_wp
        potcm_rchfsp               = 2.747000e0_wp
        v                          = 0.e0_wp; g = 0.e0_wp; d = 0.e0_wp
        input_cartesian            = 0.e0_wp
        do iatom=1, natoms
            do idir=1, 3
                input_cartesian(iatom,idir) = x(iatom,idir)
            enddo
        enddo
        call prepare_local_context
        call pot
        if( igrad == 0 )then
            do istate=1, nstates
                p(istate) = output_ground_state_energy*hartree_to_electronvolt
            enddo
        elseif( igrad == 1 )then
            if( present(status) ) call status%set(status_derivative_unavailable, &
                'requested derivatives are unavailable')
        elseif( igrad == 2 )then
            if( present(status) ) call status%set(status_derivative_unavailable, &
                'requested derivatives are unavailable')
        endif

        contains

        !> @brief Evaluate POT for the C2H6F_VBMM potential.
        subroutine pot
            !   System: C2H6 + F --> C2H5 + HF.
            !                                  Joaquin Espinosa-Garcia 2018
            !   All the information passed to and from the potential energy surface
            !   routine is in hartree atomic units.
            !        This potential is written such that:
            !                       X(1)  - X(3)  : X, Y, Z for C1
            !                       X(4)  - X(6)  : X, Y, Z for C2
            !                       X(7)  - X(9)  : X, Y, Z for H1
            !                       X(10) - X(12) : X, Y, Z for H2
            !                       X(13) - X(15) : X, Y, Z for H3
            !                       X(16) - X(18) : X, Y, Z for H4
            !                       X(19) - X(21) : X, Y, Z for H5
            !                       X(22) - X(24) : X, Y, Z for H6
            !                       X(25) - X(27) : X, Y, Z for Hb
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: en, vchf, vip, vop, vstr, vtor
            integer  :: i, n
            ! Start of changes by EMN.
            ! The lines below do not seem to be needed because the Cartesian
            ! coordinates are in common qpdot.
            ! Besides, BOHR_A in utility.f does not match the value below.
            ! As a consequence, q(i) changes and energy is not conserved
            cartesian_coordinates(1:atom_count,:) = input_cartesian(1:atom_count,:)
            call carttor
            !     PUT COORDINATES IN PROPER ARRAYS
            ! Inicialization de variables
            do i=1, 27
                qpdot_q(i)    = pt1cm_r(i)
                qpdot_pdot(i) = 0.e0_wp
            enddo
            ! Changing units from angstrom to bohr
            ! End of corrections by EMN
            en = 0.0e0_wp
            call coorden
            !  calculate switching functions
            call switchf
            !  calculate reference angles and their derivatives
            call refangles
            ! CRD 2011 incluimos los terminos de potencial de torsion
            call torsion(vtor)
            !  calculate stretching potential
            call stretch(vstr)
            !  calculate out of plane bending potential
            call opbend(vop)
            !  calculate in plane bending potential
            call ipbend(vip)
            !  calculate C-H-F in plane bending potential
            call chfbend(vchf)
            en = vstr+vop+vip+vtor+vchf
            !  convert from 10(5) j/mol to au
            en                  = en*0.03812e0_wp
            ground_state_energy = en
            call eunitzero
            if( requested_derivative_order .ne. 0 )then
                !  Initialize derivatives
                do n=1, 27
                    ground_state_internal_gradient(n) = qpdot_pdot(n)*0.0201723e0_wp
                enddo
                ! Start of changes by EMN.
                ! Convert from 10^5 J/mol to hartree.
                ! 0.0201723 conversion factor from 10(5)j/mol/A to hartrees/bohr
                ! pdot sale de la derivada en hartrees/bohr por eso no lo multiplico
                ! End of corrections by EMN
                call rtocart
                call dedcou
            endif
        end subroutine pot

        !> @brief Evaluate coorden for the C2H6F_VBMM potential.
        subroutine coorden
            !  calculates relative coordinates and bond lengths
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: argmax, argp3, argp4, p3, p4, t3tmp, t4tmp
            integer  :: i, ind
            !  calculate relative coordinates
            do ind=1, 3
                coords3_tc1b(ind) = qpdot_q(ndx2_nc1(ind))-qpdot_q(ndx_nhb(ind))
                coords3_tc2b(ind) = qpdot_q(ndx2_nc2(ind))-qpdot_q(ndx_nhb(ind))
                coords2_tcc(ind)  = qpdot_q(ndx2_nc1(ind))-qpdot_q(ndx2_nc2(ind))
            enddo
            do ind=1, 3
                do i=1, 3
                    coords1_tc1h(i,ind)  = qpdot_q(ndx2_nc1(ind))-qpdot_q(ndx_nh(i,ind))
                    coords1_tc2h(i,ind)  = qpdot_q(ndx2_nc2(ind))-qpdot_q(ndx_nh(i+3,ind))
                    coords1_tbh(i,ind)   = qpdot_q(ndx_nhb(ind))-qpdot_q(ndx_nh(i,ind))
                    coords1_tbh(i+3,ind) = qpdot_q(ndx_nhb(ind))-qpdot_q(ndx_nh(i+3,ind))
                enddo
            enddo
            ! coordenadas entre los hidrogenos de los dos carbonos
            !  calculate bond lengths
            bonds3_rc1b = sqrt(coords3_tc1b(1)*coords3_tc1b(1)+coords3_tc1b(2)*coords3_tc1b(2)+coords3_tc1b(3)* &
                & coords3_tc1b(3))
            bonds3_rc2b = sqrt(coords3_tc2b(1)*coords3_tc2b(1)+coords3_tc2b(2)*coords3_tc2b(2)+coords3_tc2b(3)* &
                & coords3_tc2b(3))
            potcm_rcc = sqrt(coords2_tcc(1)*coords2_tcc(1)+coords2_tcc(2)*coords2_tcc(2)+coords2_tcc(3)*coords2_tcc(3))
            do i=1, 3
                bonds2_rc1h(i) = sqrt(coords1_tc1h(i,1)*coords1_tc1h(i,1)+coords1_tc1h(i,2)*coords1_tc1h(i,2)+ &
                    & coords1_tc1h(i,3)*coords1_tc1h(i,3))
                ! redondeo para corregir las frecuencias
                bonds2_rc2h(i) = sqrt(coords1_tc2h(i,1)*coords1_tc2h(i,1)+coords1_tc2h(i,2)*coords1_tc2h(i,2)+ &
                    & coords1_tc2h(i,3)*coords1_tc2h(i,3))
                ! redondeo para corregir las frecuencias
            enddo
            do i=1, 6
                bonds2_rbh(i) = sqrt(coords1_tbh(i,1)*coords1_tbh(i,1)+coords1_tbh(i,2)*coords1_tbh(i,2)+ &
                    & coords1_tbh(i,3)*coords1_tbh(i,3))
            enddo
            ! calculamos las distancias H-H
            !    *                thh(i,j,3)*thh(i,j,3))
            ! crd 2013 modificaciones de las distancias
            argmax = 19.e0_wp
            p3     = 1.e0_wp
            do i=1, 3
                argp3 = (potcm_w3*(bonds2_rc1h(i)-potcm_w4))
                if( argp3 .lt. argmax )then
                    t3tmp = 1-tanh(argp3)
                else
                    t3tmp = 0.e0_wp
                endif
                p3 = p3*t3tmp
            enddo
            bonds_r0c1h = p3*potcm_r0c1hr+(1-p3)*potcm_r0c1hp
            p4          = 1.e0_wp
            do i=1, 3
                argp4 = (potcm_w5*(bonds2_rc2h(i)-potcm_w6))
                if( argp4 .lt. argmax )then
                    t4tmp = 1-tanh(argp4)
                else
                    t4tmp = 0.e0_wp
                endif
                p4 = p4*t4tmp
            enddo
            bonds_r0c2h = p4*potcm_r0c2hr+(1-p4)*potcm_r0c2hp
        end subroutine coorden

        !> @brief Evaluate torsion for the C2H6F_VBMM potential.
        subroutine torsion( vtor )
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: dihed, t1(3), t2(3), vtor
            integer  :: i
            !      pi=4.0d0*atan(1.0d0)
            ! CRD 2011 incluimos un apartado para calcular los angulos dihedro
            ! para poder calcular despues vtorsion
            call dihedro(3, 1, 2, 6, dihed)
            thetahcch_thetahcch(1) = dihed*PI/180.0e0_wp
            call dihedro(3, 1, 2, 7, dihed)
            thetahcch_thetahcch(2) = dihed*PI/180.0e0_wp
            call dihedro(3, 1, 2, 8, dihed)
            thetahcch_thetahcch(3) = dihed*PI/180.0e0_wp
            call dihedro(4, 1, 2, 6, dihed)
            thetahcch_thetahcch(4) = dihed*PI/180.0e0_wp
            call dihedro(4, 1, 2, 7, dihed)
            thetahcch_thetahcch(5) = dihed*PI/180.0e0_wp
            call dihedro(4, 1, 2, 8, dihed)
            thetahcch_thetahcch(6) = dihed*PI/180.0e0_wp
            call dihedro(5, 1, 2, 6, dihed)
            thetahcch_thetahcch(7) = dihed*PI/180.0e0_wp
            call dihedro(5, 1, 2, 7, dihed)
            thetahcch_thetahcch(8) = dihed*PI/180.0e0_wp
            call dihedro(5, 1, 2, 8, dihed)
            thetahcch_thetahcch(9) = dihed*PI/180.0e0_wp
            ! CRD 2011 calculamos los terminos switching t1 y t2
            do i=1, 3
                t1(i) = 0.5e0_wp*(1-tanh(potcm_w1*(bonds2_rc1h(i)-potcm_w2)))
                t2(i) = 0.5e0_wp*(1-tanh(potcm_w1*(bonds2_rc2h(i)-potcm_w2)))
            enddo
            ! CRD 2011 inicializamos vtor
            vtor = 0.0e0_wp
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(1)))*t1(1)*t2(1)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(2)))*t1(1)*t2(2)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(3)))*t1(1)*t2(3)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(4)))*t1(2)*t2(1)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(5)))*t1(2)*t2(2)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(6)))*t1(2)*t2(3)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(7)))*t1(3)*t2(1)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(8)))*t1(3)*t2(2)
            vtor = vtor+(potcm_v3/3.0e0_wp)*(1+cos(3*thetahcch_thetahcch(9)))*t1(3)*t2(3)
        end subroutine torsion

        !> @brief Evaluate dihedro for the C2H6F_VBMM potential.
        subroutine dihedro( i, j, k, l, dihed )
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: dihed
            integer  :: i, j, k, l
            integer  :: m
            real(wp) :: rij(3), rjk(3), rkl(3)
            real(wp) :: zijjk(3), zjkkl(3)
            real(wp) :: arg1, arg2
            !        pi=4.0d0*atan(1.0d0)
            do m = 1, 3
                rij(m) = qpdot_q((i-1)*3+m)-qpdot_q((j-1)*3+m)
                rjk(m) = qpdot_q((j-1)*3+m)-qpdot_q((k-1)*3+m)
                rkl(m) = qpdot_q((k-1)*3+m)-qpdot_q((l-1)*3+m)
            enddo
            zjkkl = cross_product_3d(rjk, rkl)
            zijjk = cross_product_3d(rij, rjk)
            arg2  = norm2(rjk)*dot_product(rij, zjkkl)
            arg1  = dot_product(zijjk, zjkkl)
            if( abs(arg1) .lt. 1.e-6_wp )then
                if( arg2 .gt. 0.e0_wp ) dihed = 90.e0_wp
                if( arg2 .lt. 0.e0_wp ) dihed = -90.e0_wp
                return
            endif
            if( arg1 .gt. 0.e0_wp )then
                dihed = atan(arg2/arg1) *180.e0_wp/PI
                return
            endif
            if( arg2 .ge. 0.e0_wp )then
                dihed = 180.e0_wp + atan(arg2/arg1) *180.e0_wp/PI
                return
            endif
            if( arg2 .lt. 0.e0_wp )then
                dihed = -180.e0_wp + atan(arg2/arg1) *180.e0_wp/PI
                return
            endif
        end subroutine dihedro

        !> @brief Evaluate refangles for the C2H6F_VBMM potential.
        subroutine refangles
            !  subroutine calculates reference angles for the "in-plane" potential
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: halfpi, tau, taucc, twopi
            integer  :: i, j
            tau = acos(-1.0e0_wp/3.0e0_wp)
            ! CRD 2012 taucc para el angulo H-C-C
            taucc  = acos(-0.3616e0_wp)
            halfpi = 0.5e0_wp*PI
            twopi  = 2.0e0_wp*PI
            ! jcc-2010
            ! valor para ajustar el angulo
            ! jcc-2010
            !  set diagonal elements to zero
            do i=1, 8
                angles_theta0(i,i) = 0.0e0_wp
            enddo
            !  calculate reference angles
            !    *             +(tau-anghch/3.0d0)*(stheta(3)*stheta(4)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(2)*stheta(4)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(2)*stheta(3)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(1)*stheta(4)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(1)*stheta(3)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(1)*stheta(2)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(7)*stheta(8)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(6)*stheta(8)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(6)*stheta(7)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(5)*stheta(8)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(5)*stheta(7)-1.0d0)
            !    *             +(tau-anghch/3.0d0)*(stheta(5)*stheta(6)-1.0d0)
            ! el atomo 4 es el c2
            angles_theta0(1,2) = tau+(tau-halfpi)*(switch1_sphi(1)*switch1_sphi(2)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(3)*switch1_stheta(4)-1.0e0_wp)
            angles_theta0(1,3) = tau+(tau-halfpi)*(switch1_sphi(1)*switch1_sphi(3)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(2)*switch1_stheta(4)-1.0e0_wp)
            angles_theta0(1,4) = taucc+(tau-halfpi)*(switch1_sphi(1)*switch1_sphi(4)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(2)*switch1_stheta(3)-1.0e0_wp)
            angles_theta0(2,3) = tau+(tau-halfpi)*(switch1_sphi(2)*switch1_sphi(3)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(1)*switch1_stheta(4)-1.0e0_wp)
            angles_theta0(2,4) = taucc+(tau-halfpi)*(switch1_sphi(2)*switch1_sphi(4)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(1)*switch1_stheta(3)-1.0e0_wp)
            angles_theta0(3,4) = taucc+(tau-halfpi)*(switch1_sphi(3)*switch1_sphi(4)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(1)*switch1_stheta(2)-1.0e0_wp)
            !  el atomo 8 es el c1
            angles_theta0(5,6) = tau+(tau-halfpi)*(switch1_sphi(5)*switch1_sphi(6)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(7)*switch1_stheta(8)-1.0e0_wp)
            angles_theta0(5,7) = tau+(tau-halfpi)*(switch1_sphi(5)*switch1_sphi(7)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(6)*switch1_stheta(8)-1.0e0_wp)
            angles_theta0(5,8) = taucc+(tau-halfpi)*(switch1_sphi(5)*switch1_sphi(8)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(6)*switch1_stheta(7)-1.0e0_wp)
            angles_theta0(6,7) = tau+(tau-halfpi)*(switch1_sphi(6)*switch1_sphi(7)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(5)*switch1_stheta(8)-1.0e0_wp)
            angles_theta0(6,8) = taucc+(tau-halfpi)*(switch1_sphi(6)*switch1_sphi(8)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(5)*switch1_stheta(7)-1.0e0_wp)
            angles_theta0(7,8) = taucc+(tau-halfpi)*(switch1_sphi(7)*switch1_sphi(8)-1.0e0_wp) +(tau-twopi/3.0e0_wp)* &
                & (switch1_stheta(5)*switch1_stheta(6)-1.0e0_wp)
            !  fill in the other half of the matrix
            do i=1, 3
                do j=i+1, 4
                    angles_theta0(j,i) = angles_theta0(i,j)
                enddo
            enddo
            do i=5, 7
                do j=i+1, 8
                    angles_theta0(j,i) = angles_theta0(i,j)
                enddo
            enddo
        end subroutine refangles

        !> @brief Evaluate stretch for the C2H6F_VBMM potential.
        subroutine stretch( vstr )
            !  subroutine to calculate leps-type stretching potential and its
            !  derivatives
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: ach1, ach2, arga1, arga2, dt, e1, e3, expterm, rav1, rav2, vcc, vj(3), vjbh(6), vjc1b, vjc1h(3), vjc2b, vjc2h(3), vq(3), vqbh(6), vqc1b, vqc1h(3), vqc2b, vqc2h(3), vstr
            integer  :: i
            !  calculate avergage bond length for the methane moiety
            rav1 = (bonds2_rc1h(1)+bonds2_rc1h(2)+bonds2_rc1h(3))/3.0e0_wp
            rav2 = (bonds2_rc2h(1)+bonds2_rc2h(2)+bonds2_rc2h(3))/3.0e0_wp
            !  initialise:
            vstr = 0.0e0_wp
            !  ach:
            !  nb: in double precision tanh(19.0d0)=1.0d0 and we put the if statemen
            !  in to avoid overflow/underflow errors
            arga1 = potcm_c1c1h*(rav1-bonds_r0c1h)
            arga2 = potcm_c1c2h*(rav2-bonds_r0c2h)
            if( arga1 .lt. 19.0e0_wp )then
                ach1 = potcm_a1c1h+potcm_b1c1h*(tanh(arga1)+1.0e0_wp)*0.5e0_wp
            else
                ach1 = potcm_a1c1h+potcm_b1c1h
            endif
            if( arga2 .lt. 19.0e0_wp )then
                ach2 = potcm_a1c2h+potcm_b1c2h*(tanh(arga2)+1.0e0_wp)*0.5e0_wp
            else
                ach2 = potcm_a1c2h+potcm_b1c2h
            endif
            !  calculate singlet: e1, triplet: e3 energies and vq and vj
            !  terms for each bond
            e1    = potcm_d1cb*(exp(-2.0e0_wp*potcm_acb*(bonds3_rc1b-potcm_r0cb))-2.0e0_wp*exp(-potcm_acb* &
                & (bonds3_rc1b- potcm_r0cb)))
            e3    = potcm_d3cb*(exp(-2.0e0_wp*potcm_acb*(bonds3_rc1b-potcm_r0cb))+2.0e0_wp*exp(-potcm_acb* &
                & (bonds3_rc1b- potcm_r0cb)))
            vqc1b = (e1+e3)*0.5e0_wp
            vjc1b = (e1-e3)*0.5e0_wp
            e1    = potcm_d1cb*(exp(-2.0e0_wp*potcm_acb*(bonds3_rc2b-potcm_r0cb))-2.0e0_wp*exp(-potcm_acb* &
                & (bonds3_rc2b- potcm_r0cb)))
            e3    = potcm_d3cb*(exp(-2.0e0_wp*potcm_acb*(bonds3_rc2b-potcm_r0cb))+2.0e0_wp*exp(-potcm_acb* &
                & (bonds3_rc2b- potcm_r0cb)))
            vqc2b = (e1+e3)*0.5e0_wp
            vjc2b = (e1-e3)*0.5e0_wp
            do i=1, 3
                e1       = potcm_d1c1h*(exp(-2.0e0_wp*ach1*(bonds2_rc1h(i)-bonds_r0c1h)) -2.0e0_wp*exp(-ach1* &
                    & (bonds2_rc1h(i)-bonds_r0c1h)))
                e3       = potcm_d3c1h*(exp(-2.0e0_wp*ach1*(bonds2_rc1h(i)-bonds_r0c1h)) +2.0e0_wp*exp(-ach1* &
                    & (bonds2_rc1h(i)-bonds_r0c1h)))
                vqc1h(i) = (e1+e3)*0.5e0_wp
                vjc1h(i) = (e1-e3)*0.5e0_wp
                e1       = potcm_d1c2h*(exp(-2.0e0_wp*ach2*(bonds2_rc2h(i)-bonds_r0c2h)) -2.0e0_wp*exp(-ach2* &
                    & (bonds2_rc2h(i)-bonds_r0c2h)))
                e3       = potcm_d3c2h*(exp(-2.0e0_wp*ach2*(bonds2_rc2h(i)-bonds_r0c2h)) +2.0e0_wp*exp(-ach2* &
                    & (bonds2_rc2h(i)-bonds_r0c2h)))
                vqc2h(i) = (e1+e3)*0.5e0_wp
                vjc2h(i) = (e1-e3)*0.5e0_wp
            enddo
            do i=1, 6
                e1      = potcm_d1hh*(exp(-2.0e0_wp*potcm_ahh*(bonds2_rbh(i)-potcm_r0hh)) -2.0e0_wp*exp(-potcm_ahh* &
                    & (bonds2_rbh(i)-potcm_r0hh)))
                e3      = potcm_d3hh*(exp(-2.0e0_wp*potcm_ahh*(bonds2_rbh(i)-potcm_r0hh)) +2.0e0_wp*exp(-potcm_ahh* &
                    & (bonds2_rbh(i)-potcm_r0hh)))
                vqbh(i) = (e1+e3)*0.5e0_wp
                vjbh(i) = (e1-e3)*0.5e0_wp
            enddo
            !  calculate 3 body potential
            do i=1, 3
                vq(i) = vqc1h(i)+vqc1b+vqbh(i)
                vj(i) = -sqrt(((vjc1h(i)-vjc1b)**2+(vjc1b-vjbh(i))**2 +(vjbh(i)-vjc1h(i))**2)*0.5e0_wp)
                vstr  = vstr+vq(i)+vj(i)
            enddo
            do i=1, 3
                vq(i) = vqc2h(i)+vqc2b+vqbh(i+3)
                vj(i) = -sqrt(((vjc2h(i)-vjc2b)**2+(vjc2b-vjbh(i+3))**2 +(vjbh(i+3)-vjc2h(i))**2)*0.5e0_wp)
                vstr  = vstr+vq(i)+vj(i)
            enddo
            ! CRD 2012 potencial morse para el enlace C-C
            dt      = (potcm_rcc-potcm_r0cc)
            expterm = exp(-potcm_acc*dt)
            vcc     = potcm_d1cc*(1.0e0_wp-expterm)**2.0e0_wp
            vstr    = vstr + vcc
        end subroutine stretch

        !> @brief Evaluate opbend for the C2H6F_VBMM potential.
        subroutine opbend( vop )
            !  subroutine calculates symmetrized vop potential and derivatives
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: sum2, sum4, sumd2(8), sumd4(8), vop
            integer  :: i, j, k, l
            vop = 0.0e0_wp
            !  calculate force constants and their derivatives
            call opforce
            !  calculate out-of-plane angle and derivatives
            ! CRD 2012 cambiamos el bucle a 3 para no incluir que salga el C2
            i = 4
            j = i+1
            if( j .gt. 4 ) j=j-4
            k = j+1
            if( k .gt. 4 ) k=k-4
            l = k+1
            if( l .gt. 4 ) l=l-4
            call calcdelta1(i, j, k, l, sum2, sum4)
            sumd2(i) = sum2
            sumd4(i) = sum4
            vop      = vop+delta1_fdelta(i)*sumd2(i)+delta1_hdelta(i)*sumd4(i)
            ! CRD 2012 cambiamos el bucle a 3 para no incluir que salga el C1
            i = 8
            j = i+1
            if( j .gt. 8 ) j=j-4
            k = j+1
            if( k .gt. 8 ) k=k-4
            l = k+1
            if( l .gt. 8 ) l=l-4
            call calcdelta2(i, j, k, l, sum2, sum4)
            sumd2(i) = sum2
            sumd4(i) = sum4
            vop      = vop+delta1_fdelta(i)*sumd2(i)+delta1_hdelta(i)*sumd4(i)
        end subroutine opbend

        !> @brief Evaluate ipbend for the C2H6F_VBMM potential.
        subroutine ipbend( vip )
            !  subroutine calculates symmetrised in plane bend term
            !  and its derivatives
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: costh(8,8), dth(8,8), theta(8,8), vip
            integer  :: i, j
            !  initialise
            vip = 0.0e0_wp
            !  calculate force constants: fk0(i,j), f1(i)
            !  and derivatives wrt rch(k) and rbh(k): dfdc(i,j,k), dfdh(i,j,k)
            call ipforce
            !  calculate theta(i,j) and in plane bend potential
            ! bucle para el c1
            do i=1, 3
                do j=i+1, 3
                    costh(i,j) = coords1_tc1h(i,1)*coords1_tc1h(j,1)+coords1_tc1h(i,2)*coords1_tc1h(j,2) + &
                        & coords1_tc1h(i,3)*coords1_tc1h(j,3)
                    costh(i,j) = costh(i,j)/bonds2_rc1h(i)/bonds2_rc1h(j)
                    theta(i,j) = acos(costh(i,j))
                    dth(i,j)   = theta(i,j)-angles_theta0(i,j)
                    vip        = vip+0.5e0_wp*force1_fk0(i,j)*force1_f1(i)*force1_f1(j)*dth(i,j)**2
                enddo
                j = 4
                costh(i,j) = coords1_tc1h(i,1)*coords2_tcc(1)+coords1_tc1h(i,2)*coords2_tcc(2) + coords1_tc1h(i,3)* &
                    & coords2_tcc(3)
                costh(i,j) = costh(i,j)/bonds2_rc1h(i)/potcm_rcc
                theta(i,j) = acos(costh(i,j))
                dth(i,j)   = theta(i,j)-angles_theta0(i,j)
                vip        = vip+0.5e0_wp*force1_fk0(i,j)*force1_f1(i)*force1_f1(j)*dth(i,j)**2
            enddo
            ! bucle para el c2 para los theta 5,6,7,8
            do i=1, 3
                do j=i+1, 3
                    costh(i+4,j+4) = coords1_tc2h(i,1)*coords1_tc2h(j,1)+coords1_tc2h(i,2)*coords1_tc2h(j,2) + &
                        & coords1_tc2h(i,3)*coords1_tc2h(j,3)
                    costh(i+4,j+4) = costh(i+4,j+4)/bonds2_rc2h(i)/bonds2_rc2h(j)
                    theta(i+4,j+4) = acos(costh(i+4,j+4))
                    dth(i+4,j+4)   = theta(i+4,j+4)-angles_theta0(i+4,j+4)
                    vip            = vip+0.5e0_wp*force1_fk0(i+4,j+4)*force1_f1(i+4)*force1_f1(j+4)*dth(i+4,j+4)**2
                enddo
                j = 4
                ! modificacion para corregir los angulos del c2
                !    *                       +tc2h(i,3)*tcc(3)
                costh(i+4,j+4) = coords1_tc2h(i,1)*(-coords2_tcc(1))+coords1_tc2h(i,2)*(-coords2_tcc(2)) + &
                    & coords1_tc2h(i,3)*(-coords2_tcc(3))
                costh(i+4,j+4) = costh(i+4,j+4)/bonds2_rc2h(i)/potcm_rcc
                theta(i+4,j+4) = acos(costh(i+4,j+4))
                dth(i+4,j+4)   = theta(i+4,j+4)-angles_theta0(i+4,j+4)
                vip            = vip+0.5e0_wp*force1_fk0(i+4,j+4)*force1_f1(i+4)*force1_f1(j+4)*dth(i+4,j+4)**2
            enddo
        end subroutine ipbend

        !> @brief Evaluate calcdelta1 for the C2H6F_VBMM potential.
        subroutine calcdelta1( i, j, k, l, sum2, sum4 )
            !  subroutine calculates out of plane angle delta, loops
            !  through delta(i,j), delta(i,k), delta(i,l)
            !   also calculates the derivatives wrt delta
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: a(3), argd(8), axb(3), b(3), c(8,3), delta(8), sum2, sum4
            integer  :: i, ii, in(3), ind, j, k, l
            real(wp) :: norma
            !  initialise
            sum2 = 0.0e0_wp; sum4 = 0.0e0_wp
            !  set j,k,l indices
            in(1) = j
            in(2) = k
            in(3) = l
            ! CRD 2005 incluimos bucles if para asegurar que siempre
            ! que una de los valores j, k o l sea 4 las coordenadas
            ! corresponden al atomo nuevo.
            !  vector a is rk-rj, vector b is rl-rj
            if( j .eq. 4 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k,ind))-qpdot_q(ndx2_nc2(ind))
                    b(ind) = qpdot_q(ndx_nh(l,ind))-qpdot_q(ndx2_nc2(ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            if( k .eq. 4 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx2_nc2(ind))-qpdot_q(ndx_nh(j,ind))
                    b(ind) = qpdot_q(ndx_nh(l,ind))-qpdot_q(ndx_nh(j,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            if( l .eq. 4 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k,ind))-qpdot_q(ndx_nh(j,ind))
                    b(ind) = qpdot_q(ndx2_nc2(ind))-qpdot_q(ndx_nh(j,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                ! modificacion para que hiciese vxu
                norma = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma = sqrt(norma)
            else
            endif
            ! CRD 2012 eliminamos porque seria la salida del C2
            if( k .lt. 4.and.j .lt. 4.and.l .lt. 4 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k,ind))-qpdot_q(ndx_nh(j,ind))
                    b(ind) = qpdot_q(ndx_nh(l,ind))-qpdot_q(ndx_nh(j,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            !  c is position vector of h(ii): calculate c(j),c(k),c(l)
            do ii=1, 3
                if( in(ii) .eq. 4 )then
                    do ind=1, 3
                        c(in(ii),ind) = -coords2_tcc(ind)/potcm_rcc
                    enddo
                else
                    do ind=1, 3
                        c(in(ii),ind) = -coords1_tc1h(in(ii),ind)/bonds2_rc1h(in(ii))
                    enddo
                endif
            enddo
            !  argd is the dot product axb dot c
            do ii=1, 3
                argd(in(ii)) = axb(1)*c(in(ii),1)+axb(2)*c(in(ii),2) +axb(3)*c(in(ii),3)
                argd(in(ii)) = argd(in(ii))/norma
                ! Start of corrections by EMN
                ! The two lines below are added to avoid problems when acos is
                ! calculated
                if( argd(in(ii)) > 1.e0_wp ) argd(in(ii))  = 1
                if( argd(in(ii)) < -1.e0_wp ) argd(in(ii)) = -1
                ! End of corrections by EMN
                delta(in(ii)) = acos(argd(in(ii)))-angles_theta0(i,in(ii))
                sum2          = sum2+delta(in(ii))**2
                sum4          = sum4+delta(in(ii))**4
            enddo
        end subroutine calcdelta1

        !> @brief Evaluate calcdelta2 for the C2H6F_VBMM potential.
        subroutine calcdelta2( i, j, k, l, sum2, sum4 )
            !  subroutine calculates out of plane angle delta, loops
            !  through delta(i,j), delta(i,k), delta(i,l)
            !   also calculates the derivatives wrt delta
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: a(3), argd(8), axb(3), b(3), c(8,3), delta(8), sum2, sum4
            integer  :: i, ii, in(3), ind, j, k, l
            real(wp) :: norma
            !  initialise
            sum2 = 0.0e0_wp; sum4 = 0.0e0_wp
            !  set j,k,l indices
            in(1) = j
            in(2) = k
            in(3) = l
            ! CRD 2005 incluimos bucles if para asegurar que siempre
            ! que una de los valores j, k o l sea 4 las coordenadas
            ! corresponden al atomo nuevo.
            !  vector a is rk-rj, vector b is rl-rj
            if( j .eq. 8 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k-1,ind))-qpdot_q(ndx2_nc1(ind))
                    b(ind) = qpdot_q(ndx_nh(l-1,ind))-qpdot_q(ndx2_nc1(ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            if( k .eq. 8 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx2_nc1(ind))-qpdot_q(ndx_nh(j-1,ind))
                    b(ind) = qpdot_q(ndx_nh(l-1,ind))-qpdot_q(ndx_nh(j-1,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            if( l .eq. 8 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k-1,ind))-qpdot_q(ndx_nh(j-1,ind))
                    b(ind) = qpdot_q(ndx2_nc1(ind))-qpdot_q(ndx_nh(j-1,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            ! CRD 2012 eliminamos porque seria la salida del C1
            if( k .lt. 8.and.j .lt. 8.and.l .lt. 8 )then
                do ind=1, 3
                    a(ind) = qpdot_q(ndx_nh(k-1,ind))-qpdot_q(ndx_nh(j-1,ind))
                    b(ind) = qpdot_q(ndx_nh(l-1,ind))-qpdot_q(ndx_nh(j-1,ind))
                enddo
                axb(1) = a(2)*b(3)-a(3)*b(2)
                axb(2) = a(3)*b(1)-a(1)*b(3)
                axb(3) = a(1)*b(2)-a(2)*b(1)
                norma  = axb(1)*axb(1)+axb(2)*axb(2)+axb(3)*axb(3)
                norma  = sqrt(norma)
            else
            endif
            !  c is position vector of h(ii): calculate c(j),c(k),c(l)
            do ii=1, 3
                if( in(ii) .eq. 4 )then
                    do ind=1, 3
                        c(in(ii),ind) = -coords2_tcc(ind)/potcm_rcc
                    enddo
                else
                    do ind=1, 3
                        c(in(ii),ind) = -coords1_tc2h(in(ii)-4,ind)/bonds2_rc2h(in(ii)-4)
                    enddo
                endif
            enddo
            !  argd is the dot product axb dot c
            do ii=1, 3
                argd(in(ii)) = axb(1)*c(in(ii),1)+axb(2)*c(in(ii),2) +axb(3)*c(in(ii),3)
                argd(in(ii)) = argd(in(ii))/norma
                ! Start of corrections by EMN
                ! The two lines below are added to avoid problems when acos is
                ! calculated
                if( argd(in(ii)) > 1.e0_wp ) argd(in(ii))  = 1
                if( argd(in(ii)) < -1.e0_wp ) argd(in(ii)) = -1
                ! End of corrections by EMN
                delta(in(ii)) = acos(argd(in(ii)))-angles_theta0(i,in(ii))
                sum2          = sum2+delta(in(ii))**2
                sum4          = sum4+delta(in(ii))**4
            enddo
        end subroutine calcdelta2

        !> @brief Evaluate opforce for the C2H6F_VBMM potential.
        subroutine opforce
            !  calculates the out-of-plane bending force constants
            !  and their derivatives
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: switch(8)
            integer  :: i
            !  calculate switching functions:
            switch(1) = (1.0e0_wp-op1_s3(1))*op1_s3(2)*op1_s3(3)*op1_s3(4)
            switch(2) = (1.0e0_wp-op1_s3(2))*op1_s3(3)*op1_s3(4)*op1_s3(1)
            switch(3) = (1.0e0_wp-op1_s3(3))*op1_s3(4)*op1_s3(1)*op1_s3(2)
            switch(4) = (1.0e0_wp-op1_s3(4))*op1_s3(1)*op1_s3(2)*op1_s3(3)
            switch(5) = (1.0e0_wp-op1_s3(5))*op1_s3(6)*op1_s3(7)*op1_s3(8)
            switch(6) = (1.0e0_wp-op1_s3(6))*op1_s3(7)*op1_s3(8)*op1_s3(5)
            switch(7) = (1.0e0_wp-op1_s3(7))*op1_s3(8)*op1_s3(5)*op1_s3(6)
            switch(8) = (1.0e0_wp-op1_s3(8))*op1_s3(5)*op1_s3(6)*op1_s3(7)
            !  calculate the force constants
            do i=1, 8
                delta1_fdelta(i) = switch(i)*potcm_fch3
                delta1_hdelta(i) = switch(i)*potcm_hch3
            enddo
        end subroutine opforce

        !> @brief Evaluate ipforce for the C2H6F_VBMM potential.
        subroutine ipforce
            !  calculates the symmetrised in plane bend force constants and
            !  all partial derivatives involving them
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: a1, a2, arga1, arga2, f0, f2
            integer  :: i
            !  set force constant at asymptotes
            f0              = potcm_fkinf+potcm_ak
            f2              = potcm_fkinf
            force1_fk0(1,2) = f0+f0*(ip1_s1(1)*ip1_s1(2)-1.0e0_wp)+(f0-f2)*(ip1_s2(3)*ip1_s2(4)-1.0e0_wp)
            force1_fk0(1,3) = f0+f0*(ip1_s1(1)*ip1_s1(3)-1.0e0_wp)+(f0-f2)*(ip1_s2(2)*ip1_s2(4)-1.0e0_wp)
            force1_fk0(1,4) = f0+f0*(ip1_s1(1)*ip1_s1(4)-1.0e0_wp)+(f0-f2)*(ip1_s2(2)*ip1_s2(3)-1.0e0_wp)
            force1_fk0(2,3) = f0+f0*(ip1_s1(2)*ip1_s1(3)-1.0e0_wp)+(f0-f2)*(ip1_s2(1)*ip1_s2(4)-1.0e0_wp)
            force1_fk0(2,4) = f0+f0*(ip1_s1(2)*ip1_s1(4)-1.0e0_wp)+(f0-f2)*(ip1_s2(1)*ip1_s2(3)-1.0e0_wp)
            force1_fk0(3,4) = f0+f0*(ip1_s1(3)*ip1_s1(4)-1.0e0_wp)+(f0-f2)*(ip1_s2(1)*ip1_s2(2)-1.0e0_wp)
            force1_fk0(5,6) = f0+f0*(ip1_s1(5)*ip1_s1(6)-1.0e0_wp)+(f0-f2)*(ip1_s2(7)*ip1_s2(8)-1.0e0_wp)
            force1_fk0(5,7) = f0+f0*(ip1_s1(5)*ip1_s1(7)-1.0e0_wp)+(f0-f2)*(ip1_s2(6)*ip1_s2(8)-1.0e0_wp)
            force1_fk0(5,8) = f0+f0*(ip1_s1(5)*ip1_s1(8)-1.0e0_wp)+(f0-f2)*(ip1_s2(6)*ip1_s2(7)-1.0e0_wp)
            force1_fk0(6,7) = f0+f0*(ip1_s1(6)*ip1_s1(7)-1.0e0_wp)+(f0-f2)*(ip1_s2(5)*ip1_s2(8)-1.0e0_wp)
            force1_fk0(6,8) = f0+f0*(ip1_s1(6)*ip1_s1(8)-1.0e0_wp)+(f0-f2)*(ip1_s2(5)*ip1_s2(7)-1.0e0_wp)
            force1_fk0(7,8) = f0+f0*(ip1_s1(7)*ip1_s1(8)-1.0e0_wp)+(f0-f2)*(ip1_s2(5)*ip1_s2(6)-1.0e0_wp)
            ! f1 para los h del c1
            do i=1, 3
                !  calc derivatives of fk0 wrt each of the rch(i) bonds
                !  calculate the terms f1(i)
                arga1        = potcm_aa1*bonds2_rbh(i)*bonds2_rbh(i)
                arga2        = potcm_aa4*(bonds2_rbh(i)-potcm_r0hh)*(bonds2_rbh(i)-potcm_r0hh)
                a1           = 1.0e0_wp-exp(-arga1)
                a2           = potcm_aa2+potcm_aa3*exp(-arga2)
                force1_f1(i) = a1*exp(-a2*(bonds2_rc1h(i)-bonds_r0c1h)**2)
            enddo
            ! f1 para el c2
            ! CRD 2012 eliminamos el calculo de a1c y a2c pq es constante
            ! lo incluimos en el CONST
            force1_f1(4) = potcm_a1c*exp(-potcm_a2c*(potcm_rcc-potcm_r0cc)**2)
            force1_f1(8) = force1_f1(4)
            ! f1 para los h del c2
            do i=5, 7
                !  calc derivatives of fk0 wrt each of the rch(i) bonds
                !  calculate the terms f1(i)
                arga1        = potcm_aa1*bonds2_rbh(i-1)*bonds2_rbh(i-1)
                arga2        = potcm_aa4*(bonds2_rbh(i-1)-potcm_r0hh)*(bonds2_rbh(i-1)-potcm_r0hh)
                a1           = 1.0e0_wp-exp(-arga1)
                a2           = potcm_aa2+potcm_aa3*exp(-arga2)
                force1_f1(i) = a1*exp(-a2*(bonds2_rc2h(i-4)-bonds_r0c2h)**2)
            enddo
            ! f1 para el c2
            ! CRD 2012 eliminamos el calculo de a1c y a2c pq es constante
            ! lo incluimos en el CONST
        end subroutine ipforce

        !> @brief Evaluate switchf for the C2H6F_VBMM potential.
        subroutine switchf
            !  calculates switching functions: s3,sphi,stheta
            !  and their derivatives ds3,dsphi,dstheta
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: argmax, args1, args2, args3, argsc1, argsc2, argsc3, argsphi, argsphic, argstheta, argsthetac
            integer  :: i
            !  nb remember that integration units are:
            !  energy in   1.0d+05 j/mol
            !  time in     1.0d-14 s
            ! original     a1s=1.5313681d-7
            !      a1s=1.5313681d-8
            !      b1s=-4.6696246d0
            ! original      a2s=1.0147402d-7
            !      a2s=1.0147402d-8
            !      b2s=-12.363798d0
            !  use double precision criterion:
            !  tanh(19.0d0)=1.0d0
            argmax = 19.0e0_wp
            !  calculate s1 and ds1
            do i=1, 3
                args1 = potcm_a1s*(bonds2_rc1h(i)-bonds_r0c1h)*(bonds2_rc1h(i)-potcm_b1s)**8
                if( args1 .lt. argmax )then
                    ip1_s1(i) = 1.0e0_wp-tanh(args1)
                else
                    ip1_s1(i) = 0.0e0_wp
                endif
            enddo
            do i=1, 3
                args1 = potcm_a1s*(bonds2_rc2h(i)-bonds_r0c2h)*(bonds2_rc2h(i)-potcm_b1s)**8
                if( args1 .lt. argmax )then
                    ip1_s1(i+4) = 1.0e0_wp-tanh(args1)
                else
                    ip1_s1(i+4) = 0.0e0_wp
                endif
            enddo
            ! CRD 2012 todos los S de los carbonos son 1
            argsc1 = potcm_a1scc*(potcm_rcc-potcm_r0cc)*(potcm_rcc-potcm_b1scc)**8
            if( argsc1 .lt. argmax )then
                ip1_s1(4) = 1.0e0_wp-tanh(argsc1)
                ip1_s1(8) = ip1_s1(4)
            else
                ip1_s1(4) = 0.0e0_wp
                ip1_s1(8) = ip1_s1(4)
            endif
            !  calculate s2 and ds2
            do i=1, 3
                args2 = potcm_a2s*(bonds2_rc1h(i)-bonds_r0c1h)*(bonds2_rc1h(i)-potcm_b2s)**6
                if( args2 .lt. argmax )then
                    ip1_s2(i) = 1.0e0_wp-tanh(args2)
                else
                    ip1_s2(i) = 0.0e0_wp
                endif
            enddo
            do i=1, 3
                args2 = potcm_a2s*(bonds2_rc2h(i)-bonds_r0c2h)*(bonds2_rc2h(i)-potcm_b2s)**6
                if( args2 .lt. argmax )then
                    ip1_s2(i+4) = 1.0e0_wp-tanh(args2)
                else
                    ip1_s2(i+4) = 0.0e0_wp
                endif
            enddo
            ! CRD 2005 s2(4)for the new atom
            ! CRD 2012 todos los S de los carbonos son 1
            argsc2 = potcm_a2scc*(potcm_rcc-potcm_r0cc)*(potcm_rcc-potcm_b2scc)**6
            if( argsc2 .lt. argmax )then
                ip1_s2(4) = 1.0e0_wp-tanh(argsc2)
                ip1_s2(8) = ip1_s2(4)
            else
                ip1_s2(4) = 0.0e0_wp
                ip1_s2(8) = ip1_s2(4)
            endif
            !  calculate s3 and ds3
            do i=1, 3
                args3 = potcm_a3s*(bonds2_rc1h(i)-bonds_r0c1h)*(bonds2_rc1h(i)-potcm_b3s)**2
                if( args3 .lt. argmax )then
                    op1_s3(i) = 1.0e0_wp-tanh(args3)
                else
                    op1_s3(i) = 0.0e0_wp
                endif
            enddo
            do i=1, 3
                args3 = potcm_a3s*(bonds2_rc2h(i)-bonds_r0c2h)*(bonds2_rc2h(i)-potcm_b3s)**2
                if( args3 .lt. argmax )then
                    op1_s3(i+4) = 1.0e0_wp-tanh(args3)
                else
                    op1_s3(i+4) = 0.0e0_wp
                endif
            enddo
            ! CRD 2005 s3(4) for the new atom
            ! CRD 2012 todos los S de los carbonos son 1
            argsc3 = potcm_a3scc*(potcm_rcc-potcm_r0cc)*(potcm_rcc-potcm_b3scc)**2
            if( argsc3 .lt. argmax )then
                op1_s3(4) = 1.0e0_wp-tanh(argsc3)
                op1_s3(8) = op1_s3(4)
            else
                op1_s3(4) = 0.0e0_wp
                op1_s3(8) = op1_s3(4)
            endif
            ! JEG 2019
            op1_s3(4) = 1.0e0_wp
            op1_s3(8) = 1.0e0_wp
            ! JEG 2019 No hay cambios en las k(T) !!
            !  calculate sphi and dsphi
            !  condition here is on the bondlength rch(i)
            !  st argsphi is lt approx 19.0d0
            do i=1, 3
                if( bonds2_rc1h(i) .lt. 3.8e0_wp )then
                    argsphi         = potcm_aphi*(bonds2_rc1h(i)-bonds_r0c1h)*exp(potcm_bphi*(bonds2_rc1h(i)- &
                        & potcm_cphi)**3)
                    switch1_sphi(i) = 1.0e0_wp-tanh(argsphi)
                else
                    switch1_sphi(i) = 0.0e0_wp
                endif
            enddo
            do i=1, 3
                if( bonds2_rc2h(i) .lt. 3.8e0_wp )then
                    argsphi           = potcm_aphi*(bonds2_rc2h(i)-bonds_r0c2h)*exp(potcm_bphi*(bonds2_rc2h(i)- &
                        & potcm_cphi)**3)
                    switch1_sphi(i+4) = 1.0e0_wp-tanh(argsphi)
                else
                    switch1_sphi(i+4) = 0.0e0_wp
                endif
            enddo
            ! CRD 2012 todos los S de los carbonos son 1
            if( potcm_rcc .lt. 3.8e0_wp )then
                argsphic        = potcm_aphi*(potcm_rcc-potcm_r0cc)*exp(potcm_bphi*(potcm_rcc-potcm_cphi)**3)
                switch1_sphi(4) = 1.0e0_wp-tanh(argsphic)
                switch1_sphi(8) = switch1_sphi(4)
            else
                switch1_sphi(4) = 0.0e0_wp
                switch1_sphi(8) = switch1_sphi(4)
            endif
            !  calculate stheta and dstheta
            do i=1, 3
                if( bonds2_rc1h(i) .lt. 3.8e0_wp )then
                    argstheta = potcm_atheta*(bonds2_rc1h(i)-bonds_r0c1h)*exp(potcm_btheta*(bonds2_rc1h(i)- &
                        & potcm_ctheta)**3)
                    switch1_stheta(i) = 1.0e0_wp-tanh(argstheta)
                else
                    switch1_stheta(i) = 0.0e0_wp
                endif
            enddo
            do i=1, 3
                if( bonds2_rc2h(i) .lt. 3.8e0_wp )then
                    argstheta   = potcm_atheta*(bonds2_rc2h(i)-bonds_r0c2h)*exp(potcm_btheta*(bonds2_rc2h(i)- &
                        & potcm_ctheta)**3)
                    switch1_stheta(i+4) = 1.0e0_wp-tanh(argstheta)
                else
                    switch1_stheta(i+4) = 0.0e0_wp
                endif
            enddo
            ! CRD 2012 todos los S de los carbonos son 1
            if( potcm_rcc .lt. 3.8e0_wp )then
                argsthetac        = potcm_atheta*(potcm_rcc-potcm_r0cc)*exp(potcm_btheta*(potcm_rcc-potcm_ctheta)**3)
                switch1_stheta(4) = 1.0e0_wp-tanh(argsthetac)
                switch1_stheta(8) = switch1_stheta(4)
            else
                switch1_stheta(4) = 0.0e0_wp
                switch1_stheta(8) = switch1_stheta(4)
            endif
        end subroutine switchf

        !> @brief Evaluate prepare_local_context for the C2H6F_VBMM potential.
        subroutine prepare_local_context
            !   N3TMMN = 3 * NATOMS
            !   NATOMS = the number of atoms represented by this potential function
            !   The variable N3TMMN is the minimum value of N3TM allowed to be
            !   passed by the calling routine for the number of cartesian
            !   coordinates needed to represent the full system represented by this
            !   potential energy surface routine.
            !   N3TM must be greater than or equal to N3TMMN.
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: d1bc, d3bc, fact1, fact2, vdwc2
            integer  :: i, icount, ind
            !  CHECK THE NUMBER OF CARTESIAN COORDINATES SET BY THE CALLING PROGRAM
            if( atom_count .gt. 25 )then
                if( present(status) ) call status%set(status_invalid_input, &
                    'legacy kernel rejected the evaluation request')
                return
            endif
            do i=1, 5
                infocm_ref(i) = ' '
            enddo
            !      REF(1)='J. Espinosa-Garcia and J. C. Corchado'
            !  calculate indexes for coordinates
            do ind=1, 3
                icount        = ind-3
                ndx2_nc1(ind) = 3*potcm_nnc1+icount
                ndx2_nc2(ind) = 3*potcm_nnc2+icount
                ndx_nhb(ind)  = 3*potcm_nnb+icount
                do i=1, 6
                    ndx_nh(i,ind) = 3*ndx2_nnh(i)+icount
                enddo
            enddo
            !  convert to appropriate units:
            !  From:
            !  kcal/mol
            !  mdyn A-1        -> 1.0d+05 j/mol...
            !  mdyn A rad-1
            !  To
            !  energy   in 1.0d+05 j/mol
            !  distance in 1.0d-10 m
            !  angles   in radians
            !  mass     in amu
            fact1       = 0.041840e0_wp
            fact2       = 6.022045e0_wp
            stret1_d1ch = stret1_d1ch*fact1
            stret1_d3ch = stret1_d3ch*fact1
            potcm_d1c1h = potcm_d1c1h*fact1
            potcm_d3c1h = potcm_d3c1h*fact1
            potcm_d1c2h = potcm_d1c2h*fact1
            potcm_d3c2h = potcm_d3c2h*fact1
            potcm_d1cc  = potcm_d1cc*fact1
            d1bc        = d1bc*fact1
            d3bc        = d3bc*fact1
            potcm_d1cb  = potcm_d1cb*fact1
            potcm_d3cb  = potcm_d3cb*fact1
            potcm_d1hh  = potcm_d1hh*fact1
            potcm_d3hh  = potcm_d3hh*fact1
            potcm_fch3  = potcm_fch3*fact2
            potcm_hch3  = potcm_hch3*fact2
            potcm_fkinf = potcm_fkinf*fact2
            potcm_ak    = potcm_ak*fact2
            potcm_a1s   = potcm_a1s*1.e-8_wp
            potcm_a2s   = potcm_a2s*1.e-8_wp
            potcm_a1scc = potcm_a1scc*1.e-8_wp
            potcm_a2scc = potcm_a2scc*1.e-8_wp
            vdwc2       = vdwc2*1.e+4_wp
        end subroutine prepare_local_context

        !> @brief Evaluate chfbend for the C2H6F_VBMM potential.
        subroutine chfbend( vchf )
            ! JCC: 15/2/2018
            ! Incorporacion del potencial de bending del CHF
            use chempeslib_kinds, only: wp
            implicit none
            real(wp) :: arga, coschb, dthchb, rcb, thetachb, vchf, xb, xc, xh, yb, yc, yh, zb, zc, zh
            integer  :: i, ihchf, jchf
            !  initialise
            vchf = 0.0e0_wp
            !  calculate force constants: fk0(i,j), f1(i)
            jchf = 1
            rcb  = bonds3_rc1b
            if( bonds3_rc2b .lt. bonds3_rc1b )then
                jchf = 2
                rcb  = bonds3_rc2b
            endif
            arga = potcm_chfsw*(rcb-potcm_rchfsp)
            if( arga .gt. 19.e0_wp ) return
            if( jchf == 1 )then
                ihchf = 1
                do i=2, 3
                    if( bonds2_rbh(i) < bonds2_rbh(ihchf) ) ihchf=i
                enddo
            else
                ihchf = 4
                do i=5, 6
                    if( bonds2_rbh(i) < bonds2_rbh(ihchf) ) ihchf=i
                enddo
            endif
            i = ihchf
            if( jchf .eq. 1 )then
                coschb      = coords1_tc1h(i,1)*coords1_tbh(i,1)+coords1_tc1h(i,2)*coords1_tbh(i,2) +coords1_tc1h(i, &
                    & 3)*coords1_tbh(i,3)
                coschb   = coschb/bonds2_rc1h(i)/bonds2_rbh(i)
                thetachb = acos(coschb)
                dthchb   = PI-thetachb
                xb       = qpdot_q(ndx_nhb(1))
                yb       = qpdot_q(ndx_nhb(2))
                zb       = qpdot_q(ndx_nhb(3))
                xh       = qpdot_q(ndx_nh(i,1))
                yh       = qpdot_q(ndx_nh(i,2))
                zh       = qpdot_q(ndx_nh(i,3))
                xc       = qpdot_q(ndx2_nc1(1))
                yc       = qpdot_q(ndx2_nc1(2))
                zc       = qpdot_q(ndx2_nc1(3))
            else
                coschb      = coords1_tc2h(i-3,1)*coords1_tbh(i,1)+coords1_tc2h(i-3,2)*coords1_tbh(i,2) + &
                    & coords1_tc2h(i-3,3)*coords1_tbh(i,3)
                coschb   = coschb/bonds2_rc2h(i-3)/bonds2_rbh(i)
                thetachb = acos(coschb)
                dthchb   = PI-thetachb
                xb       = qpdot_q(ndx_nhb(1))
                yb       = qpdot_q(ndx_nhb(2))
                zb       = qpdot_q(ndx_nhb(3))
                xh       = qpdot_q(ndx_nh(i,1))
                yh       = qpdot_q(ndx_nh(i,2))
                zh       = qpdot_q(ndx_nh(i,3))
                xc       = qpdot_q(ndx2_nc2(1))
                yc       = qpdot_q(ndx2_nc2(2))
                zc       = qpdot_q(ndx2_nc2(3))
            endif
            vchf = potcm_fk0chf*(0.75e0_wp*PI - acos(((xb - xh)*(xc - xh) + (yb - yh)*(yc - yh) + (zb - zh)*(zc - &
                & zh))/ (sqrt((xb - xh)** 2 + (yb - yh)**2 + (zb - zh)**2)* sqrt((xc - xh)**2 + (yc - yh)**2 + (zc - &
                & zh)** 2))))**4* (1 - tanh(potcm_chfsw*(- potcm_rchfsp + sqrt((-xb + xc)**2 + (-yb + yc)**2 + (-zb + &
                & zc)** 2)))**2)
            !    *                 vchf*0.03812D0*627.51
        end subroutine chfbend

        !> @brief Evaluate POTINFO for the C2H6F_VBMM potential.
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

        !> @brief Evaluate CARTTOR for the C2H6F_VBMM potential.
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

        !> @brief Evaluate EUNITZERO for the C2H6F_VBMM potential.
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

        !> @brief Evaluate RTOCART for the C2H6F_VBMM potential.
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

        !> @brief Evaluate DEDCOU for the C2H6F_VBMM potential.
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
end module chempeslib_c2h6f_vbmm_pes

!> @brief Expose C2H6F_VBMM through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_c2h6f_vbmm_pes, only: evaluate
    use chempeslib_kinds,          only: wp
    implicit none
    integer, parameter    :: natoms  = 9
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
