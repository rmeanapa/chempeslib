! System:                        H2O
! Functional form:               Morse-coordinate spectroscopic polynomial
! Common name:                   Polyansky-Jensen-Tennyson water potential
! Reference:                     O. L. Polyansky, P. Jensen, and J. Tennyson,
!                                J. Chem. Phys. 105, 6490-6497 (1996), doi:10.1063/1.472501
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published fit constants are embedded
! Notes:                         Cartesian adapter to the released internal-coordinate fit

!> @brief Implement the 1996 Polyansky-Jensen-Tennyson H2O potential.
module chempeslib_h2o_pjt_1996_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the H2O energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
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
                & 'H2O_PJT_1996 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one O-H-H Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: bond_angle, cartesian_distance
        use chempeslib_status,   only: chempeslib_status_t
        use chempeslib_units,    only: angstrom_to_bohr, electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: angle, first_bond_bohr, second_bond_bohr
        if( status%failed() ) return
        first_bond_bohr  = cartesian_distance(coordinates(1,:), coordinates(2,:))*angstrom_to_bohr
        second_bond_bohr = cartesian_distance(coordinates(1,:), coordinates(3,:))*angstrom_to_bohr
        angle            = bond_angle(coordinates(2,:), coordinates(1,:), coordinates(3,:))
        values(1) = evaluate_inverse_centimeter(first_bond_bohr, second_bond_bohr, angle)/ &
            & electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the published fit in inverse centimeters from two O-H bonds and their angle.
    pure function evaluate_inverse_centimeter( first_bond_bohr, second_bond_bohr, angle ) result(energy)
        real(wp), intent(in) :: first_bond_bohr, second_bond_bohr, angle
        real(wp)             :: energy
        real(wp), parameter  :: published_angstrom_per_bohr = 0.5291772_wp
        real(wp), parameter  :: published_pi                = 3.141592654_wp
        real(wp), parameter  :: equilibrium_angle_degree    = 75.50035308_wp
        real(wp), parameter  :: equilibrium_bond_angstrom   = 0.95792059_wp
        real(wp), parameter  :: morse_exponent              = 2.226_wp
        real(wp), parameter  :: degree_to_radian            = published_pi/180.0_wp
        real(wp), parameter  :: equilibrium_rho             = equilibrium_angle_degree*degree_to_radian
        real(wp), parameter  :: fa2                         = 18902.44193433_wp, fa3 = 1893.99788146_wp
        real(wp), parameter  :: fa4                         = 4096.73443772_wp, fa5 = -1959.60113289_wp
        real(wp), parameter  :: fa6                         = 4484.15893388_wp, fa7 = 4044.55388819_wp
        real(wp), parameter  :: fa8                         = -4771.45043545_wp
        real(wp), parameter  :: f1a1                        = -6152.40141181_wp, f2a1 = -2902.13912267_wp
        real(wp), parameter  :: f3a1                        = -5732.68460689_wp, f4a1 = 953.88760833_wp
        real(wp), parameter  :: f11                         = 42909.88869093_wp, f1a11 = -2767.19197173_wp
        real(wp), parameter  :: f2a11                       = -3394.24705517_wp
        real(wp), parameter  :: f13                         = -1031.93055205_wp, f1a13 = 6023.83435258_wp
        real(wp), parameter  :: f1a111                      = 124.23529382_wp, f2a111 = -1282.50661226_wp
        real(wp), parameter  :: f113                        = -1146.49109522_wp, f1a113 = 9884.41685141_wp
        real(wp), parameter  :: f2a113                      = 3040.34021836_wp, f1111 = 2040.96745268_wp
        real(wp), parameter  :: f1113                       = -422.03394198_wp, fa1113 = -7238.09979404_wp
        real(wp), parameter  :: f11111                      = -4969.24544932_wp, f111111 = 8108.49652354_wp
        real(wp), parameter  :: f71                         = 90.0_wp
        real(wp), parameter  :: repulsion_symmetric         = 50.0_wp, repulsion_antisymmetric = 10.0_wp
        real(wp), parameter  :: beta_symmetric              = 22.0_wp, beta_antisymmetric = 13.5_wp
        real(wp), parameter  :: gamma_symmetric             = 0.05_wp, gamma_antisymmetric = 0.10_wp
        real(wp), parameter  :: repulsion_fraction          = 0.85_wp, reference_hh_bohr = 1.40_wp
        real(wp), parameter  :: mass_positive               = sqrt(2.0_wp)/3.0_wp+0.5_wp
        real(wp), parameter  :: mass_negative               = mass_positive-1.0_wp
        real(wp)             :: alpha, angular_coordinate, antisymmetric_length, dr_hh, first_morse, hh_distance_bohr
        real(wp)             :: large_length, second_morse, symmetric_length, term, v0
        real(wp)             :: fe1, fe3, fe11, fe33, fe13, fe111, fe333, fe113, fe133
        real(wp)             :: fe1111, fe3333, fe1113, fe1333, fe11111, fe33333, fe111111, fe333333
        first_morse  = 1.0_wp-exp(-morse_exponent*(published_angstrom_per_bohr*first_bond_bohr- &
            & equilibrium_bond_angstrom))
        second_morse = 1.0_wp-exp(-morse_exponent*(published_angstrom_per_bohr*second_bond_bohr- &
            & equilibrium_bond_angstrom))
        angular_coordinate = cos(angle)+cos(equilibrium_rho)
        v0 = (fa2+fa3*angular_coordinate+fa4*angular_coordinate**2+fa6*angular_coordinate**4+ fa7*angular_coordinate** &
            & 5)*angular_coordinate**2
        v0 = v0+(fa8*angular_coordinate**6+fa5*angular_coordinate**3)*angular_coordinate**2
        fe1      = f1a1*angular_coordinate+f2a1*angular_coordinate**2+f3a1*angular_coordinate**3+ f4a1* &
            & angular_coordinate**4
        fe3      = fe1
        fe11     = f11+f1a11*angular_coordinate+f2a11*angular_coordinate**2
        fe33     = fe11
        fe13     = f13+f1a13*angular_coordinate
        fe111    = f1a111*angular_coordinate+f2a111*angular_coordinate**2
        fe333    = fe111
        fe113    = f113+f1a113*angular_coordinate+f2a113*angular_coordinate**2
        fe133    = fe113
        fe1111   = f1111
        fe3333   = fe1111
        fe1113   = f1113+fa1113*angular_coordinate
        fe1333   = fe1113
        fe11111  = f11111
        fe33333  = f11111
        fe111111 = f111111
        fe333333 = f111111
        energy = v0+fe1*first_morse+fe3*second_morse+fe11*first_morse**2+fe33*second_morse**2+ fe13*first_morse* &
            & second_morse+fe111*first_morse**3+fe333*second_morse**3+ fe113*first_morse**2*second_morse+fe133* &
            & first_morse*second_morse**2+ fe1111*first_morse**4+fe3333*second_morse**4+fe1113*first_morse**3* &
            & second_morse+ fe1333*first_morse*second_morse**3+fe11111*first_morse**5+fe33333*second_morse**5+ &
            & fe111111*first_morse**6+fe333333*second_morse**6+f71*(first_morse**7+second_morse**7)
        term = 2.0_wp*mass_negative*mass_positive*first_bond_bohr*second_bond_bohr*cos(angle)
        symmetric_length = published_angstrom_per_bohr*(sqrt((mass_positive*first_bond_bohr)**2+ (mass_negative* &
            & second_bond_bohr)**2-term)+sqrt((mass_negative*first_bond_bohr)**2+ (mass_positive*second_bond_bohr)**2- &
            & term))/sqrt(2.0_wp)
        antisymmetric_length = published_angstrom_per_bohr*(sqrt((mass_positive*first_bond_bohr)**2+ (mass_negative* &
            & second_bond_bohr)**2-term)-sqrt((mass_negative*first_bond_bohr)**2+ (mass_positive*second_bond_bohr)**2- &
            & term))/sqrt(2.0_wp)
        hh_distance_bohr = sqrt(first_bond_bohr**2+second_bond_bohr**2- 2.0_wp*first_bond_bohr*second_bond_bohr* &
            & cos(angle))
        large_length = symmetric_length**2
        alpha        = (1.0_wp-tanh(gamma_symmetric*large_length))* (1.0_wp-tanh(gamma_antisymmetric* &
            & antisymmetric_length**2))
        dr_hh = published_angstrom_per_bohr*(hh_distance_bohr-repulsion_fraction*reference_hh_bohr)
        energy = energy+repulsion_symmetric*exp(-beta_symmetric*alpha*dr_hh)+ repulsion_antisymmetric*exp(- &
            & beta_antisymmetric*alpha*dr_hh)
    end function evaluate_inverse_centimeter
end module chempeslib_h2o_pjt_1996_pes

!> @brief Provide the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h2o_pjt_1996_pes, only: evaluate
    use chempeslib_kinds,            only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
