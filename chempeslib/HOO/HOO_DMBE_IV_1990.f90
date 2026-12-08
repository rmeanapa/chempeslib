! System:                        HO2
! Functional form:               double many-body expansion
! Common name:                   DMBE IV
! Reference:                     M. R. Pastrana, L. A. M. Quintales, J. Brandao,
!                                and A. J. C. Varandas, J. Phys. Chem. 94, 8073-8080 (1990)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded

!> @brief Evaluate the H + O2 DMBE-IV potential energy surface.
module chempeslib_hoo_dmbe_iv_1990_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: coefficients(52) = [ &
        & 4.9040645_wp, -8.6748216_wp, 5.0555792_wp, 4.2941301_wp, -4.1874792_wp, 0.13461379_wp, &
        & -0.99064922_wp, 1.3358488_wp, 1.3495231_wp, -0.18529696_wp, -23.534213_wp, 24.289930_wp, &
        & -5.0209026_wp, -10.365484_wp, 4.6692224_wp, -1.4747138_wp, 2.3119718_wp, -1.8247842_wp, &
        & -0.28472166_wp, 0.51036509_wp, 0.19124083_wp, 4.5405729_wp, 0.11087611_wp, -0.19990481_wp, &
        & -0.37356178_wp, 0.046142042_wp, -0.20565580_wp, -0.27015963_wp, 0.34085281_wp, 0.28321162_wp, &
        & -0.11558481_wp, -0.29448886_wp, -0.52932488_wp, 0.058159523_wp, -0.0048649560_wp, &
        & 0.011949167_wp, 0.021409804_wp, -0.0020620608_wp, 0.030177088_wp, 0.027880291_wp, &
        & 0.0088458711_wp, 0.013137410_wp, -0.024705619_wp, -0.031085889_wp, 0.0034317857_wp, &
        & 0.052593878_wp, 0.079500714_wp, -0.0079782216_wp, 0.031164575_wp, -0.028737598_wp, &
        & 0.98201698_wp, 0.62000000_wp]
    real(wp), parameter :: oxygen_coefficients(10) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 15.40_wp, &
        & 0.0_wp, 235.219943_wp, 0.0_wp, 4066.23929_wp]
    real(wp), parameter :: hydroxyl_coefficients(10) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 10.0_wp, &
        & 0.0_wp, 180.447673_wp, 0.0_wp, 3685.25842_wp]
    real(wp), parameter :: oxygen_kappa_0(10) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, -0.27847758_wp, &
        & 0.0_wp, -0.46815641_wp, 0.0_wp, -1.20506384_wp]
    real(wp), parameter :: oxygen_kappa_1(10) = [0.0_wp, 0.0_wp, 0.0_wp, 3.35224980_wp, 3.35224980_wp, &
        & 0.95273753_wp, 0.0_wp, 0.94148408_wp, 0.0_wp, 0.72379129_wp]
    real(wp), parameter :: hydroxyl_kappa_0(10) = [0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.02465005_wp, &
        & 0.0_wp, 0.05036950_wp, 0.0_wp, 0.06294371_wp]
    real(wp), parameter :: hydroxyl_kappa_1(10) = [0.0_wp, 0.0_wp, 0.0_wp, 2.54532760_wp, 2.54532760_wp, &
        & 0.68758097_wp, 0.0_wp, 0.82542359_wp, 0.0_wp, 0.94034225_wp]
    real(wp), parameter :: damping_a(10) = [0.0_wp, 0.0_wp, 0.0_wp, 5.0079875_wp, 3.8428294_wp, &
        & 3.0951333_wp, 0.0_wp, 2.1999000_wp, 0.0_wp, 1.6880714_wp]
    real(wp), parameter :: damping_b(10) = [0.0_wp, 0.0_wp, 0.0_wp, 10.6645006_wp, 9.6758155_wp, &
        & 8.7787895_wp, 0.0_wp, 7.2265123_wp, 0.0_wp, 5.9487108_wp]
    real(wp), parameter :: oxygen_equilibrium   = 2.2818_wp, oxygen_reference = 5.661693_wp
    real(wp), parameter :: hydroxyl_equilibrium = 1.8344_wp, hydroxyl_reference = 6.294894_wp

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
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
                & 'HOO_DMBE_IV_1990 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one H-O-O Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: ordered_pair_distances
        use chempeslib_status,   only: chempeslib_status_t
        use chempeslib_units,    only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer, parameter :: first_atoms(3) = [2, 1, 1], second_atoms(3) = [3, 2, 3]
        real(wp)           :: distances(3), energy_hartree
        if( status%failed() ) return
        call ordered_pair_distances(coordinates, first_atoms, second_atoms, distances)
        distances = distances*angstrom_to_bohr
        call evaluate_internal(distances, energy_hartree)
        values(1) = energy_hartree*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Evaluate DMBE-IV from O-O, H-O(1), and H-O(2) distances in bohr.
    pure subroutine evaluate_internal( distance, energy )
        real(wp), intent(in)  :: distance(3)
        real(wp), intent(out) :: energy
        real(wp)              :: symmetry_1, symmetry_2, symmetry_3, three_body
        symmetry_1 = sum(distance)/sqrt(3.0_wp)
        symmetry_2 = (distance(2)-distance(3))/sqrt(2.0_wp)
        symmetry_3 = (2.0_wp*distance(1)-distance(2)-distance(3))/sqrt(6.0_wp)
        three_body = three_body_energy(symmetry_1, symmetry_2, symmetry_3, distance)
        energy = oxygen_energy(distance(1))+hydroxyl_energy(distance(2))+hydroxyl_energy(distance(3)) + three_body+ &
            & exchange_dispersion(distance)+electrostatic_energy(distance)
    end subroutine evaluate_internal

    !> @brief Evaluate the damped three-body polynomial.
    pure function three_body_energy( q1, q2, q3, distance ) result( energy )
        real(wp), intent(in) :: q1, q2, q3, distance(3)
        real(wp)             :: energy, polynomial, t1, t2, t3
        real(wp)             :: q1_2, q1_3, q1_4, q1_5, q1_6, q2_2, q3_2
        q1_2 = q1*q1; q1_3 = q1_2*q1; q1_4 = q1_3*q1; q1_5 = q1_4*q1; q1_6 = q1_5*q1
        q2_2 = q2*q2; q3_2 = q3*q3
        t1   = q2_2+q3_2; t2 = q3_2-3.0_wp*q2_2; t3 = q2_2-q3_2
        polynomial = coefficients(1)*q1+coefficients(2)*q1_2+coefficients(3)*t1 + coefficients(4)*q1_3+ &
            & coefficients(5)*q1*t1+coefficients(6)*q3*t2 + coefficients(7)*q1_4+coefficients(8)*q1_2*t1+ &
            & coefficients(9)*t1**2 + coefficients(10)*q1*q3*t2+coefficients(11)*q3+coefficients(12)*q1*q3 + &
            & coefficients(13)*t3+coefficients(14)*q1_2*q3+coefficients(15)*q1*t3 + coefficients(16)*q3*t1+ &
            & coefficients(17)*q1_3*q3+coefficients(18)*q1_2*t3 + coefficients(19)*q1*q3*t1+coefficients(20)*q3_2*t2+ &
            & coefficients(21)*t1*t3 + coefficients(22)+coefficients(23)*q1_5+coefficients(24)*q1_3*t1 + &
            & coefficients(25)*q1*t1**2+coefficients(26)*q1_2*q3*t2+coefficients(27)*q3*t1*t2 + coefficients(28)*q1_4* &
            & q3+coefficients(29)*q1_3*t3+coefficients(30)*q1_2*q3*t1 + coefficients(31)*q1*q3_2*t2+coefficients(32)* &
            & q1*t1*t3+coefficients(33)*q3*t1**2 + coefficients(34)*q3*t2*t3+coefficients(35)*q1_6+coefficients(36)* &
            & q1_4*t1 + coefficients(37)*q1_2*t1**2+coefficients(38)*q1_3*q3*t2 + coefficients(39)*q1*q3*t1*t2+ &
            & coefficients(40)*t1**3+coefficients(41)*q3_2*t2**2 + coefficients(42)*q1_5*q3+coefficients(43)*q1_4*t3+ &
            & coefficients(44)*q1_3*q3*t1 + coefficients(45)*q1_2*q3_2*t2+coefficients(46)*q1_2*t1*t3 + &
            & coefficients(47)*q1*q3*t1**2+coefficients(48)*q1*q3*t2*t3 + coefficients(49)*q3_2*t1*t2+ &
            & coefficients(50)*t1**2*t3
        energy = polynomial*(1.0_wp-tanh(coefficients(51)*(distance(1)-2.5143_wp)))* (1.0_wp-tanh(coefficients(52)* &
            & (distance(2)-2.6469057_wp)))* (1.0_wp-tanh(coefficients(52)*(distance(3)-2.6469057_wp)))
    end function three_body_energy

    !> @brief Evaluate the OH extended-Hartree-Fock plus dispersion term.
    pure function hydroxyl_energy( distance ) result( energy )
        real(wp), intent(in) :: distance
        real(wp)             :: energy, displacement
        displacement = distance-hydroxyl_equilibrium
        energy = -0.13825385_wp*(1.0_wp+2.6564788_wp*displacement+1.7450528_wp*displacement**2 + 0.71014391_wp* &
            & displacement**3)*exp(-2.5453276_wp*displacement) + dispersion(distance, hydroxyl_coefficients(6), &
            & hydroxyl_coefficients(8), hydroxyl_coefficients(10), hydroxyl_reference, hydroxyl_equilibrium)
    end function hydroxyl_energy

    !> @brief Evaluate the O2 extended-Hartree-Fock plus dispersion term.
    pure function oxygen_energy( distance ) result( energy )
        real(wp), intent(in) :: distance
        real(wp)             :: energy, displacement
        displacement = distance-oxygen_equilibrium
        energy = -0.14291202_wp*(1.0_wp+3.6445906_wp*displacement+3.9281238_wp*displacement**2 + 2.0986689_wp* &
            & displacement**3)*exp(-3.3522498_wp*displacement) + dispersion(distance, oxygen_coefficients(6), &
            & oxygen_coefficients(8), oxygen_coefficients(10), oxygen_reference, oxygen_equilibrium)
    end function oxygen_energy

    !> @brief Evaluate one environment-dependent dispersion coefficient.
    pure function effective_coefficient( coefficient, kappa_01, kappa_11, kappa_02, kappa_12, &
            & equilibrium_1, equilibrium_2, distance_1, distance_2 ) result( value )
        real(wp), intent(in) :: coefficient, kappa_01, kappa_11, kappa_02, kappa_12
        real(wp), intent(in) :: equilibrium_1, equilibrium_2, distance_1, distance_2
        real(wp)             :: value
        value = 0.5_wp*coefficient*((1.0_wp-kappa_01*exp(-kappa_11*(distance_1-equilibrium_1)))* tanh(kappa_12* &
            & distance_2)+(1.0_wp-kappa_02*exp(-kappa_12*(distance_2-equilibrium_2)))* tanh(kappa_11*distance_1))
    end function effective_coefficient

    !> @brief Evaluate the geometry-dependent exchange-dispersion correction.
    pure function exchange_dispersion( distance ) result( energy )
        real(wp), intent(in) :: distance(3)
        real(wp)             :: energy, correction_oo(3), correction_oh_1(3), correction_oh_2(3)
        integer              :: index, order
        do index=1, 3
            order = 2*index+4
            correction_oo(index) = effective_coefficient(oxygen_coefficients(order), hydroxyl_kappa_0(order), &
                & hydroxyl_kappa_1(order), hydroxyl_kappa_0(order), hydroxyl_kappa_1(order), hydroxyl_equilibrium, &
                & hydroxyl_equilibrium, distance(2), distance(3))-oxygen_coefficients(order)
            correction_oh_1(index) = effective_coefficient(hydroxyl_coefficients(order), oxygen_kappa_0(order), &
                & oxygen_kappa_1(order), hydroxyl_kappa_0(order), hydroxyl_kappa_1(order), oxygen_equilibrium, &
                & hydroxyl_equilibrium, distance(1), distance(3))-hydroxyl_coefficients(order)
            correction_oh_2(index) = effective_coefficient(hydroxyl_coefficients(order), oxygen_kappa_0(order), &
                & oxygen_kappa_1(order), hydroxyl_kappa_0(order), hydroxyl_kappa_1(order), oxygen_equilibrium, &
                & hydroxyl_equilibrium, distance(1), distance(2))-hydroxyl_coefficients(order)
        enddo
        energy = dispersion(distance(1), correction_oo(1), correction_oo(2), correction_oo(3), oxygen_reference, &
            & oxygen_equilibrium) + dispersion(distance(2), correction_oh_1(1), correction_oh_1(2), &
            & correction_oh_1(3), hydroxyl_reference, hydroxyl_equilibrium) + dispersion(distance(3), &
            & correction_oh_2(1), correction_oh_2(2), correction_oh_2(3), hydroxyl_reference, hydroxyl_equilibrium)
    end function exchange_dispersion

    !> @brief Evaluate the damped electrostatic correction.
    pure function electrostatic_energy( distance ) result( energy )
        real(wp), intent(in) :: distance(3)
        real(wp)             :: c4_oo, c4_oh_1, c4_oh_2, c5_oo, c5_oh_1, c5_oh_2, energy
        real(wp)             :: exponential_2, exponential_3, reduced_oo, reduced_oh_1, reduced_oh_2
        exponential_2 = 0.5_wp*distance(2)**4/hydroxyl_equilibrium**4 * exp(-hydroxyl_kappa_1(4)*(distance(2)- &
            & hydroxyl_equilibrium))
        exponential_3 = 0.5_wp*distance(3)**4/hydroxyl_equilibrium**4 * exp(-hydroxyl_kappa_1(4)*(distance(3)- &
            & hydroxyl_equilibrium))
        c4_oh_1 = -0.92921_wp*exponential_3*tanh(oxygen_kappa_1(4)*distance(1))
        c4_oh_2 = -0.92921_wp*exponential_2*tanh(oxygen_kappa_1(4)*distance(1))
        c5_oh_1 = -1.79000_wp*exponential_3*tanh(oxygen_kappa_1(4)*distance(1))
        c5_oh_2 = -1.79000_wp*exponential_2*tanh(oxygen_kappa_1(4)*distance(1))
        c4_oo = -0.92921_wp*(exponential_3*tanh(hydroxyl_kappa_1(4)*distance(2)) + exponential_2* &
            & tanh(hydroxyl_kappa_1(4)*distance(3)))
        c5_oo = -1.79000_wp*(exponential_3*tanh(hydroxyl_kappa_1(4)*distance(2)) + exponential_2* &
            & tanh(hydroxyl_kappa_1(4)*distance(3)))
        reduced_oo   = 2.0_wp*distance(1)/(oxygen_equilibrium+2.5_wp*oxygen_reference)
        reduced_oh_1 = 2.0_wp*distance(2)/(hydroxyl_equilibrium+2.5_wp*hydroxyl_reference)
        reduced_oh_2 = 2.0_wp*distance(3)/(hydroxyl_equilibrium+2.5_wp*hydroxyl_reference)
        energy = c4_oo/distance(1)**4*damping(reduced_oo, 4) + c4_oh_1/distance(2)**4*damping(reduced_oh_1, 4) + &
            & c4_oh_2/distance(3)**4*damping(reduced_oh_2, 4) + c5_oo/distance(1)**5*damping(reduced_oo, 5) + c5_oh_1/ &
            & distance(2)**5*damping(reduced_oh_1, 5) + c5_oh_2/distance(3)**5*damping(reduced_oh_2, 5)
    end function electrostatic_energy

    !> @brief Evaluate a Tang-Toennies-like damping power.
    pure function damping( reduced_distance, order ) result( value )
        real(wp), intent(in) :: reduced_distance
        integer, intent(in)  :: order
        real(wp)             :: value
        value = (1.0_wp-exp(-damping_a(order)*reduced_distance - damping_b(order)*reduced_distance**2))**order
    end function damping

    !> @brief Evaluate the damped inverse-power dispersion expansion.
    pure function dispersion( distance, c6, c8, c10, reference_distance, equilibrium_distance ) result( energy )
        real(wp), intent(in) :: distance, c6, c8, c10, reference_distance, equilibrium_distance
        real(wp)             :: energy, reduced_distance
        reduced_distance = 2.0_wp*distance/(equilibrium_distance+2.5_wp*reference_distance)
        energy = -c6/distance**6*damping(reduced_distance, 6) - c8/distance**8*damping(reduced_distance, 8) - c10/ &
            & distance**10*damping(reduced_distance, 10)
    end function dispersion
end module chempeslib_hoo_dmbe_iv_1990_pes

!> @brief Expose HOO_DMBE_IV_1990 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hoo_dmbe_iv_1990_pes, only: evaluate
    use chempeslib_kinds,                only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
