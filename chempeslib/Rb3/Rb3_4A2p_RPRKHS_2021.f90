! System:                        Rb3
! Functional form:               Many-body reciprocal-power RKHS with damped multipole asymptotics
! Common name:                   Rb3 quartet RP-RKHS
! Reference:                     J. Schnabel et al., Zenodo 5379475 (2021)
! Number of derivatives:         0
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable release coefficients are embedded
! Notes:                         Energy is relative to three separated ground-state rubidium atoms.

!> @brief Evaluate the quartet Rb3 many-body RP-RKHS potential.
module chempeslib_rb3_4a2p_rprkhs_2021_pes
    use chempeslib_kinds,                 only: wp
    use chempeslib_rb3_rprkhs_parameters, only: rb2_coefficients, rb2_support, rb3_coefficients, rb3_r12, &
        & rb3_r23, rb3_r13
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: z111 = 3.543e5_wp, z112 = 7.750e6_wp

    contains

    !> @brief Evaluate the released Rb2 pair term.
    pure function pair_energy( distance_bohr ) result( energy_hartree )
        real(wp), intent(in) :: distance_bohr
        real(wp)             :: energy_hartree, first, second
        integer              :: point
        energy_hartree = 0.0_wp
        do point=1, size(rb2_support)
            first  = (rb2_support(point)+0.004913287570305499_wp)**2
            second = distance_bohr**2
            if( first >= second )then
                energy_hartree = energy_hartree+rb2_coefficients(point)*0.3_wp*first**(-3)* (1.0_wp-second/first+ &
                    & (2.0_wp/7.0_wp)*(second/first)**2)
            else
                energy_hartree = energy_hartree+rb2_coefficients(point)*0.3_wp*second**(-3)* (1.0_wp-first/second+ &
                    & (2.0_wp/7.0_wp)*(first/second)**2)
            endif
        enddo
        energy_hartree = energy_hartree+31.8214_wp/distance_bohr*exp(-0.89515_wp*distance_bohr)
    end function pair_energy

    !> @brief Evaluate the one-dimensional n=2, m=0 reciprocal-power kernel.
    pure function three_body_kernel_1d( first, second ) result( kernel )
        real(wp), intent(in) :: first, second
        real(wp)             :: kernel, greater, lesser
        greater = max(first, second); lesser = min(first, second)
        kernel  = 2.0_wp/greater*(1.0_wp-lesser/(3.0_wp*greater))
    end function three_body_kernel_1d

    !> @brief Evaluate one separable three-dimensional reciprocal-power kernel.
    pure function three_body_kernel( support, point ) result( kernel )
        real(wp), intent(in) :: support(3), point(3)
        real(wp)             :: kernel
        kernel = three_body_kernel_1d(support(1), point(1))* three_body_kernel_1d(support(2), point(2))* &
            & three_body_kernel_1d(support(3), point(3))
    end function three_body_kernel

    !> @brief Evaluate the permutationally symmetrized transformed three-body fit.
    pure function transformed_three_body( distances ) result( energy )
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, point(3), support(3), term
        integer              :: index
        point  = (distances/10.0_wp)**3
        energy = 0.0_wp
        do index=1, size(rb3_coefficients)
            support = ([rb3_r12(index), rb3_r23(index), rb3_r13(index)]/10.0_wp)**3
            term = three_body_kernel(support, point([1,2,3])) + three_body_kernel(support([3,1,2]), point) + &
                & three_body_kernel(support([2,3,1]), point) + three_body_kernel(support([3,2,1]), point) + &
                & three_body_kernel(support([1,3,2]), point) + three_body_kernel(support([2,1,3]), point)
            energy = energy+rb3_coefficients(index)*term/6.0_wp
        enddo
    end function transformed_three_body

    !> @brief Return an internal angle of a triangle from its side lengths.
    pure function triangle_angle( vertex, distances ) result( angle )
        integer, intent(in)  :: vertex
        real(wp), intent(in) :: distances(3)
        real(wp)             :: angle, cosine_value, x, y, z
        x = distances(1); y = distances(2); z = distances(3)
        select case( vertex )
        case( 1 ); cosine_value = (x*x+z*z-y*y)/(2.0_wp*x*z)
        case( 2 ); cosine_value = (x*x+y*y-z*z)/(2.0_wp*x*y)
        case default; cosine_value = (y*y+z*z-x*x)/(2.0_wp*y*z)
        end select
        angle = acos(max(-1.0_wp, min(1.0_wp, cosine_value)))
    end function triangle_angle

    !> @brief Evaluate the short-range damping factor for one Rb--Rb distance.
    pure function damping_1d( distance ) result( factor )
        real(wp), intent(in) :: distance
        real(wp)             :: factor
        if( distance > 0.0_wp .and. distance < 18.0_wp )then
            factor = exp(-((18.0_wp/distance)-1.0_wp)**2)
        else
            factor = 1.0_wp
        endif
    end function damping_1d

    !> @brief Evaluate one dipole-dipole-quadrupole angular contribution.
    pure function ddq_term( permutation, distances, angles ) result( value )
        integer, intent(in)  :: permutation
        real(wp), intent(in) :: distances(3), angles(3)
        real(wp)             :: value, x, y, z
        x = distances(1); y = distances(2); z = distances(3)
        select case( permutation )
        case( 1 )
            value = 3.0_wp/(16.0_wp*y**4*z**4*x**3)*(9.0_wp*cos(angles(3))-25.0_wp*cos(3.0_wp*angles(3)) + 6.0_wp* &
                & cos(angles(1)-angles(2))*(3.0_wp+5.0_wp*cos(2.0_wp*angles(3))))
        case( 2 )
            value = 3.0_wp/(16.0_wp*z**4*x**4*y**3)*(9.0_wp*cos(angles(1))-25.0_wp*cos(3.0_wp*angles(1)) + 6.0_wp* &
                & cos(angles(2)-angles(3))*(3.0_wp+5.0_wp*cos(2.0_wp*angles(1))))
        case default
            value = 3.0_wp/(16.0_wp*x**4*y**4*z**3)*(9.0_wp*cos(angles(2))-25.0_wp*cos(3.0_wp*angles(2)) + 6.0_wp* &
                & cos(angles(3)-angles(1))*(3.0_wp+5.0_wp*cos(2.0_wp*angles(2))))
        end select
    end function ddq_term

    !> @brief Recover the physical nonadditive Rb3 energy from its transformed RKHS fit.
    pure function nonadditive_energy( distances ) result( energy )
        real(wp), intent(in) :: distances(3)
        real(wp)             :: energy, angles(3), damping, denominator, ddd, ddq, isotropic
        integer              :: vertex
        do vertex=1, 3
            angles(vertex) = triangle_angle(vertex, distances)
        enddo
        denominator = (1.0_wp+cos(angles(1))**2)*distances(2)**6 + (1.0_wp+cos(angles(2))**2)*distances(3)**6 + &
            & (1.0_wp+cos(angles(3))**2)*distances(1)**6
        isotropic = product(distances**3)/denominator
        damping   = damping_1d(distances(1))*damping_1d(distances(2))*damping_1d(distances(3))
        ddd       = 3.0_wp*z111*(1.0_wp+3.0_wp*cos(angles(3))*cos(angles(1))*cos(angles(2)))/ product(distances**3)
        ddq    = z112*sum([ddq_term(1, distances, angles), ddq_term(2, distances, angles), ddq_term(3, distances, &
            & angles)])
        energy = transformed_three_body(distances)/isotropic+damping*(ddd+ddq)
    end function nonadditive_energy

    !> @brief Evaluate Rb3 Cartesian coordinates supplied in angstrom.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_geometry, only: all_pair_distances
        use chempeslib_units,    only: angstrom_to_bohr, hartree_to_electronvolt
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: distances(3)
        call all_pair_distances(x, distances)
        distances = distances*angstrom_to_bohr
        p(1) = (sum([pair_energy(distances(1)), pair_energy(distances(2)), pair_energy(distances(3))]) + &
            & nonadditive_energy(distances))*hartree_to_electronvolt
        g = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_rb3_4a2p_rprkhs_2021_pes

!> @brief Expose the quartet Rb3 RP-RKHS potential through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                    only: wp
    use chempeslib_rb3_4a2p_rprkhs_2021_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
