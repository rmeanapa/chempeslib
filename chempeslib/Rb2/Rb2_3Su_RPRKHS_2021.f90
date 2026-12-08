! System:                        Rb2
! Functional form:               Reciprocal-power reproducing-kernel Hilbert-space interpolation
! Common name:                   Rb2 triplet RP-RKHS
! Reference:                     J. Schnabel et al., Zenodo 5379475 (2021)
! Number of derivatives:         0
! Number of bodies:              2
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable release coefficients are embedded
! Notes:                         Energy is relative to separated ground-state rubidium atoms.

!> @brief Evaluate the triplet Rb2 RP-RKHS potential released with the Rb3 model.
module chempeslib_rb2_3su_rprkhs_2021_pes
    use chempeslib_kinds,                 only: wp
    use chempeslib_rb2_rprkhs_parameters, only: rb2_coefficients, rb2_support
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the immutable one-dimensional reciprocal-power kernel expansion.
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

    !> @brief Evaluate Rb2 Cartesian coordinates supplied in angstrom.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_geometry, only: cartesian_distance
        use chempeslib_units,    only: angstrom_to_bohr, hartree_to_electronvolt
        integer, parameter    :: natoms = 2, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: distance_bohr
        distance_bohr = cartesian_distance(x(1,:), x(2,:))*angstrom_to_bohr
        p(1)          = pair_energy(distance_bohr)*hartree_to_electronvolt
        g             = 0.0_wp*real(igrad, wp)
        d             = 0.0_wp
    end subroutine evaluate
end module chempeslib_rb2_3su_rprkhs_2021_pes

!> @brief Expose the triplet Rb2 RP-RKHS potential through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                   only: wp
    use chempeslib_rb2_3su_rprkhs_2021_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 2, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
