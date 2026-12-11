! System:                        H3Op
! Functional form:               TROVE symmetry-adapted spectroscopic expansion
! Common name:                   Hydronium umbrella inversion
! Reference:                     Yurchenko et al., doi:10.1093/mnras/staa2034
! Number of derivatives:         1
! Gradient method:               numerical (centered Cartesian differences)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     ExoMol fit parameters embedded at build time
! Notes:                         Native atom order O,H,H,H. Input angstrom, output eV and eV/angstrom.

!> @brief Evaluate hydronium umbrella inversion on the ground electronic surface.
module chempeslib_h3op_exel_2020_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate hydronium umbrella inversion energies and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(evaluate_energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Evaluate the eXeL polynomial in the released internal coordinates.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_constants,          only: PI
        use chempeslib_geometry,           only: bond_angle, cartesian_distance
        use chempeslib_h3op_exel_2020_fit, only: coeff, umbrella_polynomial
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,              only: electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: r(3), angle(3), stretch(3), bend1, bend2, umbrella
        integer  :: i, j, k
        values = 0.0_wp
        do i = 1, 3
            r(i) = cartesian_distance(coordinates(1,:), coordinates(i+1,:))
        enddo
        if( minval(r) <= tiny(1.0_wp) )then
            call status%set(status_invalid_input, 'Hydronium requires three nonzero O-H bonds')
            return
        endif
        do i = 1, 3
            j        = mod(i, 3)+2; k = mod(i+1, 3)+2
            angle(i) = bond_angle(coordinates(j,:), coordinates(1,:), coordinates(k,:))
        enddo
        stretch = 1.0_wp-exp(-coeff(3)*(r-coeff(1)))
        bend1   = (2.0_wp*angle(1)-angle(2)-angle(3))/sqrt(6.0_wp)
        bend2   = (angle(2)-angle(3))/sqrt(2.0_wp)
        umbrella = 2.0_wp*sin(coeff(2)*PI/360.0_wp)/sqrt(3.0_wp) - min(1.0_wp, 2.0_wp*sin(sum(angle)/6.0_wp)/ &
            & sqrt(3.0_wp))
        values(1) = umbrella_polynomial(stretch(1), stretch(2), stretch(3), bend1, bend2, umbrella, coeff(4:))/ &
            & electronvolt_to_inverse_centimeter
    end subroutine evaluate_energy_ev
end module chempeslib_h3op_exel_2020_pes

!> @brief Expose H3Op_eXeL_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h3op_exel_2020_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
