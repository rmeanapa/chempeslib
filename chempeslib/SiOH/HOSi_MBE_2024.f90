! System:                        SiOH
! Functional form:               many-body expansion at the complete-basis-set limit
! Common name:                   HOSi MBE/CBS
! Reference:                     J. Phys. Chem. A 128, 10837-10850 (2024)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded
! Notes:                         Global H + OSi <-> OH + Si reactive surface

!> @brief Evaluate the 2024 HOSi ground-state MBE/CBS surface.
module chempeslib_hosi_mbe_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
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
                do atom=1, 3
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'HOSi_MBE_2024 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one H-O-Si geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,                 only: all_pair_distances
        use chempeslib_hosi_mbe_2024_parameters, only: hsi_coefficients, oh_coefficients, &
            & osi_coefficients, three_body_coefficients
        use chempeslib_status, only: chempeslib_status_t
        use chempeslib_units,  only: bohr_to_angstrom, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: basis(255), distances(3), distances_bohr(3), energy_hartree
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        distances_bohr = distances/bohr_to_angstrom
        call three_body_basis(distances_bohr, basis)
        energy_hartree = pair_energy(distances_bohr(1), oh_coefficients, 2.89880_wp, 0.7152_wp)+ &
            & pair_energy(distances_bohr(2), hsi_coefficients, 0.9637_wp, 0.6858_wp)+ pair_energy(distances_bohr(3), &
            & osi_coefficients, 1.3395_wp, 0.5779_wp)+ dot_product(three_body_coefficients, basis)
        values(1) = energy_hartree*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Evaluate one released two-body expansion.
    pure function pair_energy( distance, coefficients, beta_1, beta_2 ) result( energy )
        real(wp), intent(in) :: distance, coefficients(:), beta_1, beta_2
        real(wp)             :: energy, radial
        integer              :: power
        radial = distance*exp(-beta_2*distance)
        energy = coefficients(1)*exp(-beta_1*distance)/distance
        do power=1, size(coefficients)-1
            energy = energy+coefficients(power+1)*radial**power
        enddo
    end function pair_energy

    !> @brief Build the released 255-term HOSi three-body polynomial basis.
    pure subroutine three_body_basis( distances, basis )
        real(wp), intent(in)  :: distances(3)
        real(wp), intent(out) :: basis(255)
        real(wp)              :: radial(3)
        integer               :: first_power, second_power, third_power, term
        radial = distances*exp(-[0.81_wp, 0.80_wp, 0.87_wp]*distances)
        term   = 0
        do first_power=0, 10
            do second_power=0, 10-first_power
                do third_power=0, 10-first_power-second_power
                    if( count([first_power, second_power, third_power] > 0) < 2 ) cycle
                    term        = term+1
                    basis(term) = radial(1)**first_power*radial(2)**second_power*radial(3)**third_power
                enddo
            enddo
        enddo
    end subroutine three_body_basis
end module chempeslib_hosi_mbe_2024_pes

!> @brief Expose HOSi_MBE_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hosi_mbe_2024_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
