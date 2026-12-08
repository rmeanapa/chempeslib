! System:                        CS2
! Functional form:               exchange-symmetric damped polynomial with dissociation continuation
! Common name:                   CS2 Ames-1
! Reference:                     X. Huang et al., Astrophys. J. Suppl. Ser. 272, 17 (2024)
!                                doi:10.3847/1538-4365/ad3809
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released Ames-1 coefficients are embedded
! Notes:                         Ground-state spectroscopic surface in C-S-S atom order.

!> @brief Evaluate the Ames-1 ground-state spectroscopic surface for CS2.
module chempeslib_cs2_ames1_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the CS2 Ames-1 energy and optional numerical Cartesian gradient.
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
                'CS2_Ames1_2024 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the CS2 fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate Ames-1 for Cartesian coordinates ordered C, S, S.
    pure function energy_electronvolt( coordinates ) result(energy)
        use chempeslib_ames_spectroscopic,   only: ames_triatomic_energy_hartree
        use chempeslib_cs2_ames1_parameters, only: alpha, coefficients, damping_parameters, &
            & dissociation_parameters, exponents, minimum_hartree, reference_lengths_angstrom
        use chempeslib_geometry, only: cartesian_distance
        use chempeslib_units,    only: hartree_to_electronvolt
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: energy
        real(wp)             :: angle, first_vector(3), second_vector(3), first_distance, second_distance
        first_vector    = coordinates(2,:)-coordinates(1,:)
        second_vector   = coordinates(3,:)-coordinates(1,:)
        first_distance  = cartesian_distance(coordinates(1,:), coordinates(2,:))
        second_distance = cartesian_distance(coordinates(1,:), coordinates(3,:))
        angle = acos(max(-1.0_wp, min(1.0_wp, dot_product(first_vector, second_vector)/ (first_distance* &
            & second_distance))))
        energy = ames_triatomic_energy_hartree(first_distance, second_distance, angle, .true., minimum_hartree, &
            & [reference_lengths_angstrom(2), reference_lengths_angstrom(2)], alpha, dissociation_parameters, &
            & damping_parameters, exponents, coefficients)*hartree_to_electronvolt
    end function energy_electronvolt
end module chempeslib_cs2_ames1_2024_pes

!> @brief Expose CS2_Ames1_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_cs2_ames1_2024_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
