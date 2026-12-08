! System:                        N2O
! Functional form:               equilibrium-region reproducing-kernel Hilbert-space interpolation
! Common name:                   N2O singlet A-prime RKHS 2020
! Reference:                     D. Koner, J. C. San Vicente Veliz, R. J. Bemish,
!                                and M. Meuwly, Phys. Chem. Chem. Phys. 22, 18488-18498 (2020)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; the released RKHS tensor is embedded
! Notes:                         Equilibrium-region singlet ground-state surface in N-N-O order.

!> @brief Evaluate the 2020 equilibrium-region singlet N2O RKHS surface.
module chempeslib_n2o_1ap_rkhs_2020_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the singlet A-prime energy and optional numerical gradient.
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
                & 'N2O_1Ap_RKHS_2020 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate the released fit through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate the embedded Jacobi-coordinate RKHS for Cartesian N-N-O coordinates.
    pure function energy_electronvolt( coordinates ) result(energy)
        use chempeslib_n2o_1ap_rkhs_2020_parameters, only: angular_grid, first_radial_grid, lookup_column, &
            & second_radial_grid
        use chempeslib_rkhs,  only: evaluate_ts2_rp2_fast_3d, rkhs_lookup_index_3d
        use chempeslib_units, only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: cosine_angle, diatomic_vector(3), energy, energy_hartree
        real(wp)             :: jacobi_vector(3), lookup_sums(96), point(3)
        integer              :: lookup_index
        diatomic_vector = coordinates(2,:)-coordinates(1,:)
        jacobi_vector   = coordinates(3,:)-0.5_wp*(coordinates(1,:)+coordinates(2,:))
        cosine_angle    = dot_product(diatomic_vector, jacobi_vector)/(norm2(diatomic_vector)*norm2(jacobi_vector))
        point = [(1.0_wp-abs(max(-1.0_wp, min(1.0_wp, cosine_angle))))/2.0_wp, norm2(jacobi_vector)*angstrom_to_bohr, &
            & norm2(diatomic_vector)*angstrom_to_bohr]
        lookup_index = rkhs_lookup_index_3d(point, angular_grid, first_radial_grid, second_radial_grid)
        call lookup_column(lookup_index, lookup_sums)
        call evaluate_ts2_rp2_fast_3d(point, lookup_sums, 5, 5, energy_hartree)
        energy = energy_hartree*hartree_to_electronvolt
    end function energy_electronvolt
end module chempeslib_n2o_1ap_rkhs_2020_pes

!> @brief Expose N2O_1Ap_RKHS_2020 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_kinds,                 only: wp
    use chempeslib_n2o_1ap_rkhs_2020_pes, only: evaluate
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
