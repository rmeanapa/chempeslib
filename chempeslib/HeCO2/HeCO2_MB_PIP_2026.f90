! System:                        HeCO2
! Functional form:               one-body plus two-body permutationally invariant polynomial
! Common name:                   He--CO2 many-body PIP
! Reference:                     He--CO2 supporting data, Zenodo record 22911016 (2026)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released polynomial coefficients are embedded
! Notes:                         Full-dimensional He--CO2 surface in He-C-O-O order.

!> @brief Evaluate the released one-body plus two-body PIP surface for He--CO2.
module chempeslib_heco2_mb_pip_2026_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the He--CO2 energy and optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,12)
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
                & 'HeCO2_MB_PIP_2026 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status

        contains

        !> @brief Evaluate He--CO2 through the public electronvolt contract.
        subroutine evaluate_energy_ev( coordinates, values, local_status )
            use chempeslib_status, only: chempeslib_status_t
            real(wp), intent(in)  :: coordinates(:,:)
            real(wp), intent(out) :: values(:)
            type(chempeslib_status_t), intent(inout) :: local_status
            if( local_status%failed() ) return
            values(1) = energy_electronvolt(coordinates)
        end subroutine evaluate_energy_ev
    end subroutine evaluate

    !> @brief Evaluate the embedded He--CO2 polynomial in its released angstrom convention.
    pure function energy_electronvolt( coordinates ) result(energy)
        use chempeslib_geometry,                     only: cartesian_distance
        use chempeslib_heco2_mb_pip_2026_parameters, only: evaluate_one_body_basis, evaluate_two_body_basis, &
            & one_body_coefficients, one_body_d0_co, one_body_d0_oo, one_body_k_co, one_body_k_oo, &
            & two_body_coefficients, two_body_d0_co, two_body_d0_hec, two_body_d0_heo, two_body_d0_oo, &
            & two_body_k_co, two_body_k_hec, two_body_k_heo, two_body_k_oo
        use chempeslib_units, only: electronvolt_to_kilocalorie_per_mole
        real(wp), intent(in) :: coordinates(:,:)
        real(wp)             :: carbon(3), distances(6), energy, helium(3), oxygen_1(3), oxygen_2(3)
        real(wp)             :: one_body_basis(49), one_body_variables(3)
        real(wp)             :: two_body_basis(222), two_body_variables(6)
        helium       = coordinates(1,:)
        carbon       = coordinates(2,:)
        oxygen_1     = coordinates(3,:)
        oxygen_2     = coordinates(4,:)
        distances(1) = cartesian_distance(carbon, oxygen_1)
        distances(2) = cartesian_distance(carbon, oxygen_2)
        distances(3) = cartesian_distance(oxygen_1, oxygen_2)
        distances(4) = cartesian_distance(helium, carbon)
        distances(5) = cartesian_distance(helium, oxygen_1)
        distances(6) = cartesian_distance(helium, oxygen_2)
        one_body_variables = [exp(one_body_k_co*(one_body_d0_co-distances(1))), exp(one_body_k_co*(one_body_d0_co- &
            & distances(2))), exp(one_body_k_oo*(one_body_d0_oo-distances(3)))]
        two_body_variables(1:3) = [exp(two_body_k_co*(two_body_d0_co-distances(1))), exp(two_body_k_co* &
            & (two_body_d0_co-distances(2))), exp(two_body_k_oo*(two_body_d0_oo-distances(3)))]
        two_body_variables(4) = exp(two_body_k_hec*(two_body_d0_hec-distances(4)))/distances(4)
        two_body_variables(5) = exp(two_body_k_heo*(two_body_d0_heo-distances(5)))/distances(5)
        two_body_variables(6) = exp(two_body_k_heo*(two_body_d0_heo-distances(6)))/distances(6)
        call evaluate_one_body_basis(one_body_variables, one_body_basis)
        call evaluate_two_body_basis(two_body_variables, two_body_basis)
        energy = (dot_product(one_body_coefficients, one_body_basis) + dot_product(two_body_coefficients, &
            & two_body_basis))/electronvolt_to_kilocalorie_per_mole
    end function energy_electronvolt
end module chempeslib_heco2_mb_pip_2026_pes

!> @brief Expose HeCO2_MB_PIP_2026 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_heco2_mb_pip_2026_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
