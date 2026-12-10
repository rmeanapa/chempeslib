! System:                        CH2BrCl
! Functional form:               Spin-coupled matrix reactive force field
! Common name:                   Valero–Truhlar bromochloromethane adiabatic surfaces
! Reference:                     J. Chem. Phys. 137, 22A539 (2012), doi:10.1063/1.4747704
! Number of derivatives:         1
! Nonadiabatic coupling:         available
! Gradient method:               numerical
! Number of bodies:              5
! Number of electronic surfaces: 24
! Interface:                     PES
! Data file:                     embedded ANT 2023 revision B coefficients
! Notes:                         Br,C,Cl,H,H. Both C-halogen photofragmentation channels, original energy zero.

!> @brief Evaluate the 24-state bromochloromethane photodissociation adiabatic energies.
module chempeslib_ch2brcl_vt_2012_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the ordered energies (eV) and optional centered Cartesian derivatives (eV/angstrom).
    recursive subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_derivative_unavailable
        use chempeslib_ch2brcl_vt,         only: energy_values
        use chempeslib_finite_difference,  only: central_finite_difference_gradient
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        integer, parameter    :: natoms = 5, nstates = 24
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        real(wp) :: values(24), gradient(24,15)
        integer  :: atom, dir
        g = 0.0_wp; d = 0.0_wp
        select case( igrad )
        case( 0 )
            call energy_values(x, values, result)
        case( 1, 2 )
            call central_finite_difference_gradient(energy_values, x, 0.001_wp, values, gradient, result)
            if( .not.result%failed() )then
                do atom=1, natoms
                    do dir=1, 3
                        g(:,atom,dir) = gradient(:,3*atom-3+dir)
                    enddo
                enddo
            endif
            if( igrad == 2 .and. .not.result%failed() ) call derivative_couplings(x, d, result)
        case default
            call result%set(status_derivative_unavailable, 'CH2BrCl supports derivative flags 0, 1 and 2')
        end select
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = p(1)
        else
            p = values
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Project the diabatic derivatives into a real adiabatic basis with positive largest components.
    recursive subroutine derivative_couplings( x, d, status )
        use chempeslib_status,            only: chempeslib_status_t, status_numerical_error
        use chempeslib_ch2brcl_vt,        only: matrix_values
        use chempeslib_linear_algebra,    only: symmetric_eigendecomposition
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        real(wp), intent(in)  :: x(5,3)
        real(wp), intent(out) :: d(24,24,5,3)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: flat(576), du(576,15), e(24), vectors(24,24), projected(24,24), gap_floor
        integer  :: i, j, atom, dir, info, pivot
        d = 0.0_wp
        call central_finite_difference_gradient(matrix_values, x, 0.001_wp, flat, du, status)
        if( status%failed() ) return
        call symmetric_eigendecomposition(reshape(flat, [24, 24]), e, vectors, info)
        gap_floor = 64*epsilon(1.0_wp)*max(1.0_wp, maxval(abs(e)))
        if( info /= 0 .or. any(e(2:)-e(:23) <= gap_floor) )then
            call status%set(status_numerical_error, 'CH2BrCl derivative coupling requires resolved nondegenerate states')
            return
        endif
        do i=1, 24
            pivot                                        = maxloc(abs(vectors(:,i)), dim=1)
            if( vectors(pivot,i) < 0.0_wp ) vectors(:,i) = -vectors(:,i)
        enddo
        do atom=1, 5
            do dir=1, 3
                projected = matmul(transpose(vectors), matmul(reshape(du(:,3*atom-3+dir), [24, 24]), vectors))
                do j=2, 24
                    do i=1, j-1
                        d(i,j,atom,dir) = projected(i,j)/(e(j)-e(i))
                        d(j,i,atom,dir) = -d(i,j,atom,dir)
                    enddo
                enddo
            enddo
        enddo
    end subroutine derivative_couplings
end module chempeslib_ch2brcl_vt_2012_pes

!> @brief Expose the Valero–Truhlar PES through the Python-facing Fortran interface.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ch2brcl_vt_2012_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 24
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
