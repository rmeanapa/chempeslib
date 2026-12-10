! System:                        CH2BrCl
! Functional form:               Spin-coupled matrix reactive force field
! Common name:                   Valero–Truhlar bromochloromethane diabatic matrix
! Reference:                     J. Chem. Phys. 137, 22A539 (2012), doi:10.1063/1.4747704
! Number of derivatives:         1
! Gradient method:               numerical
! Number of bodies:              5
! Number of electronic surfaces: 24
! Interface:                     DPEM
! Data file:                     embedded ANT 2023 revision B coefficients
! Notes:                         Br,C,Cl,H,H. Both C-halogen photofragmentation channels, original energy zero.

!> @brief Evaluate the 24-state bromochloromethane photodissociation Hamiltonian.
module chempeslib_ch2brcl_vt_2012_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the spin-coupled matrix (eV) and optional centered Cartesian derivatives (eV/angstrom).
    recursive subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_status,             only: chempeslib_status_t, status_derivative_unavailable
        use chempeslib_ch2brcl_vt,         only: matrix_values
        use chempeslib_finite_difference,  only: central_finite_difference_gradient
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        integer, parameter    :: natoms = 5, nstates = 24
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        real(wp) :: values(576), gradient(576,15)
        integer  :: atom, dir
        ug = 0.0_wp
        select case( igrad )
        case( 0 )
            call matrix_values(x, values, result)
        case( 1 )
            call central_finite_difference_gradient(matrix_values, x, 0.001_wp, values, gradient, result)
            if( .not.result%failed() )then
                do atom=1, natoms
                    do dir=1, 3
                        ug(:,:,atom,dir) = reshape(gradient(:,3*atom-3+dir), [nstates, nstates])
                    enddo
                enddo
            endif
        case default
            call result%set(status_derivative_unavailable, 'CH2BrCl supports energies and first Cartesian derivatives')
        end select
        if( result%failed() )then
            u = ieee_value(0.0_wp, ieee_quiet_nan); ug = u(1,1)
        else
            u = reshape(values, [nstates, nstates])
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_ch2brcl_vt_2012_dpem_pes

!> @brief Expose the Valero–Truhlar DPEM through the Python-facing Fortran interface.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_ch2brcl_vt_2012_dpem_pes, only: evaluate
    use chempeslib_kinds,                    only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 24
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
