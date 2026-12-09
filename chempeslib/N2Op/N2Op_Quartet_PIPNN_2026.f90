! System:                        N2Op
! Functional form:               Quartet nitrous oxide cation PIP neural network
! Common name:                   Quartet nitrous oxide cation PIP neural network
! Reference:                     10.1021/acs.jpca.5c08231
! Number of derivatives:         1
! Gradient method:               numerical (centered differences in the original release)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none at evaluation time
! Notes:                         O,N,N; native centered differences use a step of one microbohr.

!> @brief Evaluate the Quartet nitrous oxide cation PIP neural network.
module chempeslib_n2op_quartet_pipnn_2026_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate N2Op_Quartet_PIPNN_2026 for Cartesian coordinates in angstrom and return energies in eV.
    recursive subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        use chempeslib_n2op_quartet_fit,   only: energy_at
        use chempeslib_units,              only: angstrom_to_bohr, hartree_to_electronvolt, hartree_per_bohr_to_ev_per_angstrom
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        integer             :: i, j
        real(wp), parameter :: step = 1.e-6_wp
        real(wp)            :: q(3,3), plus, minus
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'Requested derivative unavailable for N2Op_Quartet_PIPNN_2026')
        elseif( .not. all(ieee_is_finite(x)) )then
            call result%set(status_invalid_input, 'Expected finite coordinates')
        else
            do i = 1, natoms-1
                do j = i+1, natoms
                    if( norm2(x(i,:)-x(j,:)) == 0.0_wp ) call result%set(status_invalid_input, 'Coincident atoms')
                enddo
            enddo
        endif
        if( .not. result%failed() )then
            q    = x*angstrom_to_bohr
            p(1) = energy_at(q)*hartree_to_electronvolt
            if( igrad == 1 )then
                do i = 1, 3
                    do j = 1, 3
                        q(i,j)   = q(i,j)+step; plus = energy_at(q)
                        q(i,j)   = q(i,j)-2*step; minus = energy_at(q)
                        q(i,j)   = q(i,j)+step
                        g(1,i,j) = (plus-minus)/(2*step)*hartree_per_bohr_to_ev_per_angstrom
                    enddo
                enddo
            endif
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = p(1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_n2op_quartet_pipnn_2026_pes

!> @brief Expose N2Op_Quartet_PIPNN_2026 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_n2op_quartet_pipnn_2026_pes, only: evaluate
    use chempeslib_kinds,                       only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
