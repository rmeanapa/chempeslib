! System:                        H5O2p
! Functional form:               seventh-degree protonated water dimer PES110K PIP
! Common name:                   seventh-degree protonated water dimer PES110K PIP
! Reference:                     Kotaru et al., doi:10.1021/acs.jpca.5c07198
! Number of derivatives:         1
! Number of bodies:              7
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none at evaluation time
! Notes:                         O,O,H,H,H,H,H; absolute Hartree energy and analytic gradient from the PES110K fit.

!> @brief Evaluate proton transfer and dissociation of the Zundel cation on the PES110K fit.
module chempeslib_h5o2p_pes110k_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate H5O2p_PES110K for Cartesian coordinates in angstrom and return energies in eV.
    recursive subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        use chempeslib_h5o2p_pes110k_fit,  only: product_rules, pointer_count, term_count, basis, coef
        use chempeslib_generated_pip,      only: evaluate_morse_pip
        integer, parameter    :: natoms = 7, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        integer, allocatable :: first(:), left(:), right(:)
        integer              :: i, j
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'Requested derivative unavailable for H5O2p_PES110K')
        elseif( .not. all(ieee_is_finite(x)) )then
            call result%set(status_invalid_input, 'Expected finite coordinates')
        else
            do i = 1, natoms-1
                do j = i+1, natoms
                    if( norm2(x(i,:)-x(j,:)) <= 0.0_wp ) call result%set(status_invalid_input, 'Coincident atoms')
                enddo
            enddo
        endif
        if( .not. result%failed() )then
            allocate(first(pointer_count), left(term_count), right(term_count))
            call product_rules(first, left, right)
            call evaluate_morse_pip(x, [1, 2, 3, 4, 5, 6, 7], 3.0_wp, 0.0_wp, &
                first, left, right, basis, coef, igrad, p(1), g(1,:,:))
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = p(1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_h5o2p_pes110k_pes

!> @brief Expose H5O2p_PES110K through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h5o2p_pes110k_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 7, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
