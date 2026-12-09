! System:                        Na2Rb2
! Functional form:               Sodium-rubidium exchange PIP neural network with two asymptotic channels
! Common name:                   Sodium-rubidium exchange PIP neural network with two asymptotic channels
! Reference:                     10.1021/acs.jpca.2c06438
! Number of derivatives:         0
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none at evaluation time
! Notes:                         Na,Na,Rb,Rb; energy zero at the D2h minimum.

!> @brief Evaluate the Sodium-rubidium exchange PIP neural network with two asymptotic channels.
module chempeslib_na2rb2_pipnn_2022_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate Na2Rb2_PIPNN_2022 for Cartesian coordinates in angstrom and return energies in eV.
    recursive subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        use chempeslib_na2rb2_liu_fit,     only: pes_interface
        use chempeslib_units,              only: angstrom_to_bohr, electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        integer  :: i, j
        real(wp) :: wavenumber
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad < 0 .or. igrad > 0 )then
            call result%set(status_derivative_unavailable, 'Requested derivative unavailable for Na2Rb2_PIPNN_2022')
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
            call pes_interface(x*angstrom_to_bohr, wavenumber)
            if( .not. ieee_is_finite(wavenumber) ) call result%set(status_invalid_input, 'Outside Na2Rb2 model domain')
            p(1) = wavenumber/electronvolt_to_inverse_centimeter
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = p(1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_na2rb2_pipnn_2022_pes

!> @brief Expose Na2Rb2_PIPNN_2022 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_na2rb2_pipnn_2022_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
