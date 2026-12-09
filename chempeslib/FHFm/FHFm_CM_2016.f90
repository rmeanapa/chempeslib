! System:                        FHFm
! Functional form:               Bifluoride proton-transfer surface of Cornaton and Marquardt
! Common name:                   Bifluoride proton-transfer surface of Cornaton and Marquardt
! Reference:                     10.1021/acs.jpca.6b05325
! Number of derivatives:         0
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none at evaluation time
! Notes:                         F,H,F; energy from the two H-F distances and F-H-F angle.

!> @brief Evaluate the Bifluoride proton-transfer surface of Cornaton and Marquardt.
module chempeslib_fhfm_cm_2016_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate FHFm_CM_2016 for Cartesian coordinates in angstrom and return energies in eV.
    recursive subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        use chempeslib_fhfm_cm_fit,        only: fhfm
        use chempeslib_units,              only: electronvolt_to_inverse_centimeter
        use chempeslib_constants,          only: PI
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        integer  :: i, j
        real(wp) :: a(3), b(3), r1, r2, angle, energy
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad < 0 .or. igrad > 0 )then
            call result%set(status_derivative_unavailable, 'Requested derivative unavailable for FHFm_CM_2016')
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
            a     = x(1,:)-x(2,:); b = x(3,:)-x(2,:)
            r1    = norm2(a); r2 = norm2(b)
            angle = acos(max(-1.0_wp, min(1.0_wp, dot_product(a/r1, b/r2))))*180.0_wp/PI
            call fhfm(r1, r2, angle, energy)
            p(1) = energy/electronvolt_to_inverse_centimeter
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = p(1)
        endif
        if( present(status) ) status = result
    end subroutine evaluate
end module chempeslib_fhfm_cm_2016_pes

!> @brief Expose FHFm_CM_2016 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_fhfm_cm_2016_pes, only: evaluate
    use chempeslib_kinds,            only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
