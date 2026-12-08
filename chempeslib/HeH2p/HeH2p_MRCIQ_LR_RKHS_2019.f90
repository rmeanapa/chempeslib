! System:                        HeH2p
! Functional form:               RKHS interpolation with an analytical long-range tail
! Common name:                   He--H2+ MRCI+Q+LR RKHS 2019
! Reference:                     D. Koner, J. C. San Vicente Veliz, A. van der Avoird,
!                                and M. Meuwly, Phys. Chem. Chem. Phys. 21, 24976 (2019)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable RKHS, two-body, and long-range parameters are embedded
! Notes:                         MRCI+Q/aug-cc-pV6Z short range joined to the published long-range model.

!> @brief Expose the MRCI+Q+LR He--H2+ RKHS potential.
module chempeslib_heh2p_mrciq_lr_rkhs_2019_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the MRCI+Q+LR energy and optional numerical gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_heh2p_rkhs_runtime, only: evaluate_heh2p_rkhs, level_mrciq_lr
        use chempeslib_status,             only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        call evaluate_heh2p_rkhs(x, igrad, level_mrciq_lr, p, g, d, status)
    end subroutine evaluate
end module chempeslib_heh2p_mrciq_lr_rkhs_2019_pes

!> @brief Expose HeH2p_MRCIQ_LR_RKHS_2019 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_heh2p_mrciq_lr_rkhs_2019_pes, only: evaluate
    use chempeslib_kinds,                        only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
