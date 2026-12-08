! System:                        SiH2p
! Functional form:               two-state diabatic neural network
! Common name:                   1 and 2 doublet A' states of SiH2+ (spin-free)
! Reference:                     W. Li, Y. Liang, X. Niu, D. He, W. Xing, and Y. Zhang
!                                J. Chem. Phys. (2024), doi:10.1063/5.0219621
! Number of derivatives:         1 (centered Cartesian differences)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 2
! Interface:                     DPEM
! Data file:                     none (embedded network)
! Notes:                         Si,H,H order. Exchanging H labels reverses the off-diagonal phase.

!> @brief Evaluate the 1 and 2 doublet A' states of SiH2+ (spin-free).
module chempeslib_sih2p_2state_nn_2024_dpem_pes
    use chempeslib_kinds,  only: wp
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the diabatic matrix in eV and its optional gradient in eV/angstrom.
    subroutine evaluate( x, igrad, u, ug, status )
        use chempeslib_xh2_diabatic, only: evaluate_xh2_dpem
        real(wp), intent(in)  :: x(3,3)
        integer, intent(in)   :: igrad
        real(wp), intent(out) :: u(2,2), ug(2,2,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        call evaluate_xh2_dpem(matrix_at, x, igrad, u, ug, status)
    end subroutine evaluate

    !> @brief Apply the published angular convention to the SiH2p network.
    subroutine matrix_at( x, values, status )
        use chempeslib_sih2p_diabatic_parameters, only: w1, b1, w2, b2, w3, b3
        use chempeslib_xh2_diabatic,              only: xh2_network_matrix
        real(wp), intent(in)  :: x(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        call xh2_network_matrix(x, values, status, w1, b1, w2, b2, w3, b3, sine_modulation=.true., &
            & repulsive_core_bohr=[1.6_wp, 1.6_wp, 0.7_wp])
    end subroutine matrix_at
end module chempeslib_sih2p_2state_nn_2024_dpem_pes

!> @brief Expose SiH2p_2state_NN_2024_DPEM through the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_sih2p_2state_nn_2024_dpem_pes, only: evaluate
    use chempeslib_kinds,                         only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 2
    real(wp), intent(in)  :: x(natoms,3)
    integer, intent(in)   :: igrad
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
