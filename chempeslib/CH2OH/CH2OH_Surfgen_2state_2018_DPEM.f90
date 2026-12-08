! System:                        CH2OH
! Functional form:               third-order symmetry-adapted quasi-diabatic expansion
! Common name:                   CH2OH two-state Surfgen DPEM
! Number of derivatives:         1
! Number of bodies:              5
! Number of electronic surfaces: 2
! Interface:                     DPEM
! Data file:                     none; immutable hd.data coefficients are embedded
! Notes:                         Canonical atom order is O, C, H, H, hydroxyl H.
! Reference: C. Xie, C. L. Malbon, D. R. Yarkony, D. Xie, and H. Guo,
!            Journal of Chemical Physics (2018), released through POTLIB.

!> @brief Implement the two-state CH2OH Surfgen diabatic potential matrix released in 2018.
module chempeslib_ch2oh_surfgen_2state_2018_dpem_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the CH2OH two-state diabatic Hamiltonian and optional first derivative.
    subroutine evaluate( x, derivative_order, hamiltonian, gradient, status )
        use chempeslib_ch2oh_2state_parameters, only: coefficient_column, coefficient_order, coefficient_row, &
            & coefficient_term, coefficient_value
        use chempeslib_ch2oh_surfgen_runtime, only: evaluate_ch2oh_diabatic
        use chempeslib_status,                only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, intent(in)   :: derivative_order
        real(wp), intent(in)  :: x(5,3)
        real(wp), intent(out) :: hamiltonian(2,2), gradient(2,2,5,3)
        call evaluate_ch2oh_diabatic(x, derivative_order, coefficient_order, coefficient_row, coefficient_column, &
            & coefficient_term, coefficient_value, hamiltonian, gradient, status)
    end subroutine evaluate
end module chempeslib_ch2oh_surfgen_2state_2018_dpem_pes

!> @brief Expose the two-state CH2OH Surfgen model through the Python-facing DPEM entry point.
subroutine dpem( x, igrad, u, ug )
    use chempeslib_ch2oh_surfgen_2state_2018_dpem_pes, only: evaluate
    use chempeslib_kinds,                              only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 2
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: u(nstates,nstates), ug(nstates,nstates,natoms,3)
    call evaluate(x, igrad, u, ug)
end subroutine dpem
