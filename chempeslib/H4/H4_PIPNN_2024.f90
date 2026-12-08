! System:                        H4
! Functional form:               permutationally invariant polynomial neural network
! Common name:                   H4 PIP-NN
! Reference:                     J. Chem. Theory Comput. (2024), doi:10.1021/acs.jctc.3c01379
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; released weights and biases are embedded
! Notes:                         Global ground-state surface for H2 + H2 dynamics

!> @brief Evaluate the 2024 global H4 PIP-NN surface.
module chempeslib_h4_pipnn_2024_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3)
        real(wp), intent(out) :: d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(nstates,3*natoms)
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
                & 'H4_PIPNN_2024 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one four-hydrogen geometry in the CHEMPESLIB electronvolt contract.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry,                 only: all_pair_distances
        use chempeslib_h4_pipnn_2024_parameters, only: alpha, hidden_1_biases, hidden_2_biases, &
            & hidden_hidden_weights, input_hidden_weights, network_count, &
            & scale_averages, scale_deltas
        use chempeslib_status, only: chempeslib_status_t
        use chempeslib_units,  only: bohr_to_angstrom, electronvolt_to_inverse_centimeter
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: distances(6), hidden_1(30), hidden_2(20), invariants(0:39), monomials(0:62)
        real(wp) :: morse_variables(6), network_output, normalized_input(39), total_wavenumber
        integer  :: network
        if( status%failed() ) return
        call all_pair_distances(coordinates, distances)
        morse_variables = exp(-(distances/bohr_to_angstrom)/alpha)
        call evaluate_monomials(morse_variables, monomials)
        call evaluate_invariants(monomials, invariants)
        total_wavenumber = 0.0_wp
        do network=1, network_count
            normalized_input = (invariants(1:39)-scale_averages(1:39, network))/ scale_deltas(1:39, network)
            hidden_1 = tanh(hidden_1_biases(:, network)+ matmul(transpose(input_hidden_weights(:, :, network)), &
                & normalized_input))
            hidden_2 = tanh(hidden_2_biases(:, network)+ matmul(transpose(hidden_hidden_weights(:, :, network)), &
                & hidden_1))
            network_output   = output_value(hidden_2, network)
            total_wavenumber = total_wavenumber+network_output*scale_deltas(40, network)+ scale_averages(40, network)
        enddo
        values(1) = total_wavenumber/(real(network_count, wp)*electronvolt_to_inverse_centimeter)
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the linear output neuron for one ensemble member.
    pure function output_value( hidden, network ) result( value )
        use chempeslib_h4_pipnn_2024_parameters, only: hidden_output_weights, output_biases
        real(wp), intent(in) :: hidden(20)
        integer, intent(in)  :: network
        real(wp)             :: value
        value = output_biases(1, network)+dot_product(hidden_output_weights(:, 1, network), hidden)
    end function output_value

    !> @brief Build the released H4 monomial basis from six Morse variables.
    pure subroutine evaluate_monomials( x, m )
        real(wp), intent(in)  :: x(6)
        real(wp), intent(out) :: m(0:62)
        m(0)   = 1.0_wp
        m(1:6) = [x(6), x(5), x(4), x(3), x(2), x(1)]
        m(7)   = m(3)*m(4); m(8) = m(2)*m(5); m(9) = m(1)*m(6)
        m(10)  = m(1)*m(2); m(11) = m(1)*m(3); m(12) = m(2)*m(3)
        m(13)  = m(1)*m(4); m(14) = m(2)*m(4); m(15) = m(1)*m(5)
        m(16)  = m(3)*m(5); m(17) = m(4)*m(5); m(18) = m(2)*m(6)
        m(19)  = m(3)*m(6); m(20) = m(4)*m(6); m(21) = m(5)*m(6)
        m(22)  = m(1)*m(7); m(23) = m(2)*m(7); m(24) = m(1)*m(8)
        m(25)  = m(2)*m(16); m(26) = m(2)*m(17); m(27) = m(3)*m(17)
        m(28)  = m(1)*m(18); m(29) = m(1)*m(19); m(30) = m(1)*m(20)
        m(31)  = m(3)*m(20); m(32) = m(1)*m(21); m(33) = m(2)*m(21)
        m(34)  = m(1)*m(12); m(35) = m(1)*m(17); m(36) = m(2)*m(20)
        m(37)  = m(3)*m(21); m(38) = m(1)*m(14); m(39) = m(1)*m(16)
        m(40)  = m(2)*m(19); m(41) = m(4)*m(21); m(42) = m(2)*m(27)
        m(43)  = m(1)*m(31); m(44) = m(1)*m(33); m(45) = m(1)*m(23)
        m(46)  = m(1)*m(25); m(47) = m(1)*m(26); m(48) = m(1)*m(27)
        m(49)  = m(1)*m(40); m(50) = m(1)*m(36); m(51) = m(2)*m(31)
        m(52)  = m(1)*m(37); m(53) = m(2)*m(37); m(54) = m(1)*m(41)
        m(55)  = m(2)*m(41); m(56) = m(3)*m(41); m(57) = m(1)*m(42)
        m(58)  = m(1)*m(51); m(59) = m(1)*m(53); m(60) = m(1)*m(55)
        m(61)  = m(1)*m(56); m(62) = m(2)*m(56)
    end subroutine evaluate_monomials

    !> @brief Build the 39 nonconstant released H4 permutational invariants.
    pure subroutine evaluate_invariants( m, p )
        real(wp), intent(in)  :: m(0:62)
        real(wp), intent(out) :: p(0:39)
        p(0)  = m(0)
        p(1)  = sum(m(1:6)); p(2) = m(7)+m(8)+m(9); p(3) = sum(m(10:21))
        p(4)  = p(1)*p(1)-2.0_wp*p(3)-2.0_wp*p(2)
        p(5)  = sum(m(22:33)); p(6) = sum(m(34:37)); p(7) = sum(m(38:41))
        p(8)  = p(1)*p(2)-p(5)
        p(9)  = p(1)*p(3)-3.0_wp*(p(6)+p(7))-2.0_wp*p(5)
        p(10) = p(1)*p(4)-p(9)-p(8)
        p(11) = sum(m(42:44)); p(12) = sum(m(45:56)); p(13) = p(2)*p(3)-p(12)
        p(14) = p(1)*p(5)-2.0_wp*p(12)-4.0_wp*p(11)-p(13)
        p(15) = p(1)*p(6)-p(12); p(16) = p(1)*p(7)-p(12)
        p(17) = p(2)*p(2)-2.0_wp*p(11)
        p(18) = p(3)*p(3)-4.0_wp*p(12)-4.0_wp*p(11)-2.0_wp*(p(15)+p(16)+p(14))
        p(19) = p(2)*p(4)-p(14); p(20) = p(3)*p(4)-p(15)-p(16)-p(13)
        p(21) = p(1)*p(10)-p(20)-p(19); p(22) = sum(m(57:62))
        p(23) = p(1)*p(11)-p(22); p(24) = p(2)*p(6); p(25) = p(2)*p(7)
        p(26) = p(1)*p(12)-4.0_wp*p(22)-p(24)-p(25)
        p(27) = p(2)*p(5)-2.0_wp*p(22)-p(23)
        p(28) = p(3)*p(5)-4.0_wp*p(22)-2.0_wp*(p(24)+p(25)+p(23))-p(26)
        p(29) = p(3)*p(6)-2.0_wp*p(22)-p(26); p(30) = p(3)*p(7)-2.0_wp*p(22)-p(26)
        p(31) = p(2)*p(9)-p(26)-p(28); p(32) = p(1)*p(14)-p(26)-p(23)-p(28)
        p(33) = p(4)*p(6)-p(25); p(34) = p(4)*p(7)-p(24)
        p(35) = p(1)*p(17)-p(27); p(36) = p(1)*p(18)-p(29)-p(30)-p(28)
        p(37) = p(2)*p(10)-p(32); p(38) = p(3)*p(10)-p(33)-p(34)-p(31)
        p(39) = p(1)*p(21)-p(38)-p(37)
    end subroutine evaluate_invariants
end module chempeslib_h4_pipnn_2024_pes

!> @brief Expose H4_PIPNN_2024 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h4_pipnn_2024_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
