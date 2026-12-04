! System:                        H2 over a deformable BN ortho site
! Functional form:               Symmetry-adapted Fourier/PIP neural network
! Common name:                   H2/BN ortho-site PIP-NN
! Reference:                     Kuravax/pes_bnplush2_sitespecific release (2025)
! Number of derivatives:         0
! Number of bodies:              surface model
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable released weights are embedded
! Notes:                         Coordinates use the released canonical BN lattice frame.

!> @brief Evaluate the H2 dissociation surface over the ortho BN site.
module chempotpy_h2bn_ortho_pipnn_2025_pes
    use chempotpy_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate H,H,B,N coordinates in the canonical lattice frame.
    subroutine evaluate( x, igrad, p, g, d )
        use chempotpy_h2bn_ortho_parameters, only: hidden_1_biases, hidden_2_biases, hidden_hidden_weights, &
            & hidden_output_weights, input_hidden_weights, input_maxima, input_minima, output_bias, &
            & output_maximum, output_minimum
        use chempotpy_h2bn_ortho_runtime, only: h2bn_ortho_features
        use chempotpy_neural_network,     only: evaluate_minmax_two_hidden_tanh_network
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: coordinates(8), features(16)
        coordinates(1:3) = x(1,:)
        coordinates(4:6) = x(2,:)
        coordinates(7)   = x(3,3)
        coordinates(8)   = x(4,3)
        call h2bn_ortho_features(coordinates, features)
        call evaluate_minmax_two_hidden_tanh_network(features, input_minima, input_maxima, &
            & input_hidden_weights, hidden_1_biases, hidden_hidden_weights, hidden_2_biases, &
            & hidden_output_weights, output_bias, output_minimum, output_maximum, p(1), .true.)
        g = 0.0_wp*real(igrad, wp)
        d = 0.0_wp
    end subroutine evaluate
end module chempotpy_h2bn_ortho_pipnn_2025_pes

!> @brief Expose the H2/BN ortho-site surface through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempotpy_h2bn_ortho_pipnn_2025_pes, only: evaluate
    use chempotpy_kinds,                     only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
