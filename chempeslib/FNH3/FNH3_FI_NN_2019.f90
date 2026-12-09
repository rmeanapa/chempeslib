! System:                        FNH3
! Functional form:               fundamental-invariant neural network (FI-NN)
! Common name:                   neutral F + NH3 → HF + NH2, ground electronic state
! Reference:                     L. Tian, Y. Zhu, H. Song and M. Yang, PCCP 21, 11385 (2019), doi:10.1039/C9CP02113B
! Number of derivatives:         0
! Number of bodies:              5
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     fit parameters are compiled from the locally imported support module
! Notes:                         H,H,H,N,F; atom coordinates in angstrom, energy in eV.
! The separate parameter module retains the authors’ original notices. See FNH3_FI_NN_2019.license.

!> @brief Evaluate the neutral F + ammonia reactive surface of Tian, Zhu, Song and Yang.
module chempeslib_fnh3_fi_nn_2019_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the three fitted networks for H,H,H,N,F Cartesian coordinates.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_fnh3_finn_parameters, only: weights_1, biases_1, weights_2, biases_2, weights_3, biases_3, &
            input_range, output_range
        use chempeslib_geometry,           only: all_pair_distances
        use chempeslib_neural_network,     only: evaluate_minmax_two_hidden_tanh_network
        use chempeslib_status,             only: chempeslib_status_t, status_derivative_unavailable, status_invalid_input
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
        implicit none
        integer, parameter    :: natoms = 5, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), optional, intent(out) :: status
        type(chempeslib_status_t) :: result
        real(wp) :: distance(10), features(20), energy(3)
        integer  :: model
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        if( igrad /= 0 )then
            call result%set(status_derivative_unavailable, 'The F + NH3 FI-NN release provides energies only')
        elseif( .not. all(ieee_is_finite(x)) )then
            call result%set(status_invalid_input, 'F + NH3 requires finite Cartesian coordinates')
        else
            call all_pair_distances(x, distance)
            if( minval(distance) <= tiny(1.0_wp) )then
                call result%set(status_invalid_input, 'F + NH3 requires distinct atom positions')
            else
                call fundamental_invariants(exp(-distance), features)
                do model = 1, 3
                    call evaluate_minmax_two_hidden_tanh_network(features, input_range(1, :, model), input_range(2, :, model), &
                        weights_1(:, :, model), biases_1(:, model), weights_2(:, :, model), biases_2(:, model), &
                        weights_3(:, 1, model), biases_3(1, model), output_range(1, model), output_range(2, model), energy(model))
                enddo
                p(1) = sum(energy)/3.0_wp
            endif
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = ieee_value(0.0_wp, ieee_quiet_nan)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Form the 20 permutation invariants using the three equivalent H atoms as a common index.
    pure subroutine fundamental_invariants( bonds, features )
        implicit none
        real(wp), intent(in)  :: bonds(10)
        real(wp), intent(out) :: features(20)
        real(wp)              :: hh(3), hn(3), hf(3), adjacent_hh(3)
        ! hh(i) is the H–H bond opposite hydrogen i.
        hh              = bonds([5,2,1]); hn = bonds([3,6,8]); hf = bonds([4,7,9])
        adjacent_hh     = [hh(2)+hh(3), hh(1)+hh(3), hh(1)+hh(2)]
        features(1:3)   = [sum(hh), sum(hn), sum(hf)]
        features(4:6)   = [sum(hh**2), sum(hn**2), sum(hf**2)]
        features(7:9)   = [dot_product(adjacent_hh, hn), dot_product(adjacent_hh, hf), dot_product(hn, hf)]
        features(10:12) = [sum(hh**3), sum(hn**3), sum(hf**3)]
        adjacent_hh     = [hh(2)**2+hh(3)**2, hh(1)**2+hh(3)**2, hh(1)**2+hh(2)**2]
        features(13:15) = [dot_product(adjacent_hh, hn), dot_product(adjacent_hh, hf), dot_product(hn**2, hf)]
        features(16:17) = [dot_product(hn**2, hh), dot_product(hf**2, hh)]
        features(18)    = dot_product(hf**2, [hn(2)+hn(3), hn(1)+hn(3), hn(1)+hn(2)])
        features(19)    = dot_product([hh(2)+hh(3), hh(1)+hh(3), hh(1)+hh(2)], hn*hf)
        features(20)    = bonds(10)
    end subroutine fundamental_invariants
end module chempeslib_fnh3_fi_nn_2019_pes

!> @brief Expose the neutral F + ammonia energy through the standard PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_fnh3_fi_nn_2019_pes, only: evaluate
    use chempeslib_kinds,               only: wp
    implicit none
    integer, parameter    :: natoms = 5, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
