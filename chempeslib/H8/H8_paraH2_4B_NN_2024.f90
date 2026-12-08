! System:                        H8
! Functional form:               Permutationally invariant shifted-softplus neural network with analytic extensions
! Common name:                   para-H2 four-body NN
! Reference:                     A. Ibrahim et al., J. Chem. Phys. 160, 244308 (2024), doi:10.1063/5.0214495
! Number of derivatives:         0
! Number of bodies:              4 rigid para-H2 molecules
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable published SSP weights are embedded
! Notes:                         Atoms 1--2, 3--4, 5--6, and 7--8 define the four H2 centers.

!> @brief Evaluate the full-range isotropic nonadditive four-body para-hydrogen interaction.
module chempeslib_h8_parah2_4b_nn_2024_pes
    use chempeslib_constants,            only: PI
    use chempeslib_h8_parah2_parameters, only: copy_network_parameters
    use chempeslib_kinds,                only: wp
    implicit none
    private
    public :: evaluate
    public :: interaction_energy_inverse_centimeter
    integer, parameter :: permutations(6,24) = reshape([ &
        1, 2, 3, 4, 5, 6, 1, 3, 2, 5, 4, 6, 1, 4, 5, 2, 3, 6, 1, 5, 4, 3, 2, 6, &
        2, 1, 3, 4, 6, 5, 2, 3, 1, 6, 4, 5, 2, 4, 6, 1, 3, 5, 2, 6, 4, 3, 1, 5, &
        3, 1, 2, 5, 6, 4, 3, 2, 1, 6, 5, 4, 3, 5, 6, 1, 2, 4, 3, 6, 5, 2, 1, 4, &
        4, 1, 5, 2, 6, 3, 4, 2, 6, 1, 5, 3, 4, 5, 1, 6, 2, 3, 4, 6, 2, 5, 1, 3, &
        5, 1, 4, 3, 6, 2, 5, 3, 6, 1, 4, 2, 5, 4, 1, 6, 3, 2, 5, 6, 3, 4, 1, 2, &
        6, 2, 4, 3, 5, 1, 6, 3, 5, 2, 4, 1, 6, 4, 2, 5, 3, 1, 6, 5, 3, 4, 2, 1], [6, 24])

    contains

    !> @brief Evaluate the shifted-softplus activation used by the published network.
    pure elemental function shifted_softplus( argument ) result( value )
        real(wp), intent(in) :: argument
        real(wp)             :: value, shifted
        shifted = argument+0.5_wp
        if( shifted > 20.0_wp )then
            value = shifted-log(1.0_wp+exp(0.5_wp))
        else
            value = log(1.0_wp+exp(shifted))-log(1.0_wp+exp(0.5_wp))
        endif
    end function shifted_softplus

    !> @brief Compare two transformed six-distance tuples with the released tolerance.
    pure function tuple_is_less( first, second ) result( is_less )
        real(wp), intent(in) :: first(6), second(6)
        logical              :: is_less
        integer              :: index
        is_less = .false.
        do index=1, 6
            if( abs(first(index)-second(index)) > 1.0e-4_wp )then
                is_less = first(index) < second(index)
                return
            endif
        enddo
    end function tuple_is_less

    !> @brief Apply reciprocal scaling and choose the lexicographically minimum molecular permutation.
    pure subroutine transform_distances( distances, features )
        real(wp), intent(in)  :: distances(6)
        real(wp), intent(out) :: features(6)
        real(wp)              :: candidate(6), scaled(6)
        integer               :: permutation
        scaled   = 2.2_wp/distances
        features = scaled(permutations(:,1))
        do permutation=2, 24
            candidate = scaled(permutations(:,permutation))
            if( tuple_is_less(candidate, features) ) features=candidate
        enddo
    end subroutine transform_distances

    !> @brief Contract the embedded 6-64-128-128-64-1 shifted-softplus network.
    pure function network_output( distances ) result( output )
        real(wp), intent(in)  :: distances(6)
        real(wp)              :: output, features(6), b1(64), b2(128), b3(128), b4(64), b5(1)
        real(wp), allocatable :: flat_w1(:), flat_w2(:), flat_w3(:), flat_w4(:), flat_w5(:)
        real(wp), allocatable :: w1(:,:), w2(:,:), w3(:,:), w4(:,:), w5(:,:)
        real(wp)              :: h1(64), h2(128), h3(128), h4(64)
        allocate(flat_w1(384), flat_w2(8192), flat_w3(16384), flat_w4(8192), flat_w5(64))
        allocate(w1(64,6), w2(128,64), w3(128,128), w4(64,128), w5(1,64))
        call copy_network_parameters(flat_w1, b1, flat_w2, b2, flat_w3, b3, flat_w4, b4, flat_w5, b5)
        w1 = reshape(flat_w1, shape(w1)); w2 = reshape(flat_w2, shape(w2)); w3 = reshape(flat_w3, shape(w3))
        w4 = reshape(flat_w4, shape(w4)); w5 = reshape(flat_w5, shape(w5))
        call transform_distances(distances, features)
        h1     = shifted_softplus(matmul(w1, features)+b1)
        h2     = shifted_softplus(matmul(w2, h1)+b2)
        h3     = shifted_softplus(matmul(w3, h2)+b3)
        h4     = shifted_softplus(matmul(w4, h3)+b4)
        output = dot_product(w5(1,:), h4)+b5(1)
    end function network_output

    !> @brief Restore an NN output to the released inverse-centimeter energy scale.
    pure function neural_network_energy( distances ) result( energy )
        real(wp), intent(in) :: distances(6)
        real(wp)             :: energy, average_distance, reduced_energy, rescaling_value
        real(wp), parameter  :: c6                     = 58203.64_wp, c9 = 34336.220013464925_wp
        real(wp), parameter  :: short_coefficient      = 3.8163129e7_wp/12.0_wp
        real(wp), parameter  :: short_exponent         = 9.2092762e-1_wp*5.02_wp
        real(wp), parameter  :: dispersion_coefficient = 0.125_wp*(5.0_wp*c9*c9/(3.0_wp*c6))
        average_distance = sum(distances)/6.0_wp
        reduced_energy = network_output(distances)* (8.64592170715332_wp+3.2619903087615967_wp)/2.0_wp + &
            & (8.64592170715332_wp-3.2619903087615967_wp)/2.0_wp
        rescaling_value = short_coefficient*exp(-short_exponent*average_distance) + dispersion_coefficient/ &
            & average_distance**12
        energy = reduced_energy*rescaling_value
    end function neural_network_energy

    !> @brief Return a smooth zero-to-one cosine transition.
    pure function smooth_transition( argument, lower_bound, upper_bound ) result( fraction )
        real(wp), intent(in) :: argument, lower_bound, upper_bound
        real(wp)             :: fraction
        if( argument <= lower_bound )then
            fraction = 0.0_wp
        elseif( argument >= upper_bound )then
            fraction = 1.0_wp
        else
            fraction = 0.5_wp*(1.0_wp-cos(PI*(argument-lower_bound)/(upper_bound-lower_bound)))
        endif
    end function smooth_transition

    !> @brief Extrapolate an NN energy below the shortest fitted side length.
    pure function short_range_energy( distances ) result( energy )
        real(wp), intent(in) :: distances(6)
        real(wp)             :: energy, lower_distances(6), upper_distances(6), lower_energy, upper_energy
        real(wp)             :: exponential, exponential_slope, linear, shortest, weight
        shortest          = minval(distances)
        lower_distances   = distances*(2.25_wp/shortest)
        upper_distances   = distances*(2.26_wp/shortest)
        lower_energy      = neural_network_energy(lower_distances)
        upper_energy      = neural_network_energy(upper_distances)
        linear            = lower_energy+(upper_energy-lower_energy)*(shortest-2.25_wp)/0.01_wp
        exponential_slope = -log(max(1.0e-6_wp, abs(upper_energy))/ max(1.0e-6_wp, abs(lower_energy)))/0.01_wp
        exponential       = lower_energy*exp(-exponential_slope*(shortest-2.25_wp))
        if( lower_energy*upper_energy <= 0.0_wp .or. exponential_slope < 0.0_wp )then
            energy = linear
        elseif( exponential_slope <= 6.0_wp )then
            energy = exponential
        elseif( exponential_slope >= 8.0_wp )then
            energy = linear
        else
            weight = smooth_transition(exponential_slope, 6.0_wp, 8.0_wp)
            energy = weight*linear+(1.0_wp-weight)*exponential
        endif
    end function short_range_energy

    !> @brief Evaluate one ordered four-point quadruple-dipole contribution.
    pure function quadruplet_contribution( points, i, j, k, l ) result( value )
        real(wp), intent(in) :: points(4,3)
        integer, intent(in)  :: i, j, k, l
        real(wp)             :: value, numerator, denominator
        real(wp)             :: vij(3), vjk(3), vkl(3), vli(3), rij, rjk, rkl, rli
        real(wp)             :: p12, p13, p14, p23, p24, p34
        vij = points(i,:)-points(j,:); vjk = points(j,:)-points(k,:)
        vkl = points(k,:)-points(l,:); vli = points(l,:)-points(i,:)
        rij = norm2(vij); rjk = norm2(vjk); rkl = norm2(vkl); rli = norm2(vli)
        vij = vij/rij; vjk = vjk/rjk; vkl = vkl/rkl; vli = vli/rli
        p12 = dot_product(vij, vjk); p13 = dot_product(vij, vkl); p14 = dot_product(vij, vli)
        p23 = dot_product(vjk, vkl); p24 = dot_product(vjk, vli); p34 = dot_product(vkl, vli)
        numerator = -1.0_wp+p12**2+p13**2+p14**2+p23**2+p24**2+p34**2 - 3.0_wp*(p12*p23*p13+p12*p24*p14+p13*p34*p14+ &
            & p23*p34*p24)+9.0_wp*p12*p23*p34*p14
        denominator = (rij*rjk*rkl*rli)**3
        value       = numerator/denominator
    end function quadruplet_contribution

    !> @brief Evaluate the published long-range four-body dispersion extension.
    pure function dispersion_energy( centers ) result( energy )
        real(wp), intent(in) :: centers(4,3)
        real(wp)             :: energy
        real(wp), parameter  :: c6  = 58203.64_wp, c9 = 34336.220013464925_wp
        real(wp), parameter  :: b12 = 0.8736_wp*5.0_wp*c9*c9/(3.0_wp*c6)
        energy = -2.0_wp*b12*(quadruplet_contribution(centers, 4, 3, 2, 1) + quadruplet_contribution(centers, 3, 4, 2, &
            & 1)+quadruplet_contribution(centers, 3, 2, 4, 1))
    end function dispersion_energy

    !> @brief Evaluate the published full-range four-body interaction in inverse centimeters.
    pure function interaction_energy_inverse_centimeter( centers ) result( energy )
        real(wp), intent(in) :: centers(4,3)
        real(wp)             :: energy, average_distance, distances(6), mid_energy, shortest, weight
        distances = [norm2(centers(1,:)-centers(2,:)), norm2(centers(1,:)-centers(3,:)), norm2(centers(1,:)-centers(4, &
            & :)), norm2(centers(2,:)-centers(3,:)), norm2(centers(2,:)-centers(4,:)), norm2(centers(3,:)-centers(4,:))]
        average_distance = sum(distances)/6.0_wp
        shortest         = minval(distances)
        if( average_distance > 4.5_wp )then
            energy = dispersion_energy(centers)
            return
        endif
        if( shortest < 2.2_wp )then
            mid_energy = short_range_energy(distances)
        elseif( shortest < 2.25_wp )then
            weight     = smooth_transition(shortest, 2.2_wp, 2.25_wp)
            mid_energy = (1.0_wp-weight)*short_range_energy(distances)+weight*neural_network_energy(distances)
        else
            mid_energy = neural_network_energy(distances)
        endif
        if( average_distance < 4.0_wp )then
            energy = mid_energy
        else
            weight = smooth_transition(average_distance, 4.0_wp, 4.5_wp)
            energy = (1.0_wp-weight)*mid_energy+weight*dispersion_energy(centers)
        endif
    end function interaction_energy_inverse_centimeter

    !> @brief Evaluate eight Cartesian H atoms supplied as four consecutive H2 pairs.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_units, only: electronvolt_to_inverse_centimeter
        integer, parameter    :: natoms = 8, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        real(wp)              :: centers(4,3)
        integer               :: molecule
        do molecule=1, 4
            centers(molecule,:) = 0.5_wp*(x(2*molecule-1,:)+x(2*molecule,:))
        enddo
        p(1) = interaction_energy_inverse_centimeter(centers)/electronvolt_to_inverse_centimeter
        g    = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_h8_parah2_4b_nn_2024_pes

!> @brief Expose the 2024 H8 para-hydrogen four-body correction through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_h8_parah2_4b_nn_2024_pes, only: evaluate
    use chempeslib_kinds,                    only: wp
    implicit none
    integer, parameter    :: natoms = 8, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
