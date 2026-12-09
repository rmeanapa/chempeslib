!> @brief Evaluate the common two- and five-body invariant expansion for the 2013 O + acetylene potentials.
module chempeslib_c2h2o_grb
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: grb_energy_ev
    integer, parameter :: degree = 6, basis_size = 2304
    ! Cumulative numbers of primary monomials and secondary invariants at each weighted degree.
    integer, parameter :: primary_end(-1:degree)   = [0, 1, 6, 26, 86, 246, 622, 1442]
    integer, parameter :: secondary_end(-1:degree) = [0, 1, 1, 3, 7, 8, 8, 8]

    contains

    !> @brief Evaluate the fitted pair potentials and the five-body PIP at H,H,C,C,O Cartesian coordinates in angstrom.
    subroutine grb_energy_ev( coordinates, pair_coefficients, coefficients, values, status )
        use chempeslib_geometry, only: fill_distance_matrix
        use chempeslib_status,   only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,    only: bohr_to_angstrom, hartree_to_electronvolt
        implicit none
        real(wp), intent(in)  :: coordinates(:,:), pair_coefficients(3,5), coefficients(basis_size)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        ! The pair blocks are HH, HC, CC, HO and CO, in the released polynomial expansion.
        integer, parameter :: pair_kind(10) = [1, 2, 2, 2, 2, 3, 4, 4, 5, 5]
        ! The GRB driver defines its fitted length unit as 0.529177249 angstrom. Express the published
        ! range, cutoffs and inverse-distance prefactor in canonical bohr to retain that calibration.
        real(wp), parameter :: fit_length_bohr     = 0.529177249_wp/bohr_to_angstrom
        real(wp), parameter :: morse_range_bohr    = 1.8_wp*fit_length_bohr, pair_cutoff_bohr = 8.0_wp*fit_length_bohr
        real(wp), parameter :: cluster_cutoff_bohr = 1.0e36_wp*fit_length_bohr
        real(wp)            :: distances(5,5), morse(5,5), pair_basis(3,5), basis(basis_size), energy, r, y, weight, rms
        integer             :: first, second, pair, kind
        values = 0.0_wp
        if( status%failed() ) return
        call fill_distance_matrix(coordinates/bohr_to_angstrom, distances)
        morse      = exp(-distances/morse_range_bohr)
        pair_basis = 0.0_wp
        pair       = 0
        do second = 2, 5
            do first = 1, second-1
                pair = pair+1
                kind = pair_kind(pair)
                r    = distances(first,second)
                if( r <= tiny(1.0_wp) )then
                    call status%set(status_invalid_input, 'C2H2O GRB requires distinct atomic positions')
                    return
                endif
                if( r < pair_cutoff_bohr )then
                    weight             = (1.0_wp-r/pair_cutoff_bohr)**3*(fit_length_bohr/r)
                    y                  = morse(first,second)
                    pair_basis(:,kind) = pair_basis(:,kind) + weight*[1.0_wp, y, y*y]
                endif
            enddo
        enddo
        energy = 0.0_wp
        do kind = 1, 5
            energy = energy+dot_product(pair_coefficients(:,kind), pair_basis(:,kind))
        enddo
        rms = norm2(distances)/sqrt(20.0_wp)
        if( rms < cluster_cutoff_bohr )then
            call five_body_basis(morse, basis)
            energy = energy+dot_product(coefficients, basis)*(1.0_wp-rms/cluster_cutoff_bohr)**3
        endif
        values(1) = energy*hartree_to_electronvolt
    end subroutine grb_energy_ev

    !> @brief Build the X2Y2Z invariant basis from the ten Morse-transformed internuclear distances.
    pure subroutine five_body_basis( y, basis )
        implicit none
        real(wp), intent(in)  :: y(5,5)
        real(wp), intent(out) :: basis(basis_size)
        real(wp)              :: hc(2,2), ho(2), co(2), u(10), secondary(8), terms(1442)
        integer               :: hydrogen, carbon, n, k, l, first, last, count, position
        hc = y(1:2,3:4)
        ho = y(1:2,5)
        co = y(3:4,5)
        ! The first five generators have degree one, the last five degree two.
        u(1:5)  = [y(1,2), sum(hc)/4, y(3,4), sum(ho)/2, sum(co)/2]
        u(6:10) = [sum((sum(hc, dim=2)/2)**2)/2, sum((sum(hc, dim=1)/2)**2)/2, sum(hc**2)/4, sum(ho**2)/2, sum(co**2)/2]
        call primary_monomials(u, terms)
        secondary    = 0.0_wp
        secondary(1) = 1.0_wp
        do carbon = 1, 2
            do hydrogen = 1, 2
                secondary(2:7) = secondary(2:7) + [hc(hydrogen,carbon)*ho(hydrogen), hc(hydrogen,carbon)*co(carbon), &
                    & hc(hydrogen,carbon)**3, hc(hydrogen,carbon)**2*ho(hydrogen), hc(hydrogen,carbon)**2*co(carbon), &
                    & hc(hydrogen,carbon)*ho(hydrogen)*co(carbon)]/4
            enddo
        enddo
        secondary(8) = secondary(2)*secondary(3)
        position     = 1
        do n = 0, degree
            do k = 0, n
                first = primary_end(n-k-1)+1
                last  = primary_end(n-k)
                count = last-first+1
                do l = secondary_end(k-1)+1, secondary_end(k)
                    basis(position:position+count-1) = secondary(l)*terms(first:last)
                    position                         = position+count
                enddo
            enddo
        enddo
    end subroutine five_body_basis

    !> @brief Enumerate weighted-degree monomials in the published coefficient order using products of lower degrees.
    pure subroutine primary_monomials( generators, terms )
        implicit none
        integer, parameter    :: weights(10) = [1, 1, 1, 1, 1, 2, 2, 2, 2, 2]
        real(wp), intent(in)  :: generators(10)
        real(wp), intent(out) :: terms(primary_end(degree))
        integer               :: first_factor(primary_end(degree)), position, factor, n, remaining, j
        terms(1)        = 1.0_wp
        first_factor(1) = size(generators)+1
        position        = 1
        do n = 1, degree
            do factor = 1, size(generators)
                remaining = n-weights(factor)
                if( remaining < 0 ) cycle
                do j = primary_end(remaining-1)+1, primary_end(remaining)
                    if( first_factor(j) < factor ) cycle
                    position               = position+1
                    terms(position)        = generators(factor)*terms(j)
                    first_factor(position) = factor
                enddo
            enddo
        enddo
    end subroutine primary_monomials
end module chempeslib_c2h2o_grb
