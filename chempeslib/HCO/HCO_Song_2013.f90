! System:                        HCO
! Functional form:               UCCSD(T)/CBS RKHS fit with damped inverse powers and CO RKR potential
! Common name:                   Song–van der Avoird–Groenenboom H–CO
! Reference:                     L. Song, A. van der Avoird, G. C. Groenenboom, J. Phys. Chem. A 117, 7571 (2013).
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; original RKHS and CO RKR tables embedded
! Notes:                         H,C,O; zero energy at separated H + CO at CO equilibrium. Fit rCO = 1.65–2.85 bohr.

!> @brief Evaluate the ground doublet HCO association and dissociation surface.
module chempeslib_hco_song_2013_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Return the HCO energy and optional Cartesian gradient in eV and eV/angstrom.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        d = 0.0_wp
        call evaluate_scalar_cartesian(energy_ev, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Add the fitted interaction to the CO RKR spline in the authors' Jacobi frame.
    subroutine energy_ev( coordinates, values, status )
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_hco_song_parameters,  only: co_bond, co_energy, co_first, co_second, co_third
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_interpolation,        only: evaluate_cubic_spline_polynomial
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), parameter :: fit_masses(2) = [12.0_wp, 15.9949146221_wp], co_shift = 4.9280667951504186e-3_wp
        real(wp)            :: radius, cosine, bond, diatom
        logical             :: valid
        values = 0.0_wp
        if( status%failed() ) return
        call rigid_diatom_jacobi_coordinates(coordinates, fit_masses, radius, cosine, valid)
        if( .not. valid )then
            call status%set(status_invalid_input, 'HCO_Song_2013 requires finite Jacobi axes')
            return
        endif
        bond   = cartesian_distance(coordinates(2,:), coordinates(3,:))*angstrom_to_bohr
        diatom = evaluate_cubic_spline_polynomial(co_bond, co_energy, co_first, co_second, co_third, bond)+co_shift
        ! The released angle points from CO toward H, opposite to the core atom-to-diatom axis.
        values(1) = (diatom+interaction(max(2.0_wp, radius), -cosine, bond))*hartree_to_electronvolt
    end subroutine energy_ev

    !> @brief Evaluate the 13 angular components at the nine CO stretches and fit their weighted Legendre expansion.
    pure function interaction( radius, cosine, bond ) result( energy )
        use chempeslib_hco_song_parameters, only: radial_grid, long_range, kernel_coefficients
        use chempeslib_rkhs,                only: reciprocal_power_n2
        real(wp), intent(in) :: radius, cosine, bond
        real(wp), parameter  :: stretches(9) = [1.65_wp, 1.85_wp, 2.05_wp, 2.1322_wp, 2.20_wp, 2.25_wp, 2.45_wp, 2.65_wp, 2.85_wp]
        integer, parameter   :: powers(13)   = [6, 7, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]
        integer, parameter   :: decay(13)    = [7, 8, 7, 8, 9, 10, 9, 10, 11, 12, 13, 14, 15]
        ! These are the released 32-bit factorial denominators used in the fitted long-range subtraction.
        ! From 13! onward these differ from mathematical factorials; spelling them out avoids integer overflow.
        real(wp), parameter :: denominator(0:16) = [1.0_wp, 1.0_wp, 2.0_wp, 6.0_wp, 24.0_wp, 120.0_wp, 720.0_wp, &
            & 5040.0_wp, 40320.0_wp, 362880.0_wp, 3628800.0_wp, 39916800.0_wp, 479001600.0_wp, &
            & 1932053504.0_wp, 1278945280.0_wp, 2004310016.0_wp, 2004189184.0_wp]
        real(wp) :: energy, kernel(32), radial(9), angular(0:12), damping(0:16), factorial_sum
        real(wp) :: system(9,7), weight, basis(0:5), column(9), projection, norm, coefficients(6)
        integer  :: k, l, m, i, j
        angular       = legendre(cosine, 12)
        radial        = 0.0_wp
        factorial_sum = 0.0_wp
        do k=0, 16
            factorial_sum = factorial_sum+(2.0_wp*radius)**k/denominator(k)
            damping(k)    = 1.0_wp-factorial_sum*exp(-2.0_wp*radius)
        enddo
        do l=1, 13
            m      = decay(l)
            kernel = reciprocal_power_n2(radial_grid, radius, m)
            k      = powers(l)
            radial = radial+angular(l-1)*(matmul(kernel, kernel_coefficients(:, l, :))+long_range(l, :)*radius**(-k)* &
                & damping(k))
        enddo
        do i=1, 9
            weight        = exp(-4.0_wp*max(0.0_wp, radial(i)-0.1_wp))
            system(i,1:6) = weight*legendre(((stretches(i)-1.64_wp)+(stretches(i)-2.86_wp))/1.22_wp, 5)
            system(i,7)   = weight*radial(i)
        enddo
        ! The released SVD solves the full-rank 9-by-6 weighted fit. Householder QR solves the same least-squares problem.
        do j=1, 6
            column(j:) = system(j:,j)
            column(j)  = column(j)+sign(norm2(column(j:)), column(j))
            norm       = norm2(column(j:))
            column(j:) = column(j:)/norm
            do k=j, 7
                projection   = 2.0_wp*dot_product(column(j:), system(j:,k))
                system(j:,k) = system(j:,k)-projection*column(j:)
            enddo
        enddo
        do j=6, 1, -1
            coefficients(j) = (system(j,7)-dot_product(system(j,j+1:6), coefficients(j+1:6)))/system(j,j)
        enddo
        basis  = legendre(((bond-1.64_wp)+(bond-2.86_wp))/1.22_wp, 5)
        energy = dot_product(basis, coefficients)
    end function interaction

    !> @brief Construct the Legendre angular and CO stretch bases for the published HCO expansion.
    pure function legendre( x, n ) result( terms )
        real(wp), intent(in) :: x
        integer, intent(in)  :: n
        real(wp)             :: terms(0:n)
        integer              :: k
        terms(0)             = 1.0_wp
        if( n > 0 ) terms(1) = x
        do k=1, n-1
            terms(k+1) = ((2*k+1)*x*terms(k)-k*terms(k-1))/(k+1)
        enddo
    end function legendre
end module chempeslib_hco_song_2013_pes

!> @brief Expose the Song HCO ground-state surface through the Python-facing PES interface.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_hco_song_2013_pes, only: evaluate
    use chempeslib_kinds,             only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
