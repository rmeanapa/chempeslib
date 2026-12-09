! System:                        WaterCluster
! Functional form:               Rigid-water two- and three-body fits with many-body polarization
! Common name:                   CCpol23+
! Reference:                     U. Góra et al., J. Chem. Phys. 140, 194101 (2014), doi:10.1063/1.4875097
! Number of derivatives:         1
! Gradient method:               numerical
! Number of bodies:              variable
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     Revised data2 and data3 embedded in the parameter module
! Notes:                         Intermolecular energy for 2–1000 water monomers, grouped O,H,H in Cartesian input.
!                                Intramolecular stretching and bending energies are excluded.
!                                The uncut released trimer fit can have an unphysical tail beyond 25 angstrom.
!                                The 1000-monomer limit is the release ceiling; direct trimer work scales cubically.

!> @brief Evaluate the revised CCpol23+ polarizable potential of Góra et al. for rigid water clusters.
module chempeslib_watercluster_ccpol23_2014_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    integer, parameter :: nsites = 25, ntrimer = 17

    contains

    !> @brief Return CCpol23+ energies in eV and optional central Cartesian gradients in eV/angstrom.
    subroutine evaluate( x, natoms, igrad, p, g, d, status )
        use chempeslib_finite_difference,  only: evaluate_scalar_cartesian
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        integer, parameter    :: nstates = 1
        integer, intent(in)   :: natoms, igrad
        real(wp), intent(in)  :: x(10000,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        type(chempeslib_status_t) :: result
        d = 0.0_wp
        if( mod(natoms, 3) /= 0 .or. natoms < 6 .or. natoms > 3000 )then
            call result%set(status_invalid_input, 'CCpol23+ requires 2 to 1000 O,H,H monomers')
        elseif( igrad < 0 .or. igrad > 2 )then
            call result%set(status_derivative_unavailable, 'CCpol23+ supports energy and first derivatives')
        else
            ! The one-state diagonal derivative coupling is zero.
            call evaluate_scalar_cartesian(cluster_energy, x(:natoms,:), min(igrad, 1), p, g(1,:,:), result)
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = ieee_value(0.0_wp, ieee_quiet_nan)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Sum the pair energy, nonadditive three-body fit, and all-monomer induction at one rigid geometry.
    subroutine cluster_energy( x, values, status )
        use chempeslib_status,             only: chempeslib_status_t, status_invalid_input, status_numerical_error
        use chempeslib_units,              only: angstrom_to_bohr, hartree_to_electronvolt
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(wp), intent(in)  :: x(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp), allocatable :: sites(:,:,:), center(:,:)
        real(wp)              :: energy
        integer               :: m, i, j, k
        logical               :: valid
        values = 0.0_wp
        m      = size(x, 1)/3
        allocate(sites(3,nsites,m), center(3,m))
        do i=1, m
            call rigid_sites(x(3*i-2:3*i,:)*angstrom_to_bohr, center(:,i), sites(:,:,i), valid)
            if( .not. valid )then
                call status%set(status_invalid_input, 'CCpol23+ requires noncollinear O,H,H coordinates')
                return
            endif
        enddo
        energy = 0.0_wp
        do i=1, m-1
            do j=i+1, m
                if( norm2(center(:,i)-center(:,j)) <= 1.0e-12_wp )then
                    call status%set(status_invalid_input, 'CCpol23+ monomer centers coincide')
                    return
                endif
                energy = energy+pair_energy(sites(:,:,i), sites(:,:,j))
                if( .not. ieee_is_finite(energy) )then
                    call status%set(status_numerical_error, 'CCpol23+ pair interaction is singular')
                    return
                endif
            enddo
        enddo
        do i=1, m-2
            do j=i+1, m-1
                do k=j+1, m
                    energy = energy+trimer_energy(sites(:,:ntrimer,[i,j,k]), center(:,[i,j,k]))
                enddo
            enddo
        enddo
        ! In the total CCpol23+ energy the pair and trimer induction subtractions cancel.
        energy = energy+induction_energy(sites)
        if( .not. ieee_is_finite(energy) )then
            call status%set(status_numerical_error, 'CCpol23+ energy is singular or induction failed to converge')
            return
        endif
        values(1) = energy*hartree_to_electronvolt
    end subroutine cluster_energy

    !> @brief Recover the original center and body frame from the O–H bisector and H–H direction.
    subroutine rigid_sites( atoms, center, sites, valid )
        use chempeslib_geometry,           only: cross_product_3d
        use chempeslib_ccpol23_parameters, only: body_sites
        real(wp), intent(in)  :: atoms(3,3)
        real(wp), intent(out) :: center(3), sites(3,nsites)
        logical, intent(out)  :: valid
        real(wp), parameter   :: hydrogen_fraction = body_sites(3, 1)/(2*(body_sites(3, 1)-body_sites(3, 2)))
        real(wp)              :: oh1(3), oh2(3), axes(3,3), bond1, bond2, axis_x, axis_z
        integer               :: k
        valid  = .false.
        oh1    = atoms(2,:)-atoms(1,:); oh2 = atoms(3,:)-atoms(1,:)
        center = atoms(1,:)+hydrogen_fraction*(oh1+oh2)
        bond1  = norm2(oh1); bond2 = norm2(oh2)
        if( min(bond1, bond2) < 1.0e-12_wp ) return
        oh1       = oh1/bond1; oh2 = oh2/bond2
        axes(:,1) = oh2-oh1; axes(:,3) = -oh1-oh2
        axis_x    = norm2(axes(:,1)); axis_z = norm2(axes(:,3))
        if( min(axis_x, axis_z) < 1.0e-12_wp ) return
        axes(:,1) = axes(:,1)/axis_x; axes(:,3) = axes(:,3)/axis_z
        axes(:,2) = cross_product_3d(axes(:,3), axes(:,1))
        do k=1, nsites
            sites(:,k) = center+matmul(axes, body_sites(:, k))
        enddo
        valid = .true.
    end subroutine rigid_sites

    !> @brief Sum the revised damped exponential, electrostatic, and dispersion site-pair terms in hartree.
    function pair_energy( a, b ) result(energy)
        use chempeslib_ccpol23_parameters, only: par => pair_parameters, coef => pair_coefficients, pair_exponent, site_class
        use chempeslib_dispersion,         only: tang_toennies_damping
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        real(wp), intent(in) :: a(3,nsites), b(3,nsites)
        integer, parameter   :: charge_damping(3,3) = reshape([28, 29, 31, 29, 30, 32, 31, 32, 33], [3, 3])
        real(wp)             :: energy, r, u, exponential, coulomb, dispersion
        integer              :: i, j, ia, ib, n, index, k, order
        exponential = 0.0_wp; coulomb = 0.0_wp; dispersion = 0.0_wp
        do i=1, nsites
            ia = site_class(i)
            do j=1, nsites
                ib = site_class(j)
                r  = norm2(a(:,i)-b(:,j))
                if( r <= 1.0e-12_wp )then
                    energy = ieee_value(0.0_wp, ieee_quiet_nan)
                    return
                endif
                n     = pair_exponent(ia, ib)
                index = n-98
                if( index < 0 ) index = index+65
                u = exp(-par(n)*r)*(coef(index)+coef(index+36)*r+coef(index+72)*r**2+coef(index+108)*r**3)
                if( u < 0.0_wp ) u = u/(1.0_wp+exp(-20.0_wp*(r-1.4_wp)))
                exponential = exponential+u
                if( max(ia, ib) <= 3 )then
                    k       = charge_damping(ia,ib)
                    coulomb = coulomb+tang_toennies_damping(1, par(k)*r)*par(24+ia)*par(24+ib)/r
                endif
                if( max(ia, ib) <= 2 )then
                    k = 82+ia+ib
                    do order=6, 10, 2
                        dispersion = dispersion-tang_toennies_damping(order, par(k+9)*r)*par(k)/r**order
                        k          = k+3
                    enddo
                endif
            enddo
        enddo
        energy = exponential+coulomb+dispersion
    end function pair_energy

    !> @brief Solve the release's self-consistent induced dipoles at the oxygen and two hydrogen sites.
    function induction_energy( sites ) result(energy)
        use chempeslib_ccpol23_parameters, only: par => pair_parameters, site_class
        use chempeslib_dispersion,         only: tang_toennies_damping
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
        real(wp), intent(in)  :: sites(:,:,:)
        real(wp), parameter   :: alpha(3) = [6.5186_wp, 1.5507_wp, 1.5507_wp]
        real(wp), allocatable :: field(:,:), dipole(:,:), position(:,:), factor(:,:), three_over_r2(:,:)
        real(wp)              :: energy, change, r, delta(3), induced_field(3), updated(3)
        integer               :: m, n, i, j, a, b, ip, jp, iteration
        m = size(sites, 3); n = 3*m
        allocate(field(3,n), dipole(3,n), position(3,n), factor(n,n), three_over_r2(n,n))
        field = 0.0_wp; dipole = 0.0_wp
        do i=1, m
            do a=1, 3
                ip = 3*(i-1)+a; position(:,ip) = sites(:,a,i)
                do j=1, m
                    if( i == j ) cycle
                    do b=1, 5
                        delta       = position(:,ip)-sites(:,b,j); r = norm2(delta)
                        field(:,ip) = field(:,ip)+par(24+site_class(b))*delta*(tang_toennies_damping(2, 1.65_wp*r)/r**3)
                    enddo
                enddo
            enddo
        enddo
        do ip=1, n
            do jp=3*((ip-1)/3+1)+1, n
                r                    = norm2(position(:,ip)-position(:,jp))
                factor(ip,jp)        = tang_toennies_damping(3, 1.55_wp*r)/r**3; factor(jp,ip) = factor(ip,jp)
                three_over_r2(ip,jp) = 3.0_wp/r**2; three_over_r2(jp,ip) = three_over_r2(ip,jp)
            enddo
        enddo
        do iteration=1, 200
            energy = 0.0_wp; change = 0.0_wp
            do ip=1, n
                induced_field = field(:,ip)
                do jp=1, n
                    if( (ip-1)/3 == (jp-1)/3 ) cycle
                    delta = position(:,ip)-position(:,jp)
                    induced_field = induced_field+factor(ip,jp)*(delta*dot_product(delta, dipole(:,jp))* &
                        & three_over_r2(ip,jp) -dipole(:,jp))
                enddo
                updated      = alpha(1+mod(ip-1, 3))*induced_field
                change       = change+sum((dipole(:,ip)-updated)**2)
                dipole(:,ip) = updated
                energy       = energy-0.5_wp*dot_product(updated, field(:,ip))
            enddo
            if( change <= 1.0e-16_wp .and. iteration < 200 ) return
            if( .not. ieee_is_finite(change) ) exit
        enddo
        energy = ieee_value(0.0_wp, ieee_quiet_nan)
    end function induction_energy

    !> @brief Evaluate the damped, permutation-symmetric three-monomer fit and its exchange term.
    function trimer_energy( sites, centers ) result(energy)
        use chempeslib_ccpol23_parameters, only: par => trimer_parameters, coef => trimer_coefficients, &
            & trimer_exponent, basis_index, site_class
        real(wp), intent(in) :: sites(3,ntrimer,3), centers(3,3)
        real(wp)             :: energy, distance(ntrimer,ntrimer,3), potential(ntrimer,ntrimer,3), basis(size(coef))
        real(wp)             :: ab, ac, bc, product, r, value
        integer, parameter   :: left(3) = [1, 1, 2], right(3) = [2, 3, 3]
        integer              :: pair, a, b, c, i, j, k, n, ia, ib, ic, low, mid, high, index
        do pair=1, 3
            do a=1, ntrimer
                do b=1, ntrimer
                    r                   = norm2(sites(:,a,left(pair))-sites(:,b,right(pair)))
                    distance(a,b,pair)  = r
                    n                   = trimer_exponent(site_class(a), site_class(b))
                    potential(a,b,pair) = exp(-par(n)*r)/(1.0_wp+exp(-par(n+21)*(r-par(n+42))))
                enddo
            enddo
        enddo
        basis = 0.0_wp
        do a=1, ntrimer
            do b=1, ntrimer
                ab = distance(a,b,1)
                do c=1, ntrimer
                    ac      = distance(a,c,2); bc = distance(b,c,3)
                    product = potential(a,b,1)*potential(a,c,2)*potential(b,c,3)
                    do i=0, 1
                        ia = 2*(site_class(a)-1)+i
                        do j=0, 1
                            ib = 2*(site_class(b)-1)+j
                            do k=0, 1
                                ic = 2*(site_class(c)-1)+k
                                ! Class each site together with its opposite bond power; permutations share a coefficient.
                                low          = min(ia, ib, ic); high = max(ia, ib, ic); mid = ia+ib+ic-low-high
                                index        = basis_index(1+low+mid*(mid+1)/2+high*(high+1)*(high+2)/6)
                                value        = product*bc**i*ac**j*ab**k
                                basis(index) = basis(index)+value
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
        energy = exchange_energy(sites, centers)+dot_product(coef, basis)
    end function trimer_energy

    !> @brief Couple the exchange charge induced by each pair to the five charge sites of the third monomer.
    function exchange_energy( sites, centers ) result(energy)
        use chempeslib_ccpol23_parameters, only: par => trimer_parameters
        real(wp), intent(in) :: sites(3,ntrimer,3), centers(3,3)
        real(wp), parameter  :: qo        = 0.258504607653328389_wp, qh = 0.564050362569283648_wp, qd = -0.693302666395947953_wp
        real(wp), parameter  :: charge(5) = [qo, qh, qh, qd, qd]
        real(wp)             :: energy, qind, r, shift(3), point(3), coulomb
        integer              :: i, j, k, a, b, kind
        energy = 0.0_wp
        do i=1, 3
            j    = 1+mod(i, 3); k = 1+mod(i+1, 3)
            qind = 0.0_wp
            do a=1, 3
                do b=1, 3
                    kind = 3
                    if( a == 1 .and. b == 1 ) kind = 1
                    if( a > 1 .and. b > 1 ) kind = 2
                    r    = norm2(sites(:,a,j)-sites(:,b,k))
                    qind = qind+(par(36+kind)*exp(-par(39+kind)*r))**2
                enddo
            enddo
            shift   = centers(:,k)-centers(:,j); shift = par(43)*shift/norm2(shift)
            coulomb = 0.0_wp
            do a=1, 5
                point = sites(:,a,i)
                coulomb = coulomb+charge(a)*(1.0_wp/norm2(centers(:,j)-point)+1.0_wp/norm2(centers(:,k)-point) - &
                    & 1.0_wp/norm2(centers(:,j)-shift-point)-1.0_wp/norm2(centers(:,k)+shift-point))
            enddo
            energy = energy+qind*coulomb
        enddo
    end function exchange_energy
end module chempeslib_watercluster_ccpol23_2014_pes

!> @brief Expose the rigid-water CCpol23+ evaluator through the Python-facing PES entry point.
subroutine pes( x, natoms, igrad, p, g, d )
    use chempeslib_kinds,                         only: wp
    use chempeslib_watercluster_ccpol23_2014_pes, only: evaluate
    implicit none
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: natoms, igrad
    real(wp), intent(in)  :: x(10000,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, natoms, igrad, p, g, d)
end subroutine pes
