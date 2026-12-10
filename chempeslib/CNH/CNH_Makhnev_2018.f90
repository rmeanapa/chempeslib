! System:                        CNH
! Functional form:               MRCI+P-r global HCN/HNC Morse-Legendre fit with adiabatic and relativistic corrections
! Common name:                   Makhnev HCN/HNC global PES
! Reference:                     Makhnev et al., J. Phys. Chem. A 122, 1326 (2018), doi:10.1021/acs.jpca.7b10483
! Number of derivatives:         1 (centered finite difference)
! Gradient method:               numerical
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     author tables embedded at build time
! Notes:                         C,N,H order. Standard 1H-12C-14N masses. Fit energy zero as in released dpotv.

!> @brief Evaluate HCN to HNC isomerization on the corrected 2018 global surface.
module chempeslib_cnh_makhnev_2018_pes
    use chempeslib_kinds,              only: wp
    use, intrinsic :: iso_fortran_env, only: real32
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: cn_masses(2)   = [12.0_wp, 14.003074_wp]
    real(wp), parameter :: radius_wall(5) = [6.5_wp, 6.0_wp, 5.5_wp, 5.0_wp, real(4.8_real32, wp)]
    real(wp), parameter :: cosine_wall(5) = real([0.35_real32, 0.3_real32, 0.23173_real32, 0.12945_real32, -0.12944_real32], wp)

    contains

    !> @brief Return the corrected energy and optional Cartesian finite-difference gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: evaluate_scalar_cartesian
        use chempeslib_status,            only: chempeslib_status_t
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(3,3)
        real(wp), intent(out) :: p(1), g(1,3,3), d(1,1,3,3)
        type(chempeslib_status_t), intent(out), optional :: status
        d = 0.0_wp
        call evaluate_scalar_cartesian(cartesian_energy, x, igrad, p, g(1,:,:), status)
    end subroutine evaluate

    !> @brief Map C,N,H Cartesian coordinates to the isotopologue-specific Jacobi fit.
    subroutine cartesian_energy( coordinates, values, status )
        use chempeslib_geometry,             only: cartesian_distance
        use chempeslib_internal_coordinates, only: rigid_diatom_jacobi_coordinates
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input
        use chempeslib_units,                only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        real(wp) :: cn, radius, cosine, nearest_h
        logical  :: valid
        values = 0.0_wp
        if( status%failed() ) return
        call rigid_diatom_jacobi_coordinates(coordinates([3,1,2],:), cn_masses, radius, cosine, valid)
        cn = cartesian_distance(coordinates(1,:), coordinates(2,:))*angstrom_to_bohr
        nearest_h = min(cartesian_distance(coordinates(3,:), coordinates(1,:)), cartesian_distance(coordinates(3,:), &
            & coordinates(2,:)))*angstrom_to_bohr
        if( .not. valid .or. min(radius, nearest_h) <= epsilon(1.0_wp)*cn )then
            call status%set(status_invalid_input, 'Coincident nuclei or undefined CN Jacobi coordinates')
            return
        endif
        values(1) = potential_hartree(cn, radius, cosine)*hartree_to_electronvolt
    end subroutine cartesian_energy

    !> @brief Evaluate the full global fit for the standard isotopologue in the release's Jacobi frame.
    pure function potential_hartree( cn, radius, jacobi_cosine ) result(energy)
        use chempeslib_cnh_makhnev_parameters, only: fit
        use chempeslib_special_functions,      only: associated_legendre_polynomial
        real(wp), intent(in) :: cn, radius, jacobi_cosine
        real(wp)             :: energy, gamma, bend, cosine, sr, br, path, offset, shift, cn_eq, radius_eq, beta
        real(wp)             :: radial(0:5), stretch(0:5), legendre(0:6), rch, rc, bond_cosine, patch
        integer              :: i, j, k
        gamma  = acos(jacobi_cosine)
        bend   = sin(gamma)+real(0.131325005_real32, wp)*sin(2*gamma)
        sr     = cn+real(0.001635_real32, wp)+real(0.0018646949949_real32, wp)*bend**4
        br     = radius+real(0.002205_real32, wp)-real(0.014287178436_real32, wp)*bend**4
        gamma  = gamma+real(0.0105990601023_real32, wp)*bend**16
        cosine = cos(gamma)
        path   = 0.0_wp
        do j = 0, 4
            path = path+fit(264+j)*cosine**j
        enddo
        offset = br-path; shift = 0.0_wp
        do i = 0, 2
            do j = 0, 2
                shift = shift+fit(269+3*i+j)*offset**i*cosine**j
            enddo
        enddo
        br         = br+shift*exp(-(real(0.6_real32, wp)*(acos(cosine)-real(3.1415927_real32, wp)))**6)
        radius_eq  = fit(253)+fit(254)*cosine+fit(255)*cosine**2+fit(256)*cosine**2*sr
        beta       = fit(257)+fit(258)*cosine+fit(259)*cosine**2
        cn_eq      = fit(260)+fit(261)*cosine+fit(262)*cosine**2
        radial(0)  = 1.0_wp; stretch(0) = 1.0_wp
        radial(1)  = 1-exp(-beta*((br-radius_eq)/radius_eq))
        stretch(1) = 1-exp(-fit(263)*((sr-cn_eq)/cn_eq))
        do i = 2, 5
            radial(i) = radial(1)**i; stretch(i) = stretch(1)**i
        enddo
        do k = 0, 6
            legendre(k) = associated_legendre_polynomial(k, 0, cosine)
        enddo
        energy = 0.0_wp
        do i = 0, 5
            do j = 0, 5
                do k = 0, 6
                    energy = energy+fit(1+42*i+7*j+k)*radial(i)*stretch(j)*legendre(k)
                enddo
            enddo
        enddo
        bend = sin(gamma)+real(0.131325005_real32, wp)*sin(2*gamma)
        energy = energy-real(1.2381427e-07_real32, wp)*(atan(15*(gamma-real(1.2_real32, wp)))+real(1.5708_real32, &
            & wp)) +1.2115228e-4_wp*bend**16
        patch = real(2.113058664103_real32, wp)+cosine*real(0.1544661511693_real32, wp)+cosine**2* &
            & real(0.9706585547594_real32, wp)
        if( energy <= 0 .or. cn <= real(1.7_real32, wp) .or. cn >= 3.5_wp .or. radius >= 7 .or. &
            (cosine <= real(0.969_real32, wp) .and. cosine > real(0.071_real32, wp) .and. &
            radius <= patch-real(0.8_real32, wp)) .or. &
            any(radius >= radius_wall .and. cosine <= cosine_wall) ) energy = 100.0_wp
        ! The correction fit receives the morphed angle and the unmorphed bond lengths.
        rc          = cn*cn_masses(2)/sum(cn_masses)
        rch         = sqrt((rc-radius)**2+2*rc*radius*(1-cosine))
        bond_cosine = (rc-radius*cosine)/max(rch, tiny(rch))-9.0e-15_wp
        energy = energy-real(4.250289e-05_real32, wp)-real(0.00027338_real32, wp) +correction(rch, cn, max(-1.0_wp, &
            & min(1.0_wp, bond_cosine)))
    end function potential_hartree

    !> @brief Add the isotopic diagonal Born-Oppenheimer and MVD1 corrections in hartree.
    pure function correction( rch, cn, cosine ) result(value)
        use chempeslib_cnh_makhnev_parameters, only: powers, dboc, dboc_d, dboc_c13, mvd1
        real(wp), intent(in) :: rch, cn, cosine
        real(wp), parameter  :: fit_length = 0.5291772_wp, wavenumbers_per_hartree = 219474.624_wp
        real(wp)             :: value, x, y, z, monomial, terms(4), hydrogen, carbon, nitrogen
        integer              :: n
        x     = rch*fit_length-1.066_wp
        y     = cn*fit_length-1.153_wp
        z     = cosine-cos(3.14159_wp)
        terms = 0.0_wp
        do n = 1, size(powers, 2)
            monomial = x**powers(1, n)*y**powers(2, n)*z**powers(3, n)
            terms    = terms+monomial*[dboc(n), dboc_d(n), dboc_c13(n), mvd1(n)]
        enddo
        hydrogen = (terms(2)-terms(1))/(1.0_wp/real(2.013553_real32, wp)-1.0_wp/real(1.007276_real32, wp))
        carbon   = (terms(3)-terms(1))/(1.0_wp/real(12.996218_real32, wp)-1.0_wp/real(11.993412_real32, wp))
        nitrogen = (terms(1)-hydrogen/real(1.007276_real32, wp)-carbon/real(11.993412_real32, wp))* &
            & real(13.995388_real32, wp)
        value = (hydrogen/1.007825032_wp+carbon/cn_masses(1)+nitrogen/cn_masses(2)+terms(4))/wavenumbers_per_hartree
    end function correction
end module chempeslib_cnh_makhnev_2018_pes

!> @brief Expose CNH_Makhnev_2018 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_cnh_makhnev_2018_pes, only: evaluate
    use chempeslib_kinds,                only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
