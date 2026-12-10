! System:                        LiFH
! Functional form:               Aguado-Paniagua three-body expansion and three pair potentials
! Common name:                   LiHF_AP
! Reference:                     IIT Kanpur, N. Sathyamurthy potential energy surface collection, LiHF_AP.f
! Number of derivatives:         1
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     author coefficients embedded at build time
! Notes:                         Cartesian order Li,F,H. The released zero is Li + HF at equilibrium.

!> @brief Evaluate Li + HF hydrogen displacement on the released single-state AP surface.
module chempeslib_lifh_ap_iitk_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate

    contains

    !> @brief Evaluate the Li + HF ground-state energy and transform its radial derivatives to Cartesian gradients.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_geometry,             only: all_pair_distances
        use chempeslib_internal_coordinates, only: prepare_legacy_triatomic_coordinates, finalize_legacy_triatomic_surface
        use chempeslib_status,               only: chempeslib_status_t, status_invalid_input, status_derivative_unavailable
        use, intrinsic :: ieee_arithmetic,   only: ieee_is_finite, ieee_value, ieee_quiet_nan
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t), intent(out), optional :: status
        type(chempeslib_status_t) :: result
        real(wp) :: r(3), jac(3,9), dr(3), energy
        call all_pair_distances(x, r)
        if( .not.all(ieee_is_finite(x)) .or. minval(r) <= tiny(1.0_wp) )then
            call result%set(status_invalid_input, 'LiFH AP requires three distinct finite atomic positions')
        elseif( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'LiFH AP supplies energy and first derivatives')
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = 0.0_wp
        else
            call prepare_legacy_triatomic_coordinates(x, r, jac)
            call radial_fit(r, energy, dr)
            call finalize_legacy_triatomic_surface(igrad, energy, dr, jac, p, g, d)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Combine LiF, FH and LiH pair curves with the damped seventh-degree three-body polynomial.
    pure subroutine radial_fit( r, energy, gradient )
        use chempeslib_lifh_ap_parameters, only: cf0, cf1, cf2, cf3, alfa, beta, decay, coef, powers
        real(wp), intent(in)  :: r(3)
        real(wp), intent(out) :: energy, gradient(3)
        real(wp)              :: repulsion(3), rho(3), damp(3), polynomial(0:6,3), dpoly(3), term
        integer               :: i, j, k, exponent(3)
        damp            = exp(-beta*r); rho = r*damp
        repulsion       = cf0*exp(-alfa*r)/r
        energy          = 0.201791344_wp+sum(repulsion+rho*(cf1+rho*(cf2+rho*cf3)))
        gradient        = -repulsion*(alfa+1/r)+damp*(1-beta*r)*(cf1+rho*(2*cf2+3*cf3*rho))
        damp            = exp(-decay*r); rho = r*damp
        polynomial(0,:) = 1.0_wp
        do i = 1, 6
            polynomial(i,:) = polynomial(i-1,:)*rho
        enddo
        dpoly = 0.0_wp
        do i = 1, size(coef)
            exponent = powers(:, i)
            energy   = energy+coef(i)*polynomial(exponent(1),1)*polynomial(exponent(2),2)*polynomial(exponent(3),3)
            do j = 1, 3
                if( exponent(j) == 0 ) cycle
                term = coef(i)*exponent(j)
                do k = 1, 3
                    term = term*polynomial(exponent(k)-merge(1, 0, j==k),k)
                enddo
                dpoly(j) = dpoly(j)+term
            enddo
        enddo
        gradient = gradient+dpoly*damp*(1-decay*r)
    end subroutine radial_fit
end module chempeslib_lifh_ap_iitk_pes

!> @brief Expose LiFH_AP_IITK through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_lifh_ap_iitk_pes, only: evaluate
    use chempeslib_kinds,            only: wp
    implicit none
    integer, parameter    :: natoms  = 3
    integer, parameter    :: nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates)
    real(wp), intent(out) :: g(nstates,natoms,3)
    real(wp), intent(out) :: d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
