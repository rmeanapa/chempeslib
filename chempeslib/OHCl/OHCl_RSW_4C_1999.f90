! System:                        OHCl
! Functional form:               Triplet O + HCl modified Aguado-Paniagua expansion, RSW 4C
! Common name:                   RSW surface 4C
! Reference:                     B. Ramachandran et al., J. Chem. Phys. 111, 3862 (1999), doi:10.1063/1.480264.
! Number of derivatives:         1
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable parameters are embedded
! Notes:                         Energy zero is the separated O + HCl minimum. Fortran order is O, H, Cl.

!> @brief Evaluate O(3P) + HCl exchange on the RSW 4C surface.
module chempeslib_ohcl_rsw_4c_1999_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    ! The OH molecule parameters:
    real(wp), parameter :: p1(7) = [ 2.69104191e0_wp, -2.54552087e0_wp, 1.01791599e0_wp, -0.16343704e0_wp, &
        & 0.16981780e0_wp, 1.76758304e0_wp, 1.8269436762e0_wp ]
    ! The HCl molecule parameters:
    real(wp), parameter :: p2(7) = [ 2.69104191e0_wp, -2.54552086e0_wp, 1.01791599e0_wp, -0.16343704e0_wp, &
        & 0.16968172e0_wp, 1.43830055e0_wp, 2.4108004228e0_wp ]
    ! The ClO molecule parameters:
    real(wp), parameter :: p3(7) = [ 2.69104191e0_wp, -2.54552086e0_wp, 1.01791599e0_wp, -0.16343704e0_wp, &
        & 0.10301553e0_wp, 1.76376805e0_wp, 2.966172e0_wp ]
    real(wp), parameter :: hcl_minimum = -p2(5)*sum(p2(1:4))

    contains

    !> @brief Evaluate the 4C triplet energy and transform its radial derivatives to Cartesian gradients.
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
            call result%set(status_invalid_input, 'RSW 4C requires three distinct finite atomic positions')
        elseif( igrad < 0 .or. igrad > 1 )then
            call result%set(status_derivative_unavailable, 'RSW 4C supplies energy and first derivatives')
        endif
        if( result%failed() )then
            p = ieee_value(0.0_wp, ieee_quiet_nan); g = p(1); d = 0.0_wp
        else
            call prepare_legacy_triatomic_coordinates(x, r, jac)
            energy = vci(r(1), r(2), r(3), dr)-hcl_minimum
            call finalize_legacy_triatomic_surface(igrad, energy, dr, jac, p, g, d)
        endif
        if( present(status) ) status = result
    end subroutine evaluate

    !> @brief Evaluate the three pair terms and the 112-term polynomial in OH, HCl and the O-H-Cl angle.
    real(wp) function vci( r1, r2, r3, dr )
        implicit none
        integer, parameter :: ip(112) = [ &
            & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, &
            & 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, &
            & 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, &
            & 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, &
            & 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5, 5, 5, &
            & 5, 6, 6, 6, 6, 6, 6 ]
        integer, parameter :: jp(112) = [ &
            & 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, &
            & 4, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 2, 2, &
            & 2, 2, 2, 2, 3, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 6, 6, 1, 1, 1, &
            & 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 5, 5, 6, 1, 1, 1, &
            & 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4, 5, 1, 1, 1, 1, 2, 2, 2, 3, 3, &
            & 4, 1, 1, 1, 2, 2, 3 ]
        integer, parameter :: kp(112) = [ &
            & 0, 1, 2, 3, 4, 5, 6, 7, 0, 1, 2, 3, 4, 5, 6, 0, 1, 2, 3, 4, 5, &
            & 0, 1, 2, 3, 4, 0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 3, 4, 5, 6, 0, 1, &
            & 2, 3, 4, 5, 0, 1, 2, 3, 4, 0, 1, 2, 3, 0, 1, 2, 0, 1, 0, 1, 2, &
            & 3, 4, 5, 0, 1, 2, 3, 4, 0, 1, 2, 3, 0, 1, 2, 0, 1, 0, 0, 1, 2, &
            & 3, 4, 0, 1, 2, 3, 0, 1, 2, 0, 1, 0, 0, 1, 2, 3, 0, 1, 2, 0, 1, &
            & 0, 0, 1, 2, 0, 1, 0 ]
        real(wp), parameter :: p(112) = [ &
            & -0.870523095250e-02_wp, 0.400356765754e+00_wp, 0.303606482023e+00_wp, &
            & -0.409616357451e-03_wp, 0.948189559622e-02_wp, 0.922719829127e-01_wp, &
            & -0.109172041200e+00_wp, -0.856827066938e-01_wp, -0.355266217526e+00_wp, &
            & -0.766109767725e+00_wp, -0.829022280292e+00_wp, -0.421680942152e+00_wp, &
            & -0.752169575585e-01_wp, -0.550864446303e-01_wp, -0.117573103101e-01_wp, &
            &  0.406581482956e+00_wp, 0.573698082811e+00_wp, 0.494427437923e+00_wp, &
            &  0.233362243972e+00_wp, 0.492650558830e-01_wp, 0.113892625246e-01_wp, &
            & -0.154676093992e+00_wp, -0.241386442954e+00_wp, -0.140669466432e+00_wp, &
            & -0.320022622696e-01_wp, -0.239946585190e-02_wp, 0.188972654546e-01_wp, &
            &  0.538893604152e-01_wp, 0.248300149748e-01_wp, 0.105621190160e-02_wp, &
            &  0.347842352143e-03_wp, -0.471075369050e-02_wp, -0.215729831360e-02_wp, &
            &  0.366892972667e+00_wp, -0.111568553643e+01_wp, -0.585326502872e+00_wp, &
            &  0.679897165818e-01_wp, 0.153756984419e+00_wp, -0.817992778908e-01_wp, &
            & -0.176704322921e-01_wp, 0.364219704804e+00_wp, 0.118505974406e+01_wp, &
            &  0.870141697306e+00_wp, 0.266833715563e+00_wp, -0.838634251257e-01_wp, &
            & -0.149998633272e-01_wp, -0.501293198269e+00_wp, -0.441461978966e+00_wp, &
            & -0.296168161587e+00_wp, -0.139033873742e+00_wp, -0.125459008043e-01_wp, &
            &  0.140717672318e+00_wp, 0.104051824434e+00_wp, 0.250285055267e-01_wp, &
            &  0.107234607521e-01_wp, 0.180180457716e-02_wp, -0.208449947438e-01_wp, &
            & -0.364825637734e-03_wp, -0.396159835158e-02_wp, 0.163634086994e-02_wp, &
            & -0.812935356520e+00_wp, 0.104768770128e+01_wp, 0.300318825328e+00_wp, &
            & -0.589953284070e-01_wp, -0.871636548717e-01_wp, 0.221940814313e-01_wp, &
            &  0.192735280683e+00_wp, -0.996266495093e+00_wp, -0.397756630609e+00_wp, &
            & -0.871782035648e-01_wp, 0.211001010218e-01_wp, 0.228345525656e+00_wp, &
            &  0.235376432933e+00_wp, 0.848597458792e-01_wp, 0.153550904565e-01_wp, &
            & -0.827238664103e-01_wp, -0.145618258495e-01_wp, -0.230803140781e-02_wp, &
            &  0.408746307820e-03_wp, 0.147387253989e-02_wp, 0.213510155850e-02_wp, &
            &  0.669875529913e+00_wp, -0.423548490808e+00_wp, -0.983196840777e-02_wp, &
            &  0.271724319514e-01_wp, 0.222427003967e-01_wp, -0.407102097129e+00_wp, &
            &  0.406782569876e+00_wp, 0.667630561224e-01_wp, 0.162137391173e-01_wp, &
            &  0.137598057033e-01_wp, -0.787804704261e-01_wp, -0.106508547645e-01_wp, &
            &  0.233008904857e-01_wp, 0.674772493425e-03_wp, -0.371085846306e-02_wp, &
            & -0.234889374566e+00_wp, 0.722967890636e-01_wp, -0.221679107703e-01_wp, &
            & -0.362591104822e-02_wp, 0.174426632527e+00_wp, -0.730342398552e-01_wp, &
            &  0.803320640414e-03_wp, -0.332360049130e-01_wp, 0.106662543758e-01_wp, &
            &  0.141898236904e-02_wp, 0.293726812253e-01_wp, -0.386746784948e-02_wp, &
            &  0.277622976556e-02_wp, -0.215729949344e-01_wp, 0.419154763367e-02_wp, &
            &  0.362797649049e-02_wp ]
        real(wp), parameter   :: b1  = 0.132568728000e+01_wp
        real(wp), parameter   :: re1 = 0.182694367620e+01_wp
        real(wp), parameter   :: b2  = 0.107872541250e+01_wp
        real(wp), parameter   :: re2 = 0.241080042280e+01_wp
        real(wp), intent(in)  :: r1, r2, r3
        real(wp), intent(out) :: dr(3)
        real(wp)              :: dt1, dt2, dz(3), base, angular
        real(wp)              :: xp(0:7), yp(0:7), zp(0:7), dzp(0:7)
        real(wp)              :: term, x, y, z
        integer               :: i, n
        ! Diatomic potentials (and derivatives):
        vci = diat(1, r1, dr(1))
        vci = vci+diat(2, r2, dr(2))
        vci = vci+diat(3, r3, dr(3))
        ! Coordinates for expanding the three-body potential [coordinates of
        ! Aguado and Paniagua with a minor modification, Ref. J. Chem. Phys.
        ! 96, 1265 (1990)]:
        x     = r1 * exp( -b1 * ( r1 - re1 ) )
        y     = r2 * exp( -b2 * ( r2 - re2 ) )
        z     = min(1.0_wp, max(-1.0_wp, (r1*r1+r2*r2-r3*r3)/(2.0_wp*r1*r2)))
        dz    = [1.0_wp/r2-z/r1, 1.0_wp/r1-z/r2, -r3/(r1*r2)]
        dt1   = ( 1.e0_wp/r1-b1 )
        dt2   = ( 1.e0_wp/r2-b2 )
        xp(0) = 1.e0_wp
        yp(0) = 1.e0_wp
        zp(0) = 1.e0_wp; dzp(0) = 0.0_wp
        do i = 1, 7
            xp(i)  = xp(i-1) * x
            yp(i)  = yp(i-1) * y
            dzp(i) = i*zp(i-1)
            zp(i)  = zp(i-1) * z
        enddo
        ! Compute the potential:
        do n = 1, 112
            base    = p(n)*xp(ip(n))*yp(jp(n))
            term    = base*zp(kp(n))
            angular = base*dzp(kp(n))
            vci     = vci+term
            dr      = dr+angular*dz
            dr(1)   = dr(1)+term*ip(n)*dt1
            dr(2)   = dr(2)+term*jp(n)*dt2
        enddo
    end function vci

    !> @brief Evaluate the fitted OH, HCl or ClO potential and its radial derivative.
    real(wp) function diat( id, r, dr )
        implicit none
        integer, intent(in)   :: id
        real(wp), intent(in)  :: r
        real(wp), intent(out) :: dr
        real(wp)              :: term, x
        integer               :: i
        diat = 0.e0_wp
        dr   = 0.e0_wp
        if( id == 1 )then
            ! Diatomic potential function of OH
            x = exp( -p1(6) * ( r - p1(7) ) )
            do i = 1, 4
                term = p1(i) * ( x**i )
                diat = diat + term
                dr   = dr + real(i, wp)*term
            enddo
            diat = -p1(5) * diat
            dr   = p1(5) * p1(6) * dr
        elseif( id == 2 )then
            ! Diatomic potential function of HCl
            x = exp(-p2(6)*(r-p2(7)))
            do i = 1, 4
                term = p2(i) * ( x**i )
                diat = diat + term
                dr   = dr + real(i, wp)*term
            enddo
            diat = -p2(5) * diat
            dr   = p2(5) * p2(6) * dr
        elseif( id == 3 )then
            ! Diatomic potential function of ClO
            x    = exp( -0.5e0_wp * p3(6) * ( r - p3(7) ) )
            term = p3(2) * ( x**2 ) + p3(4) * ( x**4 )
            dr   = 2.0e0_wp * p3(2) * ( x**2 ) + 4.0e0_wp * p3(4) * ( x**4 )
            diat = -p3(5) * term
            dr   = 0.5e0_wp * p3(5) * p3(6) * dr
        endif
    end function diat
end module chempeslib_ohcl_rsw_4c_1999_pes

!> @brief Expose OHCl_RSW_4C_1999 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_ohcl_rsw_4c_1999_pes, only: evaluate
    use chempeslib_kinds,                only: wp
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
