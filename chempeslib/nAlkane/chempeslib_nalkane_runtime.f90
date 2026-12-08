! System:                        CnH(2n+2), n = 4 to 30
! Functional form:               Transferable many-body permutationally invariant polynomial
! Common name:                   Transferable n-alkane MB-PIP
! Reference:                     C. Qu et al., J. Chem. Theory Comput. 20, 9339 (2024)
! Number of derivatives:         0
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     variable-atom PES
! Data file:                     none; immutable released coefficients are embedded
! Notes:                         Trained on n-tetradecane and transferable across linear alkanes.

!> @brief Evaluate the transferable n-alkane many-body polynomial expansion.
module chempeslib_nalkane_runtime
    use chempeslib_kinds,              only: wp
    use chempeslib_nalkane_bemsa2,     only: pot2b
    use chempeslib_nalkane_bemsa3,     only: emsav3
    use chempeslib_nalkane_bemsa21,    only: emsav21
    use chempeslib_nalkane_bemsa4,     only: emsav4
    use chempeslib_nalkane_bemsa31,    only: emsav31
    use chempeslib_nalkane_bemsa22,    only: emsav22
    use chempeslib_nalkane_parameters, only: coef => nalkane_coefficients
    implicit none
    private
    public :: nalkane_energy
    integer, parameter  :: np2   = 10, np3 = 32, np21 = 78
    integer, parameter  :: np4   = 40, np31 = 115, np22 = 174
    real(wp), parameter :: r2i   = 8.5_wp/0.5291772083_wp
    real(wp), parameter :: r2f   = 9.5_wp/0.5291772083_wp
    real(wp), parameter :: r3i   = 6.5_wp/0.5291772083_wp
    real(wp), parameter :: r3f   = 7.5_wp/0.5291772083_wp
    real(wp), parameter :: r4i   = 4.5_wp/0.5291772083_wp
    real(wp), parameter :: r4f   = 5.5_wp/0.5291772083_wp
    real(wp), parameter :: a_cc  = 2.5_wp, a_ch = 2.5_wp, a_hh = 2.5_wp
    real(wp), parameter :: a_c3  = 1.8_wp, a_c2h = 1.8_wp, a_h2c = 1.8_wp, a_h3 = 1.8_wp
    real(wp), parameter :: a_c4  = 1.2_wp, a_c3h = 1.2_wp, a_c2h2 = 1.2_wp
    real(wp), parameter :: a_h3c = 1.2_wp, a_h4 = 1.2_wp

    contains

    !> @brief Return the smooth many-body cutoff between its inner and outer radii.
    subroutine switching_value( s, r, ri, rf )
        real(wp), intent(out) :: s
        real(wp), intent(in)  :: r, ri, rf
        real(wp)              :: ra, ra2, ra3
        ra  = (r-ri)/(rf-ri)
        ra2 = ra*ra
        ra3 = ra2*ra
        s   = 10.0_wp*ra3-15.0_wp*ra*ra3+6.0_wp*ra3*ra2
        s   = 1.0_wp-s
    end subroutine switching_value

    !> @brief Evaluate nalkane_energy.
    subroutine nalkane_energy( x1d, nc, nh, pot )
        real(wp), intent(in)  :: x1d(:)
        real(wp), intent(out) :: pot
        real(wp)              :: x(3,size(x1d)/3)
        real(wp)              :: rint(size(x1d)/3,size(x1d)/3), morse3(3), morse4(6)
        integer               :: j, k, l, m, istart, iend, natm
        real(wp)              :: vt, s, rmax
        integer, intent(in)   :: nc, nh
        natm = size(x1d)/3
        do j=1, natm
            x(:,j) = x1d(3*j-2:3*j)
        enddo
        do j=1, natm-1
            do k=j+1, natm
                rint(j,k) = norm2(x(:,j)-x(:,k))
                rint(k,j) = rint(j,k)
            enddo
        enddo
        pot    = -37.8519753684_wp*real(nc, wp) - 0.501257936933_wp*real(nh, wp)
        istart = 1
        iend   = np2+istart-1
        do j=1, nc-1
            do k=j+1, nc
                if( rint(j,k) > r2f ) cycle
                vt = pot2b(rint(j,k), a_cc, coef(istart:iend))
                if( rint(j,k) > r2i )then
                    call switching_value(s, rint(j,k), r2i, r2f)
                    pot = pot + vt*s
                else
                    pot = pot + vt
                endif
            enddo
        enddo
        istart = istart+np2
        iend   = iend+np2
        do j=1, nc
            do k=nc+1, natm
                if( rint(j,k) > r2f ) cycle
                vt = pot2b(rint(j,k), a_ch, coef(istart:iend))
                if( rint(j,k) > r2i )then
                    call switching_value(s, rint(j,k), r2i, r2f)
                    pot = pot + vt*s
                else
                    pot = pot + vt
                endif
            enddo
        enddo
        istart = istart+np2
        iend   = iend+np2
        do j=nc+1, natm-1
            do k=j+1, natm
                if( rint(j,k) > r2f ) cycle
                vt = pot2b(rint(j,k), a_hh, coef(istart:iend))
                if( rint(j,k) > r2i )then
                    call switching_value(s, rint(j,k), r2i, r2f)
                    pot = pot + vt*s
                else
                    pot = pot + vt
                endif
            enddo
        enddo
        istart = istart+np2
        iend   = iend+np3
        do j=1, nc-2
            do k=j+1, nc-1
                if( rint(j,k) > r3f ) cycle
                morse3(1) = exp(-rint(j,k) / a_c3)
                do l=k+1, nc
                    if( rint(j,l) > r3f .or. rint(k,l) > r3f ) cycle
                    morse3(2) = exp(-rint(j,l) / a_c3)
                    morse3(3) = exp(-rint(k,l) / a_c3)
                    vt        = emsav3(morse3, coef(istart:iend))
                    rmax      = max(rint(j,k), rint(j,l), rint(k,l))
                    if( rmax > r3i )then
                        call switching_value(s, rmax, r3i, r3f)
                        pot = pot + vt*s
                    else
                        pot = pot + vt
                    endif
                enddo
            enddo
        enddo
        istart = istart+np3
        iend   = iend+np21
        do j=1, nc-1
            do k=j+1, nc
                if( rint(j,k) > r3f ) cycle
                morse3(1) = exp(-rint(j,k) / a_c2h)
                do l=nc+1, natm
                    if( rint(j,l) > r3f .or. rint(k,l) > r3f ) cycle
                    morse3(2) = exp(-rint(j,l) / a_c2h)
                    morse3(3) = exp(-rint(k,l) / a_c2h)
                    vt        = emsav21(morse3, coef(istart:iend))
                    rmax      = max(rint(j,k), rint(j,l), rint(k,l))
                    if( rmax > r3i )then
                        call switching_value(s, rmax, r3i, r3f)
                        pot = pot + vt*s
                    else
                        pot = pot + vt
                    endif
                enddo
            enddo
        enddo
        istart = istart+np21
        iend   = iend+np21
        do j=nc+1, natm-1
            do k=j+1, natm
                if( rint(j,k) > r3f ) cycle
                morse3(1) = exp(-rint(j,k) / a_h2c)
                do l=1, nc
                    if( rint(j,l) > r3f .or. rint(k,l) > r3f ) cycle
                    morse3(2) = exp(-rint(j,l) / a_h2c)
                    morse3(3) = exp(-rint(k,l) / a_h2c)
                    vt        = emsav21(morse3, coef(istart:iend))
                    rmax      = max(rint(j,k), rint(j,l), rint(k,l))
                    if( rmax > r3i )then
                        call switching_value(s, rmax, r3i, r3f)
                        pot = pot + vt*s
                    else
                        pot = pot + vt
                    endif
                enddo
            enddo
        enddo
        istart = istart+np21
        iend   = iend+np3
        do j=nc+1, natm-2
            do k=j+1, natm-1
                if( rint(j,k) > r3f ) cycle
                morse3(1) = exp(-rint(j,k) / a_h3)
                do l=k+1, natm
                    if( rint(j,l) > r3f .or. rint(k,l) > r3f ) cycle
                    morse3(2) = exp(-rint(j,l) / a_h3)
                    morse3(3) = exp(-rint(k,l) / a_h3)
                    vt        = emsav3(morse3, coef(istart:iend))
                    rmax      = max(rint(j,k), rint(j,l), rint(k,l))
                    if( rmax > r3i )then
                        call switching_value(s, rmax, r3i, r3f)
                        pot = pot + vt*s
                    else
                        pot = pot + vt
                    endif
                enddo
            enddo
        enddo
        istart = istart+np3
        iend   = iend+np4
        do j=1, nc-3
            do k=j+1, nc-2
                if( rint(j,k) > r4f ) cycle
                morse4(1) = exp(-rint(j,k) / a_c4)
                do l=k+1, nc-1
                    if( rint(j,l) > r4f .or. rint(k,l) > r4f ) cycle
                    morse4(2) = exp(-rint(j,l) / a_c4)
                    morse4(4) = exp(-rint(k,l) / a_c4)
                    do m=l+1, nc
                        if( rint(j,m) > r4f .or. rint(k,m) > r4f .or. rint(l,m) > r4f ) cycle
                        morse4(3) = exp(-rint(j,m) / a_c4)
                        morse4(5) = exp(-rint(k,m) / a_c4)
                        morse4(6) = exp(-rint(l,m) / a_c4)
                        vt        = emsav4(morse4, coef(istart:iend))
                        rmax      = max(rint(j,k), rint(j,l), rint(k,l), rint(j,m), rint(k,m), rint(l,m))
                        if( rmax > r4i )then
                            call switching_value(s, rmax, r4i, r4f)
                            pot = pot + vt*s
                        else
                            pot = pot + vt
                        endif
                    enddo
                enddo
            enddo
        enddo
        istart = istart+np4
        iend   = iend+np31
        do j=1, nc-2
            do k=j+1, nc-1
                if( rint(j,k) > r4f ) cycle
                morse4(1) = exp(-rint(j,k) / a_c3h)
                do l=k+1, nc
                    if( rint(j,l) > r4f .or. rint(k,l) > r4f ) cycle
                    morse4(2) = exp(-rint(j,l) / a_c3h)
                    morse4(4) = exp(-rint(k,l) / a_c3h)
                    do m=nc+1, natm
                        if( rint(j,m) > r4f .or. rint(k,m) > r4f .or. rint(l,m) > r4f ) cycle
                        morse4(3) = exp(-rint(j,m) / a_c3h)
                        morse4(5) = exp(-rint(k,m) / a_c3h)
                        morse4(6) = exp(-rint(l,m) / a_c3h)
                        vt        = emsav31(morse4, coef(istart:iend))
                        rmax      = max(rint(j,k), rint(j,l), rint(k,l), rint(j,m), rint(k,m), rint(l,m))
                        if( rmax > r4i )then
                            call switching_value(s, rmax, r4i, r4f)
                            pot = pot + vt*s
                        else
                            pot = pot + vt
                        endif
                    enddo
                enddo
            enddo
        enddo
        istart = istart+np31
        iend   = iend+np22
        do j=1, nc-1
            do k=j+1, nc
                if( rint(j,k) > r4f ) cycle
                morse4(1) = exp(-rint(j,k) / a_c2h2)
                do l=nc+1, natm-1
                    if( rint(j,l) > r4f .or. rint(k,l) > r4f ) cycle
                    morse4(2) = exp(-rint(j,l) / a_c2h2)
                    morse4(4) = exp(-rint(k,l) / a_c2h2)
                    do m=l+1, natm
                        if( rint(j,m) > r4f .or. rint(k,m) > r4f .or. rint(l,m) > r4f ) cycle
                        morse4(3) = exp(-rint(j,m) / a_c2h2)
                        morse4(5) = exp(-rint(k,m) / a_c2h2)
                        morse4(6) = exp(-rint(l,m) / a_c2h2)
                        vt        = emsav22(morse4, coef(istart:iend))
                        rmax      = max(rint(j,k), rint(j,l), rint(k,l), rint(j,m), rint(k,m), rint(l,m))
                        if( rmax > r4i )then
                            call switching_value(s, rmax, r4i, r4f)
                            pot = pot + vt*s
                        else
                            pot = pot + vt
                        endif
                    enddo
                enddo
            enddo
        enddo
        istart = istart+np22
        iend   = iend+np31
        do j=nc+1, natm-2
            do k=j+1, natm-1
                if( rint(j,k) > r4f ) cycle
                morse4(1) = exp(-rint(j,k) / a_h3c)
                do l=k+1, natm
                    if( rint(j,l) > r4f .or. rint(k,l) > r4f ) cycle
                    morse4(2) = exp(-rint(j,l) / a_h3c)
                    morse4(4) = exp(-rint(k,l) / a_h3c)
                    do m=1, nc
                        if( rint(j,m) > r4f .or. rint(k,m) > r4f .or. rint(l,m) > r4f ) cycle
                        morse4(3) = exp(-rint(j,m) / a_h3c)
                        morse4(5) = exp(-rint(k,m) / a_h3c)
                        morse4(6) = exp(-rint(l,m) / a_h3c)
                        vt        = emsav31(morse4, coef(istart:iend))
                        rmax      = max(rint(j,k), rint(j,l), rint(k,l), rint(j,m), rint(k,m), rint(l,m))
                        if( rmax > r4i )then
                            call switching_value(s, rmax, r4i, r4f)
                            pot = pot + vt*s
                        else
                            pot = pot + vt
                        endif
                    enddo
                enddo
            enddo
        enddo
        istart = istart+np31
        iend   = iend+np4
        do j=nc+1, natm-3
            do k=j+1, natm-2
                if( rint(j,k) > r4f ) cycle
                morse4(1) = exp(-rint(j,k) / a_h4)
                do l=k+1, natm-1
                    if( rint(j,l) > r4f .or. rint(k,l) > r4f ) cycle
                    morse4(2) = exp(-rint(j,l) / a_h4)
                    morse4(4) = exp(-rint(k,l) / a_h4)
                    do m=l+1, natm
                        if( rint(j,m) > r4f .or. rint(k,m) > r4f .or. rint(l,m) > r4f ) cycle
                        morse4(3) = exp(-rint(j,m) / a_h4)
                        morse4(5) = exp(-rint(k,m) / a_h4)
                        morse4(6) = exp(-rint(l,m) / a_h4)
                        vt        = emsav4(morse4, coef(istart:iend))
                        rmax      = max(rint(j,k), rint(j,l), rint(k,l), rint(j,m), rint(k,m), rint(l,m))
                        if( rmax > r4i )then
                            call switching_value(s, rmax, r4i, r4f)
                            pot = pot + vt*s
                        else
                            pot = pot + vt
                        endif
                    enddo
                enddo
            enddo
        enddo
    end subroutine nalkane_energy
end module chempeslib_nalkane_runtime
