!> @brief Evaluate immutable reproducing-kernel Hilbert-space fits.
module chempeslib_rkhs
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_ts2_rp25_2d
    public :: evaluate_ts2_rp2_3d
    public :: evaluate_ts2_rp2_fast_3d
    public :: evaluate_ts2_rp26_3d
    public :: evaluate_ts2_rp24_rp26_fast_3d
    public :: add_compensated
    public :: rkhs_lookup_index_3d
    public :: reciprocal_power_n2
    public :: reciprocal_power_n2_m5
    public :: reciprocal_power_n3
    public :: reciprocal_power_n3_derivative

    contains

    !> @brief Evaluate a 3D TS2/RP2 RKHS with selectable radial decay powers from immutable fast lookup sums.
    pure subroutine evaluate_ts2_rp2_fast_3d( point, lookup_sums, first_decay_power, second_decay_power, value )
        real(wp), intent(in)  :: point(3), lookup_sums(:)
        integer, intent(in)   :: first_decay_power, second_decay_power
        real(wp), intent(out) :: value
        real(wp)              :: gamma_new(size(lookup_sums)), gamma_old(size(lookup_sums))
        integer               :: first_index, first_mode, new_index, old_index
        integer               :: second_index, second_mode, third_index
        gamma_old = lookup_sums
        gamma_new = gamma_old
        do first_index=1, 3
            do second_index=1, 2
                do first_mode=0, 1
                    do second_mode=0, 1
                        new_index            = sigma_index_2d(first_index, second_index, first_mode, second_mode)
                        gamma_new(new_index) = 0.0_wp
                        do third_index=1, 2
                            old_index = sigma_index_3d(first_index, second_index, third_index, first_mode, &
                                & second_mode, 0)
                            gamma_new(new_index) = gamma_new(new_index)+gamma_old(old_index)* reciprocal_f3(point(3), &
                                & third_index, second_decay_power)
                            old_index = sigma_index_3d(first_index, second_index, third_index, first_mode, &
                                & second_mode, 1)
                            gamma_new(new_index) = gamma_new(new_index)+gamma_old(old_index)* reciprocal_f2(point(3), &
                                & third_index)
                        enddo
                    enddo
                enddo
            enddo
        enddo
        gamma_old(1:24) = gamma_new(1:24)
        do first_index=1, 3
            do first_mode=0, 1
                new_index            = sigma_index_1d(first_index, first_mode)
                gamma_new(new_index) = 0.0_wp
                do second_index=1, 2
                    old_index = sigma_index_2d(first_index, second_index, first_mode, 0)
                    gamma_new(new_index) = gamma_new(new_index)+gamma_old(old_index)* reciprocal_f3(point(2), &
                        & second_index, first_decay_power)
                    old_index = sigma_index_2d(first_index, second_index, first_mode, 1)
                    gamma_new(new_index) = gamma_new(new_index)+gamma_old(old_index)* reciprocal_f2(point(2), &
                        & second_index)
                enddo
            enddo
        enddo
        value = 0.0_wp
        do first_index=1, 3
            value = value+gamma_new(sigma_index_1d(first_index, 0))*taylor_f3(point(1), first_index) + &
                & gamma_new(sigma_index_1d(first_index, 1))*taylor_f2(point(1), first_index)
        enddo
    end subroutine evaluate_ts2_rp2_fast_3d

    !> @brief Evaluate the historical TS2/RP2-m4/RP2-m6 fast RKHS specialization.
    pure subroutine evaluate_ts2_rp24_rp26_fast_3d( point, lookup_sums, value )
        real(wp), intent(in)  :: point(3), lookup_sums(:)
        real(wp), intent(out) :: value
        call evaluate_ts2_rp2_fast_3d(point, lookup_sums, 4, 6, value)
    end subroutine evaluate_ts2_rp24_rp26_fast_3d

    !> @brief Return the flattened fast-RKHS lookup column for a three-dimensional point.
    pure integer function rkhs_lookup_index_3d( point, first_grid, second_grid, third_grid ) result(index)
        real(wp), intent(in) :: point(3), first_grid(:), second_grid(:), third_grid(:)
        integer              :: z(3)
        z(1)  = lower_grid_index(first_grid, point(1))
        z(2)  = lower_grid_index(second_grid, point(2))
        z(3)  = lower_grid_index(third_grid, point(3))
        index = z(3)+1+z(2)*(size(third_grid)+1) + z(1)*(size(third_grid)+1)*(size(second_grid)+1)
    end function rkhs_lookup_index_3d

    !> @brief Return the lower bracketing grid index, including zero and upper sentinels.
    pure integer function lower_grid_index( grid, value ) result(index)
        real(wp), intent(in) :: grid(:), value
        integer              :: left, middle, right
        if( value < grid(1) )then
            index = 0
            return
        elseif( value > grid(size(grid)) )then
            index = size(grid)
            return
        endif
        left = 1; right = size(grid)
        do while( left <= right )
            middle = (left+right)/2
            if( grid(middle) > value )then
                right = middle-1
            else
                left = middle+1
            endif
        enddo
        index = (left+right)/2
    end function lower_grid_index

    !> @brief Map one fixed fast-RKHS mode and kernel index to its lookup row.
    pure integer function sigma_index_1d( first_index, first_mode ) result(index)
        integer, intent(in) :: first_index, first_mode
        index = 2*first_index-first_mode
    end function sigma_index_1d

    !> @brief Map two fixed fast-RKHS dimensions to their lookup row.
    pure integer function sigma_index_2d( first_index, second_index, first_mode, second_mode ) result(index)
        integer, intent(in) :: first_index, second_index, first_mode, second_mode
        index = sigma_index_1d(first_index, first_mode)+(2*second_index-second_mode-1)*6
    end function sigma_index_2d

    !> @brief Map three fixed fast-RKHS dimensions to their lookup row.
    pure integer function sigma_index_3d( first_index, second_index, third_index, first_mode, second_mode, &
            & third_mode ) result(index)
        integer, intent(in) :: first_index, second_index, third_index, first_mode, second_mode, third_mode
        index = sigma_index_2d(first_index, second_index, first_mode, second_mode) + (2*third_index-third_mode-1)*24
    end function sigma_index_3d

    !> @brief Return an n=2 reciprocal-power f2 basis value.
    pure real(wp) function reciprocal_f2( value, index ) result(basis)
        real(wp), intent(in) :: value
        integer, intent(in)  :: index
        if( index == 1 )then
            basis = 1.0_wp
        else
            basis = value
        endif
    end function reciprocal_f2

    !> @brief Return an n=2 reciprocal-power f3 basis value.
    pure real(wp) function reciprocal_f3( value, index, decay_power ) result(basis)
        real(wp), intent(in) :: value
        integer, intent(in)  :: index, decay_power
        basis = value**(-decay_power-index)
    end function reciprocal_f3

    !> @brief Return a Taylor-spline n=2 f2 basis value.
    pure real(wp) function taylor_f2( value, index ) result(basis)
        real(wp), intent(in) :: value
        integer, intent(in)  :: index
        select case( index )
        case( 1 ); basis = value**3-1.5_wp
        case( 2 ); basis = value
        case default; basis = value**2
        end select
    end function taylor_f2

    !> @brief Return a Taylor-spline n=2 f3 basis value.
    pure real(wp) function taylor_f3( value, index ) result(basis)
        real(wp), intent(in) :: value
        integer, intent(in)  :: index
        if( index == 1 )then
            basis = 1.0_wp
        else
            basis = value
        endif
    end function taylor_f3

    !> @brief Evaluate a 2D order-two Taylor-spline/reciprocal-power RKHS.
    pure subroutine evaluate_ts2_rp25_2d( point, angular_grid, radial_grid, coefficients, value )
        real(wp), intent(in)  :: point(2), angular_grid(:), radial_grid(:), coefficients(:)
        real(wp), intent(out) :: value
        real(wp)              :: angular_kernel(size(angular_grid)), correction(1), partial(1)
        real(wp)              :: radial_kernel(size(radial_grid)), term(1)
        integer               :: angular_index, coefficient_index, radial_index
        do angular_index=1, size(angular_grid)
            angular_kernel(angular_index) = taylor_spline_n2(point(1), angular_grid(angular_index))
        enddo
        do radial_index=1, size(radial_grid)
            radial_kernel(radial_index) = reciprocal_power_n2_m5(point(2), radial_grid(radial_index))
        enddo
        partial = 0.0_wp; correction = 0.0_wp; coefficient_index = 0
        do angular_index=1, size(angular_grid)
            do radial_index=1, size(radial_grid)
                coefficient_index = coefficient_index+1
                term(1)           = coefficients(coefficient_index)*angular_kernel(angular_index)* &
                    & radial_kernel(radial_index)
                call add_compensated(term, partial, correction)
            enddo
        enddo
        value = partial(1)+correction(1)
    end subroutine evaluate_ts2_rp25_2d

    !> @brief Evaluate a 3D Taylor-spline/reciprocal-power tensor-product RKHS.
    pure subroutine evaluate_ts2_rp2_3d( point, angular_grid, first_radial_grid, second_radial_grid, &
            coefficients, first_decay_power, second_decay_power, value, derivative, compensated )
        real(wp), intent(in)          :: point(3), angular_grid(:), first_radial_grid(:), second_radial_grid(:)
        real(wp), intent(in)          :: coefficients(:)
        integer, intent(in)           :: first_decay_power, second_decay_power
        real(wp), intent(out)         :: value, derivative(3)
        logical, intent(in), optional :: compensated
        real(wp)                      :: angular_kernel(size(angular_grid)), angular_derivative(size(angular_grid))
        real(wp)                      :: first_kernel(size(first_radial_grid)), first_derivative(size(first_radial_grid))
        real(wp)                      :: second_kernel(size(second_radial_grid)), second_derivative(size(second_radial_grid))
        real(wp)                      :: correction(4), partial(4), term(4)
        logical                       :: use_compensation
        integer                       :: coefficient_index, first_index, second_index, third_index
        do first_index=1, size(angular_grid)
            angular_kernel(first_index)     = taylor_spline_n2(point(1), angular_grid(first_index))
            angular_derivative(first_index) = taylor_spline_n2_derivative(point(1), angular_grid(first_index))
        enddo
        do second_index=1, size(first_radial_grid)
            first_kernel(second_index) = reciprocal_power_n2(point(2), first_radial_grid(second_index), &
                & first_decay_power)
            first_derivative(second_index) = reciprocal_power_n2_derivative(point(2), first_radial_grid(second_index), &
                & first_decay_power)
        enddo
        do third_index=1, size(second_radial_grid)
            second_kernel(third_index) = reciprocal_power_n2(point(3), second_radial_grid(third_index), &
                & second_decay_power)
            second_derivative(third_index) = reciprocal_power_n2_derivative(point(3), second_radial_grid(third_index), &
                & second_decay_power)
        enddo
        use_compensation = .true.
        if( present(compensated) ) use_compensation = compensated
        partial = 0.0_wp; correction = 0.0_wp; coefficient_index = 0
        do first_index=1, size(angular_grid)
            do second_index=1, size(first_radial_grid)
                do third_index=1, size(second_radial_grid)
                    coefficient_index = coefficient_index+1
                    term(1) = coefficients(coefficient_index)*angular_kernel(first_index)*first_kernel(second_index)* &
                        & second_kernel(third_index)
                    term(2) = coefficients(coefficient_index)*angular_derivative(first_index)* &
                        & first_kernel(second_index)*second_kernel(third_index)
                    term(3) = coefficients(coefficient_index)*angular_kernel(first_index)* &
                        & first_derivative(second_index)*second_kernel(third_index)
                    term(4) = coefficients(coefficient_index)*angular_kernel(first_index)*first_kernel(second_index)* &
                        & second_derivative(third_index)
                    if( use_compensation )then
                        call add_compensated(term, partial, correction)
                    else
                        partial = partial+term
                    endif
                enddo
            enddo
        enddo
        value      = partial(1)+correction(1)
        derivative = partial(2:4)+correction(2:4)
    end subroutine evaluate_ts2_rp2_3d

    !> @brief Evaluate a 3D tensor-product RKHS and its first derivatives.
    pure subroutine evaluate_ts2_rp26_3d( point, angular_grid, first_radial_grid, second_radial_grid, &
            coefficients, value, derivative )
        real(wp), intent(in)  :: point(3), angular_grid(:), first_radial_grid(:), second_radial_grid(:)
        real(wp), intent(in)  :: coefficients(:)
        real(wp), intent(out) :: value, derivative(3)
        real(wp)              :: angular_kernel(size(angular_grid)), angular_derivative(size(angular_grid))
        real(wp)              :: first_kernel(size(first_radial_grid)), first_derivative(size(first_radial_grid))
        real(wp)              :: second_kernel(size(second_radial_grid)), second_derivative(size(second_radial_grid))
        real(wp)              :: correction(4), partial(4), term(4)
        integer               :: coefficient_index, first_index, second_index, third_index
        do first_index=1, size(angular_grid)
            angular_kernel(first_index)     = taylor_spline_n2(point(1), angular_grid(first_index))
            angular_derivative(first_index) = taylor_spline_n2_derivative(point(1), angular_grid(first_index))
        enddo
        do second_index=1, size(first_radial_grid)
            first_kernel(second_index) = reciprocal_power_n2_m6(point(2), first_radial_grid(second_index))
            first_derivative(second_index) = reciprocal_power_n2_m6_derivative(point(2), &
                & first_radial_grid(second_index))
        enddo
        do third_index=1, size(second_radial_grid)
            second_kernel(third_index) = reciprocal_power_n2_m6(point(3), second_radial_grid(third_index))
            second_derivative(third_index) = reciprocal_power_n2_m6_derivative(point(3), &
                & second_radial_grid(third_index))
        enddo
        partial = 0.0_wp; correction = 0.0_wp; coefficient_index = 0
        do first_index=1, size(angular_grid)
            do second_index=1, size(first_radial_grid)
                do third_index=1, size(second_radial_grid)
                    coefficient_index = coefficient_index+1
                    term(1) = coefficients(coefficient_index)*angular_kernel(first_index)* first_kernel(second_index)* &
                        & second_kernel(third_index)
                    term(2) = coefficients(coefficient_index)*angular_derivative(first_index)* &
                        & first_kernel(second_index)*second_kernel(third_index)
                    term(3) = coefficients(coefficient_index)*angular_kernel(first_index)* &
                        & first_derivative(second_index)*second_kernel(third_index)
                    term(4) = coefficients(coefficient_index)*angular_kernel(first_index)* first_kernel(second_index)* &
                        & second_derivative(third_index)
                    call add_compensated(term, partial, correction)
                enddo
            enddo
        enddo
        value      = partial(1)+correction(1)
        derivative = partial(2:4)+correction(2:4)
    end subroutine evaluate_ts2_rp26_3d

    !> @brief Accumulate values with Neumaier compensation for cancellation-sensitive fits.
    pure subroutine add_compensated( values, partial, correction )
        real(wp), intent(in)    :: values(:)
        real(wp), intent(inout) :: partial(size(values)), correction(size(values))
        real(wp)                :: updated
        integer                 :: index
        do index = 1, size(values)
            updated = partial(index)+values(index)
            if( abs(partial(index)) >= abs(values(index)) )then
                correction(index) = correction(index)+(partial(index)-updated)+values(index)
            else
                correction(index) = correction(index)+(values(index)-updated)+partial(index)
            endif
            partial(index) = updated
        enddo
    end subroutine add_compensated

    !> @brief Evaluate the order-two Taylor-spline kernel on a bounded coordinate.
    pure function taylor_spline_n2( first, second ) result(value)
        real(wp), intent(in) :: first, second
        real(wp)             :: value, larger, smaller
        smaller = min(first, second); larger = max(first, second)
        value   = 1.0_wp+smaller*larger+2.0_wp*smaller**2*larger-2.0_wp*smaller**3/3.0_wp
    end function taylor_spline_n2

    !> @brief Differentiate the order-two Taylor-spline kernel by its first coordinate.
    pure function taylor_spline_n2_derivative( first, second ) result(value)
        real(wp), intent(in) :: first, second
        real(wp)             :: value
        if( first <= second )then
            value = second+4.0_wp*second*first-2.0_wp*first**2
        else
            value = second*(2.0_wp*second+1.0_wp)
        endif
    end function taylor_spline_n2_derivative

    !> @brief Evaluate the n=2, m=6 reciprocal-power radial kernel.
    pure function reciprocal_power_n2_m6( first, second ) result(value)
        real(wp), intent(in) :: first, second
        real(wp)             :: value, larger, smaller
        smaller = min(first, second); larger = max(first, second)
        value   = 1.0_wp/(14.0_wp*larger**7)-smaller/(18.0_wp*larger**8)
    end function reciprocal_power_n2_m6

    !> @brief Evaluate the n=2, m=5 reciprocal-power radial kernel.
    pure elemental function reciprocal_power_n2_m5( first, second ) result(value)
        real(wp), intent(in) :: first, second
        real(wp)             :: value, larger, smaller
        smaller = min(first, second); larger = max(first, second)
        value   = 4.0_wp*larger**(-6)/(6.0_wp*7.0_wp)*(1.0_wp-smaller/larger*6.0_wp/8.0_wp)
    end function reciprocal_power_n2_m5

    !> @brief Differentiate the n=2, m=6 reciprocal-power kernel by its first coordinate.
    pure function reciprocal_power_n2_m6_derivative( first, second ) result(value)
        real(wp), intent(in) :: first, second
        real(wp)             :: value
        if( first <= second )then
            value = -1.0_wp/(18.0_wp*second**8)
        else
            value = 4.0_wp*second/(9.0_wp*first**9)-1.0_wp/(2.0_wp*first**8)
        endif
    end function reciprocal_power_n2_m6_derivative

    !> @brief Evaluate an n=2 reciprocal-power kernel with arbitrary nonnegative decay power.
    pure elemental function reciprocal_power_n2( first, second, decay_power ) result(value)
        real(wp), intent(in) :: first, second
        integer, intent(in)  :: decay_power
        real(wp)             :: value, first_factor, larger, second_factor, smaller
        smaller       = min(first, second)
        larger        = max(first, second)
        first_factor  = 4.0_wp/real((decay_power+1)*(decay_power+2), wp)
        second_factor = 4.0_wp/real((decay_power+2)*(decay_power+3), wp)
        value         = first_factor/larger**(decay_power+1) - second_factor*smaller/larger**(decay_power+2)
    end function reciprocal_power_n2

    !> @brief Evaluate the released n=3 reciprocal-power kernels used by symmetric molecular RKHS fits.
    pure elemental function reciprocal_power_n3( first, second, decay_power ) result(value)
        real(wp), intent(in) :: first, second
        integer, intent(in)  :: decay_power
        real(wp)             :: value, larger, smaller
        smaller = min(first, second)
        larger  = max(first, second)
        select case( decay_power )
        case( 0 )
            value = 3.0_wp/larger-3.0_wp/2.0_wp*smaller/larger**2 + 3.0_wp/10.0_wp*smaller**2/larger**3
        case( 1 )
            value = 3.0_wp/(4.0_wp*larger**2)-3.0_wp/5.0_wp*smaller/larger**3 + 3.0_wp/20.0_wp*smaller**2/larger**4
        case( 5 )
            value = 3.0_wp/(56.0_wp*larger**6)-1.0_wp/14.0_wp*smaller/larger**7 + 1.0_wp/40.0_wp*smaller**2/ larger**8
        case default
            value = 0.0_wp
        end select
    end function reciprocal_power_n3

    !> @brief Differentiate the released n=3 reciprocal-power kernels by their first coordinate.
    pure elemental function reciprocal_power_n3_derivative( first, second, decay_power ) result(value)
        real(wp), intent(in) :: first, second
        integer, intent(in)  :: decay_power
        real(wp)             :: value
        select case( decay_power )
        case( 0 )
            if( first <= second )then
                value = 3.0_wp/5.0_wp*first/second**3-3.0_wp/(2.0_wp*second**2)
            else
                value = -3.0_wp/first**2+3.0_wp*second/first**3-9.0_wp/10.0_wp*second**2/first**4
            endif
        case( 1 )
            if( first <= second )then
                value = 3.0_wp/10.0_wp*first/second**4-3.0_wp/(5.0_wp*second**3)
            else
                value = -3.0_wp/(2.0_wp*first**3)+9.0_wp/5.0_wp*second/first**4 - 3.0_wp/5.0_wp*second**2/first**5
            endif
        case( 5 )
            if( first <= second )then
                value = 1.0_wp/20.0_wp*first/second**8-1.0_wp/(14.0_wp*second**7)
            else
                value = -1.0_wp/5.0_wp*second**2/first**9+0.5_wp*second/first**8 - 9.0_wp/(28.0_wp*first**7)
            endif
        case default
            value = 0.0_wp
        end select
    end function reciprocal_power_n3_derivative

    !> @brief Differentiate an n=2 reciprocal-power kernel by its first coordinate.
    pure elemental function reciprocal_power_n2_derivative( first, second, decay_power ) result(value)
        real(wp), intent(in) :: first, second
        integer, intent(in)  :: decay_power
        real(wp)             :: value, first_factor, second_factor
        first_factor  = 4.0_wp/real((decay_power+1)*(decay_power+2), wp)
        second_factor = 4.0_wp/real((decay_power+2)*(decay_power+3), wp)
        if( first <= second )then
            value = -second_factor/second**(decay_power+2)
        else
            value = -real(decay_power+1, wp)*first_factor/first**(decay_power+2) + real(decay_power+2, wp)* &
                & second_factor*second/first**(decay_power+3)
        endif
    end function reciprocal_power_n2_derivative
end module chempeslib_rkhs
