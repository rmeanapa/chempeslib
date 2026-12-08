!> @brief Reproduce the nested cubic-spline interpolation used by the released SO2 surfaces.
module chempeslib_so2_spline_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate_irregular_so2_grid
    public :: evaluate_regular_so2_grid
    abstract interface
        !> @brief Evaluate regular_energy_function.
        pure function regular_energy_function( second_index, first_index, angle_index ) result( energy )
            import wp
            integer, intent(in) :: second_index, first_index, angle_index
            real(wp)            :: energy
        end function regular_energy_function

        !> @brief Evaluate angle_kind_function.
        pure function angle_kind_function( second_index, first_index ) result( kind )
            integer, intent(in) :: second_index, first_index
            integer             :: kind
        end function angle_kind_function
    end interface

    contains

    !> @brief Evaluate one regular SO2 valence-coordinate grid with the released nesting order.
    subroutine evaluate_regular_so2_grid( first_grid, angle_grid, second_grid, energy_at, first_distance, &
            & second_distance, angle_degrees, energy )
        use chempeslib_interpolation, only: cubic_spline_coefficients, evaluate_cubic_spline
        real(wp), intent(in) :: first_grid(:), angle_grid(:), second_grid(:)
        procedure(regular_energy_function) :: energy_at
        real(wp), intent(in)  :: first_distance, second_distance, angle_degrees
        real(wp), intent(out) :: energy
        real(wp)              :: angle_values(size(angle_grid),size(first_grid))
        real(wp)              :: first_values(size(first_grid)), second_derivatives(size(second_grid))
        real(wp)              :: angle_second_derivatives(size(angle_grid)), first_second_derivatives(size(first_grid))
        real(wp)              :: radial_values(size(second_grid))
        integer               :: angle_index, count, first_index
        do first_index=1, size(first_grid)
            do angle_index=1, size(angle_grid)
                radial_values = [(energy_at(count, first_index, angle_index), count=1, size(second_grid))]
                call cubic_spline_coefficients(second_grid, radial_values, 1.0e30_wp, 1.0e30_wp, second_derivatives)
                call evaluate_cubic_spline(second_grid, radial_values, second_derivatives, &
                    & second_distance, angle_values(angle_index,first_index))
                angle_values(angle_index,first_index) = min(40.0_wp, angle_values(angle_index,first_index))
            enddo
            call cubic_spline_coefficients(angle_grid, angle_values(:,first_index), 0.0_wp, 0.0_wp, &
                & angle_second_derivatives)
            call evaluate_cubic_spline(angle_grid, angle_values(:,first_index), angle_second_derivatives, &
                & angle_degrees, first_values(first_index))
            first_values(first_index) = min(40.0_wp, first_values(first_index))
        enddo
        call cubic_spline_coefficients(first_grid, first_values, 1.0e30_wp, 1.0e30_wp, first_second_derivatives)
        call evaluate_cubic_spline(first_grid, first_values, first_second_derivatives, first_distance, energy)
        energy = min(40.0_wp, energy)
    end subroutine evaluate_regular_so2_grid

    !> @brief Evaluate the irregular excited-state SO2 grid with its four released angular meshes.
    subroutine evaluate_irregular_so2_grid( first_grid, second_grid, angle_kind_at, angle_count, angle_grids, &
            & energy_at, first_distance, second_distance, angle_degrees, energy )
        use chempeslib_interpolation, only: cubic_spline_coefficients, evaluate_cubic_spline
        real(wp), intent(in) :: first_grid(:), second_grid(:), angle_grids(:,:)
        integer, intent(in)  :: angle_count(:)
        procedure(angle_kind_function) :: angle_kind_at
        procedure(regular_energy_function) :: energy_at
        real(wp), intent(in)  :: first_distance, second_distance, angle_degrees
        real(wp), intent(out) :: energy
        real(wp)              :: angle_second_derivatives(size(angle_grids, 1))
        real(wp)              :: second_values(size(second_grid)), first_values(size(first_grid))
        real(wp)              :: second_second_derivatives(size(second_grid)), first_second_derivatives(size(first_grid))
        real(wp)              :: angular_values(size(angle_grids, 1))
        integer               :: count, first_index, index, kind, second_index
        do first_index=1, size(first_grid)
            do second_index=1, size(second_grid)
                kind                    = angle_kind_at(second_index, first_index)
                count                   = angle_count(kind)
                angular_values(1:count) = [(energy_at(index, second_index, first_index), index=1, count)]
                call cubic_spline_coefficients(angle_grids(1:count,kind), angular_values(1:count), 1.0e30_wp, &
                    & 1.0e30_wp, angle_second_derivatives(1:count))
                call evaluate_cubic_spline(angle_grids(1:count,kind), angular_values(1:count), &
                    & angle_second_derivatives(1:count), angle_degrees, second_values(second_index))
            enddo
            call cubic_spline_coefficients(second_grid, second_values, 1.0e30_wp, 1.0e30_wp, &
                & second_second_derivatives)
            call evaluate_cubic_spline(second_grid, second_values, second_second_derivatives, second_distance, &
                & first_values(first_index))
        enddo
        call cubic_spline_coefficients(first_grid, first_values, 1.0e30_wp, 1.0e30_wp, first_second_derivatives)
        call evaluate_cubic_spline(first_grid, first_values, first_second_derivatives, first_distance, energy)
        energy = min(40.0_wp, energy)
    end subroutine evaluate_irregular_so2_grid
end module chempeslib_so2_spline_runtime
