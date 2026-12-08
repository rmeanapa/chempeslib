!> @brief Provide the embedded Botschwina CEPA-1 chloronium polynomial fits.
module chempeslib_clh2p_botschwina_support
    use chempeslib_constants, only: PI
    use chempeslib_kinds,     only: wp
    implicit none
    private
    public :: evaluate_botschwina_internal
    real(wp), parameter :: legacy_bohr_to_angstrom = 0.52917720835354106_wp
    real(wp), parameter :: equilibrium_angle       = 94.244_wp*PI/180.0_wp
    real(wp), parameter :: equilibrium_distance    = 1.30207_wp/legacy_bohr_to_angstrom
    real(wp), parameter :: corrected_distance      = 1.3030_wp/legacy_bohr_to_angstrom
    real(wp), parameter :: radial_coefficients(10) = [0.0_wp, 0.141206_wp, -0.141162_wp, 0.095262_wp, &
        & -0.052840_wp, 0.022631_wp, -0.006592_wp, 0.001370_wp, -0.000288_wp, 0.000044_wp]
    real(wp), parameter :: corrected_radial_coefficients(10) = [0.0_wp, 0.140500_wp, -0.140494_wp, &
        & 0.094799_wp, -0.052602_wp, 0.022550_wp, -0.006572_wp, 0.001366_wp, -0.000288_wp, 0.000044_wp]
    real(wp), parameter :: angular_coefficients(10) = [0.0_wp, 0.086473_wp, -0.018289_wp, 0.002232_wp, &
        & 0.016749_wp, -0.051448_wp, 0.055196_wp, -0.035462_wp, 0.012360_wp, -0.001703_wp]
    real(wp), parameter :: corrected_angular_coefficients(10) = [0.0_wp, 0.083509_wp, -0.018241_wp, &
        & 0.002266_wp, 0.016749_wp, -0.051448_wp, 0.055196_wp, -0.035462_wp, 0.012362_wp, -0.001703_wp]
    real(wp), parameter :: mixed_coefficients(16) = [0.001432_wp, 0.005146_wp, -0.000339_wp, &
        & -0.002293_wp, -0.009195_wp, -0.027619_wp, 0.000191_wp, 0.000449_wp, 0.000964_wp, &
        & -0.003548_wp, 0.005228_wp, 0.028442_wp, 0.013751_wp, 0.009600_wp, 0.013060_wp, -0.006492_wp]
    real(wp), parameter :: corrected_mixed_coefficients(16) = [0.001475_wp, 0.005122_wp, -0.000335_wp, &
        & -0.002281_wp, -0.009159_wp, -0.027582_wp, 0.000191_wp, 0.000449_wp, 0.000964_wp, &
        & -0.003548_wp, 0.005228_wp, 0.028442_wp, 0.013786_wp, 0.009600_wp, 0.013060_wp, -0.006492_wp]
    integer, parameter :: mixed_powers(3,16) = reshape([ &
        & 1, 1, 0, 1, 0, 1, 2, 1, 0, 2, 0, 1, 1, 1, 1, 1, 0, 2, 3, 1, 0, 3, 0, 1, &
        & 2, 2, 0, 2, 0, 1, 2, 1, 1, 1, 1, 2, 1, 0, 3, 1, 0, 4, 2, 0, 3, 1, 1, 3], [3, 16])

    contains

    !> @brief Evaluate either the released or corrected CEPA-1 fit in hartree.
    pure subroutine evaluate_botschwina_internal( distance_1, distance_2, angle, corrected, energy )
        real(wp), intent(in)  :: distance_1, distance_2, angle
        logical, intent(in)   :: corrected
        real(wp), intent(out) :: energy
        real(wp)              :: angular_delta, distance_delta_1, distance_delta_2
        real(wp)              :: reference_distance
        integer               :: coefficient, angle_power, first_power, second_power
        reference_distance = merge(corrected_distance, equilibrium_distance, corrected)
        distance_delta_1   = distance_1-reference_distance
        distance_delta_2   = distance_2-reference_distance
        angular_delta      = angle-equilibrium_angle
        energy             = 0.0_wp
        do coefficient=1, 10
            if( corrected )then
                energy = energy+corrected_radial_coefficients(coefficient)*(distance_delta_1**coefficient + &
                    & distance_delta_2**coefficient) + corrected_angular_coefficients(coefficient)*angular_delta** &
                    & coefficient
            else
                energy = energy+radial_coefficients(coefficient)*(distance_delta_1**coefficient + distance_delta_2** &
                    & coefficient)+angular_coefficients(coefficient)*angular_delta**coefficient
            endif
        enddo
        do coefficient=1, 16
            first_power  = mixed_powers(1,coefficient)
            second_power = mixed_powers(2,coefficient)
            angle_power  = mixed_powers(3,coefficient)
            if( corrected )then
                energy = energy+corrected_mixed_coefficients(coefficient)*distance_delta_1**first_power* &
                    & distance_delta_2**second_power*angular_delta**angle_power
                if( first_power /= second_power ) energy = energy+corrected_mixed_coefficients(coefficient)* &
                    & distance_delta_1**second_power*distance_delta_2**first_power*angular_delta**angle_power
            else
                energy = energy+mixed_coefficients(coefficient)*distance_delta_1**first_power* distance_delta_2** &
                    & second_power*angular_delta**angle_power
                if( first_power /= second_power ) energy = energy+mixed_coefficients(coefficient)* &
                    & distance_delta_1**second_power*distance_delta_2**first_power*angular_delta**angle_power
            endif
        enddo
    end subroutine evaluate_botschwina_internal
end module chempeslib_clh2p_botschwina_support
