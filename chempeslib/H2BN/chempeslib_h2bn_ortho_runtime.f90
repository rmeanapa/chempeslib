!> @brief Construct released PIP/Fourier features for H2 over the ortho BN site.
module chempeslib_h2bn_ortho_runtime
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: h2bn_ortho_features
    real(wp), parameter :: lattice_unit = 1.450550_wp

    contains

    !> @brief Locate the nearest lattice point of the requested sublattice.
    pure subroutine closest_lattice_point( x, y, mode, closest_x, closest_y )
        real(wp), intent(in)  :: x, y
        integer, intent(in)   :: mode
        real(wp), intent(out) :: closest_x, closest_y
        real(wp)              :: reduced_x, reduced_y, trial_x, trial_y
        integer               :: cell_x, cell_y
        if( mode /= 2 )then
            reduced_x = x-real(mode, wp)*lattice_unit
            reduced_y = y
        else
            reduced_x = x-0.5_wp*lattice_unit
            reduced_y = y-sqrt(3.0_wp)*lattice_unit/2.0_wp
        endif
        trial_x = reduced_x
        if( reduced_x < 0.0_wp )then
            trial_x = reduced_x+real(int(reduced_x/(3.0_wp*lattice_unit))+1, wp)*3.0_wp*lattice_unit
            cell_x  = int(reduced_x/(3.0_wp*lattice_unit))-1
        else
            trial_x = modulo(trial_x, 3.0_wp*lattice_unit)
            cell_x  = int(reduced_x/(3.0_wp*lattice_unit))
        endif
        trial_y = reduced_y
        if( reduced_y < 0.0_wp )then
            trial_y = reduced_y+real(int(reduced_y/(sqrt(3.0_wp)*lattice_unit))+1, wp)* sqrt(3.0_wp)*lattice_unit
            cell_y  = int(reduced_y/(sqrt(3.0_wp)*lattice_unit))-1
        else
            trial_y = modulo(trial_y, sqrt(3.0_wp)*lattice_unit)
            cell_y  = int(reduced_y/(sqrt(3.0_wp)*lattice_unit))
        endif
        if( trial_y < lattice_unit*sqrt(3.0_wp)/2.0_wp )then
            if( trial_y < lattice_unit*sqrt(3.0_wp)-trial_x*sqrt(3.0_wp) )then
                trial_x = 0.0_wp
                trial_y = 0.0_wp
            elseif( trial_y < sqrt(3.0_wp)*trial_x-2.0_wp*lattice_unit*sqrt(3.0_wp) )then
                trial_x = 3.0_wp*lattice_unit
                trial_y = 0.0_wp
            else
                trial_x = 1.5_wp*lattice_unit
                trial_y = sqrt(3.0_wp)*lattice_unit/2.0_wp
            endif
        else
            if( trial_y > trial_x*sqrt(3.0_wp) )then
                trial_x = 0.0_wp
                trial_y = sqrt(3.0_wp)*lattice_unit
            elseif( trial_y > 3.0_wp*sqrt(3.0_wp)*lattice_unit-sqrt(3.0_wp)*trial_x )then
                trial_x = 3.0_wp*lattice_unit
                trial_y = sqrt(3.0_wp)*lattice_unit
            else
                trial_x = 1.5_wp*lattice_unit
                trial_y = sqrt(3.0_wp)*lattice_unit/2.0_wp
            endif
        endif
        if( mode /= 2 )then
            closest_x = real(cell_x, wp)*3.0_wp*lattice_unit+trial_x+real(mode, wp)*lattice_unit
            closest_y = real(cell_y, wp)*sqrt(3.0_wp)*lattice_unit+trial_y
        else
            closest_x = real(cell_x, wp)*3.0_wp*lattice_unit+trial_x+0.5_wp*lattice_unit
            closest_y = real(cell_y, wp)*sqrt(3.0_wp)*lattice_unit+trial_y+ sqrt(3.0_wp)*lattice_unit/2.0_wp
        endif
    end subroutine closest_lattice_point

    !> @brief Build the sixteen symmetry-adapted descriptors used by the released network.
    pure subroutine h2bn_ortho_features( raw_coordinates, features )
        real(wp), intent(in)  :: raw_coordinates(8)
        real(wp), intent(out) :: features(16)
        real(wp), parameter   :: c1        = 3.5_wp, fourier_x = 1.44386274_wp
        real(wp), parameter   :: fourier_y = 2.50084363_wp, fourier_double_x = 2.8877255_wp
        real(wp), parameter   :: pip_decay = 0.7_wp, vertical_decay = 2.0_wp
        real(wp)              :: coordinates(8), fourier(6), fourier_terms(9), pip_terms(4)
        real(wp)              :: x, y, z, nearest_n_x, nearest_n_y, nearest_b_x, nearest_b_y
        real(wp)              :: nearest_h_x, nearest_h_y, center_x, center_y, center_z
        real(wp)              :: h_h, h1_a, h1_b, h2_a, h2_b, z_a, z_b
        integer               :: hydrogen, feature
        coordinates    = raw_coordinates
        coordinates(3) = min(max(coordinates(3), 0.75_wp), 6.0_wp)
        coordinates(6) = min(max(coordinates(6), 0.75_wp), 6.0_wp)
        coordinates(7) = min(max(coordinates(7), -1.0_wp), 1.0_wp)
        coordinates(8) = min(max(coordinates(8), -1.0_wp), 1.0_wp)
        do hydrogen=1, 2
            x = coordinates(1+3*(hydrogen-1))
            y = coordinates(2+3*(hydrogen-1))
            z = coordinates(3*hydrogen)
            call closest_lattice_point(x, y, 0, nearest_n_x, nearest_n_y)
            call closest_lattice_point(x, y, 1, nearest_b_x, nearest_b_y)
            call closest_lattice_point(x, y, 2, nearest_h_x, nearest_h_y)
            fourier(1+3*(hydrogen-1)) = c1-(cos(fourier_x*(x-nearest_n_x)+fourier_y*(y-nearest_n_y))+ cos(fourier_x* &
                & (x-nearest_n_x)-fourier_y*(y-nearest_n_y))+ cos(fourier_double_x*(x-nearest_n_x)))+z**2
            fourier(2+3*(hydrogen-1)) = c1-(cos(fourier_x*(x-nearest_b_x)+fourier_y*(y-nearest_b_y))+ cos(fourier_x* &
                & (x-nearest_b_x)-fourier_y*(y-nearest_b_y))+ cos(fourier_double_x*(x-nearest_b_x)))+z**2
            fourier(3+3*(hydrogen-1)) = c1-(cos(fourier_x*(x-nearest_h_x)+fourier_y*(y-nearest_h_y))+ cos(fourier_x* &
                & (x-nearest_h_x)-fourier_y*(y-nearest_h_y))+ cos(fourier_double_x*(x-nearest_h_x)))+z**2
        enddo
        z_a              = coordinates(7)
        z_b              = coordinates(8)
        h_h              = sqrt(sum((coordinates(1:3)-coordinates(4:6))**2))
        h1_a             = sqrt(coordinates(1)**2+coordinates(2)**2+(coordinates(3)-z_a)**2)
        h1_b             = sqrt((coordinates(1)-lattice_unit)**2+coordinates(2)**2+(coordinates(3)-z_b)**2)
        h2_a             = sqrt(coordinates(4)**2+coordinates(5)**2+(coordinates(6)-z_a)**2)
        h2_b             = sqrt((coordinates(4)-lattice_unit)**2+coordinates(5)**2+(coordinates(6)-z_b)**2)
        h_h              = min(max(h_h, 0.3_wp), 4.0_wp)
        h1_a             = min(max(h1_a, 0.75_wp), 5.0_wp)
        h1_b             = min(max(h1_b, 0.75_wp), 5.0_wp)
        h2_a             = min(max(h2_a, 0.75_wp), 5.0_wp)
        h2_b             = min(max(h2_b, 0.75_wp), 5.0_wp)
        center_x         = 0.5_wp*(coordinates(1)+coordinates(4))
        center_y         = 0.5_wp*(coordinates(2)+coordinates(5))
        center_z         = 0.5_wp*(coordinates(3)+coordinates(6))
        fourier_terms(1) = exp(-center_z/vertical_decay)*(fourier(1)+fourier(4))**2
        fourier_terms(2) = exp(-center_z/vertical_decay)*(fourier(2)+fourier(5))**2
        fourier_terms(3) = exp(-center_z/vertical_decay)*(fourier(3)+fourier(6))**2
        fourier_terms(4) = exp(-center_z/vertical_decay)*(fourier(1)-fourier(4))**2
        fourier_terms(5) = exp(-center_z/vertical_decay)*(fourier(2)-fourier(5))**2
        fourier_terms(6) = exp(-center_z/vertical_decay)*(fourier(3)-fourier(6))**2
        call closest_lattice_point(center_x, center_y, 0, nearest_n_x, nearest_n_y)
        call closest_lattice_point(center_x, center_y, 1, nearest_b_x, nearest_b_y)
        call closest_lattice_point(center_x, center_y, 2, nearest_h_x, nearest_h_y)
        fourier_terms(7) = (c1-(cos(fourier_x*(center_x-nearest_n_x)+fourier_y*(center_y-nearest_n_y))+ cos(fourier_x* &
            & (center_x-nearest_n_x)-fourier_y*(center_y-nearest_n_y))+ cos(fourier_double_x*(center_x- &
            & nearest_n_x))))*exp(-center_z/vertical_decay)
        fourier_terms(8) = (c1-(cos(fourier_x*(center_x-nearest_b_x)+fourier_y*(center_y-nearest_b_y))+ cos(fourier_x* &
            & (center_x-nearest_b_x)-fourier_y*(center_y-nearest_b_y))+ cos(fourier_double_x*(center_x- &
            & nearest_b_x))))*exp(-center_z/vertical_decay)
        fourier_terms(9) = (c1-(cos(fourier_x*(center_x-nearest_h_x)+fourier_y*(center_y-nearest_h_y))+ cos(fourier_x* &
            & (center_x-nearest_h_x)-fourier_y*(center_y-nearest_h_y))+ cos(fourier_double_x*(center_x- &
            & nearest_h_x))))*exp(-center_z/vertical_decay)
        pip_terms(1)  = exp(-pip_decay*h1_a)+exp(-pip_decay*h2_a)
        pip_terms(2)  = exp(-pip_decay*h1_b)+exp(-pip_decay*h2_b)
        pip_terms(3)  = exp(-pip_decay*h1_a)-exp(-pip_decay*h2_a)
        pip_terms(4)  = exp(-pip_decay*h1_b)-exp(-pip_decay*h2_b)
        features(1:9) = fourier_terms
        do feature=1, 4
            features(9+feature) = pip_terms(feature)**2
        enddo
        features(14) = h_h
        features(15) = z_a
        features(16) = z_b
    end subroutine h2bn_ortho_features
end module chempeslib_h2bn_ortho_runtime
