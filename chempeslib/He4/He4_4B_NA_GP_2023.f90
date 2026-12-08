! System:                        He4
! Functional form:               Partitioned Gaussian-process four-body expansion
! Common name:                   He4 nonadditive four-body GP
! Reference:                     J. Chem. Eng. Data 68 (2023), doi:10.1021/acs.jced.3c00578
! Number of derivatives:         0
! Number of bodies:              4
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; immutable released QZ Gaussian-process parameters are embedded
! Notes:                         The compact-region QZ model is evaluated between 3 and 7 bohr.

!> @brief Evaluate the released compact-region QZ He4 nonadditive four-body Gaussian-process surface.
module chempeslib_he4_4b_na_gp_2023_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    public :: interaction_energy_hartree

    contains

    !> @brief Construct the seven or eight inverse-distance features used by the released GP models.
    pure subroutine construct_features( coordinates, distances, geometry_class, features, feature_count )
        real(wp), intent(in)  :: coordinates(3,4), distances(4,4)
        integer, intent(in)   :: geometry_class
        real(wp), intent(out) :: features(8)
        integer, intent(out)  :: feature_count
        real(wp)              :: center_a(3), center_b(3), direction_a(3), direction_b(3)
        real(wp)              :: center_distance, dot_a, dot_b, dot_ab, quadrupole
        features(1) = 1.0_wp/distances(1,2)**3
        features(2) = 1.0_wp/distances(1,3)**3
        features(3) = 1.0_wp/distances(2,3)**3
        features(4) = 1.0_wp/distances(1,4)**3
        features(5) = 1.0_wp/distances(2,4)**3
        features(6) = 1.0_wp/distances(3,4)**3
        features(7) = 1.0_wp/sqrt(distances(1,2)*distances(1,3)*distances(2,3)*distances(1,4)* distances(2,4)* &
            & distances(3,4))
        features(8)   = 0.0_wp
        feature_count = 7
        if( geometry_class == 2 )then
            features(8)   = 1.0_wp/(distances(1,2)*distances(1,3)*distances(3,4))
            feature_count = 8
        elseif( geometry_class == 4 )then
            center_a        = 0.5_wp*(coordinates(:,1)+coordinates(:,2))
            center_b        = 0.5_wp*(coordinates(:,3)+coordinates(:,4))
            center_distance = norm2(center_a-center_b)
            direction_a     = coordinates(:,1)-coordinates(:,2)
            direction_b     = coordinates(:,3)-coordinates(:,4)
            direction_a     = direction_a/norm2(direction_a)
            direction_b     = direction_b/norm2(direction_b)
            dot_a           = dot_product(center_b-center_a, direction_a)/center_distance
            dot_b           = dot_product(center_b-center_a, direction_b)/center_distance
            dot_ab          = dot_product(direction_a, direction_b)
            quadrupole      = 105.0_wp*dot_a**2*dot_b**2/4.0_wp-15.0_wp*dot_a*dot_b*dot_ab - 15.0_wp*(dot_a**2+dot_b** &
                & 2)/4.0_wp+1.5_wp*dot_ab**2+0.75_wp
            features(8)   = quadrupole/center_distance**5
            feature_count = 8
        endif
    end subroutine construct_features

    !> @brief Evaluate the QZ Gaussian-process contribution in hartree for one four-helium geometry in bohr.
    pure function interaction_energy_hartree( coordinates_bohr ) result( energy )
        use chempeslib_he4_classifier,    only: classify
        use chempeslib_he4_gp_parameters, only: evaluate_he4_qz_gp
        real(wp), intent(in) :: coordinates_bohr(3,4)
        real(wp)             :: energy, canonical_coordinates(3,4), distances(4,4), features(8), value_microhartree
        integer              :: feature_count, geometry_class, model_index, partition_set
        logical              :: long_range
        call classify(coordinates_bohr, long_range, geometry_class, partition_set, canonical_coordinates, distances)
        energy = 0.0_wp
        if( geometry_class == 0 .or. long_range ) return
        call construct_features(canonical_coordinates, distances, geometry_class, features, feature_count)
        if( partition_set <= 3 )then
            model_index = partition_set
        else
            model_index = 4+4*(partition_set-4)+(geometry_class-1)
        endif
        call evaluate_he4_qz_gp(model_index, features(:feature_count), value_microhartree)
        energy = value_microhartree*1.0e-6_wp
    end function interaction_energy_hartree

    !> @brief Evaluate four helium atoms supplied in Cartesian angstrom coordinates.
    subroutine evaluate( x, igrad, p, g, d )
        use chempeslib_units, only: angstrom_to_bohr, hartree_to_electronvolt
        integer, parameter    :: natoms = 4, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        p(1) = interaction_energy_hartree(transpose(x)*angstrom_to_bohr)*hartree_to_electronvolt
        g    = 0.0_wp*real(igrad, wp); d = 0.0_wp
    end subroutine evaluate
end module chempeslib_he4_4b_na_gp_2023_pes

!> @brief Expose the 2023 He4 nonadditive four-body GP through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_he4_4b_na_gp_2023_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    integer, parameter    :: natoms = 4, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
