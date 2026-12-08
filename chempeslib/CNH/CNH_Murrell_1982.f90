! System:                        CNH
! Functional form:               extended-Rydberg many-body expansion
! Common name:                   Murrell CNH
! Reference:                     J. N. Murrell, S. Carter, and L. O. Halonen,
!                                J. Mol. Spectrosc. 93, 307-316 (1982)
! Number of derivatives:         1 (centered finite difference)
! Number of bodies:              3
! Number of electronic surfaces: 1
! Interface:                     PES
! Data file:                     none; published coefficients are embedded

!> @brief Evaluate the full-dimensional Murrell CNH potential energy surface.
module chempeslib_cnh_murrell_1982_pes
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: evaluate
    real(wp), parameter :: legacy_bohr_to_angstrom = 0.52917715_wp
    real(wp), parameter :: legacy_ev_per_hartree   = 27.21183_wp

    contains

    !> @brief Return energy and an optional numerical Cartesian gradient.
    subroutine evaluate( x, igrad, p, g, d, status )
        use chempeslib_finite_difference, only: central_finite_difference_gradient
        use chempeslib_status,            only: chempeslib_status_t, status_derivative_unavailable
        type(chempeslib_status_t), intent(out), optional :: status
        integer, parameter    :: natoms = 3, nstates = 1
        integer, intent(in)   :: igrad
        real(wp), intent(in)  :: x(natoms,3)
        real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
        type(chempeslib_status_t) :: evaluation_status
        real(wp), parameter :: step = 1.0e-5_wp
        real(wp)            :: flat_gradient(1,9)
        integer             :: atom, direction
        p = 0.0_wp; g = 0.0_wp; d = 0.0_wp
        call evaluation_status%clear()
        if( igrad == 0 )then
            call evaluate_energy_ev(x, p, evaluation_status)
        elseif( igrad == 1 )then
            call central_finite_difference_gradient(evaluate_energy_ev, x, step, p, flat_gradient, evaluation_status)
            if( .not. evaluation_status%failed() )then
                do atom=1, natoms
                    do direction=1, 3
                        g(1,atom,direction) = flat_gradient(1,3*(atom-1)+direction)
                    enddo
                enddo
            endif
        else
            call evaluation_status%set(status_derivative_unavailable, &
                & 'CNH_Murrell_1982 provides energy and a numerical first derivative')
        endif
        if( present(status) ) status = evaluation_status
    end subroutine evaluate

    !> @brief Evaluate one C-N-H Cartesian geometry in electronvolts.
    subroutine evaluate_energy_ev( coordinates, values, status )
        use chempeslib_geometry, only: ordered_pair_distances
        use chempeslib_status,   only: chempeslib_status_t
        use chempeslib_units,    only: angstrom_to_bohr, hartree_to_electronvolt
        real(wp), intent(in)  :: coordinates(:,:)
        real(wp), intent(out) :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        integer, parameter :: first_atoms(3) = [1, 1, 2], second_atoms(3) = [3, 2, 3]
        real(wp)           :: distances_bohr(3), energy_hartree
        if( status%failed() ) return
        call ordered_pair_distances(coordinates, first_atoms, second_atoms, distances_bohr)
        distances_bohr = distances_bohr*angstrom_to_bohr
        call evaluate_internal(distances_bohr, energy_hartree)
        values(1) = energy_hartree*hartree_to_electronvolt
    end subroutine evaluate_energy_ev

    !> @brief Evaluate the Murrell kernel from CH, CN, and NH distances in bohr.
    pure subroutine evaluate_internal( distances_bohr, energy_hartree )
        real(wp), intent(in)  :: distances_bohr(3)
        real(wp), intent(out) :: energy_hartree
        real(wp)              :: bond_energy(3), distance(3), exponential(3), hyperbolic(3)
        real(wp)              :: polynomial, switched_three_body, symmetry(3), z(3)
        distance       = distances_bohr*legacy_bohr_to_angstrom
        z(1)           = distance(1)-1.0823_wp
        bond_energy(1) = -2.8521_wp*(1.0_wp+5.5297_wp*z(1)+8.7166_wp*z(1)**2 + 5.3082_wp*z(1)**3)*exp(-5.5297_wp*z(1))
        z(2)           = distance(2)-1.1718_wp
        bond_energy(2) = -7.9282_wp*(1.0_wp+5.2448_wp*z(2)+7.3416_wp*z(2)**2 + 4.9785_wp*z(2)**3)*exp(-5.2448_wp*z(2))
        z(3)           = distance(3)-1.0370_wp
        bond_energy(3) = -3.9938_wp*(1.0_wp+3.0704_wp*z(3))*exp(-3.0704_wp*z(3))
        z              = distance-[1.9607_wp, 2.2794_wp, 1.8687_wp]
        symmetry(1)    = 0.4436_wp*z(1)+0.6091_wp*z(2)+0.6575_wp*z(3)
        symmetry(2)    = -0.8941_wp*z(1)+0.2498_wp*z(2)+0.3718_wp*z(3)
        symmetry(3)    = 0.0622_wp*z(1)-0.7527_wp*z(2)+0.6554_wp*z(3)
        polynomial = -3.0578_wp*(1.0_wp+1.9076_wp*symmetry(1)-0.5008_wp*symmetry(2) - 0.0149_wp*symmetry(3)+0.6695_wp* &
            & symmetry(1)**2-1.3535_wp*symmetry(2)**2 - 1.0501_wp*symmetry(3)**2+0.2698_wp*symmetry(1)*symmetry(2) - &
            & 1.1120_wp*symmetry(1)*symmetry(3)+1.9310_wp*symmetry(2)*symmetry(3) - 0.0877_wp*symmetry(1)**3+ &
            & 0.0044_wp*symmetry(2)**3+0.0700_wp*symmetry(3)**3 + 0.0898_wp*symmetry(1)**2*symmetry(2)-1.0186_wp* &
            & symmetry(1)*symmetry(2)**2 - 0.0911_wp*symmetry(1)**2*symmetry(3)+0.0017_wp*symmetry(1)*symmetry(3)**2 + &
            & 0.4567_wp*symmetry(2)**2*symmetry(3)-0.8840_wp*symmetry(2)*symmetry(3)**2 + 0.3333_wp*product(symmetry)- &
            & 0.0367_wp*symmetry(1)**4+0.4821_wp*symmetry(2)**4 + 0.2564_wp*symmetry(3)**4-0.0017_wp*symmetry(1)**3* &
            & symmetry(2) - 0.2278_wp*symmetry(1)**2*symmetry(2)**2-0.1287_wp*symmetry(1)*symmetry(2)**3 + 0.1759_wp* &
            & symmetry(1)**3*symmetry(3)-0.0399_wp*symmetry(1)**2*symmetry(3)**2 - 0.1447_wp*symmetry(1)*symmetry(3)** &
            & 3-0.3147_wp*symmetry(2)**3*symmetry(3) + 0.1233_wp*symmetry(2)**2*symmetry(3)**2+0.3161_wp*symmetry(2)* &
            & symmetry(3)**3 + 0.0919_wp*symmetry(1)**2*symmetry(2)*symmetry(3) - 0.0954_wp*symmetry(1)*symmetry(2)** &
            & 2*symmetry(3) + 0.1778_wp*symmetry(1)*symmetry(2)*symmetry(3)**2-0.1892_wp*symmetry(2)**5)
        exponential         = exp([3.9742_wp, 4.3688_wp, 1.5176_wp]*z/2.0_wp)
        hyperbolic          = (exponential-1.0_wp/exponential)/(exponential+1.0_wp/exponential)
        switched_three_body = product(1.0_wp-hyperbolic)*polynomial
        energy_hartree      = (sum(bond_energy)+switched_three_body)/legacy_ev_per_hartree
    end subroutine evaluate_internal
end module chempeslib_cnh_murrell_1982_pes

!> @brief Expose CNH_Murrell_1982 through the Python-facing PES entry point.
subroutine pes( x, igrad, p, g, d )
    use chempeslib_cnh_murrell_1982_pes, only: evaluate
    use chempeslib_kinds,                only: wp
    implicit none
    integer, parameter    :: natoms = 3, nstates = 1
    integer, intent(in)   :: igrad
    real(wp), intent(in)  :: x(natoms,3)
    real(wp), intent(out) :: p(nstates), g(nstates,natoms,3), d(nstates,nstates,natoms,3)
    call evaluate(x, igrad, p, g, d)
end subroutine pes
