"""Compile and exercise the bundled modern Fortran core modules."""

import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


class FortranCoreTests( unittest.TestCase ):
    def test_atomic_element_data_has_one_core_owner( self ) -> None:
        repository = Path(__file__).resolve().parents[1]
        owner = repository / "chempeslib" / "core" / "chempeslib_atomic_elements.f90"
        self.assertTrue(owner.is_file())
        for source in sorted((repository / "chempeslib").rglob("*.f90")):
            text = source.read_text(errors="replace").lower()
            if source != owner:
                self.assertNotIn("periodic_1(7,32)", text, str(source))
                self.assertNotIn("ianum(7,32)", text, str(source))
                self.assertNotIn("subroutine ancvrt", text, str(source))
                self.assertNotIn("subroutine cartou", text, str(source))
                self.assertNotIn("convert_cartesian_input", text, str(source))

    def test_placeholder_legacy_variable_names_are_absent( self ) -> None:
        repository = Path(__file__).resolve().parents[1]
        pattern = re.compile(r"\blegacy_[dgxpu]\b", re.IGNORECASE)
        for source in sorted((repository / "chempeslib").rglob("*.f90")):
            match = pattern.search(source.read_text(errors="replace"))
            self.assertIsNone(match, str(source))

    def test_core_and_migrated_surface_support_quad_precision_when_available(
        self,
    ) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        core = repository / "chempeslib" / "core"
        with tempfile.TemporaryDirectory(
            prefix="chempeslib-quad-precision-"
        ) as tmp:
            directory = Path(tmp)
            probe = directory / "probe.f90"
            probe_executable = directory / "probe"
            probe.write_text("""\
program probe_quad_kind
    implicit none
    print *, selected_real_kind(33, 4931)
end program probe_quad_kind
""")
            subprocess.run(
                [compiler, str(probe), "-o", str(probe_executable)],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            quad_kind = int(subprocess.run(
                [str(probe_executable)],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            ).stdout.strip())
            if quad_kind <= 0:
                self.skipTest("compiler has no requested quadruple real kind")
            kinds = directory / "chempeslib_kinds.f90"
            kinds.write_text(
                (core / "chempeslib_kinds.f90").read_text().replace(
                    "wp = dp", "wp = qp"
                )
            )
            driver = directory / "driver.f90"
            executable = directory / "test_quad_precision"
            driver.write_text("""\
program test_quad_precision
    use chempeslib_aln_er_pes, only: evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_units, only: angstrom_to_bohr, bohr_to_angstrom
    implicit none
    real(wp) :: coordinates(10000,3), energy(1)
    real(wp) :: gradient(1,2,3), coupling(1,1,2,3)
    real(wp) :: round_trip
    if( precision(0.0_wp) < 33 .or. range(0.0_wp) < 4931 ) &
        error stop 'wp did not select requested quadruple precision'
    round_trip = angstrom_to_bohr*bohr_to_angstrom
    if( abs(round_trip-1.0_wp) > epsilon(1.0_wp) ) &
        error stop 'quadruple-precision unit round trip failed'
    coordinates = 0.0_wp
    coordinates(2,1) = 2.8_wp
    call evaluate(coordinates, 2, 0, energy, gradient, coupling)
    if( energy(1) /= energy(1) ) &
        error stop 'quadruple-precision PES evaluation returned NaN'
end program test_quad_precision
""")
            subprocess.run(
                [
                    compiler,
                    str(kinds),
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_units.f90"),
                    str(core / "chempeslib_geometry.f90"),
                    str(core / "chempeslib_status.f90"),
                    str(core / "chempeslib_contract.f90"),
                    str(core / "chempeslib_finite_difference.f90"),
                    str(repository / "chempeslib" / "Aln" / "Aln_ER.f90"),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            subprocess.run([str(executable)], check=True, cwd=directory)

    def test_neural_network_and_dispersion_contract( self ) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        core = repository / "chempeslib" / "core"
        driver_source = """\
program test_model_utilities
    use chempeslib_dispersion, only: evaluate_d3_bj_dispersion, tang_toennies_damping
    use chempeslib_kinds, only: wp
    use chempeslib_neural_network, only: activation_linear, activation_logistic, activation_tanh, &
        apply_activation, evaluate_minmax_two_hidden_tanh_network, evaluate_three_hidden_tanh_network, &
        evaluate_two_hidden_network
    use chempeslib_sgdml, only: evaluate_matern52_sgdml
    implicit none
    integer  :: atomic_numbers(2)
    real(wp) :: c6(1), distance(1), derivative(1), energy, energy_minus, energy_plus
    real(wp) :: inputs(2), averages(2), deltas(2), maxima(2), minima(2), weights_1(2,2), biases_1(2)
    real(wp) :: weights_2(2,1), biases_2(1), weights_3(1), output
    real(wp) :: three_weights_1(2,2), three_weights_2(2,2), three_weights_3(2,2), three_weights_4(2,1)
    real(wp) :: three_biases_1(2), three_biases_2(2), three_biases_3(2), three_biases_4(1)
    real(wp) :: three_output(1), three_output_minus(1), three_output_plus(1), three_jacobian(1,2)
    real(wp) :: analytic_descriptor_gradient, descriptor(1), descriptor_coefficients(1,1), descriptor_gradient(1)
    real(wp) :: energy_sgdml, energy_sgdml_minus, energy_sgdml_plus, training_descriptors(1,1)
    integer  :: descriptor_permutations(1,1), input_index
    if( abs(apply_activation(0.25_wp,activation_tanh)-tanh(0.25_wp)) > epsilon(1.0_wp) ) &
        error stop 'tanh activation failed'
    if( abs(apply_activation(0.25_wp,activation_logistic)-1.0_wp/(1.0_wp+exp(-0.25_wp))) > epsilon(1.0_wp) ) &
        error stop 'logistic activation failed'
    if( apply_activation(0.25_wp,activation_linear) /= 0.25_wp ) error stop 'linear activation failed'
    if( abs(tang_toennies_damping(0,0.5_wp)-(1.0_wp-exp(-0.5_wp))) > epsilon(1.0_wp) ) &
        error stop 'Tang--Toennies order-zero damping failed'
    if( abs(tang_toennies_damping(6,0.1_wp)-1.8180056068736556e-11_wp) > 1.0e-24_wp ) &
        error stop 'Tang--Toennies small-argument damping failed'
    inputs = [1.0_wp, -2.0_wp]; averages = 0.0_wp; deltas = 1.0_wp
    weights_1 = 0.0_wp; biases_1 = 0.0_wp; weights_2 = 0.0_wp; biases_2 = 0.0_wp; weights_3 = 0.0_wp
    call evaluate_two_hidden_network(inputs, averages, deltas, weights_1, biases_1, weights_2, biases_2, weights_3, &
        & 2.0_wp, activation_tanh, 3.0_wp, 4.0_wp, output)
    if( output /= 11.0_wp ) error stop 'dense network output scaling failed'
    minima = [0.0_wp, -4.0_wp]; maxima = [2.0_wp, 0.0_wp]
    call evaluate_minmax_two_hidden_tanh_network(inputs, minima, maxima, weights_1, biases_1, weights_2, biases_2, &
        & weights_3, 0.0_wp, -1.0_wp, 3.0_wp, output)
    if( output /= 1.0_wp ) error stop 'min--max network output scaling failed'
    three_weights_1 = reshape([0.20_wp, -0.10_wp, 0.30_wp, 0.25_wp], [2,2])
    three_weights_2 = reshape([0.15_wp, 0.35_wp, -0.20_wp, 0.10_wp], [2,2])
    three_weights_3 = reshape([0.40_wp, -0.30_wp, 0.05_wp, 0.20_wp], [2,2])
    three_weights_4(:,1) = [0.70_wp, -0.45_wp]
    three_biases_1 = [0.05_wp, -0.08_wp]; three_biases_2 = [0.03_wp, 0.02_wp]
    three_biases_3 = [-0.04_wp, 0.06_wp]; three_biases_4 = [0.11_wp]
    inputs = [0.40_wp, -0.25_wp]
    call evaluate_three_hidden_tanh_network(inputs, three_weights_1, three_biases_1, three_weights_2, &
        three_biases_2, three_weights_3, three_biases_3, three_weights_4, three_biases_4, three_output, three_jacobian)
    do input_index = 1, 2
        inputs(input_index) = inputs(input_index)-1.0e-5_wp
        call evaluate_three_hidden_tanh_network(inputs, three_weights_1, three_biases_1, three_weights_2, &
            three_biases_2, three_weights_3, three_biases_3, three_weights_4, three_biases_4, three_output_minus, &
            three_jacobian)
        inputs(input_index) = inputs(input_index)+2.0e-5_wp
        call evaluate_three_hidden_tanh_network(inputs, three_weights_1, three_biases_1, three_weights_2, &
            three_biases_2, three_weights_3, three_biases_3, three_weights_4, three_biases_4, three_output_plus, &
            three_jacobian)
        inputs(input_index) = inputs(input_index)-1.0e-5_wp
        call evaluate_three_hidden_tanh_network(inputs, three_weights_1, three_biases_1, three_weights_2, &
            three_biases_2, three_weights_3, three_biases_3, three_weights_4, three_biases_4, three_output, &
            three_jacobian)
        if( abs(three_jacobian(1,input_index)-(three_output_plus(1)-three_output_minus(1))/2.0e-5_wp) > 1.0e-9_wp ) &
            error stop 'three-layer network Jacobian failed'
    enddo
    descriptor = 2.0_wp; training_descriptors = 1.0_wp; descriptor_coefficients = 3.0_wp
    descriptor_permutations = 1
    call evaluate_matern52_sgdml(descriptor, training_descriptors, descriptor_coefficients, &
        descriptor_permutations, 2.0_wp, 0.5_wp, 4.0_wp, .true., energy_sgdml, descriptor_gradient)
    analytic_descriptor_gradient = descriptor_gradient(1)
    descriptor(1) = 2.0_wp-1.0e-5_wp
    call evaluate_matern52_sgdml(descriptor, training_descriptors, descriptor_coefficients, &
        descriptor_permutations, 2.0_wp, 0.5_wp, 4.0_wp, .false., energy_sgdml_minus, descriptor_gradient)
    descriptor(1) = 2.0_wp+1.0e-5_wp
    call evaluate_matern52_sgdml(descriptor, training_descriptors, descriptor_coefficients, &
        descriptor_permutations, 2.0_wp, 0.5_wp, 4.0_wp, .false., energy_sgdml_plus, descriptor_gradient)
    if( abs(analytic_descriptor_gradient-(energy_sgdml_plus-energy_sgdml_minus)/2.0e-5_wp) > 1.0e-9_wp ) &
        error stop 'sGDML descriptor derivative failed'
    if( energy_sgdml <= 4.0_wp ) error stop 'sGDML energy offset failed'
    atomic_numbers = [7, 8]; c6 = 16.7_wp; distance = 1.2_wp
    call evaluate_d3_bj_dispersion(distance, atomic_numbers, c6, 1.0_wp, 2.0_wp, 0.5299_wp, 2.20_wp, energy, derivative)
    distance(1) = 1.2_wp-1.0e-5_wp
    call evaluate_d3_bj_dispersion(distance, atomic_numbers, c6, 1.0_wp, 2.0_wp, 0.5299_wp, 2.20_wp, energy_minus)
    distance(1) = 1.2_wp+1.0e-5_wp
    call evaluate_d3_bj_dispersion(distance, atomic_numbers, c6, 1.0_wp, 2.0_wp, 0.5299_wp, 2.20_wp, energy_plus)
    if( abs(derivative(1)-(energy_plus-energy_minus)/2.0e-5_wp) > 1.0e-7_wp ) &
        error stop 'D3 distance derivative failed'
end program test_model_utilities
"""
        with tempfile.TemporaryDirectory(
            prefix="chempeslib-model-utilities-"
        ) as tmp:
            directory = Path(tmp)
            driver = directory / "driver.f90"
            executable = directory / "test_model_utilities"
            driver.write_text(driver_source)
            subprocess.run(
                [
                    compiler,
                    str(core / "chempeslib_kinds.f90"),
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_units.f90"),
                    str(core / "chempeslib_dispersion.f90"),
                    str(core / "chempeslib_neural_network.f90"),
                    str(core / "chempeslib_sgdml.f90"),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            subprocess.run([str(executable)], check=True, cwd=directory)

    def test_rkhs_mixed_radial_powers( self ) -> None:
        """Exercise the shared RKHS evaluator used by imported reactive PESs."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        core = repository / "chempeslib" / "core"
        driver_source = """\
program test_rkhs_mixed_radial_powers
    use chempeslib_kinds, only: wp
    use chempeslib_rkhs, only: evaluate_ts2_rp2_3d, evaluate_ts2_rp26_3d
    implicit none
    real(wp), parameter :: step = 1.0e-6_wp
    real(wp) :: angular_grid(2), coefficients(8), derivative(3), finite_difference
    real(wp) :: first_grid(2), point(3), second_grid(2), shifted_derivative(3)
    real(wp) :: value, value_minus, value_plus, wrapper_derivative(3), wrapper_value
    integer  :: coordinate
    angular_grid = [0.2_wp, 0.8_wp]
    first_grid   = [2.0_wp, 3.0_wp]
    second_grid  = [1.5_wp, 2.5_wp]
    coefficients = [0.3_wp, -0.2_wp, 0.5_wp, 0.7_wp, -0.4_wp, 0.1_wp, 0.9_wp, -0.6_wp]
    point        = [0.35_wp, 2.4_wp, 2.1_wp]
    call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, 4, 5, value, derivative)
    do coordinate=1, 3
        point(coordinate) = point(coordinate)-step
        call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, 4, 5, value_minus, &
            & shifted_derivative)
        point(coordinate) = point(coordinate)+2.0_wp*step
        call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, 4, 5, value_plus, &
            & shifted_derivative)
        point(coordinate) = point(coordinate)-step
        finite_difference = (value_plus-value_minus)/(2.0_wp*step)
        if( abs(derivative(coordinate)-finite_difference) > 2.0e-10_wp ) &
            error stop 'mixed-power RKHS derivative failed'
    enddo
    call evaluate_ts2_rp2_3d(point, angular_grid, first_grid, second_grid, coefficients, 6, 6, value, derivative)
    call evaluate_ts2_rp26_3d(point, angular_grid, first_grid, second_grid, coefficients, wrapper_value, &
        & wrapper_derivative)
    if( abs(value-wrapper_value) > epsilon(value) .or. &
            any(abs(derivative-wrapper_derivative) > epsilon(value)) ) &
        error stop 'm=6 RKHS compatibility wrapper failed'
end program test_rkhs_mixed_radial_powers
"""
        with tempfile.TemporaryDirectory(prefix="chempeslib-rkhs-core-") as tmp:
            directory = Path(tmp)
            driver = directory / "driver.f90"
            executable = directory / "test_rkhs"
            driver.write_text(driver_source)
            subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    str(core / "chempeslib_kinds.f90"),
                    str(core / "chempeslib_rkhs.f90"),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            subprocess.run([str(executable)], check=True, cwd=directory)

    def test_units_geometry_and_status_contract( self ) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        core = repository / "chempeslib" / "core"
        source_names = (
            "chempeslib_kinds.f90",
            "chempeslib_atomic_elements.f90",
            "chempeslib_constants.f90",
            "chempeslib_units.f90",
            "chempeslib_legacy_units.f90",
            "chempeslib_geometry.f90",
            "chempeslib_interpolation.f90",
            "chempeslib_quadrature.f90",
            "chempeslib_special_functions.f90",
            "chempeslib_linear_algebra.f90",
            "chempeslib_dsyev.f90",
            "chempeslib_internal_coordinates.f90",
            "chempeslib_legacy_coordinates.f90",
            "chempeslib_status.f90",
            "chempeslib_contract.f90",
            "chempeslib_finite_difference.f90",
        )
        driver_source = """
program test_fortran_core
    use chempeslib_atomic_elements, only: all_atomic_numbers_valid, atomic_mass_u, atomic_number, atomic_symbol, &
        is_valid_atomic_number, is_valid_atomic_symbol
    use chempeslib_contract, only: pes_metadata_t, pes_request_t, pes_result_t, &
        representation_adiabatic
    use chempeslib_finite_difference, only: central_finite_difference, central_finite_difference_gradient
    use chempeslib_geometry, only: all_pair_distance_jacobian, all_pair_distances, &
        all_pair_distances_and_jacobian, cartesian_distance, compute_cross_product_3d, compute_dot_product_3d, &
        cosine_between_vectors, cross_product_3d, dot_product_3d, fill_distance_matrix, &
        flatten_cartesian_coordinates, ordered_pair_distance_jacobian, ordered_pair_distances, &
        reshape_cartesian_coordinates, &
        transform_internal_gradient_to_cartesian, triatomic_distance_jacobian
    use chempeslib_internal_coordinates, only: finalize_legacy_triatomic_surface, &
        prepare_legacy_triatomic_coordinates, rigid_diatom_jacobi_coordinates
    use chempeslib_interpolation, only: cubic_spline_coefficients, cubic_spline_polynomial_coefficients, &
        evaluate_cubic_spline, evaluate_cubic_spline_polynomial, evaluate_tabulated_cubic_spline, &
        prepare_tabulated_cubic_spline
    use chempeslib_kinds, only: dp, real32, real64, sp, wp
    use chempeslib_linear_algebra, only: symmetric_eigendecomposition
    use chempeslib_quadrature, only: gauss_legendre_rule
    use chempeslib_special_functions, only: associated_legendre_polynomial
    use chempeslib_constants, only: codata_adjustment_year, PI
    use chempeslib_legacy_coordinates, only: cartesian_to_potlib_coordinates, &
        legacy_triatomic_distances_to_bohr, triatomic_distances_to_bohr
    use chempeslib_legacy_units, only: legacy_bohr_to_angstrom, &
        legacy_coordinates_to_bohr, legacy_energy_to_electronvolt, &
        legacy_gradient_to_electronvolt_per_angstrom, &
        legacy_hartree_to_electronvolt
    use chempeslib_status, only: chempeslib_status_t, &
        status_derivative_unavailable, status_internal_error, &
        status_invalid_input, status_model_unavailable, &
        status_numerical_error, status_success
    use chempeslib_units, only: angstrom_to_bohr, bohr_to_angstrom, &
        electronvolt_to_hartree, electronvolt_to_inverse_centimeter, &
        hartree_per_bohr_to_ev_per_angstrom, hartree_to_electronvolt, &
        hartree_to_inverse_centimeter, hartree_to_kilocalorie_per_mole
    implicit none

    real(wp) :: first_point(3), second_point(3), coordinates(3,3)
    real(wp) :: distances(3,3), converted(1,3), flat_coordinates(9)
    real(wp) :: reshaped_coordinates(3,3)
    real(wp) :: coordinate_jacobian(2,3), internal_gradient(2)
    real(wp) :: internal_gradient_matrix(2,2), cartesian_gradient_matrix(2,3)
    real(wp) :: internal_gradient_tensor(2,2,2), cartesian_gradient_tensor(2,2,3)
    real(wp) :: atom_gradient_matrix(2,1,3), atom_gradient_tensor(2,2,1,3)
    real(wp) :: cartesian_gradient(3), stored_cross_product(3), stored_dot_product
    real(wp) :: potlib_coordinates(9)
    real(wp) :: pair_distances(3)
    real(wp) :: triatomic_jacobian(3,9)
    real(wp) :: four_atom_coordinates(4,3), six_distances(6)
    real(wp) :: six_distance_jacobian(6,12), flat_four_atom_coordinates(12)
    real(wp) :: surface_energy(1), surface_gradient(1,3,3)
    real(wp) :: surface_coupling(1,1,3,3)
    real(wp) :: surface_energy_hartree, surface_internal_gradient(3)
    real(wp) :: finite_values(2), finite_gradient(2,9), finite_hessian(2,9,9)
    real(wp) :: symmetric_matrix(2,2), eigenvalues(2), eigenvectors(2,2)
    real(wp) :: spline_coordinates(3), spline_values(3), spline_second(3), spline_third(3), spline_first(3)
    real(wp) :: polynomial_coordinates(4), polynomial_values(4), polynomial_first(4)
    real(wp) :: polynomial_second(4), polynomial_third(4), quadrature_nodes(4), quadrature_weights(4)
    real(wp) :: jacobi_cosine, jacobi_distance, spline_value, spline_first_value, spline_second_value
    type(chempeslib_status_t) :: evaluation_status
    logical                  :: jacobi_valid
    integer                  :: conversion_status, i, j, solver_status

    if( atomic_number('H') /= 1 .or. atomic_number(' cl ') /= 17 ) &
        error stop 'atomic-symbol lookup failed'
    if( atomic_number('D') /= 1 .or. atomic_number('t') /= 1 ) &
        error stop 'hydrogen-isotope alias lookup failed'
    if( atomic_number('Xx') /= 0 .or. atomic_symbol(118) /= 'Og' ) &
        error stop 'atomic-element boundary lookup failed'
    if( atomic_symbol(0) /= '  ' .or. is_valid_atomic_number(119) ) &
        error stop 'invalid atomic-number handling failed'
    if( .not. is_valid_atomic_symbol('he') .or. is_valid_atomic_symbol('Xx') ) &
        error stop 'atomic-symbol validation failed'
    if( .not. all_atomic_numbers_valid([1, 7, 35]) .or. &
        all_atomic_numbers_valid([1, 0, 35]) ) error stop 'atomic-number array validation failed'
    if( abs(atomic_mass_u(8)-15.99940492_wp) > epsilon(1.0_wp) .or. &
        abs(atomic_mass_u('o')-15.99940492_wp) > epsilon(1.0_wp) ) &
        error stop 'standard atomic-mass lookup failed'
    if( sp /= real32 ) error stop 'single-precision kind is not binary32'
    if( dp /= real64 ) error stop 'double-precision kind is not binary64'
    if( wp /= dp ) error stop 'default working precision is not double precision'
    if( precision(0.0_wp) < 15 .or. range(0.0_wp) < 307 ) &
        error stop 'working precision contract is too small'
    if( codata_adjustment_year /= 2022 ) error stop 'CODATA version changed'
    if( abs(cos(PI)+1.0_wp) > epsilon(1.0_wp) ) &
        error stop 'canonical PI is inconsistent'
    if( abs(associated_legendre_polynomial(2,0,0.5_wp)+0.125_wp) > epsilon(1.0_wp) .or. &
        abs(associated_legendre_polynomial(2,2,0.5_wp)-2.25_wp) > 4.0_wp*epsilon(1.0_wp) ) &
        error stop 'associated Legendre polynomial failed'
    if( bohr_to_angstrom /= 0.529177210544_wp ) &
        error stop 'canonical length conversion changed'
    if( hartree_to_electronvolt /= 27.211386245981_wp ) &
        error stop 'canonical energy conversion changed'
    if( abs(hartree_per_bohr_to_ev_per_angstrom-51.42206751119799_wp) &
        > 4.0_wp*epsilon(hartree_per_bohr_to_ev_per_angstrom)* &
        abs(hartree_per_bohr_to_ev_per_angstrom) ) &
        error stop 'canonical gradient conversion changed'
    if( abs(hartree_to_kilocalorie_per_mole-627.5094740628975_wp) &
        > 4.0_wp*epsilon(hartree_to_kilocalorie_per_mole)* &
        abs(hartree_to_kilocalorie_per_mole) ) &
        error stop 'canonical molar-energy conversion changed'
    if( abs(hartree_to_inverse_centimeter-219474.63136314_wp) &
        > 4.0_wp*epsilon(hartree_to_inverse_centimeter)* &
        abs(hartree_to_inverse_centimeter) ) &
        error stop 'canonical Hartree wavenumber changed'
    if( abs(electronvolt_to_inverse_centimeter-8065.543937349212_wp) &
        > 4.0_wp*epsilon(electronvolt_to_inverse_centimeter)* &
        abs(electronvolt_to_inverse_centimeter) ) &
        error stop 'canonical electronvolt wavenumber changed'
    if( abs(angstrom_to_bohr*bohr_to_angstrom-1.0_wp) &
        > epsilon(1.0_wp) ) error stop 'length conversion is inconsistent'
    if( abs(electronvolt_to_hartree*hartree_to_electronvolt-1.0_wp) &
        > epsilon(1.0_wp) ) error stop 'energy conversion is inconsistent'

    symmetric_matrix(1,:) = [2.0_wp, 1.0_wp]
    symmetric_matrix(2,:) = [1.0_wp, 2.0_wp]
    call symmetric_eigendecomposition(symmetric_matrix, eigenvalues, eigenvectors, solver_status)
    if( solver_status /= 0 .or. any(abs(eigenvalues-[1.0_wp, 3.0_wp]) > 16.0_wp*epsilon(1.0_wp)) ) &
        error stop 'symmetric eigendecomposition failed'
    if( any(abs(matmul(symmetric_matrix,eigenvectors(:,1))-eigenvalues(1)*eigenvectors(:,1)) &
        > 32.0_wp*epsilon(1.0_wp)) ) error stop 'symmetric eigenvector residual failed'
    call symmetric_eigendecomposition(symmetric_matrix, eigenvalues, info=solver_status)
    if( solver_status /= 0 .or. any(abs(eigenvalues-[1.0_wp, 3.0_wp]) > 16.0_wp*epsilon(1.0_wp)) ) &
        error stop 'symmetric eigenvalue-only operation failed'

    spline_coordinates = [0.0_wp, 1.0_wp, 2.0_wp]
    spline_values      = [0.0_wp, 1.0_wp, 4.0_wp]
    call cubic_spline_coefficients(spline_coordinates, spline_values, 0.0_wp, 4.0_wp, spline_second)
    call evaluate_cubic_spline(spline_coordinates, spline_values, spline_second, 1.5_wp, spline_value)
    if( abs(spline_value-2.25_wp) > 32.0_wp*epsilon(1.0_wp) ) &
        error stop 'clamped cubic spline failed'
    polynomial_coordinates = [0.0_wp, 1.0_wp, 2.0_wp, 3.0_wp]
    polynomial_values      = polynomial_coordinates**3
    call cubic_spline_polynomial_coefficients(polynomial_coordinates, polynomial_values, polynomial_first, &
        polynomial_second, polynomial_third)
    spline_value = evaluate_cubic_spline_polynomial(polynomial_coordinates, polynomial_values, polynomial_first, &
        polynomial_second, polynomial_third, 1.5_wp)
    if( abs(spline_value-3.375_wp) > 64.0_wp*epsilon(1.0_wp) ) &
        error stop 'local cubic-polynomial spline failed'
    call gauss_legendre_rule(0.0_wp, 1.0_wp, quadrature_nodes, quadrature_weights)
    if( abs(dot_product(quadrature_weights,quadrature_nodes**4)-0.2_wp) > 64.0_wp*epsilon(1.0_wp) ) &
        error stop 'Gauss--Legendre quadrature failed'
    spline_values  = spline_coordinates
    spline_second  = 0.0_wp
    call prepare_tabulated_cubic_spline(spline_coordinates, spline_values, 1.0e-12_wp, spline_second, &
        spline_third, spline_first)
    call evaluate_tabulated_cubic_spline(spline_coordinates, spline_values, 1.5_wp, spline_second, spline_third, &
        spline_first, spline_value, spline_first_value, spline_second_value)
    if( abs(spline_value-1.5_wp) > 32.0_wp*epsilon(1.0_wp) .or. &
        abs(spline_first_value-1.0_wp) > 32.0_wp*epsilon(1.0_wp) .or. &
        abs(spline_second_value) > 32.0_wp*epsilon(1.0_wp) ) &
        error stop 'prepared tabulated cubic spline failed'

    if( legacy_bohr_to_angstrom /= 0.52917718887329101562_wp ) &
        error stop 'legacy length rounding changed'
    if( legacy_hartree_to_electronvolt /= &
        27.211385726928710938_wp ) &
        error stop 'legacy energy rounding changed'
    call legacy_coordinates_to_bohr( &
        reshape([legacy_bohr_to_angstrom, 0.0_wp, 0.0_wp], [1,3]), &
        converted )
    if( converted(1,1) /= 1.0_wp ) &
        error stop 'legacy coordinate conversion failed'
    if( legacy_energy_to_electronvolt(1.0_wp) /= &
        legacy_hartree_to_electronvolt ) &
        error stop 'legacy energy conversion failed'

    first_point = [0.0_wp, 0.0_wp, 0.0_wp]
    second_point = [3.0_wp, 4.0_wp, 12.0_wp]
    if( cartesian_distance(first_point,second_point) /= 13.0_wp ) &
        error stop 'Cartesian distance failed'
    if( dot_product_3d([1.0_wp,2.0_wp,3.0_wp], &
        [4.0_wp,5.0_wp,6.0_wp]) /= 32.0_wp ) &
        error stop 'dot product failed'
    if( any(cross_product_3d([1.0_wp,0.0_wp,0.0_wp], &
        [0.0_wp,1.0_wp,0.0_wp]) /= [0.0_wp,0.0_wp,1.0_wp]) ) &
        error stop 'cross product failed'
    call compute_cross_product_3d(stored_cross_product, [1.0_wp,0.0_wp,0.0_wp], &
        [0.0_wp,1.0_wp,0.0_wp])
    if( any(stored_cross_product /= [0.0_wp,0.0_wp,1.0_wp]) ) &
        error stop 'stored cross product failed'
    call compute_dot_product_3d(stored_dot_product, [1.0_wp,2.0_wp,3.0_wp], &
        [4.0_wp,5.0_wp,6.0_wp])
    if( stored_dot_product /= 32.0_wp ) error stop 'stored dot product failed'
    if( abs(cosine_between_vectors([1.0_wp,0.0_wp,0.0_wp], &
        [0.0_wp,1.0_wp,0.0_wp])) > epsilon(1.0_wp) ) &
        error stop 'angle cosine failed'
    coordinates = 0.0_wp
    coordinates(1,:) = [1.0_wp, 2.0_wp, 3.0_wp]
    coordinates(2,:) = [4.0_wp, 5.0_wp, 6.0_wp]
    coordinates(3,:) = [7.0_wp, 8.0_wp, 9.0_wp]
    call flatten_cartesian_coordinates(coordinates, flat_coordinates)
    if( any(flat_coordinates /= [1.0_wp, 2.0_wp, 3.0_wp, &
        4.0_wp, 5.0_wp, 6.0_wp, 7.0_wp, 8.0_wp, &
        9.0_wp]) ) error stop 'Cartesian flattening order changed'
    call reshape_cartesian_coordinates(flat_coordinates, reshaped_coordinates)
    if( any(reshaped_coordinates /= coordinates) ) &
        error stop 'Cartesian reshaping order changed'
    call cartesian_to_potlib_coordinates( &
        coordinates, 3, 1, potlib_coordinates, conversion_status )
    if( conversion_status /= 0 .or. any(potlib_coordinates /= flat_coordinates) ) &
        error stop 'POTLIB Cartesian flattening changed'
    coordinate_jacobian(1,:) = [1.0_wp, 2.0_wp, 3.0_wp]
    coordinate_jacobian(2,:) = [4.0_wp, 5.0_wp, 6.0_wp]
    internal_gradient = [2.0_wp, 3.0_wp]
    call transform_internal_gradient_to_cartesian( &
        internal_gradient, coordinate_jacobian, cartesian_gradient )
    if( any(cartesian_gradient /= [14.0_wp, 19.0_wp, 24.0_wp]) ) &
        error stop 'vector chain-rule transformation failed'
    internal_gradient_matrix(1,:) = internal_gradient
    internal_gradient_matrix(2,:) = [-1.0_wp, 4.0_wp]
    call transform_internal_gradient_to_cartesian( &
        internal_gradient_matrix, coordinate_jacobian, cartesian_gradient_matrix )
    if( any(cartesian_gradient_matrix(1,:) /= cartesian_gradient) .or. &
        any(cartesian_gradient_matrix(2,:) /= [15.0_wp, 18.0_wp, 21.0_wp]) ) &
        error stop 'matrix chain-rule transformation failed'
    call transform_internal_gradient_to_cartesian( &
        internal_gradient_matrix, coordinate_jacobian, atom_gradient_matrix )
    if( any(atom_gradient_matrix(1,1,:) /= cartesian_gradient) .or. &
        any(atom_gradient_matrix(2,1,:) /= [15.0_wp, 18.0_wp, 21.0_wp]) ) &
        error stop 'atom-shaped matrix chain-rule transformation failed'
    internal_gradient_tensor = 0.0_wp
    internal_gradient_tensor(1,2,:) = internal_gradient
    call transform_internal_gradient_to_cartesian( &
        internal_gradient_tensor, coordinate_jacobian, cartesian_gradient_tensor )
    if( any(cartesian_gradient_tensor(1,2,:) /= cartesian_gradient) ) &
        error stop 'tensor chain-rule transformation failed'
    call transform_internal_gradient_to_cartesian( &
        internal_gradient_tensor, coordinate_jacobian, atom_gradient_tensor )
    if( any(atom_gradient_tensor(1,2,1,:) /= cartesian_gradient) ) &
        error stop 'atom-shaped tensor chain-rule transformation failed'
    coordinates = 0.0_wp
    coordinates(2,1) = 3.0_wp
    coordinates(3,2) = 4.0_wp
    call fill_distance_matrix( coordinates, distances )
    if( distances(1,2) /= 3.0_wp &
        .or. distances(1,3) /= 4.0_wp &
        .or. distances(2,3) /= 5.0_wp ) &
        error stop 'distance matrix failed'
    if( any(distances /= transpose(distances)) ) &
        error stop 'distance matrix is not symmetric'
    call fill_distance_matrix(coordinates(:,1), coordinates(:,2), coordinates(:,3), distances)
    if( distances(1,2) /= 3.0_wp .or. distances(1,3) /= 4.0_wp .or. &
        distances(2,3) /= 5.0_wp ) error stop 'component-array distance matrix failed'
    coordinates = 0.0_wp
    coordinates(2,1) = 3.0_wp*legacy_bohr_to_angstrom
    coordinates(3,1) = 3.0_wp*legacy_bohr_to_angstrom
    coordinates(3,2) = 4.0_wp*legacy_bohr_to_angstrom
    call legacy_triatomic_distances_to_bohr(coordinates, pair_distances)
    if( any(abs(pair_distances-[3.0_wp, 4.0_wp, 5.0_wp]) &
        > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'legacy triatomic distances failed'
    coordinates(2,1) = 3.0_wp*bohr_to_angstrom
    coordinates(3,1) = 3.0_wp*bohr_to_angstrom
    coordinates(3,2) = 4.0_wp*bohr_to_angstrom
    call triatomic_distances_to_bohr(coordinates, pair_distances)
    if( any(abs(pair_distances-[3.0_wp, 4.0_wp, 5.0_wp]) &
        > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'canonical triatomic distances failed'
    call triatomic_distance_jacobian(coordinates, pair_distances, triatomic_jacobian)
    if( any(abs(pair_distances-bohr_to_angstrom*[3.0_wp, 4.0_wp, 5.0_wp]) &
        > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'triatomic distance Jacobian distances failed'
    if( any(abs(triatomic_jacobian(1,:)-[-1.0_wp, 0.0_wp, 0.0_wp, &
        1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp]) &
        > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'triatomic distance Jacobian orientation failed'
    four_atom_coordinates = 0.0_wp
    four_atom_coordinates(2,1) = 3.0_wp
    four_atom_coordinates(3,2) = 4.0_wp
    four_atom_coordinates(4,3) = 12.0_wp
    call all_pair_distances(four_atom_coordinates, six_distances)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, 5.0_wp, &
        sqrt(153.0_wp), sqrt(160.0_wp)]) ) error stop 'distance-only matrix operation failed'
    call flatten_cartesian_coordinates(four_atom_coordinates, flat_four_atom_coordinates)
    call all_pair_distances(flat_four_atom_coordinates, six_distances)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, 5.0_wp, &
        sqrt(153.0_wp), sqrt(160.0_wp)]) ) error stop 'distance-only vector operation failed'
    call ordered_pair_distances(four_atom_coordinates, [1, 1, 1, 3, 2, 2], [2, 3, 4, 4, 4, 3], six_distances)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, sqrt(160.0_wp), &
        sqrt(153.0_wp), 5.0_wp]) ) error stop 'ordered-pair matrix distances failed'
    call ordered_pair_distances(flat_four_atom_coordinates, [1, 1, 1, 3, 2, 2], [2, 3, 4, 4, 4, 3], &
        six_distances)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, sqrt(160.0_wp), &
        sqrt(153.0_wp), 5.0_wp]) ) error stop 'ordered-pair vector distances failed'
    call all_pair_distances_and_jacobian(four_atom_coordinates, six_distances, six_distance_jacobian)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, 5.0_wp,  &
        sqrt(153.0_wp), sqrt(160.0_wp)]) ) error stop 'all-pair matrix distances failed'
    call all_pair_distances_and_jacobian(flat_four_atom_coordinates, six_distances, six_distance_jacobian)
    if( any(six_distances /= [3.0_wp, 4.0_wp, 12.0_wp, 5.0_wp, &
        sqrt(153.0_wp), sqrt(160.0_wp)]) ) error stop 'all-pair vector distances failed'
    if( any(abs(six_distance_jacobian(1,:)-[-1.0_wp, 0.0_wp, 0.0_wp, &
        1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 0.0_wp]) > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'all-pair Jacobian orientation failed'
    six_distance_jacobian = 0.0_wp
    call all_pair_distance_jacobian(flat_four_atom_coordinates, six_distances, six_distance_jacobian)
    if( any(abs(six_distance_jacobian(1,:)-[-1.0_wp, 0.0_wp, 0.0_wp, &
        1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
        0.0_wp, 0.0_wp, 0.0_wp]) > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'supplied-distance all-pair Jacobian failed'
    call ordered_pair_distance_jacobian(flat_four_atom_coordinates, [1, 3, 1], [2, 4, 4], &
        six_distances([1, 6, 3]), six_distance_jacobian(1:3,:))
    if( any(abs(six_distance_jacobian(2,7:12)-[0.0_wp, 4.0_wp/sqrt(160.0_wp), &
        -12.0_wp/sqrt(160.0_wp), 0.0_wp, -4.0_wp/sqrt(160.0_wp), &
        12.0_wp/sqrt(160.0_wp)]) > 8.0_wp*epsilon(1.0_wp)) ) &
        error stop 'ordered-pair Jacobian failed'
    coordinates = 0.0_wp
    coordinates(1,1) = -2.0_wp*bohr_to_angstrom
    coordinates(2,3) = -16.0_wp/30.0_wp
    coordinates(3,3) = 14.0_wp/30.0_wp
    call rigid_diatom_jacobi_coordinates(coordinates, [14.0_wp, 16.0_wp], jacobi_distance, jacobi_cosine, &
        jacobi_valid)
    if( .not. jacobi_valid .or. abs(jacobi_distance-2.0_wp) > 8.0_wp*epsilon(1.0_wp) .or. &
        abs(jacobi_cosine) > 8.0_wp*epsilon(1.0_wp) ) error stop 'rigid-diatom Jacobi adapter failed'
    coordinates = 0.0_wp
    coordinates(2,1) = 3.0_wp*bohr_to_angstrom
    coordinates(3,1) = 3.0_wp*bohr_to_angstrom
    coordinates(3,2) = 4.0_wp*bohr_to_angstrom
    call prepare_legacy_triatomic_coordinates(coordinates, pair_distances, triatomic_jacobian)
    call test_triatomic_kernel(pair_distances, 1, surface_energy_hartree, surface_internal_gradient)
    call finalize_legacy_triatomic_surface( &
        1, surface_energy_hartree, surface_internal_gradient, triatomic_jacobian, &
        surface_energy, surface_gradient, surface_coupling)
    if( surface_energy(1) /= 12.0_wp*hartree_to_electronvolt ) &
        error stop 'internal-coordinate driver energy conversion failed'
    if( any(abs(surface_gradient(1,:,:)-hartree_per_bohr_to_ev_per_angstrom*reshape([ &
        -2.8_wp, 1.0_wp, 1.8_wp, -2.4_wp, -2.0_wp, 4.4_wp, &
        0.0_wp, 0.0_wp, 0.0_wp], [3,3])) > &
        64.0_wp*epsilon(1.0_wp)*hartree_per_bohr_to_ev_per_angstrom*5.0_wp) ) &
        error stop 'internal-coordinate driver gradient transformation failed'
    if( any(surface_coupling /= 0.0_wp) ) &
        error stop 'internal-coordinate driver coupling initialization failed'

    if( status_success /= 0 .or. status_derivative_unavailable /= 1 &
        .or. status_invalid_input /= 2 .or. status_internal_error /= 3 &
        .or. status_model_unavailable /= 4 &
        .or. status_numerical_error /= 5 ) error stop 'status contract changed'
    if( evaluation_status%failed() ) error stop 'default status is not successful'
    call evaluation_status%set(status_invalid_input, 'invalid geometry')
    if( .not. evaluation_status%failed() ) error stop 'failure status was not recorded'
    if( evaluation_status%code /= status_invalid_input ) error stop 'wrong failure code'
    if( trim(evaluation_status%message) /= 'invalid geometry' ) error stop 'wrong failure message'
    call evaluation_status%set(status_internal_error, 'must preserve first failure')
    if( evaluation_status%code /= status_invalid_input ) error stop 'first failure was overwritten'
    call evaluation_status%clear()
    if( evaluation_status%failed() .or. len_trim(evaluation_status%message) /= 0 ) &
        error stop 'status reset failed'
    block
        type(pes_metadata_t) :: metadata
        type(pes_request_t)  :: request
        type(pes_result_t)   :: result
        metadata%system_name  = 'H3'
        metadata%surface_name = 'quadratic_test'
        allocate(metadata%atom_symbols(3))
        metadata%atom_symbols = ['H  ', 'H  ', 'H  ']
        metadata%state_count = 1
        metadata%capabilities%gradient = .true.
        request%representation = representation_adiabatic
        request%gradient = .true.
        allocate(result%energy(1), result%gradient(1,3,3))
        result%energy = 0.0_wp; result%gradient = 0.0_wp
        call result%validate(metadata, request, evaluation_status)
        if( evaluation_status%failed() ) error stop 'valid PES contract was rejected'
        call result%clear()
        if( allocated(result%energy) .or. allocated(result%gradient) ) &
            error stop 'PES result clear failed'
        request%nonadiabatic_coupling = .true.
        call request%validate(metadata, evaluation_status)
        if( evaluation_status%code /= status_derivative_unavailable ) &
            error stop 'unsupported request did not report derivative status'
    end block
    call evaluation_status%clear()
    coordinates(1,:) = [1.0_wp, 2.0_wp, 3.0_wp]
    coordinates(2,:) = [4.0_wp, 5.0_wp, 6.0_wp]
    coordinates(3,:) = [7.0_wp, 8.0_wp, 9.0_wp]
    call central_finite_difference(test_quadratic_evaluator, coordinates, 1.0e-3_wp, finite_values, &
        finite_gradient, finite_hessian, evaluation_status)
    call flatten_cartesian_coordinates(coordinates, flat_coordinates)
    if( evaluation_status%failed() ) error stop 'finite-difference evaluation failed'
    if( any(abs(finite_gradient(1,:)-2.0_wp*flat_coordinates) > 1.0e-9_wp) ) &
        error stop 'finite-difference gradient failed'
    if( any(abs(finite_gradient(2,:)-1.0_wp) > 1.0e-10_wp) ) &
        error stop 'finite-difference linear gradient failed'
    do i = 1, 9
        if( abs(finite_hessian(1,i,i)-2.0_wp) > 1.0e-7_wp ) &
            error stop 'finite-difference Hessian diagonal failed'
        do j = 1, 9
            if( i /= j .and. abs(finite_hessian(1,i,j)) > 1.0e-7_wp ) &
                error stop 'finite-difference Hessian off-diagonal failed'
        enddo
    enddo
    if( maxval(abs(finite_hessian(2,:,:))) > 1.0e-7_wp ) &
        error stop 'finite-difference linear Hessian failed'
    finite_values = 0.0_wp; finite_gradient = 0.0_wp
    call central_finite_difference_gradient(test_quadratic_evaluator, coordinates, 1.0e-3_wp, finite_values, &
        finite_gradient, evaluation_status)
    if( evaluation_status%failed() ) error stop 'gradient-only finite-difference evaluation failed'
    if( any(abs(finite_gradient(1,:)-2.0_wp*flat_coordinates) > 1.0e-9_wp) ) &
        error stop 'gradient-only finite-difference quadratic result failed'
    if( any(abs(finite_gradient(2,:)-1.0_wp) > 1.0e-10_wp) ) &
        error stop 'gradient-only finite-difference linear result failed'
    contains
    subroutine test_triatomic_kernel( distances_bohr, derivative_order, energy_hartree, gradient_hartree_per_bohr )
        real(wp), intent(in)  :: distances_bohr(3)
        integer, intent(in)       :: derivative_order
        real(wp), intent(out) :: energy_hartree, gradient_hartree_per_bohr(3)
        energy_hartree = sum(distances_bohr)
        gradient_hartree_per_bohr = 0.0_wp
        if( derivative_order == 1 ) gradient_hartree_per_bohr = [1.0_wp, 2.0_wp, 3.0_wp]
    end subroutine test_triatomic_kernel

    subroutine test_quadratic_evaluator( coordinates, values, status )
        real(wp), intent(in)                    :: coordinates(:,:)
        real(wp), intent(out)                   :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
        values(1) = sum(coordinates*coordinates)
        values(2) = sum(coordinates)
    end subroutine test_quadratic_evaluator
end program test_fortran_core
"""
        with tempfile.TemporaryDirectory(prefix="chempeslib-fortran-core-") as tmp:
            directory = Path(tmp)
            driver = directory / "driver.f90"
            executable = directory / "test_fortran_core"
            driver.write_text(driver_source)
            subprocess.run(
                [
                    compiler,
                    *(str(core / name) for name in source_names),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            subprocess.run([str(executable)], check=True)


if __name__ == "__main__":
    unittest.main()
