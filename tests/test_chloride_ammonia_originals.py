"""Compare the chloride-exchange and F + ammonia surfaces with independently compiled original Fortran."""

import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from importlib import import_module
from pathlib import Path

import numpy as np

from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates


ROOT = Path(__file__).resolve().parents[1]
BOHR_ANGSTROM = 0.529177210544
HARTREE_EV = 27.211386245981
CMC = "CH3Cl2m_Tucker_Truhlar_1990"
FNH3 = "FNH3_FI_NN_2019"


def native_results(surface, natoms, calls):
    """Compile the public module with bounds checks and evaluate each requested geometry."""
    compiler = shutil.which("gfortran")
    if not compiler:
        raise unittest.SkipTest("gfortran is required for the independent PES comparisons")
    system = surface.split("_")[0]
    source = ROOT / "chempeslib" / system / (surface + ".f90")
    support = []
    if surface == FNH3:
        parameters = source.with_name("chempeslib_fnh3_finn_parameters.f90")
        if not parameters.is_file():
            raise AssertionError("Import the FNH3 parameters first with chempeslib/FNH3/import_release.py")
        support.append(parameters)
    dependencies = core_fortran_dependencies(source.read_text(), support)
    driver = f"""program compare_surface
    use chempeslib_{surface.lower()}_pes, only: evaluate
    use chempeslib_status, only: chempeslib_status_t
    use chempeslib_kinds, only: wp
    implicit none
    integer, parameter :: n = {natoms}
    real(wp) :: x(n,3), p(1), g(1,n,3), d(1,1,n,3)
    integer :: i, igrad, ios
    type(chempeslib_status_t) :: status
    do
        read(*,*,iostat=ios) igrad, (x(i,:), i=1,n)
        if (ios /= 0) exit
        call evaluate(x, igrad, p, g, d, status)
        write(*,'(i3,*(1x,es26.17e3))') status%code, p, (g(1,i,:), i=1,n), maxval(abs(d))
    enddo
end program compare_surface
"""
    lines = [str(order) + " " + " ".join(map(str, np.ravel(xyz))) for order, xyz in calls]
    with tempfile.TemporaryDirectory(prefix="original-pes-") as directory:
        work = Path(directory)
        (work / "compare.f90").write_text(driver)
        subprocess.run([compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror", "-fcheck=all",
                        *map(str, dependencies), *map(str, support), str(source), "compare.f90", "-o", "compare"],
                       cwd=work, check=True)
        output = subprocess.run([str(work / "compare")], input="\n".join(lines) + "\n", text=True,
                                capture_output=True, check=True, cwd=work).stdout
    return np.loadtxt(output.splitlines())


class OriginalFortranTest(unittest.TestCase):
    def compare(self, surface):
        fixture = ROOT / "tests/data" / (surface.lower() + "_original.json")
        original = json.loads(fixture.read_text())
        atoms = original["atom_order"]
        system = surface.split("_")[0]
        points = original["points"]
        analytic = surface == CMC
        calls = [(int(analytic), np.asarray(p["coordinates_angstrom"])) for p in points]
        for index, name in enumerate(REGRESSION_GEOMETRY_NAMES, 1):
            point = next(p for p in points if p["name"] == "catalog:" + name)
            np.testing.assert_allclose(point["coordinates_angstrom"], coordinates(len(atoms), index, system_name=system),
                                       atol=2e-15, rtol=0.0)
        xyz = calls[0][1]
        calls.extend([(0, xyz), (2 if analytic else 1, xyz), (0, np.zeros_like(xyz))])
        displacements = []
        if analytic:
            # Check all 18 public derivatives independently of the original gradient routine too.
            distorted = next(np.asarray(p["coordinates_angstrom"]) for p in points if p["name"] == "distorted complex")
            step = 1.0e-5
            for component in range(distorted.size):
                delta = np.zeros_like(distorted)
                delta.flat[component] = step
                displacements.extend([(0, distorted + delta), (0, distorted - delta)])
        values = native_results(surface, len(atoms), calls + displacements)
        table = values[:len(calls)]
        if analytic:
            perturbed = values[len(calls):]
            np.testing.assert_array_equal(perturbed[:, 0], 0)
            numerical = (perturbed[::2, 1] - perturbed[1::2, 1])/(2*step)
            index = next(i for i, p in enumerate(points) if p["name"] == "distorted complex")
            np.testing.assert_allclose(numerical, table[index, 2:-1], rtol=2e-7, atol=5e-8)
        np.testing.assert_array_equal(table[:-2, 0], 0)
        scale = HARTREE_EV if analytic else 1.0
        np.testing.assert_allclose(table[:-3, 1], [scale*p["energy"] for p in points], atol=2e-11, rtol=5e-13)
        np.testing.assert_allclose(table[-3, 1], table[0, 1], rtol=0, atol=2e-14)
        np.testing.assert_array_equal(table[:-2, -1], 0)
        np.testing.assert_array_equal(table[-3, 2:-1], 0)
        self.assertTrue(np.all(table[-2:, 0] != 0))
        self.assertTrue(np.all(np.isnan(table[-2:, 1:-1])))
        if analytic:
            for row, point in zip(table, points):
                gradient = row[2:-1].reshape(-1, 3)
                expected = np.asarray(point["gradient"])*HARTREE_EV/BOHR_ANGSTROM
                np.testing.assert_allclose(gradient, expected, atol=2e-10, rtol=5e-13)
                np.testing.assert_allclose(gradient.sum(axis=0), 0.0, atol=2e-10, rtol=0.0)
        else:
            np.testing.assert_array_equal(table[:-2, 2:-1], 0)

    def test_original_tucker_chloride_exchange(self):
        self.compare(CMC)

    def test_original_fluorine_ammonia(self):
        self.compare(FNH3)

    def test_fluorine_ammonia_parameter_integrity(self):
        from chempeslib.FNH3.import_release import PARAMETER_MODULE, materialize, parameter_arrays

        parameters = ROOT / "chempeslib/FNH3" / (PARAMETER_MODULE + ".f90")
        self.assertEqual(hashlib.sha256(parameters.read_bytes()).hexdigest(),
                         "92c019f40bfd1afc3e6c6f4e1ef9085f0e78705c3da994910110f87772e2f8d8")
        with self.assertRaisesRegex(ValueError, "Missing fitted parameter"):
            parameter_arrays("")
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "fnh3_finn.f"
            output = Path(directory) / (PARAMETER_MODULE + ".f90")
            source.write_text("unrecognized revision")
            output.write_text("existing fit")
            with self.assertRaisesRegex(ValueError, "AB-CDE revision"):
                materialize(source, output)
            self.assertEqual(output.read_text(), "existing fit")

    def test_native_atom_order(self):
        for surface, symbols, supplied in [(CMC, ("C","Cl","H","H","H","Cl"), ("H","Cl","H","C","Cl","H")),
                                           (FNH3, ("H","H","H","N","F"), ("N","H","F","H","H"))]:
            with self.subTest(surface=surface):
                system = surface.split("_")[0]
                helper = import_module("chempeslib." + system)
                geom = [[s, float(i), 0., 0.] for i, s in enumerate(supplied)]
                xyz, rank = helper.check(system, surface, geom)
                self.assertEqual(tuple(rank[:, 0]), symbols)
                np.testing.assert_array_equal(xyz[:, 0], list(rank[:, 1]))
                gradient = np.repeat(xyz[:, 0, None], 3, axis=1)[None,:,:]
                _, out, _ = helper.reverse_order([0.], gradient, np.zeros((1,1,len(geom),3)), geom, rank)
                np.testing.assert_array_equal(out[0,:,0], np.arange(len(geom)))


if __name__ == "__main__":
    unittest.main()
