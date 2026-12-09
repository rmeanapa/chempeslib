"""Compare the absolute energy and analytic gradient with the authors' global Li₂H fit."""

import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from chempeslib.Li2H import SURFACES, check
from chempeslib.core.units import BOHR_TO_ANGSTROM, HARTREE_TO_EV, HARTREE_PER_BOHR_TO_EV_PER_ANGSTROM
from scripts.build_pes import core_fortran_dependencies


class Li2HGlobalSurfaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        compiler = shutil.which("gfortran")
        if compiler is None:
            raise unittest.SkipTest("gfortran is not available")
        root = Path(__file__).resolve().parents[1]
        source = root / "chempeslib/Li2H/Li2H_Global_MSA_2019.f90"
        cls.records = json.loads((root / "tests/data/li2h_global_msa_2019_release.json").read_text())["records"]
        workspace = tempfile.TemporaryDirectory(prefix="li2h-global-")
        cls.addClassCleanup(workspace.cleanup)
        directory = Path(workspace.name)
        cls.executable = directory / "eval"
        driver = directory / "driver.f90"
        driver.write_text("""
program check_li2h
    use chempeslib_kinds,                    only: wp
    use chempeslib_li2h_global_msa_2019_pes, only: evaluate
    use chempeslib_status,                   only: chempeslib_status_t
    implicit none
    real(wp) :: x(3,3), energy(1), gradient(1,3,3), coupling(1,1,3,3)
    type(chempeslib_status_t) :: status
    integer :: atom, axis, io, request
    do
        read(*,*,iostat=io) request, ((x(atom,axis),axis=1,3),atom=1,3)
        if( io /= 0 ) exit
        call evaluate(x, request, energy, gradient, coupling, status)
        write(*,'(i2,11(1x,es27.18e3))') status%code, energy, ((gradient(1,atom,axis),axis=1,3),atom=1,3), &
            & maxval(abs(coupling))
    enddo
end program check_li2h
""")
        subprocess.run([compiler, "-std=f2018", "-O2", "-fcheck=all", *core_fortran_dependencies(source.read_text()),
                        source, driver, "-o", cls.executable], cwd=directory, check=True)

    def evaluate(self, requests):
        rows = [f"{request} " + " ".join(format(value, ".17g") for value in np.ravel(coordinates))
                for request, coordinates in requests]
        result = subprocess.run([self.executable], input="\n".join(rows) + "\n", text=True,
                                capture_output=True, check=True)
        return np.loadtxt(result.stdout.splitlines(), ndmin=2)

    def test_original_energies_and_cartesian_gradients(self):
        coordinates = [np.asarray(record["cartesian_bohr"])*BOHR_TO_ANGSTROM for record in self.records]
        for request in (0, 1):
            outputs = self.evaluate([(request, xyz) for xyz in coordinates])
            for record, output in zip(self.records, outputs):
                with self.subTest(geometry=record["label"], request=request):
                    self.assertEqual(output[0], 0)
                    self.assertAlmostEqual(output[1]/HARTREE_TO_EV, record["energy_hartree"], delta=1e-12)
                    gradient = output[2:11].reshape(3, 3)
                    if request == 1:
                        np.testing.assert_allclose(gradient/HARTREE_PER_BOHR_TO_EV_PER_ANGSTROM,
                                                   record["gradient_hartree_per_bohr"], atol=2e-12, rtol=0)
                    else:
                        np.testing.assert_array_equal(gradient, np.zeros((3, 3)))
                    self.assertEqual(output[11], 0)

    def test_exchange_and_cartesian_chain_rule(self):
        xyz = np.asarray(self.records[3]["cartesian_bohr"])*BOHR_TO_ANGSTROM
        step = 2e-5
        perturbations = [step*axis.reshape(3, 3) for axis in np.eye(9)]
        requests = [(1, xyz), (1, xyz[[0, 2, 1]])]
        requests.extend((0, xyz + shift) for shift in perturbations)
        requests.extend((0, xyz - shift) for shift in perturbations)
        results = self.evaluate(requests)
        gradient = results[0, 2:11].reshape(3, 3)
        self.assertAlmostEqual(results[0, 1], results[1, 1], delta=2e-12)
        np.testing.assert_allclose(results[1, 2:11].reshape(3, 3), gradient[[0, 2, 1]], atol=2e-12)
        np.testing.assert_allclose(gradient.sum(axis=0), 0, atol=1e-12)
        differences = (results[2:11, 1] - results[11:, 1])/(2*step)
        np.testing.assert_allclose(gradient.ravel(), differences, atol=1e-7, rtol=0)

    def test_geometry_adapter_and_invalid_requests(self):
        geometry = [["Li", 1, 0, 0], ["H", 0, 1, 0], ["Li", 0, 0, 1]]
        xyz, rank = check("Li2H", SURFACES[0], geometry)
        self.assertEqual(rank[:, 1].tolist(), [1, 0, 2])
        np.testing.assert_array_equal(xyz, [geometry[i][1:] for i in (1, 0, 2)])
        with self.assertRaises(ValueError):
            check("Li2H", SURFACES[0], [["H", 0, 0, 0]] * 3)
        outputs = self.evaluate([(2, xyz), (1, np.zeros((3, 3)))])
        np.testing.assert_array_equal(outputs[:, 0], [1, 2])
        np.testing.assert_array_equal(outputs[:, 1:], np.zeros((2, 11)))


if __name__ == "__main__":
    unittest.main()
