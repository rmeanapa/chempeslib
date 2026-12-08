"""Compare the public Cartesian VQZANO+ evaluator to the original ExoMol POTV routine."""

import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from scripts.build_pes import core_fortran_dependencies


class VQZANOplusImportTests(unittest.TestCase):
    def test_dvr3d_energies_and_gradients(self):
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        root = Path(__file__).resolve().parents[1]
        source = root / "chempeslib/CNH/CNH_VQZANOplus_2001.f90"
        fixture = json.loads((root / "tests/data/cnh_vqzanoplus_2001_release.json").read_text())
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            driver.write_text("""
program compare_vqzanoplus
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x(3,3), p(1), g(1,3,3), d(1,1,3,3)
    integer  :: ios, igrad
    do
        read(*,*,iostat=ios) igrad, x
        if( ios /= 0 ) exit
        call pes(x, igrad, p, g, d)
        write(*,'(10es26.17e3)') p, g
    enddo
end program
""")
            executable = directory / "compare"
            subprocess.run([compiler, "-std=f2018", "-O2", "-fcheck=all",
                            *core_fortran_dependencies(source.read_text()), source, driver,
                            "-o", executable], cwd=directory, check=True)
            records = fixture["records"]
            rows = [
                " ".join([str(int("gradient_ev_per_angstrom" in record))] +
                         [format(x, ".17g") for x in np.array(record["cartesian_angstrom"]).T.flat])
                for record in records
            ]
            result = subprocess.run([executable], input="\n".join(rows) + "\n", text=True,
                                    capture_output=True, check=True)
        values = np.loadtxt(result.stdout.splitlines())
        self.assertEqual(values.shape, (len(records), 10))
        for record, row in zip(records, values):
            with self.subTest(geometry=record["label"]):
                self.assertAlmostEqual(row[0] / 27.211386245981, record["energy_hartree"], delta=3e-12)
                # Taking differences 2e-5 angstrom apart amplifies rounding of the fitted polynomials.
                if "gradient_ev_per_angstrom" in record:
                    np.testing.assert_allclose(row[1:].reshape(3, 3).T, record["gradient_ev_per_angstrom"],
                                               atol=3e-6, rtol=1e-8)


if __name__ == "__main__":
    unittest.main()
