"""Compare the exported Cartesian He–H₂O PES to Hibridon's original angle-resolved SAPT energies."""

import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from scripts.build_pes import select_surfaces
from scripts.export_standalone import combined_source


ROOT = Path(__file__).resolve().parents[1]
EV_PER_CM = 6.62607015e-34 * 299792458 * 100 / 1.602176634e-19
DRIVER = """
program heh2o_parity
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x(4,3), p(1), g(1,4,3), d(1,1,4,3)
    integer :: ios
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call pes(x, 1, p, g, d)
        write(*,'(13ES26.17E3)') p, g
    enddo
end program
"""


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is unavailable")
class HeWaterImportTests(unittest.TestCase):
    def test_rigid_frame_and_reference_values(self):
        points = json.loads((ROOT / "tests/data/heh2o_sapt_2002_release.json").read_text())["points"]
        geometries = [np.array(p["xyz_angstrom"]) for p in points]
        skew = next(i for i, point in enumerate(points) if point["name"] == "skew")
        rotation = np.array([[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]])
        geometries.extend([geometries[skew][[0, 1, 3, 2]] @ rotation + [3., -2., .7], np.zeros((4, 3))])
        with tempfile.TemporaryDirectory(prefix="chempeslib-heh2o-") as tmp:
            directory = Path(tmp)
            (surface,) = select_surfaces("HeH2O", "HeH2O_SAPT_2002")
            (directory / "model.f90").write_text(combined_source(surface))
            (directory / "test.f90").write_text(DRIVER)
            subprocess.run(["gfortran", "-O2", "-std=f2018", "-fcheck=all", "model.f90", "test.f90", "-o", "test"],
                           cwd=directory, check=True)
            data = "\n".join(" ".join(map(str, g.T.ravel())) for g in geometries) + "\n"
            output = subprocess.run([str(directory / "test")], input=data, capture_output=True, text=True, check=True)
        results = np.fromstring(output.stdout, sep=" ").reshape(-1, 13) / EV_PER_CM
        np.testing.assert_allclose(results[:-2, 0], [p["released_energy_cm"] for p in points], rtol=1e-11, atol=1e-9)
        for row, point in zip(results, points):
            if "gradient_cm_per_angstrom" in point:
                np.testing.assert_allclose(row[1:].reshape(3, 4).T, point["gradient_cm_per_angstrom"], rtol=0, atol=4e-6)
        self.assertAlmostEqual(results[-2, 0], results[skew, 0], places=10)
        gradient = results[skew, 1:].reshape(3, 4).T
        np.testing.assert_allclose(results[-2, 1:].reshape(3, 4).T, gradient[[0, 1, 3, 2]] @ rotation, atol=4e-6)
        self.assertTrue(np.isnan(results[-1]).all())
