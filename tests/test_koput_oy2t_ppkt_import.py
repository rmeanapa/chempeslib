"""Check the LiOH, silane and H3+ Cartesian PESs against released Fortran executables."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import coordinates


ROOT = Path(__file__).resolve().parents[1]
INVERSE_CM_TO_EV = 6.62607015e-34 * 299792458.0 * 100.0 / 1.602176634e-19
HARTREE_TO_EV = 27.211386245981


@unittest.skipUnless(shutil.which("gfortran"), "GNU Fortran is required for release comparisons")
class SpectroscopicFitImportTests(unittest.TestCase):
    """Exercise energies, numerical gradients, and rejected input through the public entry points."""

    def compare(self, system, surface, geometry_key, natoms, unit_to_ev, atol, gradient_atol):
        fixture = json.loads((ROOT / "tests/data" / (surface.lower() + "_release.json")).read_text())
        points = fixture["points"]
        for i in range(1, 10):
            self.assertEqual(points[i - 1]["label"], "catalog_{}".format(i))
            np.testing.assert_allclose(
                points[i - 1]["xyz_angstrom"], coordinates(natoms, i, system_name=geometry_key), atol=2e-15, rtol=0.
            )
        driver_text = """
program test_release
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    use chempeslib_SURFACE_pes, only: evaluate
    implicit none
    integer, parameter :: natoms = NATOM
    real(wp) :: x(natoms,3), p(1), g(1,natoms,3), d(1,1,natoms,3)
    type(chempeslib_status_t) :: status
    integer :: ios
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call pes(x, 0, p, g, d)
        write(*,'(es26.17e3)') p(1)
        if (any(abs(g)>0) .or. any(abs(d)>0)) error stop 1
        call evaluate(x, 1, p, g, d, status)
        if (status%failed() .or. any(abs(d)>0)) error stop 2
        write(*,'(*(es26.17e3))') p, g
    enddo
    x(1,:) = x(2,:)
    call evaluate(x, 1, p, g, d, status)
    if (.not. status%failed()) error stop 3
    if (any(abs(p)>0) .or. any(abs(g)>0) .or. any(abs(d)>0)) error stop 4
end program test_release
""".replace("NATOM", str(natoms)).replace("SURFACE", surface.lower())
        src = ROOT / "chempeslib" / system / (surface + ".f90")
        with tempfile.TemporaryDirectory(prefix="chempeslib-spectroscopic-release-") as tmp:
            workdir = Path(tmp)
            driver = workdir / "driver.f90"
            driver.write_text(driver_text)
            binary = workdir / "evaluate"
            sources = core_fortran_dependencies(src.read_text(), ())
            subprocess.run(
                [shutil.which("gfortran"), "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 *map(str, sources), str(src), str(driver), "-o", str(binary)], cwd=tmp, check=True,
            )
            rows = [" ".join(map(str, np.asarray(p["xyz_angstrom"]).T.ravel())) for p in points]
            output = subprocess.run(
                [str(binary)], input="\n".join(rows) + "\n", cwd=tmp, check=True, text=True, capture_output=True,
            ).stdout
        actual = np.fromstring(output, sep=" ").reshape(len(points), 2 + 3 * natoms) / unit_to_ev
        np.testing.assert_allclose(actual[:, 0], [p["original_energy"] for p in points], atol=atol, rtol=0)
        np.testing.assert_array_equal(actual[:, 0], actual[:, 1])
        self.assertTrue(np.isfinite(actual).all())
        for values, point in zip(actual, points):
            if "original_gradient_per_angstrom" in point:
                with self.subTest(geometry=point["label"]):
                    gradient = values[2:].reshape(3, natoms).T
                    np.testing.assert_allclose(gradient, point["original_gradient_per_angstrom"],
                                               atol=gradient_atol, rtol=0)

    def test_lioh_koput_2013(self):
        """Compare LiOH at the six published geometries and distorted configurations."""
        self.compare("LiOH", "LiOH_Koput_2013", "LiOH", 3, INVERSE_CM_TO_EV, 3e-9, 4e-5)

    def test_sih4_oy2t_2017(self):
        """Compare tetrahedral, asymmetric, rotated and H-permuted silane configurations."""
        self.compare("SiH4", "SiH4_OY2T_2017", "SiH4", 5, INVERSE_CM_TO_EV, 3e-9, 4e-5)

    def test_h3p_ppkt_fit2_2000(self):
        """Compare the H3+ inner fit, two radial switching regions and the long-range channels."""
        self.compare("H3p", "H3p_PPKT_Fit2_2000", "H3p_PPKT", 3, HARTREE_TO_EV, 2e-12, 2e-8)


if __name__ == "__main__":
    unittest.main()
