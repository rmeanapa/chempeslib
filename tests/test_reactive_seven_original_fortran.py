"""Check complete Cartesian results against the authors' independent Fortran evaluators."""
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from scripts.capture_library_references import compile_dependencies


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/data/reactive_seven_original_fortran.json"
# Absolute tolerances in eV and eV/angstrom. The quartet reference differentiates
# two close floating-point energies at a step of just one microbohr.
TOLERANCES = {
    "HC2O4m_PIP_2026": (2e-9, 3e-9),
    "CH5p_Qu_PIP_2024": (2e-9, 2e-9),
    "H5O2p_PES60K": (2e-8, 2e-8),
    "N2Op_Quartet_PIPNN_2026": (2e-11, 4e-7),
    "FHFm_CM_2016": (1e-11, None),
    "Na2Rb2_PIPNN_2022": (2e-10, None),
    "HeH2p_ADT_2023_DPEM": (2e-10, None),
}


@unittest.skipUnless(shutil.which("gfortran"), "requires GNU Fortran")
class OriginalFortranTests(unittest.TestCase):
    def test_original_releases(self):
        releases = json.loads(FIXTURE.read_text())
        self.assertEqual(set(releases), set(TOLERANCES))
        for name, release in releases.items():
            with self.subTest(surface=name), tempfile.TemporaryDirectory() as directory:
                self.compare(name, release, Path(directory))

    def compare(self, name, release, work):
        source = ROOT / "chempeslib" / release["system"] / (name + ".f90")
        points = release["points"]
        n = len(points[0]["coordinates_angstrom"])
        matrix = "matrix_ev" in points[0]
        analytic_or_native_gradient = "gradient_ev_per_angstrom" in points[0]
        call = ("call dpem(x,0,u,ug)" if matrix else
                f"call pes(x,{int(analytic_or_native_gradient)},p,g,d)")
        outputs = "u" if matrix else "p,transpose(g(1,:,:))" if analytic_or_native_gradient else "p"
        driver = work / "compare.f90"
        driver.write_text(f"""program compare_original
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x({n},3), p(1), g(1,{n},3), d(1,1,{n},3), u(4,4), ug(4,4,{n},3)
    integer :: i
    do i = 1, {len(points)}
        read(*,*) x
        {call}
        write(*,'(*(es26.17e3,1x))') {outputs}
    enddo
end program compare_original
""")
        exe = work / "compare"
        subprocess.run(["gfortran", "-std=f2018", "-O1", "-fcheck=all",
                        *compile_dependencies(source, source.read_text()), source, driver, "-o", exe],
                       cwd=work, check=True)
        coordinates = [" ".join(map(str, np.array(p["coordinates_angstrom"]).flatten(order="F"))) for p in points]
        output = subprocess.run([exe], cwd=work, input="\n".join(coordinates)+"\n", capture_output=True,
                                check=True, text=True).stdout.splitlines()
        self.assertEqual(len(output), len(points))
        energy_tol, gradient_tol = TOLERANCES[name]
        for index, (line, point) in enumerate(zip(output, points)):
            with self.subTest(surface=name, geometry=index):
                actual = np.asarray([float(word) for word in line.split()])
                self.assertTrue(np.isfinite(actual).all())
                if matrix:
                    u = actual.reshape(4, 4, order="F")
                    np.testing.assert_allclose(u, u.T, atol=2e-13, rtol=0)
                    upper = np.triu_indices(4)
                    np.testing.assert_allclose(u[upper], np.asarray(point["matrix_ev"])[upper], atol=energy_tol, rtol=0)
                else:
                    self.assertAlmostEqual(actual[0], point["energy_ev"], delta=energy_tol)
                    if analytic_or_native_gradient:
                        np.testing.assert_allclose(actual[1:].reshape(n,3), point["gradient_ev_per_angstrom"],
                                                   atol=gradient_tol, rtol=0)
