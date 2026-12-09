"""Compare the rigid-water interaction model to the authors' unmodified CCpol23+ programs."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.WaterCluster import check
from chempeslib.core.python.units import BOHR_TO_ANGSTROM, HARTREE_TO_EV
from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates


ROOT = Path(__file__).resolve().parents[1]
SURFACE = "WaterCluster_CCpol23_2014"
DRIVER = """
program water_cluster_check
    use chempeslib_kinds, only: wp
    use chempeslib_watercluster_ccpol23_2014_pes, only: evaluate
    implicit none
    integer :: n, i, ios, order, atom, axis
    real(wp) :: x(10000,3), p(1)
    real(wp), allocatable :: g(:,:,:), d(:,:,:,:)
    do
        read(*,*,iostat=ios) n, order, atom, axis
        if (ios /= 0) exit
        do i=1,n
            read(*,*) x(i,:)
        enddo
        allocate(g(1,n,3),d(1,1,n,3))
        call evaluate(x,n,order,p,g,d)
        if (any(abs(d)>0)) error stop 1
        if (order==0 .and. any(abs(g)>0)) error stop 2
        write(*,'(2es26.17)') p(1),g(1,atom,axis)
        deallocate(g,d)
    enddo
end program water_cluster_check
"""


def cartesian(monomers):
    """Rotate the released O,H,H coordinates with the authors' active z-y-z Euler convention."""

    body = np.array([[0., 0., 0.1255334885],
                     [-1.45365196228170, 0., -0.9961538357],
                     [1.45365196228170, 0., -0.9961538357]])
    xyz = []
    for x, y, z, alpha, beta, gamma in monomers:
        a, b, c = np.radians([alpha, beta, gamma])
        rz1 = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        ry = np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
        rz2 = np.array([[np.cos(c), -np.sin(c), 0], [np.sin(c), np.cos(c), 0], [0, 0, 1]])
        xyz.extend(body @ (rz1 @ ry @ rz2).T + [x, y, z])
    return np.asarray(xyz)*BOHR_TO_ANGSTROM


class CCpol23Tests(unittest.TestCase):
    def test_release_and_symmetries(self):
        """Check the dimer, tetramer, hexamer and extra geometries against release energies."""

        compiler = shutil.which("gfortran")
        if not compiler:
            self.skipTest("gfortran unavailable")
        fixture = json.loads((ROOT / "tests/data/watercluster_ccpol23_release.json").read_text())
        cases = fixture["points"]
        xyz = [cartesian(case["monomers"]) for case in cases]
        expected = [case["hartree"] for case in cases]
        reference = next(i for i, case in enumerate(cases) if case["name"] == "prism")
        permuted = xyz[reference].reshape(-1, 3, 3)[::-1, [0, 2, 1]].reshape(-1, 3)
        xyz.append(permuted[:, [1, 2, 0]]+[4, -2, 3])
        expected.append(expected[reference])
        # Vary both O-H lengths independently at fixed bisector, hydrogen directions and center.
        stretched = xyz[0].copy()
        weight = 0.1255334885/(2*(0.1255334885+0.9961538357))
        monomer = stretched[:3]
        center = monomer[0]+weight*(monomer[1]+monomer[2]-2*monomer[0])
        for atom, scale in ((1, 1.08), (2, 0.93)):
            monomer[atom] = monomer[0]+scale*(monomer[atom]-monomer[0])
        monomer += center-(monomer[0]+weight*(monomer[1]+monomer[2]-2*monomer[0]))
        xyz.append(stretched)
        expected.append(expected[0])
        for i, name in enumerate(REGRESSION_GEOMETRY_NAMES, 1):
            xyz.append(np.asarray(coordinates(6, i, system_name="WaterCluster")))
            expected.append(fixture["catalog_hartree"][name])
        xyz.extend([np.zeros((6, 3)), np.tile(xyz[0][:3], (2, 1))])
        invalid_end = len(xyz)
        requests = [(0, 1, 1)]*invalid_end
        gradient_reference = []
        for item in fixture["gradient_check"]["points"]:
            case = next(c for c in cases if c["name"] == item["name"])
            for order in (1, 2):
                xyz.append(cartesian(case["monomers"]))
                requests.append((order, item["atom"]+1, item["axis"]+1))
                gradient_reference.append(item["hartree_per_bohr"])
        source = ROOT / "chempeslib/WaterCluster" / (SURFACE+".f90")
        support = [source.parent / "chempeslib_ccpol23_parameters.f90"]
        core = core_fortran_dependencies(source.read_text(), support)
        with tempfile.TemporaryDirectory(prefix="ccpol23-") as scratch:
            driver = Path(scratch) / "driver.f90"
            driver.write_text(DRIVER)
            exe = Path(scratch) / "evaluate"
            subprocess.run([compiler, "-O2", "-std=f2018", "-Wall", "-Wextra", "-Werror",
                            *map(str, core), *map(str, support), str(source), str(driver), "-o", str(exe)],
                           check=True, cwd=scratch)
            rows = []
            for point, request in zip(xyz, requests):
                rows.append(" ".join(map(str, (len(point), *request))))
                rows.extend(" ".join(format(x, ".17g") for x in atom) for atom in point)
            actual = np.fromstring(subprocess.run([str(exe)], cwd=scratch, input="\n".join(rows)+"\n",
                                                  text=True, capture_output=True, check=True).stdout, sep=" ")
        values = actual.reshape(len(xyz), 2)
        np.testing.assert_allclose(values[:invalid_end-2, 0]/HARTREE_TO_EV, expected, atol=2e-12, rtol=0)
        self.assertTrue(np.all(np.isnan(values[invalid_end-2:invalid_end, 0])))
        np.testing.assert_allclose(values[invalid_end:, 1]*BOHR_TO_ANGSTROM/HARTREE_TO_EV,
                                   gradient_reference, atol=3e-9, rtol=0)
        for case in cases:
            if "printed_kcal_mol" in case:
                # The authors printed kcal/mol using their program's factor, 627.510.
                self.assertAlmostEqual(case["hartree"]*627.510, case["printed_kcal_mol"], places=7)

    def test_cartesian_order(self):
        """Recover unambiguous water connectivity and reject incorrect compositions or linear monomers."""

        xyz = cartesian([[0, 0, 0, 30, 0, 20], [0, 0, 8, 0, 20, 90]])
        atoms = [(s, *x) for s, x in zip(("O", "H", "H")*2, xyz)]
        order = [3, 0, 4, 2, 5, 1]
        scrambled = [atoms[i] for i in order]
        ordered, rank = check("WaterCluster", SURFACE, scrambled)
        self.assertEqual(list(rank[:, 0]), ["O", "H", "H"]*2)
        np.testing.assert_array_equal(ordered, xyz[[3, 4, 5, 0, 2, 1]])
        with self.assertRaises(ValueError):
            check("WaterCluster", SURFACE, atoms[:-1])
        with self.assertRaises(ValueError):
            check("WaterCluster", SURFACE, [(s, 0, 0, 0) for s, *_ in atoms])


    def test_monomer_count_limit(self):
        """Accept the released 1000-monomer geometry ceiling and reject one more before evaluation."""

        water = cartesian([[0, 0, 0, 0, 0, 0]])
        atoms = [
            (symbol, *(position+[3.5*index, 0.0, 0.0]))
            for index in range(1001)
            for symbol, position in zip(("O", "H", "H"), water)
        ]
        self.assertEqual(check("WaterCluster", SURFACE, atoms[:-3])[0].shape, (3000, 3))
        with self.assertRaises(ValueError):
            check("WaterCluster", SURFACE, atoms)


if __name__ == "__main__":
    unittest.main()
