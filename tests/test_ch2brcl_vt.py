"""Check the two public Valero–Truhlar representations against independent ANT outputs."""
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

import chempeslib
from chempeslib.core.catalog import get_surface_record
from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.verify_ch2brcl_vt import FIXTURE, TOLERANCES

SYSTEM = "CH2BrCl"
MODEL = "CH2BrCl_VT_2012"
SOURCES = Path(__file__).resolve().parents[1]/"chempeslib"/SYSTEM
UPPER = np.triu_indices(24)
OFF_DIAGONAL = np.triu_indices(24, k=1)
DRIVER = """program compare
    use chempeslib_ch2brcl_vt_2012_pes, only: ad => evaluate
    use chempeslib_ch2brcl_vt_2012_dpem_pes, only: di => evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
    type(chempeslib_status_t) :: status
    real(wp) :: x(5,3), p(24), g(24,5,3), d(24,24,5,3), u(24,24), ug(24,24,5,3)
    integer :: i,j,a,ios
    open(10,file='values.bin',access='stream',form='unformatted',status='replace')
    do
        read(*,*,iostat=ios) (x(a,:),a=1,5)
        if (ios/=0) exit
        call ad(x,2,p,g,d,status)
        if (status%failed()) error stop 1
        call di(x,1,u,ug,status)
        if (status%failed()) error stop 2
        if (any(abs(u-transpose(u))>0)) error stop 3
        do i=1,24
            do j=i,24
                if (any(abs(ug(i,j,:,:)-ug(j,i,:,:))>0)) error stop 4
                if (any(abs(d(i,j,:,:)+d(j,i,:,:))>0)) error stop 5
            enddo
        enddo
        write(10) p, ((u(i,j),j=i,24),i=1,24), ((g(i,a,:),a=1,5),i=1,24), &
            (((ug(i,j,a,:),a=1,5),j=i,24),i=1,24), (((d(i,j,a,:),a=1,5),j=i+1,24),i=1,23)
    enddo
    close(10)
    call ad(x,1,p,g,d,status)
    if (status%failed() .or. any(abs(d)>0)) error stop 6
    call ad(x,0,p,g,d,status)
    if (status%failed() .or. any(abs(g)>0) .or. any(abs(d)>0)) error stop 7
    call di(x,0,u,ug,status)
    if (status%failed() .or. any(abs(ug)>0)) error stop 8
    call ad(x,3,p,g,d,status)
    if (.not.status%failed() .or. .not.all(ieee_is_nan(p))) error stop 9
    call di(x,2,u,ug,status)
    if (.not.status%failed() .or. .not.all(ieee_is_nan(u))) error stop 10
    x=0
    call ad(x,1,p,g,d,status)
    if (.not.status%failed()) error stop 11
    call di(x,1,u,ug,status)
    if (.not.status%failed()) error stop 12
end program
"""


def native_results(xyz):
    """Exercise the native modules even in checkouts without built Python extensions."""
    compiler = shutil.which("gfortran")
    if compiler is None:
        raise unittest.SkipTest("gfortran is required for native CH2BrCl verification")
    pes, dpem = [SOURCES/(MODEL+suffix+".f90") for suffix in ("", "_DPEM")]
    kernel = SOURCES/"chempeslib_ch2brcl_vt.f90"
    dependencies = core_fortran_dependencies(pes.read_text()+dpem.read_text(), [kernel])
    flags = [compiler, "-std=f2018", "-O2", "-fcheck=all"]
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work/"driver.f90").write_text(DRIVER)
        subprocess.run([*flags, "-c", *dependencies], cwd=work, check=True)
        subprocess.run([*flags, "-Wall", "-Wextra", "-Werror", kernel, pes, dpem, "driver.f90",
                        *sorted(work.glob("*.o")), "-o", "compare"], cwd=work, check=True)
        lines = [" ".join(map(str, point.ravel())) for point in xyz]
        subprocess.run([work/"compare"], cwd=work, input="\n".join(lines)+"\n", text=True, check=True, capture_output=True)
        data = np.fromfile(work/"values.bin", dtype=np.float64).reshape(len(xyz),9324)
    e,u,g,ug,d = np.split(data, [24,324,684,5184], axis=1)
    return dict(energy=e, matrix=u, gradient=g.reshape(-1,24,5,3), matrix_gradient=ug.reshape(-1,300,5,3),
                coupling=d.reshape(-1,276,5,3))


class BromochloromethaneTests(unittest.TestCase):
    def test_fortran_reference(self):
        with np.load(FIXTURE, allow_pickle=False) as ref:
            for key, actual in native_results(ref["xyz"]).items():
                with self.subTest(quantity=key):
                    np.testing.assert_allclose(actual, ref[key], atol=TOLERANCES[key], rtol=0)

    def test_python_atom_order(self):
        for suffix in ("", "_DPEM"):
            if importlib.util.find_spec(f"chempeslib.{SYSTEM}.{MODEL}{suffix}") is None:
                self.skipTest("Build both CH2BrCl extensions for the labeled-atom checks")
        order = [3,2,4,0,1]
        symbols = ["Br","C","Cl","H","H"]
        with np.load(FIXTURE, allow_pickle=False) as ref:
            for i,x in enumerate(ref["xyz"]):
                geom = [[symbols[j],*x[j]] for j in order]
                e,g,d = chempeslib.pgd(SYSTEM, MODEL, geom)
                u,ug = chempeslib.ug(SYSTEM, MODEL+"_DPEM", geom)
                results = dict(energy=e, gradient=g, coupling=d[OFF_DIAGONAL], matrix=u[UPPER], matrix_gradient=ug[UPPER])
                for key, actual in results.items():
                    target = ref[key][i]
                    if target.ndim == 3:
                        target = target[:,order,:]
                    with self.subTest(region=ref["region"][i], quantity=key):
                        np.testing.assert_allclose(actual, target, atol=TOLERANCES[key], rtol=0)

    def test_catalog_references(self):
        for suffix, entry in (("", "pes"), ("_DPEM", "dpem")):
            provider = get_surface_record(SYSTEM, MODEL + suffix)
            self.assertEqual((provider.atom_count, provider.state_count, provider.entry_point), (5, 24, entry))
            self.assertFalse(provider.analytic_gradient)
            self.assertEqual(provider.nonadiabatic_coupling, entry == "pes")
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        with np.load(FIXTURE, allow_pickle=False) as ref:
            self.assertEqual(list(ref["region"][:9]), list(REGRESSION_GEOMETRY_NAMES))
            for i in range(9):
                np.testing.assert_allclose(ref["xyz"][i], coordinates(5,i+1,system_name=SYSTEM), atol=2e-15, rtol=0)
            matrix = np.zeros((9,24,24))
            matrix[:,UPPER[0],UPPER[1]] = ref["matrix"][:9]
            matrix[:,UPPER[1],UPPER[0]] = ref["matrix"][:9]
            for suffix, target in (("",ref["energy"][:9]), ("_DPEM",matrix)):
                record = catalog[f"{SYSTEM}/{MODEL}{suffix}"]
                np.testing.assert_allclose(np.asarray(record["values"],dtype=float), target.ravel(), atol=5e-11, rtol=0)
