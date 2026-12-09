"""Verify standalone socket exports against the deposited Fortran energy fixtures."""

import json
import shutil
import socket
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.contract import PESRequest
from chempeslib.core.socket_transport import SocketPESClient
from chempeslib.core.units import ANGSTROM_TO_BOHR, ELECTRONVOLT_TO_INVERSE_CENTIMETER, EV_TO_HARTREE
from scripts.export_standalone import export_surface, native_provider_registry, select_surface
from tests.test_watercluster_ccpol23_import import cartesian


DATA = Path(__file__).parent / "data"
INVERSE_CM_TO_HARTREE = EV_TO_HARTREE / ELECTRONVOLT_TO_INVERSE_CENTIMETER


def release_geometries():
    """Yield each native atom order, a geometry in bohr and its original evaluator's energy in hartree."""
    for spin, column in (("Singlet", 2), ("Triplet", 3)):
        data = json.loads((DATA / "c2h2o_grb_2013_release.json").read_text())
        entry = data["points"][1]
        yield f"C2H2O/C2H2O_GRB_{spin}_2013", tuple(data["atom_order"]), np.asarray(entry[1])*ANGSTROM_TO_BOHR, entry[column]
    for system, surface, symbols in (
        ("LiOH", "LiOH_Koput_2013", ("Li", "O", "H")),
        ("SiH4", "SiH4_OY2T_2017", ("Si", "H", "H", "H", "H")),
        ("H3p", "H3p_PPKT_Fit2_2000", ("H", "H", "H")),
    ):
        data = json.loads((DATA / f"{surface.lower()}_release.json").read_text())
        point = next(point for point in data["points"] if point["label"] == "catalog_2")
        scale = {"hartree": 1., "cm-1": INVERSE_CM_TO_HARTREE}[data["native_unit"]]
        yield f"{system}/{surface}", symbols, np.asarray(point["xyz_angstrom"])*ANGSTROM_TO_BOHR, point["original_energy"]*scale
    data = json.loads((DATA / "heh2o_sapt_2002_release.json").read_text())
    point = next(point for point in data["points"] if point["name"] == "minimum")
    yield ("HeH2O/HeH2O_SAPT_2002", tuple(data["atom_order"]), np.asarray(point["xyz_angstrom"])*ANGSTROM_TO_BOHR,
           point["released_energy_cm"]*INVERSE_CM_TO_HARTREE)
    data = json.loads((DATA / "watercluster_ccpol23_release.json").read_text())
    for name in ("dimer-1", "trimer-asymmetric"):
        point = next(point for point in data["points"] if point["name"] == name)
        symbols = ("O", "H", "H")*len(point["monomers"])
        yield ("WaterCluster/WaterCluster_CCpol23_2014", symbols, cartesian(point["monomers"])*ANGSTROM_TO_BOHR,
               point["hartree"])


@unittest.skipUnless(shutil.which("gfortran"), "gfortran unavailable")
class OriginalReferenceSocketTests(unittest.TestCase):
    def test_native_export_rejects_mislabeled_coordinates(self):
        source = select_surface("C2H2O/C2H2O_GRB_Triplet_2013")
        with self.assertRaisesRegex(ValueError, "H,H,C,C,O"):
            native_provider_registry(source, ("O", "C", "C", "H", "H"))

    def test_exported_servers_match_original_energies(self):
        """Compile each native service and check the metadata and energy returned over a real TCP connection."""
        for selector, symbols, xyz, expected in release_geometries():
            with self.subTest(selector=selector, atoms=len(symbols)), tempfile.TemporaryDirectory() as temporary:
                directory = Path(temporary)
                # Fixed-composition defaults must report the actual Fortran ordering. A larger water cluster
                # carries its O,H,H monomer sequence explicitly when generating the standalone server.
                custom = symbols if selector.startswith("WaterCluster/") and len(symbols) == 9 else None
                source, = export_surface(select_surface(selector), directory, False, 1, 1.e-3,
                                         with_socket_server=True, atom_symbols=custom)
                executable = directory / "server"
                subprocess.run(["gfortran", "-std=f2018", "-pedantic", "-Wall", "-Wextra", "-Werror",
                                "-Wimplicit-interface", "-fimplicit-none", str(source), "-o", str(executable)],
                               cwd=directory, check=True)
                with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
                    probe.bind(("127.0.0.1", 0))
                    port = probe.getsockname()[1]
                server = subprocess.Popen([str(executable), "127.0.0.1", str(port), "1"], cwd=directory,
                                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                try:
                    deadline = time.monotonic()+15.
                    while time.monotonic() < deadline and server.poll() is None:
                        try:
                            client = SocketPESClient.connect_tcp("127.0.0.1", port, timeout=5.)
                            break
                        except ConnectionRefusedError:
                            time.sleep(.02)
                    else:
                        self.fail("Exported server failed to accept a local connection")
                    with client:
                        self.assertEqual(client.metadata.atom_symbols, symbols)
                        result = client.evaluate(xyz, PESRequest())
                        np.testing.assert_allclose(result.energy, [expected], rtol=0., atol=4.e-11)
                    output, _ = server.communicate(timeout=10.)
                    self.assertEqual(server.returncode, 0, output)
                finally:
                    if server.poll() is None:
                        server.terminate()
                    server.communicate(timeout=10.)


if __name__ == "__main__":
    unittest.main()
