"""Materialize release-specific Fortran modules from authenticated author archives."""
import hashlib
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile
import zipfile

from scripts import import_lih2p_hernandez
from scripts import import_xy3_inversions
from scripts import import_cnh_makhnev, import_exomol_inversions, import_heh2p_grid, import_lifh_ap
from scripts import import_reactive_fits, import_reactive_pips


RELEASES = {
    "lih2p_hernandez": ("lih2p-hernandez.pdf", "a0d6c89490c53e1080f3c4dd76f93a1408100063ef273c5d7cb474d7b4ff772b",
        "https://web.archive.org/web/20240415103507id_/https://www.rsc.org/suppdata/d3/cp/d3cp02959j/d3cp02959j1.pdf"),
    "arsine_supplement": ("arsine-supplement.zip", "23a1800867c99d1bd21931cc6906cb5593185495a998e38c6825d27c87c796d0",
        "https://web.archive.org/web/20220420051417id_/https://www.rsc.org/suppdata/c8/cp/c8cp07110a/c8cp07110a1.zip"),
    "ph3_salty": ("salty.inp", "51a564ad19a9a9c0011e545f7855a75c6367a9f3d688cab79beb74d1caf6bc67",
        "https://www.exomol.com/db/PH3/31P-1H3/SAlTY/31P-1H3__SAlTY__TROVE.model"),
    "nh3_roman": ("roman.f90", "2e59ccef3a56fc1b3d62bda685d1aaef2423332a4cfc3ceca588a5b85cbd629b",
        "https://raw.githubusercontent.com/Trovemaster/TROVE/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_NH3_Roman.f90"),
    "nh3_byte": ("byte-release.inp", "302aaba10cb0805b1fb199f6d9f124e463d7dd90c4928a6094a25bb68caf66dd",
        "https://www.exomol.com/db/NH3/14N-1H3/BYTe/14N-1H3__BYTe__TROVE__step1.inp"),
    "nh3_coyute": ("coyute.inp", "1e53795754077029b4ae628fbcbe073ec7a7e84edd2272a965b879d545421e07",
        "https://www.exomol.com/db/NH3/14N-1H3/CoYuTe/14N-1H3__CoYuTe__model-TROVE.inp"),
    "trove_xy3": ("pot_xy3.f90", "142ddeea872086d2c4e58315732677e8a9fcf67779f4434b568b82cc8b65c5c5",
        "https://raw.githubusercontent.com/Trovemaster/TROVE/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_xy3.f90"),
    "exel": ("exel.inp", "33b0722d9a995ea8c0756d3921c3cf472f6a5ad088bea385812d1958544cd7b1",
        "https://www.exomol.com/db/H3O_p/1H3-16O_p/eXeL/1H3-16O_p__eXeL__model-TROVE.inp"),
    "apty": ("apty.inp", "9f97fa95d09abebb7cd363a7f93d78b62ba053ccff3413c1075b8d5f9ba291bb",
        "https://www.exomol.com/db/H2O2/1H2-16O2/APTY/1H2-16O2__APTY__TROVE_step1.model"),
    "lifh_ap": ("LiHF_AP.f", "09b79002ca5f7c69bcf80d0e1335748d88436eea6d978ffbb030943024a10f54",
        "https://home.iitk.ac.in/~nsath/potentials/LiHF_AP.f"),
    "cnh": ("jp7b10483_si_004.zip", "0810e12d7c82349ffd6324c1ed0ae6b8742803f4484b7c87860149ca03598160",
        "https://ndownloader.figshare.com/files/10325601"),
    "pippes": ("pippes.tar.gz", "f8efc1c146cf4a98ede4ea8cb4d94f5bf8470acc60049a2934543201a6242b9f",
        "https://codeload.github.com/szquchen/pippes/tar.gz/faddf3a8648282ff8266a4c12c980a5d06b68060"),
    "fhf": ("fhf-source.pdf", "9a3bad272e8c551db163eb2c7715f06a7a98e8159cbb62fec0220e4e26654752",
        "https://ndownloader.figshare.com/files/5522396"),
    "n2o": ("n2op.zip", "ef59d05e07bbc5ead39c3b578ce718cb66f78692ecfeb807d0cd680ca70949d6",
        "https://ndownloader.figshare.com/files/61849169"),
    "narb": ("narb-next.zip", "f8f7217858e54b780312eeea435d23e84aa1d3c2e4ac402be5282f9939bd6352",
        "https://ndownloader.figshare.com/files/38303878"),
    "he": ("diab.zip", "248ce1252acf8c89445f4205d8dabbc1247efd2b2d8b108ae0418a3488828f5f",
        "https://ndownloader.figshare.com/files/40292750"),
}
OUTPUTS = {
    "XY3_MORBID_basis": ("core/chempeslib_xy3_morbid_basis.f90",
        "fa1a8f75b41e66b084125a18fd2f8b1b8352f7e87db4055fdf434574caa9d3b7"),
    "LiH2p_1_1Ap_2023": ("LiH2p/chempeslib_lih2p_1_1ap_2023_fit.f90",
        "b96a87de038d21a241fbab1e4e5e33d58a3028e5b5f247e2f70a8deac557d75f"),
    "LiH2p_2_1Ap_2023": ("LiH2p/chempeslib_lih2p_2_1ap_2023_fit.f90",
        "42a9d5fe889c542911571d3d221a1180d2111e1952b79b02dd6310510b4a5368"),
    "LiH2p_1_1App_2023": ("LiH2p/chempeslib_lih2p_1_1app_2023_fit.f90",
        "361a28ab8745b2b07b369d7f87195526e3ecd205cba7d5d4df47d126bba414d7"),
    "LiH2p_1_3Ap_2023": ("LiH2p/chempeslib_lih2p_1_3ap_2023_fit.f90",
        "06fe2bade009d1402638fbd8f9dd2f3f4ae4925afdf2eb6f06d1b450eb7c0ced"),
    "LiH2p_2_3Ap_2023": ("LiH2p/chempeslib_lih2p_2_3ap_2023_fit.f90",
        "4e3eaf2e64b59882e1d48ad51bbbaf343881f3cad89ba9b36d7cfc4cd880beea"),
    "LiH2p_1_3App_2023": ("LiH2p/chempeslib_lih2p_1_3app_2023_fit.f90",
        "184ec9432c104cfc9ecf206a031e07bfe69e510257b24a14cc534fed9156ef73"),
    "AsH3_AVQZ_DK_2019": ("AsH3/chempeslib_ash3_avqz_dk_2019_fit.f90",
        "a4244dd1e53da195d9b508da073a7f32e464961d78069341f94c4cfb83b14a86"),
    "AsH3_VQZ_PP_F12_2019": ("AsH3/chempeslib_ash3_vqz_pp_f12_2019_fit.f90",
        "b20593394eeeee326c23b0840a70b4866cbabbf2c9478d1e825151c9e1441a2e"),
    "AsH3_CYT18_2019": ("AsH3/chempeslib_ash3_cyt18_2019_fit.f90",
        "bf921a238d8d260343d40057d8c1c6ecdc27aca9a2451ff6eb13e72705f1826b"),
    "PH3_SAlTY_2015": ("PH3/chempeslib_ph3_salty_2015_fit.f90",
        "6fea3eeb8897f031407d8660dd322d84755ddf20447dbeed9c68ab60628325f5"),
    "NH3_BYTe_2011": ("NH3/chempeslib_nh3_byte_2011_fit.f90",
        "476176e7d7c396663ee0f577d9181faae4eeb99f49bc815a192ec15e2c93e2d2"),
    "NH3_CoYuTe_2019": ("NH3/chempeslib_nh3_coyute_2019_fit.f90",
        "8f28aa35852d7b94e9eea777250162bbde7f30c09ecfbe3f1be0dfaa3110b868"),
    "H3Op_eXeL_2020": ("H3Op/chempeslib_h3op_exel_2020_fit.f90",
        "31c92d1a60b709280518d92688f474d240655b7022f906e70437207a647da94a"),
    "H2O2_APTY_2016": ("H2O2/chempeslib_h2o2_apty_2016_fit.f90",
        "deb97a719cf4a09e21541dc30f363bf892cf23a76857b2116a7185264140f119"),
    "C3H7NO_NMA_DeltaPIP_2021": ("C3H7NO/chempeslib_c3h7no_nma_deltapip_2021_fit.f90",
        "678908631ddd9d902efd736b1fa4272385db40a14fe51ba3818dc6fb54b22328"),
    "C2H6O_Ethanol_DeltaPIP_2022": ("C2H6O/chempeslib_c2h6o_ethanol_deltapip_2022_fit.f90",
        "a6a771a045f6611f04e19d373e90493f49bf1386a6d649520dac91a18c360363"),
    "LiFH_AP_IITK": ("LiFH/chempeslib_lifh_ap_parameters.f90",
        "b3f2137998762d5d8ce570665589a55653ac1c646d171bd14ec2e49af99fe809"),
    "CNH_Makhnev_2018": ("CNH/chempeslib_cnh_makhnev_parameters.f90",
        "71df42ad373a5ee6e4ca5e985d6dda447900aa2a5f69ada34bff6e3d0cb7a824"),
    "HC2O4m_PIP_2026": ("HC2O4m/chempeslib_hc2o4m_pip_2026_fit.f90",
        "e7118b20b9ff429510eeb070a401c876c0b06320d7eacbc88fbd0524600f9e93"),
    "CH5p_Qu_PIP_2024": ("CH5p/chempeslib_ch5p_qu_pip_2024_fit.f90",
        "260adb430b39a1c8c396696580ebe04189b951eea351c7b29f636cfdda203035"),
    "N2Op_Quartet_PIPNN_2026": ("N2Op/chempeslib_n2op_quartet_fit.f90",
        "d494fcf608378f363e3e099b0651962c641b2c04e5048fa9bce3908e693b47f2"),
    "FHFm_CM_2016": ("FHFm/chempeslib_fhfm_cm_fit.f90",
        "b261eafe6475741a3cf59f32bcd8fbcfec17847e6d5b054e0125fff9b14382db"),
    "Na2Rb2_PIPNN_2022": ("Na2Rb2/chempeslib_na2rb2_liu_fit.f90",
        "e4d869a64f15b631dbc4fa2450633b4cd2acc3367f34a0e9ead8afa3c7fb5db5"),
    "HeH2p_ADT_2023_DPEM": ("HeH2p/chempeslib_heh2p_adt_grid.f90",
        "f7fbae45fb1cb48ecbcffa6e71d0da9b8b2bc9b88f189973a198c5aebf20870b"),
}


def digest(path):
    if not path.is_file():
        return None
    with path.open("rb") as source:
        checksum = hashlib.sha256()
        for block in iter(lambda: source.read(1024*1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def prepare(package, cache):
    """Verify both the download and generated module before installing it atomically."""
    needed = {name for name, (path, sha) in OUTPUTS.items() if digest(package/path) != sha}
    if not needed:
        return
    with tempfile.TemporaryDirectory(prefix=".prepare-published-", dir=package) as tmp:
        work = Path(tmp)
        cache = Path(cache) if cache else work
        cache.mkdir(exist_ok=True, parents=True)

        def release(key):
            filename, sha, url = RELEASES[key]
            saved = cache/filename
            if digest(saved) != sha:
                with tempfile.NamedTemporaryFile(dir=cache, delete=False) as stream:
                    staging = Path(stream.name)
                try:
                    subprocess.run(["curl","--disable","--fail","--silent","--show-error","--location",
                                    "--proto","=https","--proto-redir","=https","--retry","3","--max-time","240",
                                    "--max-filesize","67108864","--output",str(staging),url],check=True)
                    if digest(staging) != sha:
                        raise ValueError(f"Unexpected release checksum for {url}")
                    os.replace(staging,saved)
                finally:
                    staging.unlink(missing_ok=True)
            return saved

        lih2p_sources = {}
        for name in sorted(needed):
            relative, sha = OUTPUTS[name]
            out = work/Path(relative).name
            if name == "H2O2_APTY_2016":
                out.write_text(import_exomol_inversions.generate(name, release("apty")))
            elif name in import_lih2p_hernandez.MODELS:
                if not lih2p_sources:
                    lih2p_sources = import_lih2p_hernandez.listings(release("lih2p_hernandez").read_bytes())
                out.write_text(import_lih2p_hernandez.parameters(name, lih2p_sources[name]))
            elif name == "XY3_MORBID_basis":
                out.write_text(import_xy3_inversions.basis(release("trove_xy3")))
            elif name.startswith("AsH3_"):
                fit = "-".join(name.split("_")[1:-1]).lower()
                with zipfile.ZipFile(release("arsine_supplement")) as archive:
                    deck = archive.read(f"ash3_{fit}_pes.inp").decode("ascii")
                out.write_text(import_xy3_inversions.arsine_parameters(name, deck))
            elif name == "PH3_SAlTY_2015":
                out.write_text(import_xy3_inversions.parameters(name, release("ph3_salty")))
            elif name == "NH3_BYTe_2011":
                out.write_text(import_xy3_inversions.parameters(name, release("nh3_byte")))
            elif name == "NH3_CoYuTe_2019":
                out.write_text(import_xy3_inversions.parameters(name, release("nh3_coyute"), release("nh3_roman")))
            elif name == "H3Op_eXeL_2020":
                out.write_text(import_exomol_inversions.generate(name, release("exel"), release("trove_xy3")))
            elif name in ("C2H6O_Ethanol_DeltaPIP_2022", "C3H7NO_NMA_DeltaPIP_2021"):
                folder, natoms = ("04_ethanol", 9) if name.startswith("C2H6O_") else ("05_NMA", 12)
                components = []
                with tarfile.open(release("pippes")) as archive:
                    root = "pippes-faddf3a8648282ff8266a4c12c980a5d06b68060/" + folder
                    for part in ("DFT", "Delta"):
                        paths = []
                        for member in (f"src/basis_{part.lower()}.f90", f"coeff/coeff_{part}.dat"):
                            dest = work / Path(member).name
                            with archive.extractfile(root + "/" + member) as source:
                                dest.write_bytes(source.read())
                            paths.append(dest)
                        components.append(paths)
                import_reactive_pips.generate_delta(name, natoms, components, out)
            elif name.startswith(("CH5p_", "HC2O4m_")):
                ox = name.startswith("HC2O4m_")
                prefix = "02_oxalate" if ox else "03_ch5p"
                files = (("src/bemsa421.f90","coeff/coeff_421_oxa.dat") if ox
                         else ("src/bemsa.f90","coeff/coeff_CH5+_51_6"))
                with tarfile.open(release("pippes")) as archive:
                    paths = []
                    for member in files:
                        item, = [m for m in archive.getmembers() if m.isfile() and m.name.endswith("/"+prefix+"/"+member)]
                        dest = work/Path(member).name
                        dest.write_bytes(archive.extractfile(item).read())
                        paths.append(dest)
                import_reactive_pips.generate(name, 7 if ox else 6, *paths, out)
            elif name == "LiFH_AP_IITK":
                out.write_text(import_lifh_ap.parameters(release("lifh_ap")))
            elif name == "CNH_Makhnev_2018":
                out.write_text(import_cnh_makhnev.parameters(release("cnh")))
            elif name.startswith("HeH2p_"):
                import_heh2p_grid.generate(release("he"),out)
            elif name.startswith("N2Op_"):
                out.write_text(import_reactive_fits.n2op(release("n2o")))
            elif name.startswith("Na2Rb2_"):
                out.write_text(import_reactive_fits.narb(release("narb")))
            else:
                out.write_text(import_reactive_fits.fhf(release("fhf").read_bytes()))
            if digest(out) != sha:
                raise ValueError(f"Generated module differs from the validated {name} release")
        for name in needed:
            relative, _ = OUTPUTS[name]
            os.replace(work/Path(relative).name,package/relative)
