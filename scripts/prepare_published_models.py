"""Materialize release-specific Fortran modules from authenticated author archives."""
import hashlib
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

from scripts import import_heh2p_grid, import_reactive_fits, import_reactive_pips


RELEASES = {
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
    "HC2O4m_PIP_2026": ("HC2O4m/chempeslib_hc2o4m_pip_2026_fit.f90",
        "0518c48f68be8b6aecafe9f3f544590a902444780ce327617577775afbc8928f"),
    "CH5p_Qu_PIP_2024": ("CH5p/chempeslib_ch5p_qu_pip_2024_fit.f90",
        "a69bcec2945c02d3293f4383fa548ece368eb563fc0030c05a66aed27bebb674"),
    "N2Op_Quartet_PIPNN_2026": ("N2Op/chempeslib_n2op_quartet_fit.f90",
        "384ed14fcd345f64e93cda394b6ed51bc5135ed0bc71292d3ab744628ee31cc8"),
    "FHFm_CM_2016": ("FHFm/chempeslib_fhfm_cm_fit.f90",
        "e9b6a82de01599cab949b6a1201df53c470e4ccded926e0be84d40a9fbd43d44"),
    "Na2Rb2_PIPNN_2022": ("Na2Rb2/chempeslib_na2rb2_liu_fit.f90",
        "3e60449185211b1d003b1e375dabca83bdfafcbc906b6dc7924030d4cde6b12d"),
    "HeH2p_ADT_2023_DPEM": ("HeH2p/chempeslib_heh2p_adt_grid.f90",
        "654f4d831094da5423cf48f31e01b1ed887d7fd43a14319d2da6d9122e4aa2fb"),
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

        for name in sorted(needed):
            relative, sha = OUTPUTS[name]
            out = work/Path(relative).name
            if name.startswith(("CH5p_", "HC2O4m_")):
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
