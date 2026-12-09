#!/usr/bin/env python3
"""Prepare local Fortran fit parameters from verified author releases."""

import argparse
import hashlib
import http.client
import io
import os
from pathlib import Path
import runpy
import shutil
import ssl
import subprocess
import sys
import tarfile
import tempfile
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.generate_abc_parameters import HASHES as ABC_FILES, generate as generate_abc

ABC_URL = "https://data.mendeley.com/public-api/zip/r4ccz5y9xs/download/1"
ABC_TAR_SHA = "fb818fd043b422203b6acd31bc862558a351935233b09da255fcd7d52748277b"
ABC_TAR_NAME = "admx_v1_0.tar.gz"
FNH3_URL = ("https://raw.githubusercontent.com/apmtcc/AB-CDE/"
            "cf80441fe5d67993c1fd824d6f1c800f67bdb4b6/PES/fnh3_finn.f")
FNH3_SHA = "52791b5e5f1ff1f79858fb9d1b570ae3f0b9b66b31c98a8370d485ab1f47a3f5"
MODULES = {
    "FH2/chempeslib_fh2_abc_parameters.f90": "1f34cc63f728d5f33a0117fca7b81dcf1d1cd15b3418372ee837a190d3250db6",
    "ClH2/chempeslib_clh2_abc_parameters.f90": "05e864e3850db7b999244a5984bc286faf6d990148ddf91a73d5475d5a61d6d8",
    "FNH3/chempeslib_fnh3_finn_parameters.f90": "92c019f40bfd1afc3e6c6f4e1ef9085f0e78705c3da994910110f87772e2f8d8",
}
ABC_MODULES = tuple(name for name in MODULES if not name.startswith("FNH3/"))
FNH3_MODULE = "FNH3/chempeslib_fnh3_finn_parameters.f90"
MAX_BYTES = 2 * 1024 * 1024  # The two pinned releases are each below 500 kB.


def matches(path, digest):
    return path.is_file() and path.stat().st_size <= MAX_BYTES and hashlib.sha256(path.read_bytes()).hexdigest() == digest


def check_bytes(data, digest, label):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"{label} does not match the pinned release (expected SHA-256 {digest})")
    return data


def abc_tarball(data):
    """Accept the author's tarball or its Mendeley ZIP envelope, without extracting paths."""
    stream = io.BytesIO(data)
    if zipfile.is_zipfile(stream):
        with zipfile.ZipFile(stream) as archive:
            entries = [info for info in archive.infolist() if Path(info.filename).name == ABC_TAR_NAME]
            if len(entries) != 1 or entries[0].file_size > MAX_BYTES:
                raise ValueError(f"The Mendeley ZIP must contain one {ABC_TAR_NAME}")
            data = archive.read(entries[0])
    return check_bytes(data, ABC_TAR_SHA, ABC_TAR_NAME)


def fetch_with_system_tls(url):
    """Use the OS curl trust store when the Python distribution cannot validate the certificate chain."""
    curl = shutil.which("curl")
    if curl is None:
        raise RuntimeError("Python could not verify the upstream TLS certificate; configure the CA bundle or use local sources")
    with tempfile.TemporaryDirectory(prefix="chempeslib-download-") as directory:
        path = Path(directory) / "response"
        command = [curl, "--disable", "--silent", "--show-error", "--fail", "--location",
                   "--proto", "=https", "--proto-redir", "=https", "--connect-timeout", "10", "--max-time", "30",
                   "--retry", "2", "--retry-connrefused", "--max-filesize", str(MAX_BYTES), "--output", str(path), url]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(f"HTTPS download failed for {url}: {result.stderr.strip()}")
        if path.stat().st_size > MAX_BYTES:
            raise ValueError(f"Download exceeds {MAX_BYTES} bytes: {url}")
        return path.read_bytes()


def fetch(url):
    """Fetch a small pinned resource, retrying timeouts and transient HTTP failures."""
    request = Request(url, headers={"User-Agent": "ChemPESLib/1.0 (reactive PES source preparation)"})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=30) as response:
                data = response.read(MAX_BYTES + 1)
                if len(data) > MAX_BYTES:
                    raise ValueError(f"Download exceeds {MAX_BYTES} bytes: {url}")
                size = response.headers.get("Content-Length")
                if size is not None and len(data) != int(size):
                    raise OSError("incomplete response")
                return data
        except (OSError, URLError, http.client.IncompleteRead) as exc:
            if isinstance(exc, URLError) and isinstance(exc.reason, ssl.SSLCertVerificationError):
                return fetch_with_system_tls(url)
            if isinstance(exc, HTTPError):
                exc.close()
                if exc.code not in (408, 425, 429, 500, 502, 503, 504):
                    raise RuntimeError(f"Download failed for {url}: {exc}") from exc
            if attempt == 2:
                raise RuntimeError(f"Download failed after three attempts for {url}: {exc}") from exc
            time.sleep(2 ** attempt)


def cached_input(cache, name, digest, url, download, label):
    """Cache only authenticated upstream bytes; concurrent invocations may share the directory."""
    path = cache / name
    if matches(path, digest):
        return path
    if not download:
        raise ValueError(f"Missing or unverified {name}. Supply {label} or use --download.")
    raw = fetch(url)
    data = abc_tarball(raw) if name == ABC_TAR_NAME else check_bytes(raw, digest, name)
    cache.mkdir(parents=True, exist_ok=True)
    temp = tempfile.NamedTemporaryFile(dir=cache, delete=False)
    staging = Path(temp.name)
    try:
        with temp:
            temp.write(data)
        os.replace(staging, path)
    finally:
        staging.unlink(missing_ok=True)
    return path


def abc_directory(source, work):
    """Locate extracted ABC data or copy just four data members from the verified tarball."""
    if source.is_dir():
        for parent in (source, source / "abc"):
            if all((parent / name).is_file() for name in ABC_FILES):
                return parent
        for anchor in sorted(source.rglob("SW.2p")):
            if all(matches(anchor.parent / name, digest) for name, digest in ABC_FILES.items()):
                return anchor.parent
        archives = sorted(source.rglob(ABC_TAR_NAME))
        if not archives:
            raise ValueError(f"No ABC v1.0 data or {ABC_TAR_NAME} under {source}")
        source = archives[0]
    if not source.is_file():
        raise ValueError(f"Expected an ABC release directory or archive at {source}")
    if source.stat().st_size > MAX_BYTES:
        raise ValueError(f"ABC source exceeds the size of the published archive: {source}")
    raw = abc_tarball(source.read_bytes())
    target = work / "abc-input"
    target.mkdir()
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as archive:
        for name, digest in ABC_FILES.items():
            member = archive.getmember("abc/" + name)
            if not member.isfile() or member.size > MAX_BYTES:
                raise ValueError(f"Invalid ABC tar member: {name}")
            with archive.extractfile(member) as handle:
                (target / name).write_bytes(check_bytes(handle.read(), digest, name))
    return target


def prepare(package, *, abc_source=None, fnh3_source=None, download=False, download_directory=None):
    """Stage and verify every needed module before replacing any existing output."""
    need_abc = abc_source is not None or not all(matches(package / f, MODULES[f]) for f in ABC_MODULES)
    need_fnh3 = fnh3_source is not None or not matches(package / FNH3_MODULE, MODULES[FNH3_MODULE])
    if not (need_abc or need_fnh3):
        return
    # Keep outputs on the destination filesystem so their final replacements are atomic.
    with tempfile.TemporaryDirectory(prefix=".prepare-reactive-", dir=package) as directory:
        work = Path(directory)
        cache = download_directory if download_directory is not None else work / "inputs"
        pending = []
        if need_abc:
            source = abc_source or cached_input(cache, ABC_TAR_NAME, ABC_TAR_SHA, ABC_URL, download, "--abc-source PATH")
            for name in ABC_MODULES:
                (work / name).parent.mkdir()
            generate_abc(abc_directory(source, work), work)
            pending.extend(ABC_MODULES)
        if need_fnh3:
            source = fnh3_source or cached_input(cache, "fnh3_finn.f", FNH3_SHA, FNH3_URL, download, "--fnh3-source PATH")
            if source.is_dir():
                source = source / "fnh3_finn.f" if (source / "fnh3_finn.f").is_file() else source / "PES/fnh3_finn.f"
            if not matches(source, FNH3_SHA):
                raise ValueError(f"Expected the pinned AB-CDE PES/fnh3_finn.f at {source} (SHA-256 {FNH3_SHA})")
            (work / FNH3_MODULE).parent.mkdir()
            # The importer is a local ChemPESLib parser. Upstream Fortran is used only as input data.
            importer = runpy.run_path(str(ROOT / "chempeslib/FNH3/import_release.py"))
            importer["materialize"](source, work / FNH3_MODULE)
            pending.append(FNH3_MODULE)
        for name in pending:
            if not matches(work / name, MODULES[name]):
                raise ValueError(f"Generated {name} differs from the verified module (expected SHA-256 {MODULES[name]})")
        for name in pending:
            destination = package / name
            if not matches(destination, MODULES[name]):
                os.replace(work / name, destination)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="See the surface-specific .license files for the ABC nonprofit terms and the FNH3 authors' rights.")
    parser.add_argument("--download", action="store_true", help="fetch missing originals from the pinned releases")
    parser.add_argument("--download-directory", type=Path, metavar="DIR",
                        help="reuse verified original inputs across checkouts (including offline runs)")
    parser.add_argument("--abc-source", type=Path, metavar="PATH",
                        help="extracted ABC directory, checkout, original tarball, or Mendeley ZIP")
    parser.add_argument("--fnh3-source", type=Path, metavar="PATH",
                        help="unmodified fnh3_finn.f, PES directory, or pinned AB-CDE checkout")
    args = parser.parse_args(argv)
    try:
        prepare(ROOT / "chempeslib", **vars(args))
        if args.download:
            from scripts.prepare_published_models import prepare as prepare_published
            prepare_published(ROOT / "chempeslib", args.download_directory)
    except (OSError, ValueError, RuntimeError, tarfile.TarError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"Reactive PES preparation failed: {exc}\n")
    print("Verified local parameter modules for FH2_SW_1996, ClH2_BW4_ABC_2000 and FNH3_FI_NN_2019.")


if __name__ == "__main__":
    main()
