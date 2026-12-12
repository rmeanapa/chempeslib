# ChemPESLib

**A self-contained Python and modern Fortran library of validated potential-energy surfaces and diabatic potential-energy matrices**

[![All PES numerical regression](https://github.com/rmeanapa/chempeslib/actions/workflows/all-pes-numerical-regression.yml/badge.svg?branch=main)](https://github.com/rmeanapa/chempeslib/actions/workflows/all-pes-numerical-regression.yml?query=branch%3Amain)
[![Latest release](https://img.shields.io/github/v/release/rmeanapa/chempeslib?display_name=tag)](https://github.com/rmeanapa/chempeslib/releases/latest)
[![Library license: GPLv3 or later](https://img.shields.io/badge/library%20license-GPLv3%2B-blue)](NOTICE)
[![Submit a PES](https://img.shields.io/badge/Submit-a%20new%20PES-00a6a6)](https://github.com/rmeanapa/chempeslib/issues/new?template=new-pes.yml)

ChemPESLib provides callable analytic potential energy surfaces (PESs),
multistate surface sets, diabatic potential energy matrices, gradients, and
couplings for molecular simulations. Python calls use Cartesian coordinates
in angstrom, energies in electronvolt, gradients in eV/angstrom, and
nonadiabatic couplings in 1/angstrom.

ChemPESLib is the independently maintained successor to ChemPotPy, which was
created by Yinan Shu, Zoltan Varga, Dayou Zhang, and Donald G. Truhlar at the
University of Minnesota. ChemPESLib is led by Ruben Meana-Paneda and preserves
the scientific provenance and citations of the original project and every
included surface.

ChemPESLib uses its own `chempeslib` Python package, command names, Fortran
module namespace, and versioned wire identity. It does not install aliases for
the former project namespace. The clean-break naming contract is documented in
[the ChemPESLib project identity](docs/PROJECT_IDENTITY.md); modernization
history and developer-facing design remain in
[docs/MODERNIZATION.md](docs/MODERNIZATION.md).

## Licensing

ChemPESLib’s original contributions are available under the **GNU GPL version 3
or later**. The inherited library code retains its Apache 2.0 notices.
Individual surfaces, fitted parameters and reference data retain their own
terms. For example, the `CS2_Ames1_2024` fit parameters carry a
noncommercial restriction. Standalone Fortran exports carry the recorded
notices for the selected sources. See the [CS₂ parameter deposit](https://doi.org/10.5281/zenodo.14957138),
[licensing and attribution notice](NOTICE), and [full project license](LICENSE).

## Supported systems

This compact index shows the chemical systems available in the library. The complete surface-level catalog appears at the end of this README.

<!-- BEGIN GENERATED SYSTEM CATALOG -->

**185 supported systems · 557 callable surfaces.** Each row shows a system composition and its surface count; exact Python keys and surface names are listed in the detailed catalog below.

<details>
<summary><strong>A–B</strong> — 12 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>AgAuH<sup>−</sup></td><td align="center">1</td></tr>
<tr><td>ALC</td><td align="center">12</td></tr>
<tr><td>Al<sub>m</sub>H<sub>n</sub></td><td align="center">2</td></tr>
<tr><td>Al<sub>n</sub></td><td align="center">59</td></tr>
<tr><td>Ar<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>ArN<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>ArNO</td><td align="center">2</td></tr>
<tr><td>AsH<sub>3</sub></td><td align="center">3</td></tr>
<tr><td>BeH<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>BrH<sub>2</sub></td><td align="center">7</td></tr>
<tr><td>BrHCl</td><td align="center">4</td></tr>
<tr><td>BrNH<sub>3</sub></td><td align="center">1</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>C</strong> — 58 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>C<sub>2</sub>H<sub>2</sub>N<sub>2</sub>O</td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>2</sub>O</td><td align="center">3</td></tr>
<tr><td>C<sub>2</sub>H<sub>4</sub>O<sub>4</sub></td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>6</sub>Cl</td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>6</sub>F</td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>6</sub>H</td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>6</sub>O</td><td align="center">2</td></tr>
<tr><td>C<sub>2</sub>H<sub>6</sub>OH</td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>H<sub>7</sub></td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>N</td><td align="center">2</td></tr>
<tr><td>C<sub>2</sub>O<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>C<sub>2</sub>OHe</td><td align="center">1</td></tr>
<tr><td>C<sub>3</sub></td><td align="center">5</td></tr>
<tr><td>C<sub>3</sub>H</td><td align="center">1</td></tr>
<tr><td>C<sub>3</sub>H<sub>4</sub>O<sub>2</sub> (malonaldehyde)</td><td align="center">1</td></tr>
<tr><td>C<sub>3</sub>H<sub>7</sub>NO</td><td align="center">2</td></tr>
<tr><td>C<sub>4</sub></td><td align="center">1</td></tr>
<tr><td>C<sub>4</sub>H<sub>4</sub>N<sub>2</sub>O<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>C<sub>6</sub>H<sub>5</sub>SH</td><td align="center">2</td></tr>
<tr><td>C<sub>6</sub>H<sub>6</sub>O</td><td align="center">4</td></tr>
<tr><td>C<sub>7</sub>H<sub>8</sub>S</td><td align="center">16</td></tr>
<tr><td>CH<sub>2</sub><sup>+</sup></td><td align="center">1</td></tr>
<tr><td>CH<sub>2</sub>BrCl</td><td align="center">2</td></tr>
<tr><td>CH<sub>2</sub>O</td><td align="center">2</td></tr>
<tr><td>CH<sub>2</sub>O<sub>2</sub></td><td align="center">3</td></tr>
<tr><td>CH<sub>2</sub>OH</td><td align="center">4</td></tr>
<tr><td>CH<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>CH<sub>3</sub>Cl<sub>2</sub><sup>−</sup></td><td align="center">1</td></tr>
<tr><td>CH<sub>3</sub>CN</td><td align="center">1</td></tr>
<tr><td>CH<sub>3</sub>NH<sub>2</sub></td><td align="center">2</td></tr>
<tr><td>CH<sub>3</sub>OH</td><td align="center">1</td></tr>
<tr><td>CH<sub>4</sub></td><td align="center">2</td></tr>
<tr><td>CH<sub>4</sub>Br</td><td align="center">1</td></tr>
<tr><td>CH<sub>4</sub>Cl</td><td align="center">2</td></tr>
<tr><td>CH<sub>4</sub>CN</td><td align="center">1</td></tr>
<tr><td>CH<sub>4</sub>F</td><td align="center">3</td></tr>
<tr><td>CH<sub>4</sub>Ni</td><td align="center">1</td></tr>
<tr><td>CH<sub>4</sub>O</td><td align="center">4</td></tr>
<tr><td>CH<sub>4</sub>OCl</td><td align="center">2</td></tr>
<tr><td>CH<sub>4</sub>OF</td><td align="center">1</td></tr>
<tr><td>CH<sub>4</sub>OH</td><td align="center">2</td></tr>
<tr><td>CH<sub>4</sub>·(H<sub>2</sub>O)<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>CH<sub>5</sub></td><td align="center">5</td></tr>
<tr><td>CH<sub>5</sub><sup>+</sup></td><td align="center">2</td></tr>
<tr><td>CH<sub>5</sub>O</td><td align="center">1</td></tr>
<tr><td>CH<sub>5</sub>O<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>Cl<sub>2</sub>H</td><td align="center">4</td></tr>
<tr><td>ClH<sub>2</sub></td><td align="center">16</td></tr>
<tr><td>ClH<sub>2</sub><sup>+</sup></td><td align="center">3</td></tr>
<tr><td>ClH<sub>2</sub>O</td><td align="center">1</td></tr>
<tr><td>ClH<sub>4</sub>N</td><td align="center">1</td></tr>
<tr><td>ClH<sub>6</sub>NO</td><td align="center">1</td></tr>
<tr><td>ClNH<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>CNH</td><td align="center">3</td></tr>
<tr><td>CNO</td><td align="center">3</td></tr>
<tr><td>CO<sub>2</sub></td><td align="center">5</td></tr>
<tr><td>CO<sub>2</sub>CO</td><td align="center">1</td></tr>
<tr><td>CS<sub>2</sub></td><td align="center">1</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>D–G</strong> — 9 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>D<sub>2</sub>CO–H<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>F<sub>2</sub>H</td><td align="center">2</td></tr>
<tr><td>F<sub>2</sub>H<sub>2</sub></td><td align="center">3</td></tr>
<tr><td>FH<sub>2</sub></td><td align="center">26</td></tr>
<tr><td>FH<sub>2</sub>O</td><td align="center">2</td></tr>
<tr><td>FHF<sup>−</sup></td><td align="center">1</td></tr>
<tr><td>FNH<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>GeH<sub>4</sub>OH</td><td align="center">1</td></tr>
<tr><td>GeH<sub>5</sub></td><td align="center">1</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>H</strong> — 54 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>H<sub>2</sub>BN</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>CO</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>Ni</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>NSi</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>O</td><td align="center">3</td></tr>
<tr><td>(H<sub>2</sub>O)<sub>n</sub></td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>O<sub>2</sub></td><td align="center">2</td></tr>
<tr><td>H<sub>2</sub>OBr</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>S</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>S<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>SiN</td><td align="center">1</td></tr>
<tr><td>H<sub>2</sub>·(H<sub>2</sub>O)<sub>20</sub></td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub></td><td align="center">11</td></tr>
<tr><td>H<sub>3</sub><sup>+</sup></td><td align="center">3</td></tr>
<tr><td>H<sub>3</sub>Cl</td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub>ClO</td><td align="center">2</td></tr>
<tr><td>H<sub>3</sub>CO<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub>FO</td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub>O<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub>O<sub>2</sub><sup>−</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub>S</td><td align="center">1</td></tr>
<tr><td>H<sub>3</sub><sup>−</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>4</sub></td><td align="center">2</td></tr>
<tr><td>H<sub>4</sub>O</td><td align="center">1</td></tr>
<tr><td>H<sub>4</sub>O<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>H<sub>4</sub>S<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>H<sub>4</sub>SiCl</td><td align="center">1</td></tr>
<tr><td>H<sub>5</sub>O<sub>2</sub><sup>+</sup></td><td align="center">3</td></tr>
<tr><td>H<sub>6</sub></td><td align="center">1</td></tr>
<tr><td>H<sub>7</sub><sup>+</sup></td><td align="center">1</td></tr>
<tr><td>H<sub>8</sub></td><td align="center">1</td></tr>
<tr><td>HBr</td><td align="center">1</td></tr>
<tr><td>HC<sub>2</sub>O<sub>4</sub><sup>−</sup></td><td align="center">1</td></tr>
<tr><td>HClOH</td><td align="center">1</td></tr>
<tr><td>HCO</td><td align="center">1</td></tr>
<tr><td>HDCO–H<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>He<sub>4</sub></td><td align="center">1</td></tr>
<tr><td>HeBeO</td><td align="center">1</td></tr>
<tr><td>HeCH</td><td align="center">1</td></tr>
<tr><td>HeCO</td><td align="center">1</td></tr>
<tr><td>HeCO<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>HeCrH</td><td align="center">2</td></tr>
<tr><td>HeH<sub>2</sub><sup>+</sup></td><td align="center">6</td></tr>
<tr><td>HeH<sub>2</sub>O</td><td align="center">1</td></tr>
<tr><td>HeNO</td><td align="center">1</td></tr>
<tr><td>HN<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>HNi</td><td align="center">3</td></tr>
<tr><td>HNNH<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>HNO<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>HO<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>HOBr</td><td align="center">1</td></tr>
<tr><td>HOCO·Ar</td><td align="center">1</td></tr>
<tr><td>HOO</td><td align="center">1</td></tr>
<tr><td>HOPO</td><td align="center">1</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>I–M</strong> — 10 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>I<sub>2</sub>H</td><td align="center">3</td></tr>
<tr><td>IH<sub>2</sub></td><td align="center">5</td></tr>
<tr><td>K<sub>2</sub>Rb<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>KrNO</td><td align="center">1</td></tr>
<tr><td>Li<sub>2</sub>H</td><td align="center">1</td></tr>
<tr><td>LiFH</td><td align="center">7</td></tr>
<tr><td>LiH<sub>2</sub><sup>+</sup></td><td align="center">8</td></tr>
<tr><td>LiOH</td><td align="center">1</td></tr>
<tr><td>MCH</td><td align="center">10</td></tr>
<tr><td>MXH</td><td align="center">6</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>N</strong> — 22 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>N<sub>2</sub>HOC<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>N<sub>2</sub>O</td><td align="center">17</td></tr>
<tr><td>N<sub>2</sub>O<sup>+</sup></td><td align="center">1</td></tr>
<tr><td>N<sub>2</sub>O<sub>2</sub></td><td align="center">2</td></tr>
<tr><td>N<sub>3</sub></td><td align="center">3</td></tr>
<tr><td>N<sub>3</sub><sup>+</sup></td><td align="center">4</td></tr>
<tr><td>N<sub>4</sub></td><td align="center">6</td></tr>
<tr><td>Na<sub>2</sub>Rb<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>NaFH</td><td align="center">6</td></tr>
<tr><td>NaH<sub>2</sub></td><td align="center">15</td></tr>
<tr><td>NaH<sub>2</sub><sup>+</sup></td><td align="center">1</td></tr>
<tr><td>nAlkane</td><td align="center">1</td></tr>
<tr><td>NeH<sub>2</sub><sup>+</sup></td><td align="center">1</td></tr>
<tr><td>NeNO</td><td align="center">2</td></tr>
<tr><td>NH<sub>3</sub></td><td align="center">9</td></tr>
<tr><td>NH<sub>3</sub>CN</td><td align="center">1</td></tr>
<tr><td>NH<sub>3</sub>OH</td><td align="center">1</td></tr>
<tr><td>NH<sub>4</sub></td><td align="center">2</td></tr>
<tr><td>NH<sub>4</sub><sup>−</sup></td><td align="center">1</td></tr>
<tr><td>NO<sub>2</sub></td><td align="center">9</td></tr>
<tr><td>NO<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>NOH<sub>2</sub><sup>+</sup></td><td align="center">1</td></tr>
</tbody>
</table>

</details>

<details>
<summary><strong>O–Z</strong> — 20 systems</summary>

<table>
<thead>
<tr><th>System composition</th><th>Surfaces</th></tr>
</thead>
<tbody>
<tr><td>O<sub>2</sub>H</td><td align="center">1</td></tr>
<tr><td>O<sub>2</sub>H<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>O<sub>3</sub></td><td align="center">36</td></tr>
<tr><td>O<sub>4</sub></td><td align="center">7</td></tr>
<tr><td>OCS</td><td align="center">1</td></tr>
<tr><td>OH<sub>2</sub></td><td align="center">9</td></tr>
<tr><td>OH<sub>3</sub></td><td align="center">6</td></tr>
<tr><td>OHCl</td><td align="center">1</td></tr>
<tr><td>PH<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>PO<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>Rb<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>Rb<sub>3</sub></td><td align="center">1</td></tr>
<tr><td>SiC<sub>2</sub></td><td align="center">1</td></tr>
<tr><td>SiH<sub>2</sub><sup>+</sup></td><td align="center">1</td></tr>
<tr><td>SiH<sub>4</sub></td><td align="center">1</td></tr>
<tr><td>SiH<sub>4</sub>Cl</td><td align="center">1</td></tr>
<tr><td>SiH<sub>5</sub></td><td align="center">2</td></tr>
<tr><td>SiOH</td><td align="center">2</td></tr>
<tr><td>SO<sub>2</sub></td><td align="center">3</td></tr>
<tr><td>YRH</td><td align="center">2</td></tr>
</tbody>
</table>

</details>

<!-- END GENERATED SYSTEM CATALOG -->

## Installation

The recommended installation builds the modern Fortran extensions in a
dedicated conda environment:

```bash
git clone https://github.com/rmeanapa/chempeslib.git
cd chempeslib
conda env create --file environment.yml
conda activate chempeslib
python -m pip install -e .
python scripts/prepare_reactive_pes.py --download
make build
```

The preparation step downloads the authors’ releases for models with separately distributed parameters, checks their SHA-256 digests, and generates Fortran parameters that the build embeds in the evaluators. All models run offline after compilation. A shared download cache can be reused with `--download-directory DIR`. See the [import record](docs/PES_IMPORTS.md) for sources, derivative conventions, and regression tests.

The package includes its numerical support code and does not require external
MKL, LAPACK, or BLAS libraries. A Fortran compiler is required when building
the extensions from source. Builds and test modules use the available logical
CPUs by default. Set `JOBS=4` or another explicit limit when sharing a machine:

```bash
make build JOBS=4
make test TEST_JOBS=4 COMPILER_TEST_JOBS=1
```

`make check-conda` launches the extension build and the parallel test suite at
the same time, dividing the detected worker budget between them, then checks
the resulting binaries and imports concurrently.
The test runner reserves one worker for modules that invoke GNU Fortran. This
keeps source-only tests parallel without stacking several internally parallel
PES compilations on the same machine. Increase `COMPILER_TEST_JOBS` only when
the available memory can support the additional compiler processes.
The GitHub workflow follows the same model on independent Linux and macOS
runners: unit-test modules execute in parallel while the catalog-wide PES
compilation and numerical regression jobs run alongside them.

To explore the installed catalog:

```python
import chempeslib

chempeslib.system()          # list chemical systems
chempeslib.list("H3")       # list surfaces for one system
chempeslib.detail("H3")     # show references and capabilities
```

### First calculation

```python
import chempeslib

geometry = [
    ["H", 0.00, 0.00, 0.00],
    ["H", 0.74, 0.00, 0.00],
    ["H", 1.45, 0.20, 0.00],
]

energy = chempeslib.p("H3", "H3_GEN_A2_2002", geometry)
energy, numerical_gradient = chempeslib.pn(
    "H3", "H3_GEN_A2_2002", geometry
)
```

Use `pg` for a PES with an analytic gradient, `pgd` for energies, gradients,
and nonadiabatic couplings, and `u`/`ug`/`un` for diabatic matrices. The
`detail` function reports which quantities each surface provides.

### Connect molecular-simulation programs

Every catalog entry is available through one transport-neutral provider layer.
It accepts Cartesian coordinates and returns energies, gradients, and matrices
in atomic units. Surfaces without analytic gradients use the library's central
finite-difference implementation; a selected adiabatic state is obtained from
a DPEM by symmetric diagonalization and the Hellmann-Feynman gradient.

List the exact `SYSTEM/SURFACE` keys:

```bash
chempeslib-provider list
```

Run the persistent ChemPESLib socket service. The native wire contract uses
the `chempeslib-pes` identity and protocol version 2:

```bash
chempeslib-provider socket H3 H3_GEN_A2_2002 --host 127.0.0.1 --port 8021
```

The repository includes a standalone client that demonstrates the complete
socket-to-socket exchange. Start a two-state provider in the first terminal:

```bash
chempeslib-provider socket YRH YRH_LEPS_ModelSurface \
    --host 127.0.0.1 --port 8021
```

Then send an XYZ geometry from a second terminal:

```bash
chempeslib-socket-client YRH YRH_LEPS_ModelSurface examples/YRH.xyz \
    --host 127.0.0.1 --port 8021 --units angstrom \
    --output YRH_result.json
```

The client verifies the system, surface, and atom order advertised during the
protocol handshake. Its JSON result contains energies, gradients, a Cartesian
Hessian, and nonadiabatic couplings when the surface provides them. Energies
and derivatives are reported in atomic units. The Hessian is obtained by
central differences of gradients over the same persistent socket connection.
The equivalent source-checkout command is:

```bash
python examples/socket_pes_client.py \
    YRH YRH_LEPS_ModelSurface examples/YRH.xyz \
    --host 127.0.0.1 --port 8021 --units angstrom
```

A dependency-free Fortran client is also provided. Its reusable POSIX framing
and binary-array implementation lives in the Fortran core; the example support
file owns only command-line parsing, Hessian sampling, and reporting. It
implements the same versioned protocol directly with
`ISO_C_BINDING` and the operating system's POSIX socket interface; it does not
invoke Python on the client side. Compile it on Linux or macOS with:

```bash
mkdir -p build/socket-client
gfortran -std=f2018 -O2 -ffree-form \
    -J build/socket-client \
    chempeslib/core/chempeslib_status.f90 \
    chempeslib/core/chempeslib_socket_wire.f90 \
    examples/chempeslib_socket_client_support.f90 \
    examples/chempeslib_socket_client.f90 \
    -o build/socket-client/chempeslib_socket_client
```

With the YRH provider still running in the other terminal, request the same
complete evaluation with:

```bash
./build/socket-client/chempeslib_socket_client \
    YRH YRH_LEPS_ModelSurface examples/YRH.xyz \
    127.0.0.1 8021 adiabatic angstrom 1e-3
```

The positional arguments after the XYZ file are `HOST`, `PORT`,
`REPRESENTATION`, `XYZ_UNITS`, and `HESSIAN_STEP_BOHR`; they are optional and
default to `127.0.0.1`, `8021`, `auto`, `angstrom`, and `1e-3`. The standalone
Fortran client accepts a numeric IPv4 address, verifies the handshake metadata
and XYZ atom order, and prints every result with explicit indices and units.

To request the diabatic matrix, its off-diagonal couplings, gradient, and
Hessian instead, serve `YRH_LEPS_ModelSurface_DPEM` and add
`--representation diabatic` to the Python client command, or pass `diabatic`
as the sixth positional argument to the Fortran client.

Connect the same surface as an [i-PI](https://ipi-code.org/) force driver:

```bash
chempeslib-provider ipi H3 H3_GEN_A2_2002 \
    --host 127.0.0.1 --port 31415 --state 0
```

Run it as a [MolSSI Driver Interface](https://molssi-mdi.github.io/MDI_Library/)
engine after installing the optional `pymdi` package:

```bash
chempeslib-provider mdi H3 H3_GEN_A2_2002 --state 0 \
    --mdi-options='-name CHEMPESLIB -role ENGINE -method TCP -port 8021'
```

`Aln`, `AlmHn`, and `SiOH` have variable compositions and therefore also
require `--atoms`, for example `--atoms Al,Al,Al,Al`. See the
[PES interface contract](docs/PES_CONTRACT.md#provider-transports) for the
native protocol and supported i-PI/MDI quantities.

## Generate standalone Fortran PES programs

The exporter supports two distinct standalone workflows. The first evaluates a
PES directly inside one process and contains no communication code. The second
adds the native ChemPESLib socket protocol so a separate program can request PES
evaluations. In both cases, the generated Fortran contains the selected PES,
all fit parameters, PES-specific support, and every required core module. The
compiled program does not need an installed `chempeslib` package or Python.

Use the unambiguous `SYSTEM/SURFACE` selector whenever a surface name is shared
by more than one system. Variable-composition systems such as `Aln`, `AlmHn`,
and `SiOH` additionally require `--atoms`, for example
`--atoms Al,Al,Al,Al`.

### Option 1: standalone PES without communication

Use this option when the PES and the calling program will be linked into the
same executable. `--with-driver` also generates a complete Fortran example
that evaluates geometries directly and reports energies, numerical gradients,
and numerical Hessians:

```bash
python scripts/export_standalone.py \
    --surface H3/H3_GEN_A2_2002 \
    --output standalone/H3_GEN_A2_2002 \
    --with-driver \
    --geometries 2
```

This produces two complete Fortran source files:

```text
standalone/H3_GEN_A2_2002/
├── H3_GEN_A2_2002_standalone.f90  # PES, parameters, and required core
└── H3_GEN_A2_2002_example.f90     # complete direct-call example program
```

Compile and run the complete example:

```bash
mkdir -p build/H3_GEN_A2_2002
gfortran -std=f2018 -O2 -ffree-form \
    -J build/H3_GEN_A2_2002 \
    standalone/H3_GEN_A2_2002/H3_GEN_A2_2002_standalone.f90 \
    standalone/H3_GEN_A2_2002/H3_GEN_A2_2002_example.f90 \
    -o build/H3_GEN_A2_2002/H3_GEN_A2_2002_example

./build/H3_GEN_A2_2002/H3_GEN_A2_2002_example
```

There is no socket, server, client, or interprocess communication in this
executable. A different Fortran application can replace the generated example
and call the exported `pes(...)` or `dpem(...)` entry point directly:

```bash
gfortran -std=f2018 -O2 -ffree-form \
    standalone/H3_GEN_A2_2002/H3_GEN_A2_2002_standalone.f90 \
    my_program.f90 \
    -o my_program
```

### Option 2: standalone PES with native socket communication

Use this option when the PES must run as an independent service. The generated
`.f90` file contains the complete PES plus its generated provider registry,
atomic-unit adapter, POSIX wire implementation, and native Fortran listener:

```bash
python scripts/export_standalone.py \
    --surface OH2/OH2_LEPS_JW1977 \
    --output standalone/OH2_LEPS_JW1977 \
    --with-socket-server
```

This produces one complete server source:

```text
standalone/OH2_LEPS_JW1977/
└── OH2_LEPS_JW1977_standalone.f90  # PES and native Fortran server
```

Compile the standalone server:

```bash
mkdir -p build/OH2-server
gfortran -std=f2018 -O2 -ffree-form \
    -J build/OH2-server \
    standalone/OH2_LEPS_JW1977/OH2_LEPS_JW1977_standalone.f90 \
    -o build/OH2-server/OH2_LEPS_JW1977_server
```

Compile the complete standalone Fortran client. It uses the same core wire
implementation as the server and does not invoke Python:

```bash
mkdir -p build/socket-client
gfortran -std=f2018 -O2 -ffree-form \
    -J build/socket-client \
    chempeslib/core/chempeslib_status.f90 \
    chempeslib/core/chempeslib_socket_wire.f90 \
    examples/chempeslib_socket_client_support.f90 \
    examples/chempeslib_socket_client.f90 \
    -o build/socket-client/chempeslib_socket_client
```

Start the server in terminal 1:

```bash
./build/OH2-server/OH2_LEPS_JW1977_server 127.0.0.1 8021
```

Create an ordered OH2 geometry and request energies, gradients, a numerical
Hessian, and available electronic couplings from terminal 2:

```bash
mkdir -p build/OH2-client
printf '%s\n' \
    '3' \
    'OH2 example geometry in angstrom' \
    'O 0.00 0.00 0.13' \
    'H 0.93 0.11 0.39' \
    'H 1.86 0.22 0.00' \
    > build/OH2-client/OH2.xyz

./build/socket-client/chempeslib_socket_client \
    OH2 OH2_LEPS_JW1977 build/OH2-client/OH2.xyz \
    127.0.0.1 8021 adiabatic angstrom 1e-3
```

The generated adapter converts the historical angstrom/eV interface once at
the provider boundary and publishes coordinates, energies, gradients, and
couplings in atomic units. The listener is serial because legacy PES kernels
are not assumed to be thread-safe. Python providers and clients remain
available and use the same protocol, so Python and Fortran endpoints can also
be mixed in either direction.

## Contributing a PES

You do not need to know Git, Python, or modern Fortran to contribute a surface.
The easiest route is the
[new PES submission form](https://github.com/rmeanapa/chempeslib/issues/new?template=new-pes.yml).
Provide the original source and parameter files, the scientific reference,
the atom order and units, and any example geometries with known results. The
maintainers will review the scientific provenance, modernize the source, add
the tests, and prepare the integration pull request with you.

See [Submit a PES](docs/SUBMIT_A_PES.md) for the short submission checklist.
Contributors who prefer to implement a surface directly can follow the
developer procedure in [CONTRIBUTING.md](CONTRIBUTING.md). The helper below
creates a modern, non-overwriting PES scaffold:

```bash
python scripts/add_pes.py SYSTEM SURFACE_NAME \
    --natoms NATOMS \
    --nstates NSTATES \
    --entry-point pes \
    --functional-form "MODEL FAMILY" \
    --common-name "COMMON NAME" \
    --reference "AUTHORS, JOURNAL, YEAR"
```

Ordinary [GitHub issues](https://github.com/rmeanapa/chempeslib/issues) remain
available for bug reports and questions.

## Citation

When using ChemPESLib, cite the original ChemPotPy library paper and the
original publication for each selected potential energy surface:

> Y. Shu, Z. Varga, D. Zhang, and D. G. Truhlar, “ChemPotPy: A Python Library
> for Analytic Representations of Potential Energy Surfaces and Diabatic
> Potential Energy Matrices,” *J. Phys. Chem. A* **127**, 9635–9640 (2023),
> [doi:10.1021/acs.jpca.3c05899](https://doi.org/10.1021/acs.jpca.3c05899).

## Documentation

- [Project identity and namespace migration](docs/PROJECT_IDENTITY.md)
- [Modernization and validation](docs/MODERNIZATION.md)
- [PES interface contract](docs/PES_CONTRACT.md)
- [Fortran style](docs/FORTRAN_STYLE.md)
- [PES import evidence](docs/PES_IMPORTS.md)
- [Submit a PES](docs/SUBMIT_A_PES.md)
- [Contribution guide](CONTRIBUTING.md)
- [Version 3.0 release notes](docs/releases/3.0.0.md)
- [Archived version 2.0 release notes](docs/releases/2.0.0.md)
- [License](LICENSE)

## Detailed potential energy surface catalog

This table groups every callable PES and DPEM entry by chemical composition. Each row gives the exact surface name used by the Python and standalone-export interfaces.

<!-- BEGIN GENERATED PES CATALOG -->

The catalog exposes **557 callable surfaces**. Within each system, surface names containing a four-digit year are listed newest to oldest; entries without a year follow in alphabetical order. The final column gives the number of electronic surfaces represented by each callable PES or DPEM entry.

<table>
<thead>
<tr><th>System composition</th><th>Surface name</th><th>Surface description</th><th>Electronic surfaces</th></tr>
</thead>
<tbody>
<tr><td rowspan="1" valign="top"><strong>AgAuH<sup>−</sup></strong></td><td><code>AgAuHm_NN_2024</code></td><td>Neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="12" valign="top"><strong>ALC</strong></td><td><code>ALC5m0_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC6m0_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m0_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m10_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m1_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m4_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m5_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7m7_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7p2_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7p3_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC7p5_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ALC_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>Al<sub>m</sub>H<sub>n</sub></strong></td><td><code>AlmHn_VBO1</code></td><td>Valence-bond-order potential</td><td align="center">1</td></tr>
<tr><td><code>AlmHn_VBO2</code></td><td>Valence-bond-order potential</td><td align="center">1</td></tr>
<tr><td rowspan="59" valign="top"><strong>Al<sub>n</sub></strong></td><td><code>Aln_BetH</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_CleR</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_CoxJM</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_deSPH_LJAT</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_deSPH_M</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2AT</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2BA</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2CN</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2CoxJM</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2EACN</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2EAT</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2EBA</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2ECN</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2ES</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2ESCNa</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2ESCNm</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2GEA</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2MeiD</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2MisFMP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2S</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2SCNa</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ER2SCNm</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ErkIV</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ErkV</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_ErkVIII</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_Gol</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_HalP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_Jac</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_MeiD</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_MisFMP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_A</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_Ad</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_B</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_Bd</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_C</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_D</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_NP_E</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_PapCEP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_PapKEP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_PeaTHT</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_PetW</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reCoxJM</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_redeSPH_M</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reErkIV</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reErkVIII</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reGEA</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reGol</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reHalP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reJac</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reLJAT</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reMeiD</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reMisFMP</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_rePetW</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reStrM</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_reSutC</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_StrM</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>Aln_SutC</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>Ar<sub>2</sub></strong></td><td><code>Ar2_Buckingham_1938</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>ArN<sub>2</sub></strong></td><td><code>ArN2_Klos_2019</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>ArNO</strong></td><td><code>ArNO_Ap_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>ArNO_App_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>AsH<sub>3</sub></strong></td><td><code>AsH3_AVQZ_DK_2019</code></td><td>Arsine umbrella inversion (AVQZ-DK ab initio fit) potential</td><td align="center">1</td></tr>
<tr><td><code>AsH3_CYT18_2019</code></td><td>Arsine umbrella inversion (CYT18 spectroscopic fit) potential</td><td align="center">1</td></tr>
<tr><td><code>AsH3_VQZ_PP_F12_2019</code></td><td>Arsine umbrella inversion (VQZ-PP-F12 ab initio fit) potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>BeH<sub>2</sub></strong></td><td><code>BeH2_2state_NN_2025_DPEM</code></td><td>Neural-network diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="7" valign="top"><strong>BrH<sub>2</sub></strong></td><td><code>BrH2_LEPS_LTBZ1_1995</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>BrH2_LEPS_LTBZ2_1995</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>BrH2_LEPS_LTBZ2_1995_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>BrH2_LEPS_LTBZSO_1995</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>BrH2_LEPS_LTBZSO_1995_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>BrH2_LEPS_C_1982</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>BrH2_LEPS_W_1959</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="4" valign="top"><strong>BrHCl</strong></td><td><code>BrHCl_LEPS_BLM_1983</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>BrHCl_LEPS1</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>BrHCl_LEPS2</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>BrHCl_LEPS3</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>BrNH<sub>3</sub></strong></td><td><code>BrNH3_VBMM_2026</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>2</sub>N<sub>2</sub>O</strong></td><td><code>C2H2N2O_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>C<sub>2</sub>H<sub>2</sub>O</strong></td><td><code>C2H2O_GRB_Singlet_2013</code></td><td>Singlet oxygen–acetylene reactive potential</td><td align="center">1</td></tr>
<tr><td><code>C2H2O_GRB_Triplet_2013</code></td><td>Triplet oxygen–acetylene reactive potential</td><td align="center">1</td></tr>
<tr><td><code>C2H2O_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>4</sub>O<sub>4</sub></strong></td><td><code>C2H4O4_FAD_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>6</sub>Cl</strong></td><td><code>C2H6Cl_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>6</sub>F</strong></td><td><code>C2H6F_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>6</sub>H</strong></td><td><code>C2H6H_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>C<sub>2</sub>H<sub>6</sub>O</strong></td><td><code>C2H6O_Ethanol_DeltaPIP_2022</code></td><td>Ethanol trans–gauche torsional isomerization CCSD(T) delta-PIP potential</td><td align="center">1</td></tr>
<tr><td><code>C2H6O_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>6</sub>OH</strong></td><td><code>C2H6OH_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>H<sub>7</sub></strong></td><td><code>C2H7_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>C<sub>2</sub>N</strong></td><td><code>C2N_PIPNN_Ap</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>C2N_PIPNN_App</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>OHe</strong></td><td><code>C2OHe_RANGE_2025</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="5" valign="top"><strong>C<sub>3</sub></strong></td><td><code>C3_3Ap_CHIPR_2019</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>C3_3Ap_CHIPR_2BD_EXP_2019</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>C3_1Ap_DMBE_ES_SS_BETA10_2018</code></td><td>Energy-switched DMBE/spectroscopic potential</td><td align="center">1</td></tr>
<tr><td><code>C3_1Ap_DMBE_ES_SS_BETA50_2018</code></td><td>Energy-switched DMBE/spectroscopic potential</td><td align="center">1</td></tr>
<tr><td><code>C3_1Ap_DMBEII_2018</code></td><td>Double many-body expansion potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>3</sub>H</strong></td><td><code>C3H_2Ap_CHIPR_2019</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>C<sub>3</sub>H<sub>7</sub>NO</strong></td><td><code>C3H7NO_NMA_DeltaPIP_2021</code></td><td>N-methylacetamide cis–trans amide isomerization CCSD(T) delta-PIP potential</td><td align="center">1</td></tr>
<tr><td><code>C3H7NO_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>4</sub></strong></td><td><code>C4_3Ag_DMBE_2018</code></td><td>Double many-body expansion potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>4</sub>H<sub>4</sub>N<sub>2</sub>O<sub>2</sub></strong></td><td><code>C4H4N2O2_Uracil_VCM_2015_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">4</td></tr>
<tr><td rowspan="2" valign="top"><strong>C<sub>6</sub>H<sub>5</sub>SH</strong></td><td><code>C6H5SH_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C6H5SH_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td rowspan="4" valign="top"><strong>C<sub>6</sub>H<sub>6</sub>O</strong></td><td><code>C6H6O_Phenol_Lan_2005</code></td><td>Analytic potential</td><td align="center">3</td></tr>
<tr><td><code>C6H6O_Phenol_Lan_2005_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>PHOH_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>PHOH_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td rowspan="16" valign="top"><strong>C<sub>7</sub>H<sub>8</sub>S</strong></td><td><code>C7H8S_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_IA_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_IA_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_II_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_II_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_III_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_III_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S18_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S18_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S20_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S20_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S22_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S22_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S25_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">3</td></tr>
<tr><td><code>C7H8S_S25_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">3</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>2</sub>BrCl</strong></td><td><code>CH2BrCl_VT_2012</code></td><td>Spin-coupled Valero–Truhlar bromochloromethane photodissociation potential</td><td align="center">24</td></tr>
<tr><td><code>CH2BrCl_VT_2012_DPEM</code></td><td>Spin-coupled Valero–Truhlar bromochloromethane photodissociation diabatic representation</td><td align="center">24</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>2</sub>O</strong></td><td><code>CH2O_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>CH2O_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>CH<sub>2</sub>O<sub>2</sub></strong></td><td><code>CH2O2_Tew_2016</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>CH2O2_LOCAL_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>CH2O2_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="4" valign="top"><strong>CH<sub>2</sub>OH</strong></td><td><code>CH2OH_Surfgen_2state_2018</code></td><td>Surfgen multistate potential</td><td align="center">2</td></tr>
<tr><td><code>CH2OH_Surfgen_2state_2018_DPEM</code></td><td>Surfgen multistate diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>CH2OH_Surfgen_3state_2017</code></td><td>Surfgen multistate potential</td><td align="center">3</td></tr>
<tr><td><code>CH2OH_Surfgen_3state_2017_DPEM</code></td><td>Surfgen multistate diabatic representation</td><td align="center">3</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>2</sub><sup>+</sup></strong></td><td><code>CH2p_3x3_DPEM_2025</code></td><td>Neural-network coupled diabatic representation</td><td align="center">3</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>3</sub></strong></td><td><code>CH3_MHG_2006</code></td><td>CH + H₂ ⇌ CH₂ + H via the ground-state methyl radical potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>3</sub>Cl<sub>2</sub><sup>−</sup></strong></td><td><code>CH3Cl2m_Tucker_Truhlar_1990</code></td><td>Chloride–methyl chloride identity substitution potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>3</sub>CN</strong></td><td><code>CH3CN_CC_PIPNN_2025</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>3</sub>NH<sub>2</sub></strong></td><td><code>CH3NH2_APRP</code></td><td>Anchor-points reactive potential</td><td align="center">2</td></tr>
<tr><td><code>CH3NH2_APRP_DPEM</code></td><td>Anchor-points reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>3</sub>OH</strong></td><td><code>CH3OH_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>4</sub></strong></td><td><code>CH4_MRCI_PIPNN_2015</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>CH4_GEN_SP_2001</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>4</sub>·(H<sub>2</sub>O)<sub>2</sub></strong></td><td><code>CH4_H2O_H2O_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>4</sub>Br</strong></td><td><code>CH4Br_VBMM_2002</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>4</sub>Cl</strong></td><td><code>CH4Cl_VBMM_2005</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td><code>CH4Cl_VBMM_2000</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>4</sub>CN</strong></td><td><code>CH4CN_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>CH<sub>4</sub>F</strong></td><td><code>CH4F_LEPS_RNCG_2006</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH4F_GEN_GC_1996</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>CH4F_GEN_GCSO_1996</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>4</sub>Ni</strong></td><td><code>CH4Ni_EAM6_J1_1996</code></td><td>Embedded-atom potential</td><td align="center">1</td></tr>
<tr><td rowspan="4" valign="top"><strong>CH<sub>4</sub>O</strong></td><td><code>CH4O_LEP_2014</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH4O_LEP_2000</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH4O_LEP_1998</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH4O_LEP_1995</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>4</sub>OCl</strong></td><td><code>CH4OCl_VBMM_2023</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td><code>CH4OCl_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>4</sub>OF</strong></td><td><code>CH4OF_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>4</sub>OH</strong></td><td><code>CH4OH_VBMM_2015</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td><code>CH4OH_VBMM_2000</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="5" valign="top"><strong>CH<sub>5</sub></strong></td><td><code>CH5_VBMM_CBG_2009</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td><code>CH5_LEPS_JJ_2002</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH5_LEPS_JG_1995</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>CH5_GEN_J1_1987</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>CH5_GEN_J2_1987</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>5</sub>O</strong></td><td><code>CH5O_CC_PIPNN_2020</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CH<sub>5</sub>O<sub>2</sub></strong></td><td><code>CH5O2_VBMM_2023</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>CH<sub>5</sub><sup>+</sup></strong></td><td><code>CH5p_Qu_PIP_2024</code></td><td>Fluxional methanium CCSD(T) PIP refit potential</td><td align="center">1</td></tr>
<tr><td><code>CH5p_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="4" valign="top"><strong>Cl<sub>2</sub>H</strong></td><td><code>Cl2H_LEPS_PK2_1987</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>Cl2H_LEPS_PK3_1987</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>Cl2H_LEPS_BCMR_1983</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>Cl2H_LEPS_KNPRY_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="16" valign="top"><strong>ClH<sub>2</sub></strong></td><td><code>ClH2_BW4_ABC_2000</code></td><td>Spin-free Bian–Werner chlorine–hydrogen abstraction potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_ALTG1_1996</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_ALTG2_1996</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_STSBLTG1_1989</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_STSBLTG2_1989</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_TTGI1_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_TTGI2_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_GTM4_1982</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_GTM1_1981</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_GTM2_1981</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_GTM3_1981</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_LB_1980</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_SPK_1973</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_KNPRY_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_PK1_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2_LEPS_PK2_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>ClH<sub>2</sub>O</strong></td><td><code>ClH2O_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>ClH<sub>2</sub><sup>+</sup></strong></td><td><code>ClH2p_CCSDT_F12_2023</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2p_Botschwina_CEPA1_1988</code></td><td>Spectroscopic polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>ClH2p_Botschwina_CEPA1_Corrected_1988</code></td><td>Spectroscopic polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>ClH<sub>4</sub>N</strong></td><td><code>NH3_HCl_FI_NN_2026</code></td><td>Fundamental-invariant neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>ClH<sub>6</sub>NO</strong></td><td><code>NH3_HCl_H2O_FI_NN_2026</code></td><td>Fundamental-invariant neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>ClNH<sub>3</sub></strong></td><td><code>ClNH3_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>CNH</strong></td><td><code>CNH_Makhnev_2018</code></td><td>HCN ⇌ HNC isomerization on the corrected global MRCI potential</td><td align="center">1</td></tr>
<tr><td><code>CNH_VQZANOplus_2001</code></td><td>HCN–HNC isomerization potential</td><td align="center">1</td></tr>
<tr><td><code>CNH_Murrell_1982</code></td><td>Extended-Rydberg many-body potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>CNO</strong></td><td><code>CNO_2Ap_RKHS_2018</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CNO_2App_RKHS_2018</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CNO_4App_RKHS_2018</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="5" valign="top"><strong>CO<sub>2</sub></strong></td><td><code>CO2_1Ap_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CO2_1App_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CO2_21Ap_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CO2_3Ap_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>CO2_3App_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CO<sub>2</sub>CO</strong></td><td><code>CO2CO_FINN_2025</code></td><td>Fundamental-invariant neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>2</sub>O<sub>2</sub></strong></td><td><code>COCO_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>CS<sub>2</sub></strong></td><td><code>CS2_Ames1_2024</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>D<sub>2</sub>CO–H<sub>2</sub></strong></td><td><code>D2CO_H2_VLM_2026</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>F<sub>2</sub>H</strong></td><td><code>F2H_LEPS_JOT_1972</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>F2H_LEPS_KNPRY_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>F<sub>2</sub>H<sub>2</sub></strong></td><td><code>F2H2_GEN_S2_1996</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>F2H2_GEN_SQSBDE_1995</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>F2H2_GEN_JBKKL_1990</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="26" valign="top"><strong>FH<sub>2</sub></strong></td><td><code>FH2_SW_1996</code></td><td>Stark–Werner fluorine–hydrogen abstraction potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECCOG1_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECCOG2_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECCOG3_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECG1_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECG2_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECG3_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECGM4_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECS1_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECS2_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECS3_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_6SEC_1993</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SEC_1991</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_GEN_5SECW_1991</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_M5_1991</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO5_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO5a_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO5b_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO5z_1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO1_1984</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO2_1984</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO2a_1984</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO3_1984</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_NO4_1984</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_SK_1980</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>FH2_LEPS_M5SK_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>FH<sub>2</sub>O</strong></td><td><code>FH2O_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>FH2O_SOC_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>FHF<sup>−</sup></strong></td><td><code>FHFm_CM_2016</code></td><td>Bifluoride proton-transfer and dissociation potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>FNH<sub>3</sub></strong></td><td><code>FNH3_FI_NN_2019</code></td><td>Fluorine–ammonia hydrogen abstraction potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>GeH<sub>4</sub>OH</strong></td><td><code>GeH4OH_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>GeH<sub>5</sub></strong></td><td><code>GeH5_LEPS</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>·(H<sub>2</sub>O)<sub>20</sub></strong></td><td><code>H2_H2O20_SPCE_2005</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>BN</strong></td><td><code>H2BN_Ortho_PIPNN_2025</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>CO</strong></td><td><code>H2CO_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>Ni</strong></td><td><code>H2Ni_LD_LEPS_1986</code></td><td>H₂ dissociative adsorption on rigid Ni(100), Lee–DePristo potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>NSi</strong></td><td><code>H2NSi_RCCSDT_F12a_2011</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>H<sub>2</sub>O</strong></td><td><code>H2O_HOT_WAT_2020</code></td><td>Spectroscopic potential</td><td align="center">1</td></tr>
<tr><td><code>H2O_PES15K_2018</code></td><td>Spectroscopic potential</td><td align="center">1</td></tr>
<tr><td><code>H2O_PJT_1996</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>H<sub>2</sub>O<sub>2</sub></strong></td><td><code>H2O2_APTY_2016</code></td><td>Hydrogen peroxide torsional isomerization (APTY) potential</td><td align="center">1</td></tr>
<tr><td><code>H2O2_GEN_1998</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>OBr</strong></td><td><code>H2OBr_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>S</strong></td><td><code>H2S_AYT2_2016</code></td><td>Spectroscopic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>SiN</strong></td><td><code>H2SiN_RCCSDT_F12a_2011</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>2</sub>S<sup>+</sup></strong></td><td><code>H2Sp_2QApp_NN_2025_DPEM</code></td><td>Neural-network diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="11" valign="top"><strong>H<sub>3</sub></strong></td><td><code>H3_GEN_BH_2009</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_A2_2002</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_A3_2002</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_A4_2002</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_CCI_2002</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_BKMP3_1996</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_BKMP_1991</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_DMBE_1987</code></td><td>Double many-body expansion potential</td><td align="center">2</td></tr>
<tr><td><code>H3_GEN_TK_1984</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_LSTH_1978</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>H3_GEN_PK2_1964</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>Cl</strong></td><td><code>H3Cl_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>H<sub>3</sub>ClO</strong></td><td><code>H3ClO_PIP_2013</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>H3ClO_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>CO<sup>+</sup></strong></td><td><code>H3COp_LFC_2010</code></td><td>H₃⁺ + CO proton-transfer potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>FO</strong></td><td><code>H3FO_Tew_2022</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub><sup>−</sup></strong></td><td><code>H3m_AS_2004</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>O<sub>2</sub><sup>−</sup></strong></td><td><code>H3O2m_sGDML_2024</code></td><td>Symmetric gradient-domain machine-learning potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>O<sup>+</sup></strong></td><td><code>H3Op_eXeL_2020</code></td><td>Hydronium umbrella inversion (eXeL) potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>H<sub>3</sub><sup>+</sup></strong></td><td><code>H3p_KBNN_2002</code></td><td>Analytic potential</td><td align="center">3</td></tr>
<tr><td><code>H3p_UNO_2001</code></td><td>Analytic potential</td><td align="center">3</td></tr>
<tr><td><code>H3p_PPKT_Fit2_2000</code></td><td>Global H₃⁺ ground-state potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>3</sub>S</strong></td><td><code>H3S_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>H<sub>4</sub></strong></td><td><code>H4_PIPNN_2024</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>H4_BMKP_2002</code></td><td>BMKP global analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>4</sub>O</strong></td><td><code>H4O_CC_MRCI_PIPNN_2022</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>4</sub>O<sub>2</sub></strong></td><td><code>H4O2_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>4</sub>S<sub>2</sub></strong></td><td><code>H4S2_CC_PIPNN_2024</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>4</sub>SiCl</strong></td><td><code>H4SiCl_CC_PIPNN_2022</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>H<sub>5</sub>O<sub>2</sub><sup>+</sup></strong></td><td><code>H5O2p_PIP_2005</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>H5O2p_PES110K</code></td><td>Zundel ion PES110K proton transfer and dissociation potential</td><td align="center">1</td></tr>
<tr><td><code>H5O2p_PES60K</code></td><td>Zundel ion PES60K proton transfer and dissociation potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>6</sub></strong></td><td><code>H6_paraH2_3B_RKHS_2022</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>7</sub><sup>+</sup></strong></td><td><code>H7p_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>H<sub>8</sub></strong></td><td><code>H8_paraH2_4B_NN_2024</code></td><td>Neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HBr</strong></td><td><code>HBr_VTJ_2008</code></td><td>HBr photodissociation on the spin-coupled Valero–Truhlar–Jasper potential</td><td align="center">12</td></tr>
<tr><td rowspan="1" valign="top"><strong>HC<sub>2</sub>O<sub>4</sub><sup>−</sup></strong></td><td><code>HC2O4m_PIP_2026</code></td><td>Hydrogen oxalate intramolecular proton transfer potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HClOH</strong></td><td><code>HClOH_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HCO</strong></td><td><code>HCO_Song_2013</code></td><td>H + CO association and dissociation potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HDCO–H<sub>2</sub></strong></td><td><code>HDCO_H2_VLM_2026</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>He<sub>4</sub></strong></td><td><code>He4_4B_NA_GP_2023</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeBeO</strong></td><td><code>HeBeO_Klos_2013</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeCH</strong></td><td><code>HeCH_Klos_2015</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeCO</strong></td><td><code>HeCO_SAPT_1997</code></td><td>Flexible CO–helium interaction potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeCO<sub>2</sub></strong></td><td><code>HeCO2_MB_PIP_2026</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>HeCrH</strong></td><td><code>HeCrH_Klos_2016_MRCISDQ</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">1</td></tr>
<tr><td><code>HeCrH_Klos_2016_RCCSDT</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeH<sub>2</sub>O</strong></td><td><code>HeH2O_SAPT_2002</code></td><td>Rigid-water–helium SAPT interaction potential</td><td align="center">1</td></tr>
<tr><td rowspan="6" valign="top"><strong>HeH<sub>2</sub><sup>+</sup></strong></td><td><code>HeH2p_ADT_2023_DPEM</code></td><td>Four-state HeH₂⁺ diabatic matrix diabatic representation</td><td align="center">4</td></tr>
<tr><td><code>HeH2p_MP2_RKHS_2023</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>HeH2p_FCI_RKHS_2019</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>HeH2p_MRCIQ_LR_RKHS_2019</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>HeH2p_MTJS_1987</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>HeH2p_DIM_1976</code></td><td>Diatomics-in-molecules potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HeNO</strong></td><td><code>HeNO_Klos_2000</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>HN<sub>2</sub></strong></td><td><code>HN2_KSW_1991</code></td><td>Diazenyl decay to H + N₂ on the Koizumi–Schatz–Walch potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>HNi</strong></td><td><code>HNi_EAM7_1998</code></td><td>Embedded-atom potential</td><td align="center">1</td></tr>
<tr><td><code>HNi_EAM6_1996</code></td><td>Embedded-atom potential</td><td align="center">1</td></tr>
<tr><td><code>HNi_EAM5_1995</code></td><td>Embedded-atom potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HNNH<sup>+</sup></strong></td><td><code>HNNHp_CC5_2009</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HNO<sub>2</sub></strong></td><td><code>HNO2_Richter_2004</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HO<sub>3</sub></strong></td><td><code>HO3_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HOBr</strong></td><td><code>HOBr_3App_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HOCO·Ar</strong></td><td><code>HOCO_Ar_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HOO</strong></td><td><code>HOO_DMBE_IV_1990</code></td><td>Double many-body expansion potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>HOPO</strong></td><td><code>HOPO_Tew</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>I<sub>2</sub>H</strong></td><td><code>I2H_LEPS_KK_1981</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>I2H_LEPS_PT1_1971</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>I2H_LEPS_PT2_1971</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="5" valign="top"><strong>IH<sub>2</sub></strong></td><td><code>IH2_LEPS_PPW1_1974</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>IH2_LEPS_DT1_1971</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>IH2_LEPS_DT2_1971</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>IH2_LEPS_RSPTS_1970</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>IH2_LEPS_KNPRY_1966</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>K<sub>2</sub>Rb<sub>2</sub></strong></td><td><code>K2Rb2_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>KrNO</strong></td><td><code>KrNO_Klos_2009</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>Li<sub>2</sub>H</strong></td><td><code>Li2H_Global_MSA_2019</code></td><td>Global Li + LiH and H + Li₂ reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="7" valign="top"><strong>LiFH</strong></td><td><code>LiFH_LEPS_JHTP1_2002</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>LiFH_LEPS_JHTP1_2002_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>LiFH_LEPS_JHTP2_2002</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>LiFH_LEPS_JHTP2_2002_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>LiFH_LEPS_JHCTP_2001</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>LiFH_LEPS_JHCTP_2001_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>LiFH_AP_IITK</code></td><td>Li + HF ⇌ LiF + H on the Aguado–Paniagua many-body potential</td><td align="center">1</td></tr>
<tr><td rowspan="8" valign="top"><strong>LiH<sub>2</sub><sup>+</sup></strong></td><td><code>LiH2p_1_1Ap_2023</code></td><td>LiH₂⁺ hydrogen exchange, first singlet A prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_1_1App_2023</code></td><td>LiH₂⁺ hydrogen exchange, first singlet A double prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_1_3Ap_2023</code></td><td>LiH₂⁺ hydrogen exchange, first triplet A prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_1_3App_2023</code></td><td>LiH₂⁺ hydrogen exchange, first triplet A double prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_2_1Ap_2023</code></td><td>LiH₂⁺ hydrogen exchange, second singlet A prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_2_3Ap_2023</code></td><td>LiH₂⁺ hydrogen exchange, second triplet A prime potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_Excited_2003</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>LiH2p_Ground_2003</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>LiOH</strong></td><td><code>LiOH_Koput_2013</code></td><td>Ground-state spectroscopic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>C<sub>3</sub>H<sub>4</sub>O<sub>2</sub> (malonaldehyde)</strong></td><td><code>malonaldehyde_MHT_2014</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="10" valign="top"><strong>MCH</strong></td><td><code>MCHSB_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MCHSB_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MCHSL_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MCHSL_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MCHTL_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MCHTL_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MCHWB_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MCHWB_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MCHWL_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MCHWL_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="6" valign="top"><strong>MXH</strong></td><td><code>MXHSB_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MXHSB_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MXHSL_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MXHSL_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>MXHWL_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>MXHWL_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>N<sub>2</sub>HOC<sup>+</sup></strong></td><td><code>N2HOCp_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="17" valign="top"><strong>N<sub>2</sub>O</strong></td><td><code>N2O_13_1Ap_2026</code></td><td>Analytic potential</td><td align="center">13</td></tr>
<tr><td><code>N2O_13_1Ap_AE_2026</code></td><td>Analytic potential</td><td align="center">13</td></tr>
<tr><td><code>N2O_D2n_2026</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_D2nB_2026</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_11_1App_2025</code></td><td>Analytic potential</td><td align="center">11</td></tr>
<tr><td><code>N2O_11_1App_AE_2025</code></td><td>Analytic potential</td><td align="center">11</td></tr>
<tr><td><code>N2O_13_1Ap_2025</code></td><td>Analytic potential</td><td align="center">13</td></tr>
<tr><td><code>N2O_13_1Ap_AE_2025</code></td><td>Analytic potential</td><td align="center">13</td></tr>
<tr><td><code>N2O_Ames_B1b_2025</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_Ames1_2023</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_1Ap_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3Ap_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3App_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3Ap_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3App_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N2O_3App_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>N<sub>2</sub>O<sub>2</sub></strong></td><td><code>N2O2_3A_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N2O2_3A_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>N<sub>2</sub>O<sup>+</sup></strong></td><td><code>N2Op_Quartet_PIPNN_2026</code></td><td>Quartet N₂O⁺ PIP neural network potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>N<sub>3</sub></strong></td><td><code>N3_4App_RKHS_2024</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>N3_MBP_2017</code></td><td>Many-body polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N3_4App_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="4" valign="top"><strong>N<sub>3</sub><sup>+</sup></strong></td><td><code>N3p_CCSDT_F12b_aVQZ_2020</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N3p_CCSDT_F12b_aVTZ_2020</code></td><td>Coupled-cluster polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N3p_MRCISD_aVTZ_2020</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N3p_MRCISD_F12_aVTZ_2020</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="6" valign="top"><strong>N<sub>4</sub></strong></td><td><code>N4_1A_MEG2_2020</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N4_BDTC_2014</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>N4_1A_PIP_2013</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N4_1A_PIP</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>N4_1A_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>N4_1A_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>Na<sub>2</sub>Rb<sub>2</sub></strong></td><td><code>Na2Rb2_PIPNN_2022</code></td><td>NaRb + NaRb ⇌ Na₂ + Rb₂ exchange potential</td><td align="center">1</td></tr>
<tr><td rowspan="6" valign="top"><strong>NaFH</strong></td><td><code>NaFH_LEPS_JHCTP_2001</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaFH_LEPS_JHCTP_2001_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaFH_LEPS_TTYPP1_1998</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaFH_LEPS_TTYPP1_1998_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaFH_LEPS_TTYPP2_1998</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaFH_LEPS_TTYPP2_1998_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="15" valign="top"><strong>NaH<sub>2</sub></strong></td><td><code>NaH2_NN_2024</code></td><td>Neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>NaH2_LEPS_6_2000</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_6_2000_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7L_2000</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7L_2000_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7LD_2000</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7LD_2000_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7S_2000</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7S_2000_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7SD_2000</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_7SD_2000_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_5F_1992</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_5F_1992_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_5G_1992</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>NaH2_LEPS_5G_1992_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>NaH<sub>2</sub><sup>+</sup></strong></td><td><code>NaH2p_3D_RKHS_2008</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>nAlkane</strong></td><td><code>nAlkane_MB_PIP_2024</code></td><td>Permutationally invariant polynomial potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>NeH<sub>2</sub><sup>+</sup></strong></td><td><code>NeH2p_CCSDT_RKHS_2023</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>NeNO</strong></td><td><code>NeNO_Klos_2016_v0</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">2</td></tr>
<tr><td><code>NeNO_Klos_2016_v2</code></td><td>Rare-gas--diatom analytic potential</td><td align="center">2</td></tr>
<tr><td rowspan="9" valign="top"><strong>NH<sub>3</sub></strong></td><td><code>NH3_CoYuTe_2019</code></td><td>Ammonia umbrella inversion (CoYuTe spectroscopic fit) potential</td><td align="center">1</td></tr>
<tr><td><code>NH3_Surfgen_2state_2012</code></td><td>Surfgen multistate potential</td><td align="center">2</td></tr>
<tr><td><code>NH3_Surfgen_2state_2012_DPEM</code></td><td>Surfgen multistate diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NH3_BYTe_2011</code></td><td>Ammonia umbrella inversion (BYTe spectroscopic fit) potential</td><td align="center">1</td></tr>
<tr><td><code>NH3_GEN_FFW2_2007</code></td><td>General analytic potential</td><td align="center">2</td></tr>
<tr><td><code>NH3_GEN_FFW2_2007_DPEM</code></td><td>General analytic diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NH3_GEN_FFW1_2006</code></td><td>General analytic potential</td><td align="center">2</td></tr>
<tr><td><code>NH3_GEN_FFW1_2006_DPEM</code></td><td>General analytic diabatic representation</td><td align="center">2</td></tr>
<tr><td><code>NH3_MBMW_1984</code></td><td>Ammonia umbrella inversion, Maessen–Bopp–McLaughlin–Wolfsberg potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>NH<sub>3</sub>CN</strong></td><td><code>NH3CN_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>NH<sub>3</sub>OH</strong></td><td><code>NH3OH_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>NH<sub>4</sub></strong></td><td><code>NH4_VBMM_2010</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td><code>NH4_VBMM_1997</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>NH<sub>4</sub><sup>−</sup></strong></td><td><code>NH4m_CC_PIPNN_2022</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="9" valign="top"><strong>NO<sub>2</sub></strong></td><td><code>NO2_2Ap_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_2App_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_4Ap_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_2Ap_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_2Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_4Ap_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_4Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_6Ap_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>NO2_6Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>NO<sub>3</sub></strong></td><td><code>NO3_2Epp_Viel_2017_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>NOH<sub>2</sub><sup>+</sup></strong></td><td><code>NOH2p_4D_RKHS_2020</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>O<sub>2</sub>H</strong></td><td><code>O2H_GEN</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>O<sub>2</sub>H<sub>3</sub></strong></td><td><code>O2H3_PIPNN</code></td><td>PIP neural-network potential</td><td align="center">1</td></tr>
<tr><td rowspan="36" valign="top"><strong>O<sub>3</sub></strong></td><td><code>O3_16_3App_2026</code></td><td>Analytic potential</td><td align="center">16</td></tr>
<tr><td><code>O3_16_3App_AE_2026</code></td><td>Analytic potential</td><td align="center">16</td></tr>
<tr><td><code>O3_6_5app_2026</code></td><td>Analytic potential</td><td align="center">6</td></tr>
<tr><td><code>O3_6_5app_AE_2026</code></td><td>Analytic potential</td><td align="center">6</td></tr>
<tr><td><code>O3_14_3Ap_2024</code></td><td>Analytic potential</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2024_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2023</code></td><td>Analytic potential</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2023_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2023a</code></td><td>Analytic potential</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2023a_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">14</td></tr>
<tr><td><code>O3_6_5Ap_2023</code></td><td>Analytic potential</td><td align="center">6</td></tr>
<tr><td><code>O3_6_5Ap_2023_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">6</td></tr>
<tr><td><code>O3_6_5Ap_2023a</code></td><td>Analytic potential</td><td align="center">6</td></tr>
<tr><td><code>O3_6_5Ap_2023a_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">6</td></tr>
<tr><td><code>O3_14_3Ap_2022</code></td><td>Analytic potential</td><td align="center">14</td></tr>
<tr><td><code>O3_14_3Ap_2022_DPEM</code></td><td>Analytic diabatic representation</td><td align="center">14</td></tr>
<tr><td><code>O3_MBP_2017</code></td><td>Many-body polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_1Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_1Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_1App</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_1App_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_3Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_3Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_3App</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_3App_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_5Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_5Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_5App</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1_5App_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_1Ap_RKHS</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_1Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_1Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_3Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_3Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_5Ap</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O3_2_5Ap_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="7" valign="top"><strong>O<sub>4</sub></strong></td><td><code>O4_MBP_singlet_2018</code></td><td>Many-body polynomial potential</td><td align="center">1</td></tr>
<tr><td><code>O4_quintet</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O4_quintet_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O4_singlet</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O4_singlet_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O4_triplet_v2</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>O4_triplet_ZV</code></td><td>ZV analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>OCS</strong></td><td><code>OCS_Ames1_2025</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="9" valign="top"><strong>OH<sub>2</sub></strong></td><td><code>OH2_App_GEN_M3n1988</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_App_GEN_M3na1988</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_LEPS_JWS1985</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_GEN_DIM1981</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_GEN_POL1980</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_GEN_SL1979</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_LEPS_JW1977</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_Ap_GEN_M21986</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td><code>OH2_App_GEN_M21986</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="6" valign="top"><strong>OH<sub>3</sub></strong></td><td><code>OH3_PIP_FFW2_2022</code></td><td>Permutationally invariant polynomial potential</td><td align="center">3</td></tr>
<tr><td><code>OH3_PIP_FFW2_2022_DPEM</code></td><td>Permutationally invariant polynomial diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>OH3_PIP_FFW1_2019</code></td><td>Permutationally invariant polynomial potential</td><td align="center">3</td></tr>
<tr><td><code>OH3_PIP_FFW1_2019_DPEM</code></td><td>Permutationally invariant polynomial diabatic representation</td><td align="center">3</td></tr>
<tr><td><code>OH3_CXZ_2013</code></td><td>Segmented neural-network potential</td><td align="center">1</td></tr>
<tr><td><code>OH3_LEPS_SE_1986</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>OHCl</strong></td><td><code>OHCl_RSW_4C_1999</code></td><td>Triplet O + HCl ⇌ OH + Cl, RSW 4C potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>PH<sub>3</sub></strong></td><td><code>PH3_SAlTY_2015</code></td><td>Phosphine umbrella inversion (SAlTY spectroscopic fit) potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>PO<sub>2</sub></strong></td><td><code>PO2_CHIPR_2023</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>Rb<sub>2</sub></strong></td><td><code>Rb2_3Su_RPRKHS_2021</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>Rb<sub>3</sub></strong></td><td><code>Rb3_4A2p_RPRKHS_2021</code></td><td>RKHS-fitted potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>SiC<sub>2</sub></strong></td><td><code>SiC2_1Ap_CHIPR_2022</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>SiH<sub>2</sub><sup>+</sup></strong></td><td><code>SiH2p_2state_NN_2024_DPEM</code></td><td>Neural-network diabatic representation</td><td align="center">2</td></tr>
<tr><td rowspan="1" valign="top"><strong>SiH<sub>4</sub></strong></td><td><code>SiH4_OY2T_2017</code></td><td>Ground-state spectroscopic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>SiH<sub>4</sub>Cl</strong></td><td><code>SiH4Cl_VBMM</code></td><td>Valence-bond molecular-mechanics potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>SiH<sub>5</sub></strong></td><td><code>SiH5_LEP_1998v1</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td><code>SiH5_LEP_1998v2</code></td><td>LEPS reactive potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>SiOH</strong></td><td><code>HOSi_MBE_2024</code></td><td>Many-body expansion potential</td><td align="center">1</td></tr>
<tr><td><code>SiOH_GEN_1988</code></td><td>General analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="3" valign="top"><strong>SO<sub>2</sub></strong></td><td><code>SO2_C_MRCIF12_2016</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>SO2_X_CCSDTF12_2016</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td><code>SO2_X_MRCIF12_2016</code></td><td>Analytic potential</td><td align="center">1</td></tr>
<tr><td rowspan="1" valign="top"><strong>(H<sub>2</sub>O)<sub>n</sub></strong></td><td><code>WaterCluster_CCpol23_2014</code></td><td>Many-body rigid-water cluster interaction potential</td><td align="center">1</td></tr>
<tr><td rowspan="2" valign="top"><strong>YRH</strong></td><td><code>YRH_LEPS_ModelSurface</code></td><td>LEPS reactive potential</td><td align="center">2</td></tr>
<tr><td><code>YRH_LEPS_ModelSurface_DPEM</code></td><td>LEPS reactive diabatic representation</td><td align="center">2</td></tr>
</tbody>
</table>

<!-- END GENERATED PES CATALOG -->
