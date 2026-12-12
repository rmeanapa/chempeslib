# PES import record

This living note records the contract, implementation status, independent
evidence, and validation criteria for surfaces imported after the initial
ChemPESLib modernization.

## Contract

Imported surfaces use the public ChemPESLib angstrom/eV boundary, own their
published fit parameters, and reuse the core for kinds, constants, unit
conversions, geometry operations, status reporting, and shared numerical
algorithms. Released parameter files are converted into immutable Fortran
modules; installed evaluators perform no runtime file I/O. Fitting programs,
precompiled objects, and unrelated utilities distributed with a surface are
not part of its runtime kernel.

Every import must have a reference calculation from the released evaluator,
nine catalog regression geometries, strict compilation, an isolated Python
extension check, and a standalone-export check.

## Reactive singlet and triplet LiH₂⁺ surfaces

Hernández, Sanz, Enríquez, González and Paniagua published six global adiabatic fits for the H + LiH⁺ and H⁺ + LiH reaction system. Each fit has its own two-body curves and exchange-symmetric three-body expansion. The library keeps the separated-atom energy zero of each listing. For example, the first singlet A′ dissociates to Li⁺ + H + H, while the second singlet A′ uses Li + H + H⁺. Comparing absolute energies across states requires aligning their reference limits. These six fits are distinct from the two Martinazzo et al. 2003 surfaces. [Paper](https://doi.org/10.1039/D3CP02959J) · [Original Fortran, supplementary information pp. 21–54](https://www.rsc.org/suppdata/d3/cp/d3cp02959j/d3cp02959j1.pdf) · [Archived supplement](https://web.archive.org/web/20240415103507id_/https://www.rsc.org/suppdata/d3/cp/d3cp02959j/d3cp02959j1.pdf)

| Electronic state | ChemPESLib identifier | Max absolute energy error (eV) | Max Cartesian gradient error (eV/Å) |
| --- | --- | ---: | ---: |
| 1 ¹A′ | `LiH2p_1_1Ap_2023` | 2.7e-15 | 1.8e-14 |
| 2 ¹A′ | `LiH2p_2_1Ap_2023` | 1.7e-11 | 9.4e-12 |
| 1 ¹A″ | `LiH2p_1_1App_2023` | 1.1e-13 | 5.1e-13 |
| 1 ³A′ | `LiH2p_1_3Ap_2023` | 1.4e-12 | 1.2e-11 |
| 2 ³A′ | `LiH2p_2_3Ap_2023` | 3.9e-13 | 6.2e-13 |
| 1 ³A″ | `LiH2p_1_3App_2023` | 6.9e-12 | 6.2e-11 |

The table rounds the largest differences upward across both the native Fortran and reordered Python interfaces on macOS ARM64 with GNU Fortran 16. Each comparison uses 19 geometries, including the nine catalog geometries, the reported T-shaped and collinear stationary geometries in Tables S2–S5, a bent complex, separated diatomic channels and separated atoms. Each listing supplies one energy and three analytic radial derivatives. The independent reference driver passes distances in bohr in the order Li–H₁, Li–H₂, H₁–H₂, then projects the derivatives onto all nine Cartesian components in eV/Å. The public native atom order is H,H,Li. The Python test supplies Li first and exchanges the hydrogens.

The test compiles each published listing separately. The printed derivative routines access index −1 when a radial power is zero. For bounds-checked replay the driver extends the three power arrays by one zero sentinel. This gave identical energies and derivatives to the unmodified listings at all 114 model–geometry combinations with GNU Fortran at `-O0`. Production computes the derivative of a constant power directly. The regression allows 2e-10 eV and 3e-10 eV/Å for roundoff in the fitted polynomial sums and also checks all nine analytic components by finite differences at a bent geometry.

Prepare the immutable coefficients from the authenticated supplement, build the models, and run the comparisons from the repository root. The final command optionally replays the independent reference using a Python environment with NumPy and `pypdf` with layout extraction support.

```sh
python scripts/prepare_reactive_pes.py --download --download-directory build/author-sources
python scripts/build_pes.py --system LiH2p
python -m unittest tests.test_lih2p_hernandez -v
python tests/verify_lih2p_hernandez.py build/author-sources/lih2p-hernandez.pdf
```

## Arsine umbrella inversion

Three neutral singlet AsH₃ models connect the two equivalent pyramids through the planar inversion barrier. Coles, Yurchenko, Kovacich, Hobby and Tennyson released a separate coefficient table for each model and one Fortran energy function, `potential` in `pes_ash3.f90`. CYT18 refines the VQZ-PP-F12 surface against spectroscopic observations. AVQZ-DK uses a separate relativistic electronic structure calculation. The VQZ-PP-F12 grid spans As–H distances of 1.10–3.74 Å, H–As–H angles of 37–130° and energies up to 27,000 cm⁻¹. The AVQZ-DK grid spans 1.3–1.8 Å, 65–130° and energies below 15,000 cm⁻¹. [Paper](https://doi.org/10.1039/C8CP07110A) · [Archived publisher supplement](https://web.archive.org/web/20220420051417id_/https://www.rsc.org/suppdata/c8/cp/c8cp07110a/c8cp07110a1.zip)

| Model | Published fitted energies checked | Max. difference from printed energy (cm⁻¹) | Max. energy difference from double-precision Fortran (eV) | Max. Cartesian gradient component difference (eV/Å) |
| --- | ---: | ---: | ---: | ---: |
| `AsH3_CYT18_2019` | 39,873 | 0.01478 | 7.11 × 10⁻¹⁵ | 2.26 × 10⁻⁹ |
| `AsH3_AVQZ_DK_2019` | 16,396 | 0.01266 | 3.78 × 10⁻¹⁵ | 2.16 × 10⁻⁹ |
| `AsH3_VQZ_PP_F12_2019` | 39,873 | 0.01312 | 3.56 × 10⁻¹⁵ | 2.17 × 10⁻⁹ |

The native interface takes As,H,H,H Cartesian coordinates in Å and preserves the original fitted energy origin. The checksum-pinned build embeds all 184 parameters for each model. The source returns energies in cm⁻¹. ChemPESLib returns eV and supplies an optional numerical gradient in eV/Å. The compiled library and standalone exports evaluate the fits offline.

The last two columns compare 16 geometries per model, covering nine catalog geometries, the two pyramids, the published planar geometry, displacements to either side of the plane, and asymmetric stretches and bends. The independent driver compiles the original function verbatim using GNU Fortran at `-O0`. Five-point differences at 0.0002 Å supply all 576 reference derivatives. The library uses centered differences at 0.00001 Å. The tests check native Fortran and the labeled Python interface with shuffled atoms.

The original function uses an unsuffixed π literal and implicitly single-precision fifth-order terms. The double-precision comparison uses `-fdefault-real-8 -fdefault-double-8` to match the library’s working precision. The replay also runs the unmodified function at GNU Fortran’s default precision. Across all probes the two reference builds differ by up to 1.08 × 10⁻⁶ eV and 1.55 × 10⁻⁶ eV/Å. A separate test reconstructs Cartesian geometries for every row of the published outputs and compares the compiled extension against the printed fitted energy, given to two decimal places in cm⁻¹.

For CYT18, the paper’s code applies the coefficient labeled `f1a0` to the eighth power of the umbrella coordinate. At the published planar distance of 1.4688 Å it gives 14,494.67 cm⁻¹ above the reference pyramid, consistent with the paper’s rounded 14,495 cm⁻¹. The later ExoMol input routes that coefficient through a linear stretch in TROVE, giving 14,497.76 cm⁻¹ at the same geometry. The catalog entry follows the publisher’s Fortran and counts CYT18 once. [Paper, Table 3](https://doi.org/10.1039/C8CP07110A) · [ExoMol model](https://www.exomol.com/models/AsH3/75As-1H3/CYT18/)

To replay the original Fortran and check all 96,142 published grid energies, run these commands from the repository root. If the fit modules are already prepared, place the archived supplement in the indicated cache as `arsine-supplement.zip`.

```bash
python scripts/prepare_reactive_pes.py --download --download-directory build/author-sources
python scripts/build_pes.py --system AsH3 --jobs 3
python tests/verify_arsine_inversions.py build/author-sources --published-grids
python -m unittest -v tests.test_exomol_inversions
```

## Ammonia and phosphine umbrella inversion

These three ground-state fits connect the two equivalent pyramidal configurations of intact NH₃ or PH₃ through the planar geometry. The native order is N,H,H,H or P,H,H,H. Cartesian input is in Å, energy in eV and the optional numerical gradient in eV/Å. Each surface preserves the energy origin of its release. In particular, CoYuTe's additive correction gives a nonzero energy at the structural parameters in the input deck.

| Model | Public model and fit | Geometries | Max. energy difference (eV) | Max. gradient component difference (eV/Å) |
| --- | --- | ---: | ---: | ---: |
| `NH3_BYTe_2011` | 109-coefficient MORBID expansion. [Model](https://www.exomol.com/models/NH3/14N-1H3/BYTe/) · [Fit paper](https://doi.org/10.1016/j.jms.2011.04.005) | 15 | 1.00 × 10⁻¹⁵ | 6.73 × 10⁻⁹ |
| `NH3_CoYuTe_2019` | 304-coefficient expansion plus a separately weighted correction in raw N–H distances. [Model](https://www.exomol.com/models/NH3/14N-1H3/CoYuTe/) · [Fit paper](https://doi.org/10.1016/j.jqsrt.2018.07.022) | 15 | 1.45 × 10⁻¹⁵ | 8.65 × 10⁻⁹ |
| `PH3_SAlTY_2015` | Refined 109-coefficient phosphine expansion. [Model](https://www.exomol.com/models/PH3/31P-1H3/SAlTY/) · [Fit paper](https://doi.org/10.1093/mnras/stu2246) | 16 | 6.00 × 10⁻¹⁵ | 1.25 × 10⁻⁸ |

Each comparison covers the nine catalog geometries, both pyramids, the planar configuration, displacements on each side of the plane, and asymmetric stretches and bends. For PH₃ an additional test fixes all three P–H distances at 1.3611 Å in the plane. The computed barrier relative to the reference pyramid is 11,129.96 cm⁻¹, consistent with the authors’ rounded 11,130.0 cm⁻¹. The authors describe this barrier as an extrapolation of the spectroscopic fit. [Tunnelling study](https://doi.org/10.1063/1.4962259)

The independent driver builds the original TROVE function bodies with GNU Fortran 16.2 at `-O0` and reads the active input fields from the releases. BYTe and SAlTY use `MLpoten_xy3_morbid_10`. CoYuTe uses `MLpoten_xy3_morbid_Roman_10`, including its second polynomial in untransformed distances and the negative umbrella sine. The original routines return energies in cm⁻¹. All 552 Cartesian gradient components were independently calculated with five-point differences of original energies at a step of 0.0002 Å. The library uses its shared two-point rule at 0.00001 Å. The table gives upper bounds rounded up across native calls and shuffled-atom Python calls on macOS ARM64. Tests allow 10⁻¹¹ eV and 3 × 10⁻⁸ eV/Å for roundoff and finite-difference truncation. [Original BYTe and SAlTY Fortran](https://github.com/Trovemaster/TROVE/blob/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_xy3.f90) · [Original CoYuTe Fortran](https://github.com/Trovemaster/TROVE/blob/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_NH3_Roman.f90)

Run the following from the repository root. The preparation step downloads the pinned inputs for missing fit modules. The optional replay takes a directory containing `byte-release.inp`, `coyute.inp`, `salty.inp`, `pot_xy3.f90` and `roman.f90` with the hashes in the verifier. These are the filenames used in the download cache.

```bash
python scripts/prepare_reactive_pes.py --download --download-directory build/author-sources
python scripts/build_pes.py --surface NH3_BYTe_2011
python scripts/build_pes.py --surface NH3_CoYuTe_2019
python scripts/build_pes.py --surface PH3_SAlTY_2015
python -m unittest -v tests.test_exomol_inversions
python tests/verify_xy3_inversions.py build/author-sources
```

The CoYuTe-15 line list reuses the CoYuTe potential with different isotope masses, so its electronic potential is already covered. [CoYuTe-15 publication](https://doi.org/10.1093/mnras/stae1849)

## Peroxide torsional isomerization and hydronium umbrella inversion

Both models are gas-phase, ground-state spectroscopic fits to intact molecules. APTY describes interconversion of the two gauche H₂O₂ conformers through either planar barrier. Its refined coefficients distinguish it from the catalog’s 1998 Koput surface. The eXeL hydronium model connects the two equivalent pyramidal H₃O⁺ configurations through planar H₃O⁺. [APTY paper](https://doi.org/10.1093/mnras/stw1295) · [eXeL paper](https://doi.org/10.1093/mnras/staa2034)

| Model | Native Cartesian order | Fit and energy convention | Independent geometries |
| --- | --- | --- | ---: |
| `H2O2_APTY_2016` | H,O,O,H, with each terminal H bonded to its adjacent O | 162 symmetrized stretch/bend and torsion terms. Preserves the original energy origin and TROVE’s internal scale of 219474.63067 cm⁻¹ per polynomial unit. | 18 |
| `H3Op_eXeL_2020` | O,H,H,H | 307 model entries specify the equilibrium geometry, Morse range, and symmetry-adapted polynomial. Preserves the published equilibrium energy origin. | 16 |

The build reads the active `POTEN` blocks of the ExoMol model downloads and checks their SHA-256 hashes. The potential blocks in the APTY step 1 and step 3 files agree. For eXeL the active potential uses the first value after each fitting flag in the list. The compiled evaluators accept Å and return eV, with all parameters embedded. Both original Fortran evaluators return energies in cm⁻¹. ChemPESLib adds a numerical Cartesian gradient in eV/Å using its shared centered-difference routine. [APTY model](https://www.exomol.com/models/H2O2/1H2-16O2/APTY/) · [eXeL model](https://www.exomol.com/models/H3O_p/1H3-16O_p/eXeL/)

The reference driver compiles the original TROVE function bodies with GNU Fortran at `-O0`, uses binary64 arithmetic, and reads the parameters directly from the author files. The peroxide tests include both minima, cis and trans planar geometries, intermediate torsions, and an asymmetric distortion. Hydronium tests include both pyramids, the planar midpoint, displacements on either side, and unequal O–H lengths and angles. Nine geometries per model are included in the catalog regression. Each Cartesian derivative was checked against a five-point stencil of original energies (0.0002 Å step), independently of the library’s two-point calculation (0.00001 Å step). These are fixed-geometry comparisons. [Original peroxide routine](https://github.com/Trovemaster/TROVE/blob/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_abcd.f90) · [Original hydronium routine](https://github.com/Trovemaster/TROVE/blob/d7ad47c5cbbc6409372e52e88bf18391aaec1f8b/pot_xy3.f90)

Across the native and shuffled-atom Python comparisons on macOS ARM64, maximum absolute energy differences were 4.45 × 10⁻¹⁶ eV for APTY and 1.20 × 10⁻¹⁵ eV for eXeL. Maximum component differences were 6.06 × 10⁻⁹ and 7.09 × 10⁻⁹ eV/Å, respectively. The tests allow 10⁻¹¹ eV and 3 × 10⁻⁸ eV/Å to accommodate roundoff and finite-difference truncation.

```bash
python scripts/prepare_reactive_pes.py --download
python scripts/build_pes.py --system H2O2 --surface H2O2_APTY_2016
python scripts/build_pes.py --system H3Op --surface H3Op_eXeL_2020
python -m unittest -v tests.test_exomol_inversions
```

To replay the original Fortran, put the linked APTY step 1 and eXeL model files in a directory as `apty.inp` and `exel.inp`, alongside the pinned `pot_abcd.f90` and `pot_xy3.f90`. Run `python tests/verify_exomol_inversions.py DIRECTORY`. The script verifies all four input hashes.


## Ethanol and N-methylacetamide torsional isomerization

| Model | Gas-phase domain | DFT + correction basis sizes | Native atom order |
| --- | --- | ---: | --- |
| `C2H6O_Ethanol_DeltaPIP_2022` | Ethanol trans and gauche conformers | 14,752 + 208 | Methylene C, methyl C, O, two methylene H, three methyl H, hydroxyl H |
| `C3H7NO_NMA_DeltaPIP_2021` | Cis and trans N-methylacetamide | 8,040 + 569 | Three N-methyl H, N-methyl C, N, amide H, O, carbonyl C, acetyl methyl C, three acetyl methyl H |

Both ground-state singlet models combine a B3LYP PIP with the authors’ CCSD(T) correction. The existing `C3H7NO_PIP` represents the earlier DFT fit. The existing `C2H6O_VBMM` describes O + ethane abstraction. For these two new models, the labeled Python interface identifies the bonded groups from distances in the intact molecule. Native Fortran callers supply the site order above. [Ethanol paper](https://doi.org/10.1021/acs.jctc.2c00760) · [N-methylacetamide paper](https://doi.org/10.1063/5.0038301)

The build prepares the fitted bases and coefficients locally from the pinned author archive. Both terms use exp(−r/2) for distances in bohr. The port preserves the sign of the released correction and the energy offsets of +154.842488763961 and +248.170442116938 hartree, respectively. These offsets place the trans reference at zero. The evaluator returns eV and analytic Cartesian gradients in eV/Å. [Original Fortran, coefficients and example geometries](https://github.com/szquchen/pippes/tree/faddf3a8648282ff8266a4c12c980a5d06b68060)

For each model the fixture contains nine catalog geometries starting at the authors’ optimized trans configuration, the second optimized conformer, and six rigid torsion probes from −120° to 180°. The second catalog endpoint rotates the hydroxyl H or the amide N-side group by 35°. The original `calc_ef` routines take bohr and return hartree and **forces**. The reference driver reverses the force sign before unit conversion. Across the native Fortran and Python comparisons, including reordered atoms, the observed differences were below 4.4 × 10⁻¹¹ eV and 4.0 × 10⁻¹² eV/Å for ethanol, and below 2.3 × 10⁻¹¹ eV and 1.4 × 10⁻¹² eV/Å for N-methylacetamide. The tests allow 2 × 10⁻¹⁰ eV and 5 × 10⁻¹¹ eV/Å for compiler and summation-order differences. The two checks cover 32 energies and 1,008 gradient components.

From the repository root, run the regression and optionally replay the two unchanged Fortran evaluators with GNU Fortran:

```bash
python scripts/prepare_reactive_pes.py --download --download-directory build/author-sources
python scripts/build_pes.py --system C2H6O --surface C2H6O_Ethanol_DeltaPIP_2022
python scripts/build_pes.py --system C3H7NO --surface C3H7NO_NMA_DeltaPIP_2021
python -m unittest -v tests.test_delta_pip_isomers
# Supply the pinned archive directly if the fit modules were already prepared.
python tests/verify_delta_pip_isomers.py build/author-sources/pippes.tar.gz
```

## Proton transfer and dissociation of the Zundel ion on PES110K

`H5O2p_PES110K` is Kotaru and co-workers’ seventh-degree, 8,717-coefficient fit to electronic energies up to 110,046 cm⁻¹ above the minimum. It describes the seven-atom H₅O₂⁺ system, including shared-proton motion and separation into H₃O⁺ and H₂O. PES60K uses a separate basis and a lower fitting ceiling. PES110K accepts O,O,H,H,H,H,H coordinates in Å and preserves the original absolute electronic energy zero. It returns energies in eV and analytic Cartesian gradients in eV/Å. The corresponding model, coefficients and packaged reference outputs are attributed in the adjacent license record. [Paper](https://doi.org/10.1021/acs.jpca.5c07198) · [Original Fortran, parameters and example outputs](https://github.com/jmbowma/QM-22/blob/d05fa944864334fcc305b23e70bac7d6cbb55875/H5O2%2B/PES110K.zip)

The independent fixture comes from the authors’ Intel-compiled Fortran `f` and `g` in the pinned archive. A Linux driver passes positions in bohr and collects energies in hartree and gradients in hartree/bohr. All 18 distinct geometries are checked, including the nine catalog geometries, four stationary structures, a proton displaced toward either oxygen, and H₃O⁺ + H₂O with O–O distances of 3.5, 5 and 8 Å. The first catalog geometry also reproduces the rounded energy and gradient in the authors’ `geom.out`.

The native Linux builds at `-O0` and `-O2` agreed with the independent reference to within 1.03 × 10⁻⁷ eV for energies and 9.46 × 10⁻⁸ eV/Å for gradient components. The labeled-atom macOS ARM64 comparison, including permutations of the H and O sites, stayed within 1.03 × 10⁻⁷ eV and 1.63 × 10⁻⁷ eV/Å. The permanent test uses absolute tolerances of 2 × 10⁻⁷ in the respective units for the large polynomial contraction. The original-versus-ported comparison covers all 378 gradient components.

```bash
python scripts/build_pes.py --system H5O2p --surface H5O2p_PES110K
python -m unittest -v tests.test_zundel_pes110k
# Replay the independently distributed Fortran objects on Linux x86-64 with Intel Fortran.
python tests/verify_zundel_pes110k.py /path/to/PES110K.zip --compiler ifx --release-objects
```

Omitting `--release-objects` compiles the full original Fortran source. The distributed example uses 0.5291772083 Å/bohr for its printed diagnostic. The replay and regression use the ChemPESLib boundary values, 0.529177210544 Å/bohr and 27.211386245981 eV/hartree.

Two separate exchange surfaces remain candidates. Both papers describe Fortran supplements. The journal downloads available during this audit did not yield the source archives, so neither model has an independently verified import. [C + Si₂ → SiC + Si](https://doi.org/10.1093/mnras/stad1109) · [P + H₂ → PH + H](https://doi.org/10.1039/D2CP02690B)

## Bromochloromethane photodissociation

The Valero–Truhlar Hamiltonian describes competing C–Br and C–Cl cleavage in CH₂BrCl on 24 spin-coupled electronic states. The fitted coefficients are embedded in one system module. Two entries expose the same fit in adiabatic and diabatic representations. The native atom order is Br, C, Cl, H, H. The labeled Python interface accepts any atom order. The evaluators retain the energy zero of the released fit. [Original paper](https://doi.org/10.1063/1.4747704) · [ANT 2023 revision B Fortran release](https://doi.org/10.5281/zenodo.10011563)

| Entry | Outputs compared against original Fortran | Maximum absolute difference across tested macOS ARM64 and Linux x86-64 builds |
|---|---|---|
| `CH2BrCl_VT_2012` | All 24 adiabatic energies, their Cartesian gradients, and all 276 independent nonadiabatic coupling vectors | 9.1 × 10⁻¹³ eV, 2.5 × 10⁻⁹ eV/Å, and 2.1 × 10⁻⁹ Å⁻¹, respectively |
| `CH2BrCl_VT_2012_DPEM` | All 300 independent elements of the real symmetric diabatic matrix and their Cartesian gradients | 9.2 × 10⁻¹³ eV and 2.5 × 10⁻⁹ eV/Å, respectively |

Both entries use the release’s centered 0.001 Å displacement for energy derivatives. Signed nonadiabatic couplings use the phase convention that the largest-magnitude component of each eigenvector is positive. At an unresolved degeneracy an individual coupling vector is undefined. Request energies, or use the diabatic matrix and its derivatives there.

The fixture stores 149,184 original Fortran values at 16 geometries, including the nine catalog geometries, compressed bonds, the switching regions and both dissociation channels. The replay script checks the release source’s SHA-256 digest, compiles its original `POT` routine serially with GNU Fortran and LAPACK, and converts its outputs back to the fitted eV and Å units. Run these commands from the repository root:

```bash
python scripts/build_pes.py --system CH2BrCl --jobs 2
python -m unittest -v tests.test_ch2brcl_vt
python tests/verify_ch2brcl_vt.py /path/to/ANT2023_versionB/pot/BrCH2Cl-openmp.for
```

Two other reactive fits remain candidates. The public materials located for the two coupled ¹A″ states of neutral H₂S and the two-state H + O₂ ⇌ OH + O fit did not provide a complete original Fortran evaluator with its fitted parameters for independent verification. [H₂S photodissociation](https://doi.org/10.1039/D3CP03026A) · [H + O₂ exchange](https://doi.org/10.1021/acs.jctc.3c00291)

## ANT dissociation surfaces for HN₂ and HBr

Both modules use immutable parameter tables derived from the authors’ [ANT 2023 revision B Fortran release](https://doi.org/10.5281/zenodo.10011563). The comparison compiles the original fixed-form source separately with GNU Fortran at `-O0 -std=legacy -ffixed-line-length-72`. The 72-column setting preserves the sequence fields in the original HN₂ spline routines. Source checksums are recorded in the replay script.

| Model | Reaction and reference | Original outputs compared | Largest absolute energy / gradient difference |
|---|---|---|---|
| `HN2_KSW_1991` | HN₂ → H + N₂ in H,N,N order, with the ANT BS2 correction to the [Koizumi–Schatz–Walch fit](https://doi.org/10.1063/1.460768) | 18 energies and 162 Cartesian derivatives | 1.45 × 10⁻¹⁵ eV / 3.70 × 10⁻¹² eV/Å |
| `HBr_VTJ_2008` | HBr photodissociation in H,Br order, on the 12 [Valero–Truhlar–Jasper adiabatic states](https://doi.org/10.1021/jp800738b) | 192 energies and 1,152 analytic Cartesian derivatives at 16 geometries | 3.73 × 10⁻¹⁰ eV / 8.53 × 10⁻¹⁰ eV/Å |

HN₂ uses the release’s 40 × 10 distance–angle spline for the three Morse parameters, its short- and long-range continuations, and its H + equilibrium N₂ energy reference. The distributed evaluator subtracts the BS2 exponential correction. The NH + N channel is outside its scope. The test covers both N ends, linear and perpendicular arrangements, the spline boundaries, and separated H + N₂. The Cartesian derivative uses the release’s centered 0.001-bohr displacement. The independent driver calls the original `POT` in bohr and hartree.

HBr retains the eight distinct radial fits, their degeneracies and state order, and the release’s adiabatic ground-state minimum energy zero. The adapter accepts the paper’s 0.85–9 Å electronic-structure grid interval. The comparison includes both limits, the well, the switching region, and rotated bonds. It invokes the original `POT` and reverses its legacy unit conversions to recover the fitted eV and Å units. Near 9 Å large short-range terms cancel in the switching expression. The optimized native comparison at this endpoint uses absolute tolerances of 10⁻⁹ eV and 3 × 10⁻⁹ eV/Å. The tests preserve separate checks for every state and every gradient component.

The exported Fortran was also compared directly with both original evaluators on Linux x86-64 (GNU Fortran 8.5). Across the same geometries, the largest energy and gradient differences were 1.45 × 10⁻¹⁵ eV and 3.09 × 10⁻¹² eV/Å for HN₂, and 3.56 × 10⁻¹⁵ eV and 8.53 × 10⁻¹⁴ eV/Å for HBr. The table above reports the larger differences observed across the tested builds.

Only adiabatic energies and gradients are registered for HBr. The release explicitly flags its diabatic implementation as unverified. Its derivative-coupling assignments also leave the reverse of the (7,12) element zero when the forward element is nonzero. The ANT HOCO candidate remains pending because the archive includes `hoco.f` but omits its `traj.inc` include and interpolation inputs such as `IN_CNT`, `IN_ZMA` and `POT`.

The ANT release also contains three H–X–X models (`HX2ad.f`, `HX2exb.f`, and `HX2OH.f`) designed to test nonadiabatic dynamics algorithms. Their X sites are placeholders. ChemPESLib excludes these benchmark models from the PES catalog.

Run the permanent comparison, or replay both original evaluators from the unpacked author release:

```bash
python -m unittest -v tests.test_ant_dissociation
python tests/verify_ant_dissociation.py /path/to/ANT2023_versionB/pot
```

To reproduce the bundled spline and fit tables, run `python scripts/import_ant_dissociation.py /path/to/ANT2023_versionB/pot` with GNU Fortran available. Installed evaluators and standalone exports need no ANT installation or external parameter files.

## HCN isomerization and Li + HF exchange

| Model | Domain and energy reference | Original comparison | Max absolute ΔE (eV) | Max absolute Δgradient (eV/Å) |
|---|---|---|---:|---:|
| `CNH_Makhnev_2018` | Global ground-state HCN ⇌ HNC fit for ¹H¹²C¹⁴N, in C,N,H order. Preserves the released energy shift and short-range walls. | 17 energies and 153 Cartesian components from five-point differences of original energies | 3.00 × 10⁻¹¹ | 2.79 × 10⁻⁶ |
| `LiFH_AP_IITK` | Li + HF ⇌ LiF + H, in Li,F,H order. The zero is set by the released HF equilibrium energy. | 17 wrapper energies and 153 Cartesian components from the original analytic radial derivatives | 6.22 × 10⁻¹⁴ | 3.56 × 10⁻¹⁵ |

The HCN evaluator uses the 277-parameter global MRCI+P-r table, the isotopic diagonal Born–Oppenheimer correction and the MVD1 scalar-relativistic correction enabled in the release. The deposition also contains a CBS table fitted to the low-energy HCN well. Its published domain ends before isomerization. The global fit is distinct from the 2001 VQZANO+ surface already in the catalog. [Paper](https://doi.org/10.1021/acs.jpca.7b10483) · [Original Fortran and parameters](https://doi.org/10.1021/acs.jpca.7b10483.s004)

The LiFH evaluator combines three diatomic curves with a seventh-degree, 98-term three-body expansion. The source wrapper accepts Li–F, Li–H and F–H distances in bohr. Its internal derivative routines return partials for Li–F, F–H and Li–H, which the comparison driver transforms independently to Cartesian coordinates. The source identifies this fit as `LiHF_AP`; the catalog preserves that identifier without assigning an AP generation. In the separate `LiHF_BO.f` candidate, the original initialization assigns `a3=a2e` with `a2e` undefined. The resulting HF repulsion exponent depends on that initialization. A GNU Fortran run with signaling NaNs and invalid-operation trapping stopped in setup. That fit remains deferred pending an authoritative parameter or corrected source. [IIT Kanpur Fortran collection](https://home.iitk.ac.in/~nsath/potentials.html)

Each fixture includes all nine catalog geometries and eight additional physical configurations. HCN covers both near-linear wells, bent isomerization geometries and the short-CN wall. LiFH covers separated channels, a bent abstraction geometry, stretched HF, compression and linear exchange. The references were compiled with GNU Fortran 16.2 at `-O0`. HCN uses independent five-point differences at 0.00004 Å against ChemPESLib’s centered 0.00001 Å stencil. Cancellation near the HNC well limits gradient agreement. LiFH compares directly with analytic derivatives. Both replays use 0.529177210544 Å/bohr and 27.211386245981 eV/hartree.

The model-specific license records accompany the evaluators. The normal preparation command authenticates the two releases, then embeds the parameters locally for offline evaluation and standalone export. Run the permanent tests, or replay the original Fortran with downloaded originals:

```bash
python scripts/prepare_reactive_pes.py --download
python -m unittest -v tests.test_cnh_lifh_imports
python tests/verify_cnh_makhnev.py /path/to/jp7b10483_si_004.zip
python tests/verify_lifh_ap.py /path/to/LiHF_AP.f
```

## Dissociative adsorption and ammonia inversion in POLYRATE 17-C

| ChemPESLib model | Coordinates and domain | Largest absolute energy / gradient component difference |
|---|---|---|
| `H2Ni_LD_LEPS_1986` | Two H atoms in the fixed Ni(100) substrate frame. The origin is a Ni site in the top layer, with vacuum along +z. The released 817-site fcc half-sphere is implicit. | 1.47 × 10⁻¹⁰ eV / 1.44 × 10⁻¹⁰ eV/Å |
| `NH3_MBMW_1984` | N, H, H, H. Local vibrational and umbrella-inversion model through the planar structure joining the two equivalent pyramids. | 4.56 × 10⁻¹² eV / 4.83 × 10⁻¹¹ eV/Å |

The nickel surface describes H₂ dissociation into two adsorbed H atoms. It retains the release’s finite cluster, cutoff, and energy shift. Supply absolute Cartesian coordinates for the two hydrogens. Translation relative to the substrate changes the energy. The one-H Ni(111) EAM models already in the catalog describe a different process. The ammonia fit uses the released C₃ᵥ equilibrium energy zero. Its domain is intramolecular inversion near equilibrium. [Lee and DePristo](https://doi.org/10.1063/1.450889) · [Maessen et al.](https://doi.org/10.1515/zna-1984-1017) · [POLYRATE 17-C release](https://comp.chem.umn.edu/polyrate/)

The independent fixture contains 15 geometries per surface, including all nine catalog points. The additional nickel points cover the released molecular, path-start and dissociated geometries, tilted approach, the cutoff shell, and asymmetric adsorption. The ammonia points cover both pyramids, the planar structure, two near-planar displacements and asymmetric stretch/bend motion. The checks compare all six or twelve analytic Cartesian components, exercise permutation of labeled Python inputs and independently difference energies at an asymmetric point. The core supplies π at working precision. The original fits use rounded values of π, which account for differences at the scale reported above.

Run the permanent comparison, then optionally replay the checksum-pinned original Fortran with an unpacked release:

```bash
python -m unittest tests.test_adsorption_inversion_fortran
python tests/verify_polyrate17_adsorption_inversion.py /path/to/polyrate17
```

The reference executables were built with GNU Fortran 16.2.0. The original driver reads bohr and returns hartree and hartree/bohr. The fixture converts to Å, eV, and eV/Å. GNU Fortran's `-fno-automatic` gives the old ammonia routine its expected static local arrays, including its partially assigned quartic-derivative array. The ChemPESLib routine computes all six polynomial derivatives explicitly.

When both H atoms are outside all nickel cutoffs, the released embedding derivative divides by zero. ChemPESLib uses the zero-density limit there. A separate test verifies the shifted gas-phase Morse energy and all six gradient components against the closed form. That point is excluded from the original-Fortran error statistics.

## Reactive surfaces with original Fortran references

The public energy unit is eV and Cartesian gradients are in eV/Å. Each fit has nine catalog geometries and a separate fixture from the original Fortran. The fixtures retain their native energy zeros. Each surface's adjacent `.license` file records the source, modifications and applicable terms.

| Surface | Reaction and native atom order | Derivative reference |
| --- | --- | --- |
| `Li2H_Global_MSA_2019` | Li + LiH ⇌ H + Li₂. H, Li, Li. The global 252-term fit returns absolute electronic energies. | Original Cartesian gradient. [Release](https://doi.org/10.3390/molecules24010026) |
| `H3COp_LFC_2010` | H₃⁺ + CO → H₂ + HCO⁺ or H₂ + HOC⁺. H, H, H, O, C. The 1,242 interpolation centers and their confidence metrics are embedded. | Original Cartesian gradient. [Fortran and example](https://doi.org/10.1021/jp1060182.s001) |
| `CH3Cl2m_Tucker_Truhlar_1990` | Cl⁻ + CH₃Cl identity substitution, surface S. C, Cl, H, H, H, Cl. | Original POLYRATE 17-C body-frame Cartesian gradient. [Paper](https://doi.org/10.1021/ja00165a013) · [POLYRATE](https://comp.chem.umn.edu/polyrate/) |
| `FNH3_FI_NN_2019` | F + NH₃ → HF + NH₂. H, H, H, N, F. | The authors supply energy only. Use the library's finite-difference interface for a gradient. [Paper](https://doi.org/10.1039/C9CP02113B) · [Fortran](https://github.com/apmtcc/AB-CDE/blob/cf80441fe5d67993c1fd824d6f1c800f67bdb4b6/PES/fnh3_finn.f) |
| `HCO_Song_2013` | H + CO ⇌ HCO, H, C, O. The interaction fit covers CO stretches of 1.65–2.85 bohr. The released energy includes the CO diatomic potential. | Centered differences of the original energy. [Fortran and examples](https://doi.org/10.1021/jp402470b.s001) |
| `FH2_SW_1996` | F + H₂ → HF + H. F, H, H. Spin-free Stark–Werner fit. | Centered differences of the original ABC energy. [Paper](https://doi.org/10.1063/1.471372) · [ABC release](https://doi.org/10.17632/r4ccz5y9xs.1) |
| `ClH2_BW4_ABC_2000` | Cl + H₂ → HCl + H. Cl, H, H. The ABC `BW4` fit retains the 50 eV ceiling of `clh2pt`. | Centered differences of the original ABC energy. [Paper](https://doi.org/10.1063/1.480574) · [ABC release](https://doi.org/10.17632/r4ccz5y9xs.1) |

**Chloride exchange uses the POLYRATE body frame.** Use the released orientation with the first chlorine on the positive z side of carbon and the second on the negative z side. Preserve the methyl hydrogen ordering (+x, −y, +y). The Cartesian force field depends on those axes even for a rigidly rotated copy of the same geometry. The `PROD1` and `START` inputs in the fixture show the convention.

The HCO fixture includes all 44 published sample rows. An additional comparison through the Python extension at all 4,401 released geometries differed from the original evaluator by at most 6.35 × 10⁻¹³ hartree.

Run the independent comparisons from the repository root with GNU Fortran and NumPy installed.

```bash
python -m unittest tests.test_li2h_global_msa_import tests.test_lfc_song_imports \
    tests.test_chloride_ammonia_originals tests.test_abc_reactive_import
```

To prepare all three sets of parameters offline, supply the unpacked ABC ADMX v1.0 distribution and the pinned F + NH₃ Fortran file.

```bash
python scripts/prepare_reactive_pes.py --abc-source /path/to/abc --fnh3-source /path/to/PES/fnh3_finn.f
```

Git and the Python source distribution carry the evaluators and importers. The local preparation step embeds the original fitted coefficients in Fortran modules for compilation and standalone export. ABC requires author permission for redistribution of its original or modified program files. The F + NH₃ authors reserve rights in the weights. These terms also apply to downstream exports containing the parameters. The HCO and H₃CO⁺ supplementary deposits specify CC BY-NC 4.0. Each surface's rights record accompanies its source. [ABC license](https://www.elsevier.com/about/policies-and-standards/open-access-licenses/elsevier-user/cpc)

## Oxygen–acetylene, spectroscopy and intermolecular potentials

These seven evaluators take Cartesian coordinates in angstrom, return energy in
eV, and provide numerical Cartesian gradients in eV/angstrom. Each has nine
catalog energies recorded from the original Fortran. The dedicated tests also
exercise geometries chosen for the individual fits.

| Surface | What the original Fortran comparison covers |
| --- | --- |
| `C2H2O_GRB_Singlet_2013` | O + acetylene on the singlet surface. All 40 Cartesian geometries in the authors’ two XYZ files are evaluated at their printed angstrom coordinates. The fit retains the length calibration of the deposited driver and its absolute electronic energy in hartree. [Fortran and test geometries](https://ccl.net/cca/software/SOURCES/FORTRAN90/potential_energy_surface_O_C2H2/index.shtml) |
| `C2H2O_GRB_Triplet_2013` | The independent triplet coefficient set is tested at the same 40 geometries. Both fits also have derivative checks and conserve energy under exchange of identical atoms. Their native Fortran atom order is H,H,C,C,O. [Original study](https://doi.org/10.1016/j.cplett.2013.09.060) |
| `LiOH_Koput_2013` | Koput’s ground-state lithium hydroxide potential from the OYT7 archive. Original energies in cm⁻¹ check linearity, bending and unequal stretches. [ExoMol OYT7](https://exomol.com/db/LiOH/7Li-16O-1H/OYT7/7Li-16O-1H__OYT7__model.zip) |
| `SiH4_OY2T_2017` | Refined ground-state silane potential from the OY2T release. Comparisons use the released evaluator and coefficients in cm⁻¹ and include asymmetric distortions and hydrogen permutations. [ExoMol OY2T](https://exomol.com/models/SiH4/28Si-1H4/OY2T/) |
| `H3p_PPKT_Fit2_2000` | Global H₃⁺ Fit 2 from the ExoMol DVR3D distribution. The comparisons preserve the original hartree energy zero and include equilateral, distorted and dissociating geometries. [DVR3D evaluator](https://github.com/ExoMol/dvr3d/blob/81c6ab0449450c7414f4d2dafce39f638481368d/H3%2BJacobi/source/pot_h3p.f90) |
| `HeH2O_SAPT_2002` | Rigid He–water interaction. The angle-resolved Hibridon `HEH2OSAPT` evaluator supplies reference energies in cm⁻¹ for axial, in-plane and out-of-plane approaches, the minimum and the long-range tail. [Hibridon release](https://github.com/hibridon/hibridon/tree/27b79222d0e09d1ea39de6651d465c932125654b/tests/h2ohe) |
| `WaterCluster_CCpol23_2014` | The revised CCpol23+ evaluator returns the interaction energy of rigid water monomers in hartree. Supply coordinates in consecutive O,H,H groups. Tests cover dimers, trimers and larger clusters, alongside derivatives and a long-range trimer case. The original uncut three-body term has a documented unphysical tail at large separations. [Author release and errata](https://www.physics.udel.edu/~szalewic/ccpol23/) |

The source and license records beside the evaluators identify the reference
versions and their terms. The deposited GRB and CCpol23+ archives contain no
explicit redistribution license.

Run the independent comparisons and the standalone TCP checks from the repository
root in an environment with NumPy and GNU Fortran.

```sh
python -m unittest -v tests.test_c2h2o_grb_import tests.test_koput_oy2t_ppkt_import \
    tests.test_heh2o_sapt_import tests.test_watercluster_ccpol23_import \
    tests.test_new_batch_providers
```

## Seven triatomic fits verified against the original Fortran

The public interfaces use Cartesian coordinates in angstrom and energies or
matrix elements in eV. Each fit includes a source and license record beside
its implementation. The release fixtures under `tests/data` use the original
programs' energy zeros and units. Cartesian gradients are numerical.

| Catalog key | Upstream evaluator and independent checks |
| --- | --- |
| `SiH2p/SiH2p_2state_NN_2024_DPEM` | Li et al. spin-free `ffpes`. Both diagonal energies, the signed coupling, hydrogen exchange and the short-range cap are checked. [Evaluator](https://doi.org/10.60893/figshare.jcp.26264147.v1) · [Weights](https://doi.org/10.60893/figshare.jcp.26264141.v1) |
| `BeH2/BeH2_2state_NN_2025_DPEM` | Zhao et al. `behhpes`. Checks include full matrices, hydrogen exchange and approach to the H–H midpoint. The coupling has no unique limit when Be is exactly at the midpoint. [Evaluator and weights](https://doi.org/10.60893/figshare.jcp.30743939.v1) |
| `CNH/CNH_VQZANOplus_2001` | ExoMol DVR3D `potv`, including its relativistic and adiabatic corrections. Eleven geometries cover linear HCN and HNC, bent configurations and the fitted domain's repulsive walls. A gradient stencil crossing a wall samples a discontinuity. [DVR3D release](https://github.com/ExoMol/dvr3d/tree/81c6ab0449450c7414f4d2dafce39f638481368d/HCN) |
| `H2S/H2S_AYT2_2016` | The standalone ExoMol PES-Y0125 `poten` provides neutral H₂S reference energies in cm⁻¹. Cases include the quadratic continuation above 50,000 cm⁻¹. [AYT2 release](https://exomol.com/models/H2S/1H2-32S/AYT2/) |
| `H2O/H2O_PES15K_2018` | The PES15k `potv` for H₂¹⁶O provides energies in hartree. Its fixture includes unequal stretches and high-energy geometries. [PES15k release](https://doi.org/10.6084/m9.figshare.5759709.v2) |
| `H2O/H2O_HOT_WAT_2020` | The HOT_WAT `potv` for H₂¹⁶O supplies a separate set of reference energies, including the switch to its high-energy fit. The two water fits retain their individual energy zeros. [HOT_WAT supplement](https://doi.org/10.5194/acp-20-10015-2020-supplement) |
| `HeCO/HeCO_SAPT_1997` | Hibridon's `hecopot` returns the He–CO interaction energy for variable CO length. The angle is zero for linear C–O–He. The fixture checks both ends of the CO axis and the skew minimum. [Hibridon release](https://github.com/hibridon/hibridon/blob/27b79222d0e09d1ea39de6651d465c932125654b/tests/heco/pot_heco_sapt.F90) |

Run the original-release comparisons from the repository root with NumPy and
GNU Fortran installed.

```sh
python -m unittest tests.test_xh2_diabatic_import tests.test_cnh_vqzanoplus_import \
    tests.test_water_spectroscopic_import tests.test_heco_h2s_import -v
```

## Current import set

| Surface | Status | Main remaining work |
| --- | --- | --- |
| H3O2m_sGDML_2024 | Implemented and independently compared | None; all 50 released checkpoints, catalog, and standalone gates pass |
| H2O_PJT_1996 | Implemented and independently compared | None; released checkpoint, catalog, and standalone gates pass |
| C4H4N2O2_Uracil_VCM_2015_DPEM | Implemented and independently compared | None; four-state Cartesian vibronic model passes |
| H2_H2O20_SPCE_2005 | Implemented and independently compared | None; fixed-cage Cartesian adapter and standalone gates pass |
| C6H6O_Phenol_Lan_2005 | Implemented and independently compared | None; reduced two-coordinate PES and DPEM adapters pass |
| Ar2_Buckingham_1938 | Implemented and independently compared | None; released energy and radial derivative checkpoints pass |
| H5O2p_PIP_2005 | Implemented and independently compared | None; released energy/gradient, catalog, and standalone gates pass |
| H7p_PIP | Implemented and independently compared | None; catalog and standalone gates pass |
| HNi_EAM5_1995 Ni(111) adapter | Implemented and independently compared | None; canonical fixed-slab catalog and standalone gates pass |
| HNi_EAM6_1996 Ni(111) adapter | Implemented and independently compared | None; canonical fixed-slab catalog and standalone gates pass |
| HNi_EAM7_1998 Ni(111) adapter | Implemented with documented release repair | None; canonical fixed-slab catalog and standalone gates pass |
| CH4Ni_EAM6_J1_1996 Ni(111) adapter | Implemented and independently compared | None; all six released checkpoints, catalog, extension, and standalone gates pass |
| H3m_AS_2004 | Implemented with documented release repairs | None; catalog and standalone gates pass |
| HeH2p_DIM_1976 | Implemented and independently compared | None; catalog and standalone gates pass |
| HeH2p_MTJS_1987 | Implemented and independently compared | None; catalog and standalone gates pass |
| LiH2p_Ground_2003 | Implemented and independently compared | None; catalog and standalone gates pass |
| LiH2p_Excited_2003 | Implemented and independently compared | None; catalog and standalone gates pass |
| CH2OH two/three-state | Implemented and independently compared | None; catalog and standalone gates pass |
| Malonaldehyde MHT 2014 | Implemented and independently compared | None; catalog and standalone gates pass |
| CH2O2 Tew formic acid 2016 | Implemented and independently compared | None; released energy/gradient, catalog, and standalone gates pass |
| HOPO Tew | Implemented and independently compared | None; released energy/gradient, catalog, and standalone gates pass |
| H3FO Tew H2O-HF 2022 | Implemented and independently compared | None; embedded fit, released energy/gradient, catalog, and standalone gates pass |
| Malonaldehyde Bowman/Braams 2008 | Blocked: released archive omits the PES library source | Locate the source behind `libpes.a`; coefficient files alone are insufficient |
| C2H4O4 formic-acid dimer | Implemented and independently compared | None; catalog and standalone gates pass |
| CO2 five-state RKHS | Implemented and independently compared | None; catalog and standalone gates pass |
| O+C2H2 ground-triplet PIP-NN | Existing implementation independently audited | None; released 14-geometry example agrees |
| BrHCl BLM extended LEPS | Implemented and independently compared | None; catalog and standalone gates pass |
| C7H8S Ia, II, S1.8, S2.0, and S2.5 APRP pairs | Implemented and independently compared | None; all ten interfaces pass |
| CH2O2 local PIP-NN | Implemented and independently compared | None; embedded three-network ensemble passes |
| FH2 5SECGM4 | Implemented from the released evaluator | None; catalog and standalone gates pass |
| H3 LSTH | Implemented from the released evaluator | None; embedded spline and catalog gates pass |
| HCl-H2O Bowman-Mancini PIP 2013 | Implemented and independently compared | None; immutable 1,603-term fit passes |
| N4 MEG2 2020 | Implemented and independently compared | None; catalog and standalone gates pass |
| NH3 two-state Surfgen 2012 | Implemented and independently compared | None; adiabatic and diabatic interfaces pass |
| ArN2_Klos_2019 | Implemented and independently compared | None; 63 released checkpoints, catalog, and standalone gates pass |
| HeCH_Klos_2015 | Implemented and independently compared | None; 63 released two-component checkpoints pass |
| HeCrH_Klos_2016_RCCSDT | Implemented and independently compared | None; 63 rebuilt-release checkpoints pass |
| HeCrH_Klos_2016_MRCISDQ | Implemented and independently compared | None; 63 rebuilt-release checkpoints pass |
| N3+ four-surface RKHS family | Implemented and independently compared | None; 36 release checkpoints, catalog, and standalone gates pass |
| N3_4App_RKHS_2024 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| N2O triplet RKHS pair | Implemented and independently compared | None; 18 release checkpoints, catalog, and standalone gates pass |
| NO2 three-surface RKHS family | Implemented and independently compared | None; 27 release checkpoints, catalog, and standalone gates pass |
| CNO three-surface RKHS family | Implemented and independently compared | None; 27 release checkpoints, catalog, and standalone gates pass |
| HeH2p FCI, MRCI+Q+LR, and MP2 RKHS family | Implemented and independently compared | None; 27 release checkpoints, catalog, and standalone gates pass |
| NeH2p CCSD(T) RKHS | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| CH3CN_CC_PIPNN_2025 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| H4O_CC_MRCI_PIPNN_2022 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| H4S2_CC_PIPNN_2024 | Implemented with documented release repair | None; nine corrected release checkpoints, catalog, and standalone gates pass |
| CH5O_CC_PIPNN_2020 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| NH4m_CC_PIPNN_2022 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| CH4_MRCI_PIPNN_2015 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| H4SiCl_CC_PIPNN_2022 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| C3 singlet DMBE-II 2018 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| C3 DMBE/ES/SS beta 10 and beta 50 | Implemented with documented release repair | None; 18 release checkpoints, catalog, and standalone gates pass |
| CO2-CO FI-NN 2025 | Implemented and independently compared | None; nine release checkpoints, catalog, and standalone gates pass |
| OH3-CXZ 2013 | Implemented and independently compared | None; released 160-point reaction path and embedded-network gates pass |
| NaH2p_3D_RKHS_2008 | Implemented and independently compared | None; released well and grid checkpoints, catalog, and standalone gates pass |
| AgAuHm_NN_2024 | Implemented and independently compared | None; rebuilt-release network checkpoints, catalog, and standalone gates pass |
| N2O_Ames1_2023 | Implemented and independently compared | None; rebuilt-release spectroscopic checkpoints, catalog, and standalone gates pass |
| N2O_Ames_B1b_2025 | Implemented and independently compared | None; rebuilt-release spectroscopic checkpoints, catalog, and standalone gates pass |
| N2O_D2n_2026 | Implemented and independently compared | None; rebuilt-release spectroscopic checkpoints, catalog, and standalone gates pass |
| N2O_D2nB_2026 | Implemented and independently compared | None; rebuilt-release spectroscopic checkpoints, catalog, and standalone gates pass |
| O3_1Ap_RKHS | Implemented and independently compared | None; released fast-RKHS checkpoint, catalog, and standalone gates pass |
| CH2O_RKHS | Implemented and independently compared | None; rebuilt-release energy and analytic-gradient checkpoint, catalog, and standalone gates pass |
| CS2_Ames1_2024 | Implemented and independently compared | None; rebuilt-release spectroscopic checkpoints, catalog, and standalone gates pass |
| N2O_1Ap_RKHS_2020 | Implemented and independently compared | None; nine released-evaluator checkpoints, catalog, extension, and standalone gates pass |
| OCS_Ames1_2025 | Implemented and independently compared | None; both published checkpoints, catalog, extension, and standalone gates pass |
| HeCO2_MB_PIP_2026 | Implemented and independently compared | None; nine released test-set checkpoints, catalog, extension, and standalone gates pass |
| CN2 RKHS 2021 | Blocked: authoritative repository omits two of three arrangement fits | Obtain the six missing RKHS data and weight files from the authors |

## NaH2p, AgAuHm, N2O Ames-1, and CS2 Ames-1 batch

`NaH2p_3D_RKHS_2008` was rebuilt from Zenodo record `17459032`. The
released 1,847-point Jacobi grid, RKHS coefficients, and 42-point H2 spline
are immutable Fortran parameters. The evaluator reuses the core Jacobi
adapter, reciprocal-power kernel, associated Legendre polynomials, cubic
spline, finite differences, and CODATA unit conversions. At the published
well geometry the released program returns `-1184.3224411793703` inverse
centimeters. The modern evaluator returns `-1184.3220587398243` inverse
centimeters after replacing the release's rounded bohr and wavenumber
conversions with the canonical library values.

`AgAuHm_NN_2024` was rebuilt from authoritative repository revision
`bc10ef45597146a8b7decf284c333835e9bdb90e`. Its released 3-30-30-1
min--max network is embedded beside the PES and evaluated by the shared neural
network core. Rebuilt-release and modern energies agree within `1.4e-12` eV
at both independently selected triangular geometries.

`N2O_Ames1_2023` and `CS2_Ames1_2024` were rebuilt from Zenodo records
`7888194` and `14957138`. Their coefficients remain PES-owned while the shared
Ames polynomial, damping, and dissociation-continuation algebra lives in the
core. At distorted checkpoints the modern and released energies differ by
less than `2.5e-11` hartree; the difference is the canonical CODATA
inverse-centimeter conversion. Both surfaces provide numerical Cartesian
gradients through the shared finite-difference implementation.

## N2O refined, O3, and CH2O RKHS batch

The three refined N2O surfaces share the Ames spectroscopic functional form
with `N2O_Ames1_2023`, but retain independent released polynomial,
dissociation, and damping parameters. Their immutable generators preserve the
release-file digests, and the public evaluators provide canonical eV energies
and numerical Cartesian gradients. The nine regression geometries include
near-linear and bent structures that distinguish the B1b, D2n, and D2nB fits.

`O3_1Ap_RKHS` embeds the released three-arrangement fast lookup representation
and its asymptotic diatomic curves. Reusing that representation is numerically
important because directly contracting the ill-conditioned released RKHS
coefficients loses several microelectronvolts. The modern equilateral
checkpoint differs from the independently rebuilt release by less than
`4e-11` eV.

`CH2O_RKHS` embeds all 3,200 released training geometries and coefficients,
uses the core reciprocal-power kernel, all-pair distance Jacobian, and gradient
chain rule, and preserves the released C--O--H--H atom order. At the distributed
example geometry, rebuilt-release and modern energies agree within `5e-7` eV
and Cartesian gradients within `2e-7` eV/angstrom. The difference is bounded
floating-point cancellation in the rebuilt least-squares coefficients.

## N2O singlet, OCS, and He--CO2 batch

`N2O_1Ap_RKHS_2020` embeds the released fast RKHS lookup tensor from the
MMunibas N2O release and reuses the generalized core TS2/RP2 fast evaluator.
The public Cartesian adapter preserves the released N--N--O Jacobi convention.
Nine independently evaluated release points agree within `4.3e-6` eV. The
authors' fast contraction combines large cancelling lookup sums; even its
GNU Fortran `-O0` and `-O2` builds differ by about `2e-6` eV, so the focused
test uses a measured `6e-6` eV cross-optimization tolerance.

`OCS_Ames1_2025` was rebuilt from Zenodo record `14957224`. Its immutable
coefficients remain PES-owned, while the generalized Ames core supplies the
half-angle polynomial, asymmetric stretch damping, bend damping, and
dissociation continuation. The modern evaluator reproduces the release
checkpoints `35.34484` and `10638.97459` inverse centimeters.

`HeCO2_MB_PIP_2026` was rebuilt from Zenodo record `22911016`. The released
one-body and two-body PIP coefficients and generated bases are immutable
PES-owned parameters; pair distances and unit conversions use the core.
Direct evaluation of the released C++ expressions at the first nine author
test-set geometries agrees with the modern evaluator within `2e-12` eV.
All three installed evaluators perform no runtime file I/O and provide
numerical Cartesian gradients through the shared finite-difference core.

## CQPES PIP-NN batches

Seven full-dimensional PIP-NN surfaces were rebuilt from CQPES Model-Zoo
revision `40bfcc3c4a72d763dc77f4081e1de60980a44af7`. Their released network
files and generated PIP bases are compiled into immutable, PES-owned Fortran
modules. The installed evaluators perform no setup call or runtime file I/O;
all pair distances, neural-network evaluation, finite differences, kinds,
status handling, and public unit conversions use shared core facilities.

The modern implementations were compared with independently compiled author
evaluators at nine physical geometries per surface. Maximum absolute energy
differences are `2.72e-9` hartree for CH3CN, `5.57e-8` hartree for H4O,
`1.30e-8` hartree for CH5O, and `4.41e-9` hartree for NH4-. H4S2 agrees to
`6.83e-13` hartree after one documented release repair: the author wrapper
assigns its `-797.91758610` hartree energy zero from an unsuffixed default-real
literal, shifting every result by `-1.6439062505924085e-5` hartree before
promotion to binary64. The modern source uses an explicit working-precision
literal and therefore retains the published decimal value. H4S2's neural
network output is in inverse centimeters, unlike the electronvolt outputs of
the other four fits; its wrapper preserves the published fitted conversion
contract explicitly.

The second batch adds the three-network methane MRCI-F12 fit and the reactive
Cl + SiH4 CC fit. Both agree with independently compiled author evaluators at
nine geometries: methane to roundoff and H4SiCl within `3.64e-12` eV. The
H4CClO-CC-2020 and H4CFO-CC-2019 Model-Zoo releases were also evaluated at
nine geometries each. Their bases and network parameters are the models
already exposed as `CH4OCl_PIPNN` and `CH4OF_PIPNN`; the public evaluators
agree within `1.41e-12` and `2.88e-13` eV, respectively. Duplicate callable
aliases and duplicate parameter modules were therefore not added.

## Import boundary notes

### CO2-CO, OH3-CXZ, and CN2 candidate audit

`CO2CO_FINN_2025` was rebuilt from authoritative repository revision
`e6c89403c45f811abb2839df338af841103761d7`. Its two released neural-network
parameter files are generated into immutable PES-owned Fortran parameters,
while pair distances, the neural-network kernel, gradient chain rule, kinds,
status handling, and public unit conversions come from the core. The modern
evaluator was compared with the rebuilt release at nine geometries drawn from
the distributed ab-initio batches. The largest differences are below
`2.6e-6` eV for energy and `3.1e-5` eV/angstrom for gradients; these small
changes are caused by replacing the release's rounded conversion constants
with the library's canonical CODATA values.

`OH3_CXZ_2013` was rebuilt from authoritative repository revision
`b2d27eae98deb051a897de7a1f783f3a965a64eb`. All four segmented-network files
are immutable PES-owned parameters. The structured evaluator replaces the
released permutation `GOTO` flow and uses the shared finite-difference and
unit facilities. Its energy kernel agrees with the rebuilt release at all 160
distributed reaction-path geometries to within `5.2e-14` eV when both are
compared using the release's legacy `27.2116` hartree-to-eV multiplier. The
public evaluator returns the same model through the library's canonical
CODATA conversion.

The requested global CN + N RKHS release was audited at authoritative
repository revision `def652395d6f02c74374d0bf5c76cc5a437c0a00`. The source
unconditionally reads three arrangement fits. Only `data1.txt`, `w_tot1.dat`,
and `w_r1.dat` are published; `data2.txt`, `w_tot2.dat`, `w_r2.dat`,
`data3.txt`, `w_tot3.dat`, and `w_r3.dat` are absent from every published
revision and branch. An arrangement-1-only evaluator is not the published
global PES, so no callable surface or invented coefficients are included.
The regression fixture records this blocked state explicitly.

The fully variable Ni surface/cluster models still require a separate
variable-atom/environment contract and are not disguised as fixed-size
molecular PESs. The first Ni import is therefore an explicit adapter for the
released canonical 698-atom fixed Ni(111) configuration with one active H
coordinate. EAM5, EAM6, and EAM7 now share that explicit adapter contract.
The methane/Ni release uses a different explicit fixed-environment contract:
four active H atoms and one active C atom, in that order, above the released
397-atom Ni(111) secondary zone. Its implementation is tracked separately as
`CH4Ni_EAM6_J1_1996`. Movable-Ni configurations and alternate crystal faces
remain in the variable-environment batch.

POTLIB's `C2O2` archive was also audited. It is the same three-network model
already exposed as `COCO_PIPNN`, so a second callable name and a duplicate
parameter module were deliberately not added.

## David Tew PES collection

All four entries published at `https://davidtew.uk/pes/` are represented. The
malonaldehyde download is the source already modernized as
`malonaldehyde_MHT_2014`; its released-source SHA-256 is
`90aa74312151706bed35b3d1ac15a9f2e6ad63229ae50d97df4c6da0f92b830f`, so no
duplicate alias was added. The other three releases are exposed as
`CH2O2_Tew_2016`, `HOPO_Tew`, and `H3FO_Tew_2022`.

The formic-acid and HOPO DATA statements were converted to immutable fit
parameters while retaining the released binary64 evaluation behavior. At the
published equilibrium geometries, modern and released energies agree within
`8e-12` eV and analytic Cartesian gradients within `7e-8` eV/angstrom. The
H2O-HF release originally read 42,240 Gaussian indices and 42,240 Gaussian
parameters from an external file. They are now an immutable PES-owned module;
the installed evaluator performs no setup call and opens no data file. Its
equilibrium energy agrees with the rebuilt release within `5e-14` eV and its
gradient within `4e-8` eV/angstrom. The focused test also checks every analytic
gradient component against an independent centered finite difference.

## H3O2m sGDML and POTLIB alias audit

The requested POTLIB `N4_1A_MB-PIP-MEG3` and
`N2O2_3A_MB-PIP-MEG2` releases were already present as `N4_1A_ZV` and
`N2O2_3A_ZV`, respectively. Their source metadata, fit coefficients, updated
pair potentials, and distributed two-geometry outputs identify them as those
exact releases, so duplicate callable aliases were not added.

`H3O2m_sGDML_2024` embeds the authors' 3,000-point binary64 model and evaluates
all 12 oxygen/hydrogen permutations through the shared Matérn-5/2 sGDML core.
The 36,000 expanded descriptor records in the released text model are
reconstructed losslessly from the 3,000 base records and the published
permutation map. No model file is opened at runtime and no setup call or saved
mutable state is required.

GNU Fortran on Intel and ARM reduces the 36,000 kernel contributions in a
different order. The largest observed cross-platform energy difference is
`3.862e-9` eV, so the regression checker permits `5e-9` eV for this surface
only; every other PES retains the catalog default of `5e-10` eV.

Independent evidence was obtained by rebuilding commit `6dade4a` of the
authors' H3O2M Fortran evaluator with gfortran and comparing all 50 distributed
geometries in bohr. After applying the canonical CODATA 2022 public boundary,
the largest energy difference is `2.25e-9` hartree and the largest Cartesian
gradient difference is `3.82e-9` hartree/bohr. The nine catalog geometries use
two released configurations plus their controlled interpolations and
distortions. The test-only NPZ archive is retained as generator provenance;
the installed Fortran module contains the immutable parameters directly.

## 2026 POTLIB completion batch

This batch adds 18 callable interfaces and raises the catalog from 384 to 402
surfaces. Every new runtime is self-contained: released text parameters are
kept as provenance fixtures and generated into immutable Fortran modules, but
installed evaluators perform no file I/O and require no setup call.

The released CH2O2 local PIP-NN minimum evaluates to `-1.8556e-4` eV in both
implementations. The HCl-H2O 2013 minimum is
`-536.73159603777935` hartree in the released program and
`-536.7315960376366` hartree after the CODATA 2022 public-coordinate
conversion. The NH3 reference Hamiltonian has diagonal elements
`0.015036404252298` and `0.214925976476203` hartree in the rebuilt Surfgen
2.8.5 evaluator; the modern adiabatic interface returns the corresponding
`0.40916189` and `5.84843376` eV values.

The five added C7H8S parameterizations were rebuilt from their authoritative
POTLIB source at the first catalog geometry. Their released adiabatic energies
in hartree are, respectively: Ia `(5.6575397244, 6.1114383704,
6.2563635693)`, II `(5.6575397215, 6.1114266102, 6.2547584860)`, S1.8
`(5.6575397259, 6.1114391251, 6.2572688934)`, S2.0 `(5.6575397278,
6.1114401262, 6.2584872554)`, and S2.5 `(5.6575397326, 6.1114425576,
6.2615332311)`. The modern interfaces reproduce them after applying the
release's independently rounded coordinate boundary and the canonical CODATA
energy conversion. Each adiabatic/DPEM pair uses the same owned evaluator and
is checked at nine geometries.

The released N4 MEG2 evaluator returns `457.2551111154461` kcal/mol at the
first catalog geometry; the modern result is `457.2551130032926` kcal/mol.
The `1.9e-6` kcal/mol difference follows from the canonical public conversion
rather than a change to the 276 fit coefficients or the pair and D3 terms.
BrHCl BLM, FH2 5SECGM4, and H3 LSTH retain their released functional forms and
coefficient spelling while replacing COMMON/BLOCK-DATA/ENTRY lifecycles with
ordinary module ownership. LSTH's 87-point H2 spline is compiled directly into
the surface. All three pass strict compilation, nine-geometry numerical
regression, and standalone export.

## CH4Ni_EAM6_J1_1996 import contract

The public geometry contains `H,H,H,H,C` in angstrom. The 397 released Ni(111)
coordinates, all fit coefficients, and the density-to-pseudodistance maps are
immutable source parameters. Evaluation performs no setup call or runtime file
I/O. The energy is the sum of four generalized two-state DIM roots, the fixed
slab's density-dependent nickel embedding contribution, and the modified J1
methane bending term. First derivatives are evaluated from the same stateless
energy kernel using the shared centered finite-difference utility until the
released analytic chain rule has been independently reconstructed and audited.

The release has one numerically significant initialization defect. Carbon
declares ten orbital coefficients and its density loop visits all ten, but the
setup loop initializes only `NTS+NTP=4` radial prefactors. The six remaining
COMMON-block values happen to be zero in the distributed executable. The
modern evaluator makes that released behavior deterministic by retaining the
four initialized carbon radial terms explicitly; enabling the other published
coefficients would define a different surface and fails the released energy
checkpoints.

Independent component references were captured from a rebuilt authoritative
evaluator at all six distributed geometries. In hartree, the EAM/DIM and
modified-J1 contributions are respectively: `(-1.7594223550e-5,
1.7646716880e-5)`, `(1.9421758751e-2, 6.5940727505e-3)`,
`(5.1886733836e-2, 6.2008948652e-3)`, `(-1.1013728212e-2,
1.1774060522e-2)`, `(8.6729064300e-3, 1.3627036775e-2)`, and
`(3.2840793670e-3, 6.6481739535e-3)`. With the separated-slab zero aligned to
the release, the modern totals differ by at most `0.0017` kcal/mol over all six
geometries. This envelope comes from using the shared full-precision `PI` and
NIST CODATA 2022 boundary conversions instead of the rounded release constants.
At the asymmetric `geom3` checkpoint, the centered numerical gradient agrees
with 14 of the 15 printed release components within `1.3e-6` hartree/bohr; the
carbon z component differs by `1.3e-5` hartree/bohr from the release's analytic
chain rule. The numerical derivative is retained because it differentiates the
audited energy kernel directly. The six component and total-energy comparisons,
nine catalog geometries, strict compilation, Python extension, and standalone
export are the acceptance gates for the import.

The released Bowman/Braams malonaldehyde archive is different: its two source files are only
a command-line shell around a precompiled `libpes.a`. The module that owns
`pes0_init`, `pes1_init`, and `pes_h4c3o2s_pot` is supplied only as compiler-
specific module and object files. Importing the coefficient files without that
missing functional-form source would not reproduce the published surface, so
this entry remains blocked rather than being reverse engineered from binaries.

## Malonaldehyde MHT 2014 independent evidence

The Mizukami-Habershon-Tew release is a complete source evaluator for the
enol-malonaldehyde chelate and non-chelate regions, fitted to 14,757
fc-CCSD(T)(F12*)/def2-TZVP energies. Its 9 Morse, 80 one-dimensional, 1,728
two-dimensional, and 1,741 three-dimensional Gaussian terms are stored as
immutable parameters. The installed evaluator uses the shared all-pair
distance/Jacobian and internal-to-Cartesian gradient utilities; it performs no
runtime file I/O or initialization.

The authors' source was compiled in binary64-default mode and evaluated at the
published minimum plus seven independent distortions. Modern and released
energies agree exactly at all eight geometries, while the largest difference
among the 216 analytic Cartesian-gradient components is `1.2e-16`
hartree/bohr. A normal legacy build rounds the unsuffixed fit literals through
default real and differs by as much as `1.3e-7` hartree; the working-precision
module deliberately preserves the published decimal coefficients instead.

## HNi_EAM5_1995 independent evidence

POTLIB distributes EAM5 as a variable-atom program plus three environment
files. The fixed-size CHEMPESLIB adapter embeds the released `potfile1`
Ni(111) environment: one active H atom and 698 fixed Ni atoms. The evaluator
reconstructs the electron densities, piecewise nickel and hydrogen embedding
energies, screened pair interaction, and analytic H gradient without COMMON
blocks, mutable initialization, global units, or runtime data files. The
historical fixed Ni-Ni pair energy is intentionally omitted, as in the
released secondary-zone algorithm.

At the two released Ni(111) test geometries, the modern energies differ from
the ordinary legacy build by about `5e-4` kcal/mol after retaining the zero
of separated H plus slab. The remaining change comes from using binary64 fit
coefficients and the shared NIST CODATA 2022 bohr conversion rather than the
release's rounded default-real literals and `0.52917706` factor. All three
analytic H-gradient components retain the released values to the printed
test precision; an independent centered-difference check agrees within
`1.2e-8` eV/angstrom.

## HNi_EAM6_1996 and HNi_EAM7_1998 independent evidence

The POTLIB EAM6 and EAM7 releases use the same canonical 698-atom `potfile1`
Ni(111) environment and nickel fit parameters. Their modern adapters therefore
share one immutable environment module and one stateless EAM runtime while
retaining the version-specific hydrogen embedding and effective-charge
branches. Only the active H coordinate is public; fixed-fixed pair energies
are omitted exactly as in the released secondary-zone algorithm. The shared
runtime contains no setup call, mutable saved state, global unit, or external
file dependency.

At the two released `geom1` and `geom2` checkpoints, modern EAM6 energies
differ from the published test output by at most `1.3e-4` kcal/mol and EAM7 by
at most `1.3e-4` kcal/mol. The small differences follow from binary64 fit
literals, the shared full-precision `PI`, and NIST CODATA 2022 boundary
conversions in place of rounded release constants. All active-H gradient
components agree with the printed legacy values. Independent centered
differences agree with the analytic gradients within `4.9e-8` eV/angstrom.
The separated H-plus-slab limit is retained as exactly zero.

The released EAM7 source initializes its auxiliary embedding values only when
the local density exceeds `0.5`, but later consumes them unconditionally. The
modern branch explicitly assigns zero below that threshold, which is the
continuous inactive-correction value and removes the compiler-dependent
uninitialized result without changing the published checkpoints.

## H3m_AS_2004 independent evidence

The authoritative Panda-Sathyamurthy source computes two isotropic
polarizability branches as `alpha01` and `alpha02` but then selects undefined
variables named `alpha1` and `alpha2`. The latter name is subsequently reused
for the anisotropic polarizability. Consequently, an asymptotic calculation
compiled with signaling-NaN initialization returns NaN. The release also
leaves `etot` undefined when its switching argument is exactly one. The modern
evaluator repairs the branch to select `alpha01` below 4 bohr and `alpha02`
above it—the two expressions meet there—and gives the switch boundary its
continuous limiting value.

The corrected fixed-form source was rebuilt with binary64 default literals and
compared at eight compact, switching-region, and asymptotic geometries. Away
from the exact piecewise boundary, the largest modern/legacy difference is
`2.4e-13` hartree. At a reconstructed nominal 4-bohr distance, the difference
is `9.3e-9` hartree because roundoff places the Cartesian reconstruction on the
other side of the published branch. The modern evaluator also identifies the
shortest H-H distance as the H2 asymptotic fragment; permutations of the three
atoms agree within `1.8e-14` hartree. The release's 10 pair coefficients and 43
three-body terms are immutable module parameters, with no `DATA`, implicit
typing, initialization, external files, or global state.

## C2H4O4 formic-acid dimer independent evidence

The released Qu-Bowman formic-acid dimer package contains 3,764 generated
Fortran source units, a precompiled invariant library, and external PES and
dipole coefficient files. The energy evaluator's transitive closure was first
reduced to 38 modules and then algebraically specialized for its fixed
four-H/four-O/two-C partition and degree-four fit. Unreachable degree-five and
higher generated terms and the independent dipole branch were excluded. The
installed runtime contains a 1,784-term invariant basis and the exact 1,784
released PES coefficients; it has no initialization, runtime file I/O, or
compiler-specific binary library.

The specialized basis was compared term-for-term with the full released
invariant engine at all 13,475 geometries in `pts.dat`. The largest energy
difference was exactly zero in binary64. The public evaluator uses the shared
NIST CODATA 2022 angstrom/bohr and hartree/eV conversions. Strict source and
standalone Fortran 2018 builds pass, and the standalone example reports energy,
finite-difference gradient, and finite-difference Hessian without external
data files.

## CO2 five-state RKHS independent evidence

The released `CO2-PESs` evaluators and RKHS toolkit were rebuilt with GNU
Fortran for the `1A'`, `1A"`, `(2)1A'`, `3A'`, and `3A"` states. At the
release's asymmetric `rOO=2.4`, `rOC=2.3`, and `rCO=4.5` bohr geometry, the
largest difference between the immutable CHEMPESLIB energies and the released
fast-cache evaluator is `2.0e-7` hartree; the largest distance-gradient
difference is `8.2e-7` hartree/bohr. The difference is caused by replacing the
large pre-summed binary cache with a compensated direct contraction of the
same released double-precision RKHS coefficients. This reduces approximately
100 MB of compiler-specific runtime cache files to about 2.2 MB of portable
Fortran parameters and eliminates all runtime file I/O and initialization.

The shared core owns the Taylor-spline and reciprocal-power kernels. A CO2
runtime module owns the Jacobi transformations, channel blending, asymptotic
correction, switching weights, and Cartesian chain rule. Each of the five PES
modules owns only its fitted coefficients, channel offset, and switching
scales. All five pass strict compilation and the nine-geometry catalog gate;
the generated standalone source also compiles under strict Fortran 2018.

## O + C2H2 PIP-NN independent evidence

The existing `C2H2O_PIPNN` implementation was compared with the authoritative
POTLIB `C2H2O.zip` release at all 14 geometries distributed in `test.xyz`.
The largest energy difference is `4.3e-14` eV. The released evaluator reads six
weight and bias files during `pes_init`; the modern evaluator embeds the same
three-network ensemble and requires neither initialization nor a data-path
argument. Its large parameter constructors are split into standard-conforming
compile-time chunks, so the standalone export passes the Fortran continuation
limit without changing the coefficient ordering.

## H5O2p_PIP_2005 independent evidence

The authoritative QM-22 H5O2+ release supplies the 8,001 fitted coefficients,
an expanded PIP evaluator, reverse analytic derivatives, and a reference
geometry. At that geometry the release reports `-153.01000221` hartree; the
modern evaluator gives `-153.01000221171148` hartree with the NIST CODATA 2022
angstrom/bohr conversion. Every one of the 21 analytic gradient components
agrees with the release to its reported eight decimal places, and the modern
gradient also agrees with central finite differences.

The coefficient file is embedded verbatim (SHA-256
`a4941bb7cdeadbea6bde5c385f2a6928c4e339c1ce7fa9b444f1390e752d6ee3`).
The released generated source has SHA-256
`5741e49f6eff7e323a82de9f413d035c7414656d8c46ee3ec88299b10d051236`
and expands forward and reverse differentiation into roughly 221,000
Fortran lines, which made a GNU Fortran debug compile exceed 2.7 GB before
completion. The portable implementation encodes those same ordered expressions
as an immutable binary operation graph and performs reverse accumulation over
that graph. It compiles with strict Fortran 2018, needs no initialization or
external data files, and retains analytic first derivatives.

## H7p_PIP independent evidence

The authoritative POTLIB H7p archive was compiled with GNU Fortran on macOS.
At the released `geom.xyz` geometry, its evaluator produced
`-3.2966299861803634` hartree using the historical
`0.5291772083` angstrom-per-bohr boundary factor. The modern evaluator produced
`-3.2966299853096217` hartree using CHEMPESLIB's NIST CODATA 2022 conversion.
The difference is `8.71e-10` hartree and is entirely consistent with the
boundary conversion update. The modern runtime retains the released 739 PIP
coefficients and degree-seven invariant construction.

## HeH2p_DIM_1976 independent evidence

The released Whitton-Kurtz evaluator from the IIT Kanpur analytic-potential
archive was compiled with GNU Fortran on macOS. Nine geometries were evaluated
with distances supplied in the release's bohr interface and converted back to
the fit's native eV units. The modern evaluator reproduced all nine energies
bit for bit. Its analytic Cartesian gradient additionally agrees with central
finite differences to `3.7e-9` eV/angstrom at an asymmetric geometry.

The release declares its distance argument as `rs(1)` while reading three
elements; GNU Fortran diagnoses those accesses as out of bounds. The modern
interface corrects the extent, removes implicit typing and `DATA`, and applies
the shared Cartesian-distance Jacobian. The embedded numerical coefficients
and native eV/angstrom algebra are unchanged.

## HeH2p_MTJS_1987 independent evidence

The released Joseph-Sathyamurthy evaluator was compiled with GNU Fortran's DEC
compatibility mode and evaluated at nine geometries. Standard legacy mode is
insufficient because the source initializes an implicitly integer array with
character data. It also performs first-call writes of uninitialized title data
to unit 9 and rounds both coordinates and unsuffixed `DATA` constants through
single precision.

The modern evaluator removes the output, initialization flag, dead derivative
branch, implicit typing, and forced single-precision conversions. Its largest
energy change over the nine-point comparison is `9.5e-7` eV. This is the
expected effect of retaining the published decimal coefficients in `wp`; the
functional form and coefficient values are otherwise unchanged.

## LiH2p 2003 independent evidence

The released ground- and first-excited-state evaluators were compiled with GNU
Fortran using binary64 default literals and evaluated at nine independent
triatomic geometries. The modern ground state agrees within `1.8e-14` hartree;
the excited state agrees within `2.2e-11` hartree. The latter envelope reflects
Cartesian reconstruction of the comparison geometries and cancellation among
the high-order fit terms.

The release required separate `GROUND_I` and `EXCITED_I` calls to populate
three COMMON blocks and printed every generated exponent. The modern modules
embed the exact exponent enumerations (140 ground-state terms and 227 excited-
state terms), published coefficients, pair potentials, and switched long-range
models. Initialization calls, COMMON storage, implicit typing, `DATA`, `STOP`,
and writes to global units have all been removed.

## CH2OH Surfgen independent evidence

The released two- and three-state Surfgen programs were rebuilt with GNU
Fortran, their LAPACK dependency, and the required default-eight-byte-integer
mode. At the supplied reference geometry, the released two-state energies are
`-0.006654787305166` and `0.142319682531917` hartree; the released three-state
energies are `-0.006584209731028`, `0.142001316298710`, and
`0.176830389007174` hartree. The immutable evaluators agree to approximately
`1e-14` hartree.

The generic runtime originally generated a 16,026-function symmetry basis and
read `coord.in`, `irrep.in`, `surfgen.in`, and `hd.data` during initialization.
The import contracts that result into one shared 49-coordinate definition,
normalized monomial recurrence arrays, and separate surface-owned coefficient
modules containing 30,180 and 60,360 nonzero contractions. Runtime file I/O,
mutable initialization, diagnostic output, and OpenMP global-state changes are
absent. At the reference geometry, centered Cartesian derivatives reproduce
the released analytic adiabatic and diabatic derivatives within
`1.4e-9` atomic units.

## Klos rigid-diatom completion batch

The Ar--N2, He--CH, and two He--CrH releases are now self-contained modern
Fortran modules. Their published radial grids and RKHS coefficients are
immutable surface-owned parameters; the reciprocal-power kernel, associated
Legendre polynomials, atomic masses, Jacobi transformation, and unit
conversion come from the shared core. No released executable, data file,
initialization call, or mutable saved state is required at runtime.

`ArN2_Klos_2019` and `HeCH_Klos_2015` each agree with 63 points sampled across
the authors' complete distributed output grids to the six decimal places
reported by those grids. Both `HeCrH_Klos_2016_RCCSDT` and
`HeCrH_Klos_2016_MRCISDQ` were compared at 63 radius/angle points generated by
rebuilding their released Fortran evaluators; the modern and released values
agree within `5e-8` inverse centimeters. The He--CH interface exposes the
published A-double-prime and A-prime energies as two electronic surfaces.

## Reactive-PES expansion

The reactive-PES expansion imports the following released evaluators without
changing their fitted numerical models. Full-dimensional global surfaces are
implemented first, followed by proton-transfer fits and reduced-dimensional
reactive or photochemical Hamiltonians. Every item remains incomplete until it
has independent release comparisons, nine catalog geometries, an embedded-data
runtime, strict compilation, an isolated Python extension, and a standalone
export.

| Batch | Surface | Source revision | Status |
| --- | --- | --- | --- |
| CQPES | CH3CN-CC-2025 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| CQPES | H4O-CC-MRCI-2022 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| CQPES | H4S2-CC-2024 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented with documented release repair |
| CQPES | H5CO-CC-2020 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| CQPES | NH4-anion-CC-2022 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| CQPES | CH4-MRCI-2015 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| CQPES | H4CClO-CC-2020 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Existing `CH4OCl_PIPNN` implementation independently audited; duplicate alias not added |
| CQPES | H4CFO-CC-2019 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Existing `CH4OF_PIPNN` implementation independently audited; duplicate alias not added |
| CQPES | H4SiCl-CC-2022 | `40bfcc3c4a72d763dc77f4081e1de60980a44af7` | Implemented and independently compared |
| MMunibas CNO | CNO 2A-prime RKHS | `8f01c6a3c8eb5ce14cae329bbbf27d5ba83987a4` | Implemented and independently compared |
| MMunibas CNO | CNO 2A-double-prime RKHS | `8f01c6a3c8eb5ce14cae329bbbf27d5ba83987a4` | Implemented and independently compared |
| MMunibas CNO | CNO 4A-double-prime RKHS | `8f01c6a3c8eb5ce14cae329bbbf27d5ba83987a4` | Implemented and independently compared |
| MMunibas N3 | N3 4A-double-prime RKHS | `054c6aec76728998c213dfeb83d310d7d42820e2` | Implemented and independently compared |
| MMunibas N3+ | N3+ CCSD(T)-F12b/aVQZ-F12 | `62ef4dc1d17e3525b121ab0503f34ddccb426545` | Implemented and independently compared |
| MMunibas N3+ | N3+ CCSD(T)-F12b/aVTZ-F12 | `62ef4dc1d17e3525b121ab0503f34ddccb426545` | Implemented and independently compared |
| MMunibas N3+ | N3+ MRCISD-F12/aVTZ-F12 | `62ef4dc1d17e3525b121ab0503f34ddccb426545` | Implemented and independently compared |
| MMunibas N3+ | N3+ MRCISD/aVTZ | `62ef4dc1d17e3525b121ab0503f34ddccb426545` | Implemented and independently compared |
| MMunibas HeH2+ | He-H2+ FCI | `f0f884bd15dc74331f708440eb8f86266d95f1c8` | Implemented and independently compared |
| MMunibas HeH2+ | He-H2+ MRCI+Q | `f0f884bd15dc74331f708440eb8f86266d95f1c8` | Implemented and independently compared |
| MMunibas HeH2+ | He-H2+ MP2 | `0f8797af387bfec7ec4f2c7bf4a56e78339586b7` | Implemented and independently compared |
| MMunibas NeH2+ | Ne-H2+ CCSD(T) | `8cebd02281cca56648ff9f3e2743eb748cb9c6ef` | Implemented and independently compared |
| MMunibas N2O | N2O 3A-prime RKHS | `5f2ff3b7fe90b2287db5b539febf5000d4404e6c` | Implemented and independently compared |
| MMunibas N2O | N2O 3A-double-prime RKHS | `5f2ff3b7fe90b2287db5b539febf5000d4404e6c` | Implemented and independently compared |
| MMunibas NO2 | NO2 2A-prime RKHS | `8bc127d4f01c7d7ab44960427dfb8c30fd95f369` | Implemented and independently compared |
| MMunibas NO2 | NO2 2A-double-prime RKHS | `8bc127d4f01c7d7ab44960427dfb8c30fd95f369` | Implemented and independently compared |
| MMunibas NO2 | NO2 4A-prime RKHS | `8bc127d4f01c7d7ab44960427dfb8c30fd95f369` | Implemented and independently compared |
| Rocha | HC3 ground-state CHIPR | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | C3 triplet CHIPR | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | C3 triplet CHIPR two-body exponential | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | SiC2 ground-state CHIPR | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | C3 ground-state DMBE-II | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | C4 ground-state DMBE | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented and independently compared |
| Rocha | C3 ES-DMBE-II beta 10 | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented with documented release repair |
| Rocha | C3 ES-DMBE-II beta 50 | `ddbeb37666ba12e93c683b4a92fd78ec0544a141` | Implemented with documented release repair |
| Caracal | P + O2 CHIPR | `7f95ce9818b7f6d81d7cb3b634f360373c090820` | Implemented and independently compared |
| Proton transfer | NH3-HCl FI-NN | `8efa4988e288d12e4b54f0d9173c507726c4ad8f` | Implemented and independently compared |
| Proton transfer | NH3-HCl-H2O FI-NN | `8efa4988e288d12e4b54f0d9173c507726c4ad8f` | Implemented and independently compared |
| QML | ClH2+ CCSD(T)-F12 | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; published example energy verified |
| QML | Ar2 Buckingham | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported with an analytic two-atom Cartesian gradient |
| QML | ClH2+ Botschwina | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported as CEPA-1 and corrected CEPA-1 surfaces; archived minima verified |
| QML | CNH Murrell | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; three archived full-dimensional energies verified |
| QML | H2SiN | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; F12a reference and displaced energies verified |
| QML | H2NSi | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; F12a reference and displaced energies verified |
| QML | HNNH+ | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; archived Cartesian energy verified |
| QML | PH4 | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reaction-path Hamiltonian; not a general Cartesian PES |
| QML | PH4 Jo | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reaction-path Hamiltonian; not a general Cartesian PES |
| QML | HOO DMBE | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported; three archived Table VII energies verified |
| QML | H2O Polyansky-Jensen-Tennyson | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported with Cartesian adapter; released energy checkpoint verified |
| QML | H2@(H2O)20 SPC/E | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported with two-active-atom fixed-cage contract |
| QML | Formic acid | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reduced-dimensional review queued |
| QML | HONO Richter | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported with Cartesian adapter; trans and cis references verified |
| QML | NO3 2E-double-prime | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported as a two-state DPEM; two archived matrices verified |
| QML | Phenol | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported as three-state PES and DPEM with an explicit reduced-coordinate Cartesian adapter |
| QML | Fulvene | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reduced-dimensional review queued |
| QML | PSB3 | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reduced-dimensional review queued |
| QML | Retinal JPCB 2000 | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reduced-dimensional review queued |
| QML | Uracil | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Imported as a four-state Cartesian DPEM; released transformation and fit verified |
| QML | DMABN | `64d14d724dc5c5fc6350c837d93c3b2c35bca4ee` | Reduced-dimensional review queued |

The MMunibas RKHS family shares one core kernel evaluator, but each PES
owns its published grid, kernel coefficients, asymptotic fits, electronic
state, and energy zero. The CQPES and FI-NN releases will reuse the core neural
network operations while embedding their surface-owned weights. QML models
will not be presented as full Cartesian reactive surfaces when their published
contract is a reduced coordinate Hamiltonian; those entries require an
explicit reduced-coordinate adapter and metadata declaration.

The imported QML polynomial models embed their released coefficient tables in
surface-owned Fortran parameter modules. `H2SiN`, `H2NSi`, and `HNNH+` share
core Cartesian-to-valence-coordinate adapters, while the fit coefficients and
reference geometries remain with each PES. The HONO import uses the shared
tetratomic valence-coordinate adapter, and the NO3 import uses shared
diagonalization while retaining its surface-specific symmetrized coordinates.
No model performs runtime file I/O or mutable first-call initialization.

### QML water and uracil Cartesian batch

`H2O_PJT_1996` embeds the Polyansky--Jensen--Tennyson spectroscopic fit and
maps the public `O,H,H` Cartesian geometry to its two O--H stretches and H--O--H
angle with shared geometry and CODATA unit utilities. At the QML checkpoint
`(1.8, 1.7, 1.8)` in bohr, bohr, and radians, the released evaluator returns
`3.9241223130162426e-3` hartree. The modern evaluator differs only because the
released `219474.624 cm-1/hartree` conversion is replaced by the shared CODATA
2022 value; the underlying fitted wavenumber energy agrees within
`4e-12 cm-1`.

`C4H4N2O2_Uracil_VCM_2015_DPEM` embeds the released reference geometry,
coordinate masses, 36-by-36 Cartesian-to-normal-mode transformation, and all
four-state vibronic-coupling parameters. The installed evaluator performs no
parameter-file access or setup call. An independent Python implementation of
the published equations agrees with the modern Fortran matrix at the reference
geometry and two displaced Cartesian geometries within `2e-12` eV. The focused
test also verifies deterministic atom ordering and regenerates the immutable
Fortran module from the three retained provenance files.

`H2_H2O20_SPCE_2005` exposes the two Cartesian H2 atoms as its active public
geometry and embeds the released 20-water small sII clathrate cage as immutable
surface-owned data. The cage is intentionally fixed, matching the published QML
contract; it is not presented as a general 62-atom water-cluster surface.
Electrostatic and Lennard--Jones energy conversions use the shared CODATA core,
while the released cage, charges, sigma, and epsilon remain PES-specific.
An independent Python reconstruction agrees with the Fortran evaluator at
centered, translated, and rotated H2 geometries within `2e-13` eV.

### QML phenol reduced-coordinate batch

`C6H6O_Phenol_Lan_2005` and `C6H6O_Phenol_Lan_2005_DPEM` expose the published
three-state Hamiltonian through the existing ordered 13-atom Cartesian
boundary. The adapter extracts only the two coordinates owned by the model:
the O--H distance and C--C--O--H dihedral. It does not imply dependence on the
remaining phenol modes. The distance and signed periodic dihedral operations
are shared core geometry utilities; all Hamiltonian constants remain with the
surface. At `R = 1.2` angstrom and `theta = 0.2` radians, the modern evaluator
reproduces the six-decimal diabatic matrix and adiabatic energies printed by
the pinned QuantumModelLib release.

### NH3--HCl hydrate FI-NN independent evidence

The binary `NH3_HCl_FI_NN_2026` and monohydrated
`NH3_HCl_H2O_FI_NN_2026` surfaces were imported from revision
`8efa4988e288d12e4b54f0d9173c507726c4ad8f` of the authors' public
`NH3-HCl_hydrate_PES` release. The 81- and 577-member fundamental-invariant
bases and both 50-by-50 neural networks are immutable surface-owned source
data. Pair distances, min--max scaling, neural-network evaluation, unit
conversion, and numerical Cartesian differentiation use the shared core.
Neither evaluator initializes mutable state or reads files at runtime.

The authors' unmodified evaluators were compiled separately and exercised at
nine configurations per surface: the released minimum plus eight configurations
distributed through each training set. CHEMPESLIB deliberately applies its
shared CODATA angstrom--bohr conversion instead of the release's rounded 2008
factor. The largest resulting differences are `2.17e-9` hartree for the binary
surface and `2.40e-9` hartree for the monohydrate. These comparisons are stored
independently from the catalog regression fixture.

### Rocha--Varandas C3 DMBE batch

The singlet `C3_1Ap_DMBEII_2018` evaluator and its beta-10 and beta-50
energy-switched DMBE/ES/SS variants share one C3-owned numerical kernel while
remaining independent public PES modules. Published coefficients are embedded;
runtime evaluation performs no file I/O, initialization call, saved-state
mutation, or diagnostic output. Cartesian distances, the distance Jacobian,
unit conversion, and gradient chain rule use the common core adapter.

All 27 release energies at nine geometries agree bit for bit with evaluators
rebuilt from `PES_REPOSITORY` revision
`ddbeb37666ba12e93c683b4a92fd78ec0544a141`. The modernization makes one
documented release repair: the second C2v contribution declared local `ZERO`
and `PHASE` variables but used them before assignment. Their intended values
are zero, as in the neighboring first C2v branch; defining them explicitly
removes compiler- and stack-dependent behavior while reproducing the released
GNU Fortran results. The nine catalog geometries span the linear minimum, a
distorted configuration inside the switching window, and controlled
interpolations so the beta-10 and beta-50 variants remain numerically distinct.

### Remaining Rocha CHIPR and DMBE surfaces

The C3 triplet CHIPR fits with ab initio and experimental two-body terms, the
ground-state SiC2 CHIPR fit, the ground-state C4 DMBE fit, and the ground-state
C3H CHIPR fit were imported from `PES_REPOSITORY` revision
`ddbeb37666ba12e93c683b4a92fd78ec0544a141`. Each public PES is an independent
module, while large fit kernels remain private to their owning chemical system.
Published coefficients are embedded and evaluation is stateless: there is no
setup routine, external data, saved first-call flag, common block, or global
logical unit.

The release programs were rebuilt separately and evaluated at nine internal
geometries per surface. On x86-64 Linux with GNU Fortran 15.2, both C3 variants,
SiC2, and C4 match the release built on that machine exactly. C3H differs by at
most `2.23e-16` hartree. The release itself differs from the stored SiC2 and
C3H energies by up to `2.38e-12` and `3.60e-12` hartree, respectively. Their
absolute test tolerances are `3.0e-12` and `4.0e-12` hartree. The C3H port replaces
a 46 MB combinatorial scratch matrix with direct four-atom pair and triangle
enumeration. Its historical two-state diagonalizer is now a core compatibility
routine, including the released integer conversion that affects the last bits
of the fitted energy. The C4 Cartesian adapter explicitly preserves the
release's `12,13,14,34,24,23` edge order instead of assuming the core's usual
lexicographic pair order. Strict warning builds and the independent 45-value
regression fixture cover these compatibility decisions.

### PO2_CHIPR_2023 independent evidence

The ground-state PO2 CHIPR evaluator was imported from Caracal revision
`7f95ce9818b7f6d81d7cb3b634f360373c090820`. Its 227 three-body coefficients,
two diatomic fits, and contracted-basis parameters are immutable module
parameters; evaluation performs no setup call or runtime file access. The
public `P,O,O` Cartesian geometry is converted with the shared CODATA 2022
units and triatomic-distance adapter before evaluating the release's
`O-O,P-O,P-O` internal-coordinate order.

The released fixed-form evaluator was rebuilt independently and evaluated at
nine geometries, including the distributed transition-state geometry and
controlled interpolations and distortions. On x86-64 Linux with GNU Fortran
15.2, the released evaluator differs from its stored energies by up to
`1.53e-11` hartree. ChemPESLib differs from the release rebuilt on that machine
by at most `4.60e-12` hartree. The nine-geometry test uses an absolute tolerance
of `2.0e-11` hartree to allow for rounding in the 227-term expansion.

### N3+ RKHS family independent evidence

The four published N3+ surfaces were imported from MMunibas revision
`62ef4dc1d17e3525b121ab0503f34ddccb426545`. Each surface owns its immutable
three-dimensional grid, RKHS coefficients, and asymptotic correction while
sharing the stateless Jacobi-coordinate and RKHS evaluation code. Installed
evaluators perform no initialization or file access. Their public boundary is
an unordered three-nitrogen Cartesian geometry in angstrom and returns energy
in eV.

The authors' released evaluator was rebuilt separately and exercised at nine
geometries for every electronic-structure level. The release uses
compiler-generated pre-summed binary caches; the portable implementation
contracts the published decimal coefficients directly. The largest resulting
energy differences are `7.24e-8`, `2.58e-6`, `2.71e-8`, and `1.00e-5`
hartree for CCSD(T)-F12b/aVQZ-F12, CCSD(T)-F12b/aVTZ-F12,
MRCISD-F12/aVTZ-F12, and MRCISD/aVTZ, respectively. The largest is about
`0.0063` kcal/mol. The four independent comparisons, strict warning builds,
isolated Python extensions, standalone drivers, and catalog regressions pass.

### N3_4App_RKHS_2024 independent evidence

The neutral N3 quartet A-double-prime surface was imported from MMunibas
revision `054c6aec76728998c213dfeb83d310d7d42820e2`. Three arrangement channels
share one published RKHS fit and are blended with the released distance-based
weights. The three binary grids, interpolation coefficients, and N2
asymptotic correction are immutable module parameters, and evaluation opens
no files. The Cartesian boundary converts angstrom distances to the release's
bohr-domain coordinates through the core triatomic adapter.

At nine Cartesian geometries the portable coefficient contraction differs
from the authors' compiler-generated fast cache by at most `6.60e-7` hartree.
The test retains those released fast-cache energies as independent references.
Strict warning compilation, the Python extension, standalone export, and
catalog regression pass.

### N2O triplet RKHS independent evidence

The global triplet A-prime and A-double-prime N2O surfaces were imported from
MMunibas revision `5f2ff3b7fe90b2287db5b539febf5000d4404e6c`. Each owns
separate N2 and NO arrangement-channel grids, coefficients, and asymptotic
fits; both reuse one stateless mass-weighted Jacobi and RKHS runtime. The
public `N,N,O` Cartesian geometry is converted from angstrom to the release's
bohr-domain grids by the core triatomic adapter. No initialization or runtime
file access remains.

The authors' evaluators were rebuilt and evaluated at nine geometries per
surface. Portable direct contractions reproduce the released binary fast
caches within `3.00e-8` hartree for A-prime and `1.37e-8` hartree for
A-double-prime. Both independent tests, strict warning builds, Python
extensions, standalone exports, and catalog regressions pass.

### NO2 RKHS family independent evidence

The doublet A-prime, doublet A-double-prime, and quartet A-prime NO2 surfaces
were imported from MMunibas revision
`8bc127d4f01c7d7ab44960427dfb8c30fd95f369`. Each owns separate O2 and NO
arrangement-channel data while sharing one immutable, stateless runtime. The
public order is `O,O,N`; core geometry and unit adapters produce the released
bohr-domain distance convention without runtime file access.

Rebuilt author evaluators supplied nine independent reference energies per
surface. The largest portable-direct versus released-fast-cache differences
are `2.85e-8`, `5.60e-8`, and `1.53e-8` hartree for doublet A-prime, doublet
A-double-prime, and quartet A-prime, respectively. All 27 comparisons, strict
warning builds, Python extensions, standalone exports, and catalog
regressions pass.

### CNO RKHS family independent evidence

The doublet A-prime, doublet A-double-prime, and quartet A-double-prime CNO
surfaces were imported from MMunibas revision
`8f01c6a3c8eb5ce14cae329bbbf27d5ba83987a4`. Each CN, NO, and CO arrangement
channel owns an immutable grid, coefficient tensor, and asymptotic fit. The
shared stateless runtime preserves the published mass-weighted Jacobi
transformations, channel weights, and CO energy offset.

The released CSV grids were used to rebuild the authors' omitted binary
kernels before evaluating nine independent geometries per surface. The
largest portable-direct versus released-fast-cache differences are `3.0e-7`,
`5.9e-7`, and `2.9e-6` hartree for doublet A-prime, doublet A-double-prime,
and quartet A-double-prime, respectively. All 27 comparisons, strict warning
builds, Python extensions, standalone exports, and catalog regressions pass.

### Rare-gas--H2+ RKHS independent evidence

The He--H2+ FCI and MRCI+Q+LR fits were imported from MMunibas revision
`f0f884bd15dc74331f708440eb8f86266d95f1c8`, the MP2 fit from revision
`0f8797af387bfec7ec4f2c7bf4a56e78339586b7`, and the Ne--H2+ CCSD(T) fit
from revision `8cebd02281cca56648ff9f3e2743eb748cb9c6ef`. Their released RKHS
objects and pair-potential data are embedded as immutable parameters. A common
Cartesian-to-Jacobi adapter handles the two equivalent hydrogen atoms, while
the FCI, MRCI+Q, MP2, and CCSD(T) two-body corrections remain with their
owning fits. The MRCI+Q implementation includes the published analytical
long-range tail and stable switching function.

Nine independently released energies are retained for each surface. The
largest differences are `2.0e-8`, `1.3e-7`, `3.6e-5`, and `3.7e-8` hartree
for He--H2+ FCI, He--H2+ MRCI+Q+LR, He--H2+ MP2, and Ne--H2+ CCSD(T),
respectively. The MP2 difference, about `0.023` kcal/mol, reflects direct
portable coefficient contraction versus the release's presummed fast cache.
All 36 comparisons, strict warning builds, Python extensions, standalone
exports, and catalog regressions pass.

### H4, H2S+, NaH2, and HOSi 2024--2025 batch

Four self-contained reactive models were added from their authors' releases:
the 2024 H4 PIP-NN ensemble, the 2025 two-state H2S+ diabatic neural
network, the 2024 NaH2 symmetry-adapted neural network, and the 2024 HOSi
MBE/CBS fit. Released weights, biases, and published fit coefficients are
generated into immutable PES-owned modules. Evaluation performs no setup,
file access, saved-state mutation, or output. Cartesian geometry, finite
differences, numerical kinds, and CODATA 2022 conversions remain core-owned.

The H4 evaluator reproduces the release's distributed transition-state value
within `1.0e-10` hartree after the canonical inverse-centimeter conversion.
The H2S+ matrix agrees with an independent contraction of all 2388 released
network parameters to roundoff. NaH2 agrees with an independent `wp`
reconstruction; the retained release checkpoint also records the
`3.98e-8`-hartree shift removed by replacing its unsuffixed default-real
constants. HOSi agrees with an independent contraction of its 293 published
two- and three-body coefficients. Each surface additionally has nine
end-to-end regression geometries, strict warning compilation, isolated
Python-extension coverage, and standalone-export validation.

### SO2, rare-gas, alkali, surface, and transferable-alkane batch

Nine callable surfaces were added from their authors' public releases. The
three SO2 spline surfaces come from Zenodo record `4382280`; the Rb2 triplet
and Rb3 quartet RP-RKHS models from record `5379475`; the rigid C2O--He RANGE
surface from record `15505121`; and the rigid NO+--H2 RKHS surface from record
`3928184`. The transferable n-alkane MB-PIP is from revision
`68bee96eb79b07c6927b8cfe5648c9e1a3ea42a9` of
`szquchen/alkane_PES`, and the ortho-site H2/BN PIP-NN is from revision
`c52c631f3c8693515da0a6bb902afb6e3cfad2f5` of
`Kuravax/pes_bnplush2_sitespecific`.

All released grids, spline coefficients, RKHS expansions, polynomial
coefficients, and neural-network parameters are immutable PES-owned module
data. Evaluation performs no setup call or file access. Shared geometry,
coordinate flattening, units, and neural-network evaluation remain in the
core library. The H2/BN public coordinates deliberately retain the release's
canonical periodic lattice frame: the first two atoms are H, while the B and
N Cartesian z coordinates supply the two local surface heights.

The SO2 reference examples reproduce their released values within
`1.0e-17` eV, and the NO+--H2 angular grid agrees at the printed precision.
The H2/BN checkpoint is `5.99749847486702` eV in both implementations. The
n-C14H30 example gives `-551.570797215026` hartree in the released and modern
energy evaluators. The Rb3 release equilibrium checkpoint is
`-1137.96231553957 cm-1`. In addition, every surface has nine end-to-end
catalog points spanning endpoint, interpolated, and locally distorted
geometries, and every source passes strict Fortran 2018 warning compilation.

The formic-acid dimer requested with this batch was not duplicated. The
existing `C2H4O4_FAD_PIP` is already the self-contained Qu--Bowman FAD model;
its complete 13,475-geometry release comparison is documented above.

## Seven reactive models validated against the authors’ Fortran

The Python coordinates are in angstrom. Scalar energies and diabatic matrix elements are in eV, and Cartesian gradients are in eV/angstrom. The atom sequences below apply to direct Fortran calls. The Python interface accepts labeled atoms and restores gradients to the caller’s order.

| Model | Fortran atom order | Independent comparison |
| --- | --- | --- |
| HC2O4m_PIP_2026 | O O O O C C H | Four energies and all 21 gradients per point from `oxa_ef`, with the published force sign reversed. [Qu et al.](https://doi.org/10.1063/5.0315917) |
| CH5p_Qu_PIP_2024 | C H H H H H | Four energies and all 18 gradients per point from `calc_ef`. The author driver takes carbon last and returns forces. [Qu et al.](https://doi.org/10.1080/00268976.2023.2262058) |
| H5O2p_PES60K | O O H H H H H | Four energies and all 21 analytic gradient components per point from the authors’ Intel-compiled `f` and `g` routines. [Kotaru et al.](https://doi.org/10.1021/acs.jpca.5c07198) |
| N2Op_Quartet_PIPNN_2026 | O N N | Four energies and all nine Cartesian components per point from `vvdvdx`, using the release’s centered difference with a step of one microbohr. [Huang et al.](https://doi.org/10.1021/acs.jpca.5c08231.s001) |
| FHFm_CM_2016 | F H F | Four wavenumbers from `FHFm` at linear, bent, and asymmetric geometries. [Cornaton and Marquardt](https://doi.org/10.1021/acs.jpca.6b05325.s001) |
| Na2Rb2_PIPNN_2022 | Na Na Rb Rb | Five energies from `pes_interface` spanning the collision complex and both asymptotic channels, relative to the D₂h minimum. [Liu et al.](https://doi.org/10.1021/acs.jpca.2c06438.s001) |
| HeH2p_ADT_2023_DPEM | H H He | Five full four-state matrices from `potential_jacobi`, including two hyperspherical grid nodes and three off-grid points. Every diagonal and signed off-diagonal entry is checked in the authors’ basis. [Naskar et al.](https://doi.org/10.1021/acs.jpca.3c01047.s002) |

Prepare the pinned releases and rerun the original-Fortran comparison from the repository root with a Fortran compiler and NumPy installed.

```bash
python scripts/prepare_reactive_pes.py --download
python -m unittest -v tests.test_reactive_seven_original_fortran
```

The independent reference results and coordinates are in `tests/data/reactive_seven_original_fortran.json`. The test uses absolute tolerances in the public units and checks the symmetry of the full HeH₂⁺ matrix separately. Downloaded release parameters are embedded at build time. The HeH₂⁺ table produces roughly 134 MiB of local Fortran source. The adjacent `.license` files identify the terms for each model.

The original drivers used 0.529177210544 Å/bohr and 27.211386245981 eV/hartree at the interface. Force components were negated before applying the hartree/bohr to eV/angstrom conversion. For PES60K, the reference driver linked the archive’s unmodified `pes_shell.o` and `DDbemsa_6PA8000rev.o` with Intel Fortran on x86-64 Linux. The other six reference drivers used the released Fortran with GNU Fortran.

## Methyl exchange and triplet O + HCl from POLYRATE 17-C

Both single-state fits come from the Apache-2.0 POLYRATE 17-C release. The
Fortran atom orders are C,H,H,H and O,H,Cl respectively. The adjacent
license records identify the implementation, coefficients and original source
hashes. Both evaluators are self-contained. [POLYRATE distribution](https://comp.chem.umn.edu/polyrate/)

| Model | Reactive domain and reference | Largest energy difference (eV) | Largest Cartesian gradient difference (eV/Å) |
| --- | --- | ---: | ---: |
| CH3_MHG_2006 | CH + H₂ ⇌ CH₂ + H through the methyl well. Four switched polynomial fits reproduce the released CH + H₂ energy zero. [Medvedev, Harding and Gray](https://doi.org/10.1080/00268970500238663) | 2.71 × 10⁻¹² | 7.60 × 10⁻⁷ |
| OHCl_RSW_4C_1999 | O(³P) + HCl ⇌ OH + Cl on the lowest triplet A″ surface, relative to separated O + HCl at equilibrium. The fit was developed for this abstraction channel. [Ramachandran et al.](https://doi.org/10.1063/1.480264) | 6.20 × 10⁻¹⁴ | 5.31 × 10⁻¹³ |

Each original-Fortran fixture includes nine reaction-specific geometries and
all nine catalog geometries. The methyl set exercises both asymptotic switches,
the methyl well, the global fit and permutations of the isolated hydrogen.
The release provides methyl energies only. Its reference gradients use a
five-point stencil at 0.00004 Å, independent of ChemPESLib’s two-point
0.00001 Å derivative. The 2 × 10⁻⁶ eV/Å test tolerance accommodates rounding
in differences of the released 924-term fits. The RSW comparison uses all
nine analytic Cartesian components returned by the original SURF and CHAIN3
routines at each geometry, including linear, bent and nearly perpendicular
arrangements. A separate test exercises the exact right-angle limit.

The fixtures were produced with GNU Fortran 16.2 and the original source at
-O0 with -std=legacy. The interface uses 0.529177210544 Å/bohr and
27.211386245981 eV/hartree. Run the first command for routine testing. The
second replays the fixture using a local copy of the original distribution.

```bash
python -m unittest -v tests.test_mhg_rsw_original_fortran
python tests/verify_polyrate17_mhg_rsw.py /path/to/polyrate17
```

The hydrated chloride-exchange CWMC model remains a candidate. The POLYRATE
migration records a disagreement between the released gradient and finite
differences for carbon and both chlorine atoms. Resolving it would establish
which derivatives to expose. The CHIPR-4.0 acetylene example ships four-body
fitting inputs and a lower-body evaluator. It still needs a verified final
four-body fit for independent comparison. [POLYRATE migration notes](https://github.com/rmeanapa/Polyrate/blob/462a1e75e2fdb28189d01a36c2df40d56b5fc5d5/potential/MIGRATION.md) · [CHIPR distribution](https://doi.org/10.17632/8wdv87gt5x.2)
