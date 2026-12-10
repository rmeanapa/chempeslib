# Finding and importing potential energy models

Use this procedure when the maintainer asks to find and add models to ChemPESLib. For an open-ended import batch, carry each viable candidate through implementation and validation. If the request is for a shortlist or a review first, return the evidence for that decision.

## Find a genuinely new fit

1. Read the current [provider catalog](chempeslib/core/provider_catalog.json) and [import history](docs/PES_IMPORTS.md). Check previous alias audits, deferred candidates, and recently added systems.
2. Start with submissions to this repository, POTLIB, the Bowman group’s releases, and authors’ Zenodo, Figshare, or source repositories. Follow the paper’s data-availability statement to the primary release. Prefer reactive fits with runnable original Fortran and accessible parameters. A published table or a separately maintained evaluator can also supply an independent reference.
3. Identify a fit by composition, charge, spin and electronic state, fitted data or coefficients, method, and release version. Compare those details across aliases. Singlet and triplet surfaces for the same reaction can be distinct models. A renamed copy of the same coefficient set is already covered.
4. Inspect the actual release. Record the paper DOI, versioned source URL or commit, parameter files, atom order, coordinate domain, units, energy zero, and available outputs. Identify component-specific redistribution terms in the adjacent surface license record. Where appropriate, use the existing author-download procedure with pinned input checksums and local, build-time parameter generation.

For open-ended reactive batches, prioritize complete polyatomic systems that undergo bond exchange, proton transfer, isomerization, or dissociation. Keep isolated diatomic curves as components of their parent models unless the maintainer requests standalone curves.

If an essential file is missing, a download contains only training geometries, or the state or phase convention cannot be established, record the specific missing evidence. Continue with other independently usable candidates in the requested batch.

## Implement and compare

1. Build the authors’ evaluator separately, preferably from the unmodified release. Save the driver inputs, expected outputs, compiler and options, source revision or checksums, and any coordinate or unit transformations needed to reproduce the comparison.
2. Follow [CONTRIBUTING.md](CONTRIBUTING.md), the [PES contract](docs/PES_CONTRACT.md), and the [Fortran style guide](docs/FORTRAN_STYLE.md). Give each model its own module, use the shared numerical and geometry utilities, and keep fit-specific parameters with their owner. Register support modules for both the normal build and standalone export.
3. Select geometries inside the published domain that exercise distinct behavior. For a reactive model, use reactant and product arrangements, intermediate geometries, and points in each applicable switching or asymptotic region. For grid models, include both nodes and off-grid points.
4. Check energies and every available Cartesian gradient component in the public units of eV and eV/Å. Reverse the sign when the release reports forces. Record whether the reference derivatives are analytic or numerical. For an N-state real symmetric diabatic matrix, compare all N(N+1)/2 independent elements in the authors’ basis, including off-diagonal signs, and check symmetry. Include matrix derivatives or couplings when the release provides them.
5. Exercise the Python interface with labeled atoms as well as the Fortran interface. Check that atom reordering also reorders derivatives correctly. Record the largest discrepancies and justify tolerances using the reference precision, units, and numerical method. Investigate discrepancies before accepting new regression values.

## Register and verify

Keep the independent reference data and a repeatable comparison test under `tests/`. Add the nine catalog regression geometries and refresh the new record using the commands in [CONTRIBUTING.md](CONTRIBUTING.md). Regenerate the provider and README catalogs, add the provenance and comparison results to [the import history](docs/PES_IMPORTS.md), and run the new-model checker on each added source. It compiles and exercises the standalone export.

Report the model identifiers, primary sources, outputs tested, geometry counts, largest errors, and any unresolved candidates. When publication is requested, commit the reviewed files, push, and verify the Linux and macOS ARM64 Actions results for the pushed SHA. The dedicated ARM64 workflow is `apple-silicon-regression.yml`.
