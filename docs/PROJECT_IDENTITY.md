# ChemPESLib project identity

ChemPESLib is the independent, self-contained Python and modern Fortran
library of validated potential-energy surfaces and diabatic potential-energy
matrices developed in this repository. The name was adopted on December 7,
2026, after the project had grown from a collection of Python wrappers into a
common numerical runtime, provider contract, catalog, standalone exporter,
and interoperability layer.

## Public identity

- **Project name:** ChemPESLib
- **Python distribution and import:** `chempeslib`
- **Command-line programs:** `chempeslib-provider` and
  `chempeslib-socket-client`
- **Fortran module prefix:** `chempeslib_`
- **Native socket identity:** `chempeslib-pes`, protocol version 2
- **MDI engine name:** `CHEMPESLIB`
- **Repository:** `https://github.com/rmeanapa/chempeslib`

The active source tree provides only those names. It does not install an alias
package, deprecated command, Fortran facade, environment-variable alias, or
wire-protocol alias for the former project namespace.

## Scientific lineage

ChemPESLib is an independently maintained successor to ChemPotPy. The original
authors, paper, Git history, and scientific provenance remain part of the
project record. Historical release notes and the exact title of the ChemPotPy
paper retain the name under which they were published. Users must cite that
paper and the original publication for every selected PES, as described in
`CITATION.cff`.

The identity change does not alter a PES functional form, fit coefficient, or
reference value. Scientific changes remain separate, evidence-backed changes.

## Library boundary

ChemPESLib owns numerical kinds, mathematical and physical constants, unit
conversions, atomic-element data, geometry and coordinate transformations,
linear algebra, interpolation, neural-network and dispersion utilities,
finite differences, request/result/status types, the provider registry,
standalone export, and transport protocols.

Each PES provider owns its published functional form, coefficients, switching
parameters, neural-network weights, validity limits, electronic-state
definition, reference geometry, and scientific citation. Provider data are
immutable and self-contained; evaluation performs no runtime parameter-file
access or mutable first-call initialization.

## Clean-break migration

Applications move to ChemPESLib by applying these direct substitutions:

| Former identifier | ChemPESLib identifier |
|---|---|
| Python distribution/import | `chempeslib` |
| Provider command | `chempeslib-provider` |
| Socket-client command | `chempeslib-socket-client` |
| Fortran module prefix | `chempeslib_` |
| Native socket protocol | `chempeslib-pes`, version 2 |
| MDI engine name | `CHEMPESLIB` |
| Conda environment | `chempeslib` |
| Build output directory | `chempeslib` |

There is no deprecation window or compatibility shim. Downstream projects,
including POLYRATE adapters, must update their imports, `use` statements,
commands, and protocol handshakes explicitly.

## Validation criteria

The migration is complete only when:

- no tracked path contains the former namespace;
- no Python import, Fortran identifier, CLI, build variable, generated source,
  or transport token uses the former namespace;
- the built wheel contains `chempeslib` and no alias package;
- every Fortran identifier remains within the standard 63-character limit;
- direct and socket-based Python/Fortran interoperability tests pass;
- standalone exports remain dependency-complete;
- all 502 catalog entries retain their checked numerical references; and
- Linux and macOS continuous-integration jobs pass.

Historical paper titles, archived release records, and factual provenance are
the only permitted uses of the former project name.
