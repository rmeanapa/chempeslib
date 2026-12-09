#!/usr/bin/env python3
"""Export one PES and its bundled dependencies as standalone Fortran."""

from __future__ import annotations

import argparse
import importlib
from pathlib import Path
import sys
from typing import Optional, Sequence

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from chempeslib.core.catalog import (
    get_surface_record,
    resolve_atom_symbols,
)
from chempeslib.core.registry import SurfaceSource, discover_surface_sources
from scripts.capture_library_references import (
    REGRESSION_GEOMETRY_COUNT,
    SURFACE_GEOMETRY_SYSTEMS,
    VARIABLE_ATOM_COUNTS,
    assignments,
    compile_dependencies,
    first_integer_parameter,
    interface_signature,
)
from scripts.generate_provider_catalog import DERIVATIVE_PATTERN


def select_surface(selector: str) -> SurfaceSource:
    """Resolve ``SYSTEM/SURFACE`` or one unambiguous surface name."""

    normalized = selector.strip()
    if normalized.endswith(".f90"):
        normalized = normalized[:-4]
    matches = []
    for source in discover_surface_sources():
        if not source.is_surface:
            continue
        qualified = "{}/{}".format(source.system_name, source.surface_name)
        if normalized in {qualified, source.surface_name}:
            matches.append(source)
    if not matches:
        raise ValueError("unknown callable surface: {}".format(selector))
    if len(matches) > 1:
        choices = ", ".join(
            "{}/{}".format(item.system_name, item.surface_name)
            for item in matches
        )
        raise ValueError(
            "surface name is ambiguous; use SYSTEM/SURFACE: {}".format(choices)
        )
    return matches[0]


def surface_interface(source: SurfaceSource) -> tuple[str, str, int, int]:
    """Return entry point, signature, atom count, and state count."""

    source_text = source.path.read_text(errors="replace")
    entry_point, signature = interface_signature(source_text)
    arguments = signature.split(",")
    if len(arguments) in {8, 9}:
        atom_count = 3
    elif entry_point == "pes" and len(arguments) == 6 and arguments[2] != "path":
        atom_count = VARIABLE_ATOM_COUNTS.get(source.system_name, 5)
    else:
        atom_count = first_integer_parameter(source_text, "natoms", "atom_count")
    state_count = first_integer_parameter(source_text, "nstates", "state_count")
    return entry_point, signature, atom_count, state_count


def standalone_sources(
    source: SurfaceSource,
    include_validation: bool = False,
    include_socket_server: bool = False,
) -> tuple[Path, ...]:
    """Return dependency-first sources required by one PES."""

    source_text = source.path.read_text(errors="replace")
    if include_validation:
        source_text = (
            "use chempeslib_finite_difference, "
            "only: central_finite_difference\n"+source_text
        )
    ordered = [*compile_dependencies(source.path, source_text), source.path]
    if include_socket_server:
        socket_sources = (
            "chempeslib_status.f90",
            "chempeslib_contract.f90",
            "chempeslib_provider_registry.f90",
            "chempeslib_socket_wire.f90",
            "chempeslib_socket_server.f90",
        )
        core_directory = REPOSITORY_ROOT / "chempeslib" / "core"
        ordered.extend(core_directory / name for name in socket_sources)
    unique = []
    seen = set()
    for path in ordered:
        resolved = path.resolve()
        if resolved not in seen:
            unique.append(path)
            seen.add(resolved)
    return tuple(unique)


def export_notices(source_paths: Sequence[Path]) -> str:
    """Render the project notices and the records accompanying the selected sources."""

    notice = (REPOSITORY_ROOT / "NOTICE").read_text(encoding="utf-8")
    documents = {notice: [Path("NOTICE")]}
    licenses = [Path("LICENSE"), Path("LICENSES/Apache-2.0.txt")]
    records = (path.with_suffix(".license") for path in source_paths)
    for record in dict.fromkeys(records):
        if not record.is_file():
            continue
        content = record.read_text(encoding="utf-8")
        documents.setdefault(content, []).append(record.relative_to(REPOSITORY_ROOT))
        for line in content.splitlines():
            if line.startswith("License-File:"):
                reference = Path(line.partition(":")[2].strip())
                if reference.parent != Path("LICENSES") or reference.suffix != ".txt":
                    raise ValueError("invalid license file in {}: {}".format(record, line))
                if not (REPOSITORY_ROOT / reference).is_file():
                    raise ValueError("{} references missing {}".format(record, reference))
                licenses.append(reference)
    for relative in dict.fromkeys(licenses):
        content = (REPOSITORY_ROOT / relative).read_text(encoding="utf-8")
        documents.setdefault(content, []).append(relative)

    sections = []
    for content, paths in documents.items():
        lines = ["! Notice from {}".format(path.as_posix()) for path in paths]
        lines.extend("! " + line if line else "!" for line in content.splitlines())
        sections.append("\n".join(lines))
    return "\n\n".join(sections)


def combined_source(
    source: SurfaceSource,
    include_validation: bool = False,
    include_socket_server: bool = False,
    atom_symbols: Optional[Sequence[str]] = None,
) -> str:
    """Return one dependency-first free-form source file for a PES."""

    paths = standalone_sources(
        source,
        include_validation,
        include_socket_server,
    )
    header = "! ChemPESLib standalone source for {}/{}.".format(
        source.system_name, source.surface_name
    )
    if not source.path.with_suffix(".license").is_file():
        header += (
            "\n! No separate license record is on file for this evaluator."
            "\n! See the source attribution and any component notices below."
        )
    sections = [header, export_notices(paths)]
    for path in paths:
        relative = path.relative_to(REPOSITORY_ROOT)
        sections.append("! Standalone source: {}\n{}".format(
            relative, path.read_text(encoding="utf-8").rstrip()
        ))
    if include_socket_server:
        sections.append(native_provider_registry(source, atom_symbols).rstrip())
        sections.append(native_server_program().rstrip())
    return "\n\n".join(sections) + "\n"


def native_provider_registry(
    source: SurfaceSource,
    atom_symbols: Optional[Sequence[str]] = None,
) -> str:
    """Return a generated registry adapter for one statically linked PES."""

    entry_point, signature, atom_count, state_count = surface_interface(source)
    record = get_surface_record(source.system_name, source.surface_name)
    symbols = resolve_atom_symbols(record, atom_symbols)
    if atom_symbols is not None and not record.variable_atom_count:
        system_module = importlib.import_module(f"chempeslib.{source.system_name}")
        native_order = getattr(system_module, "SURFACE_ATOM_SYMBOLS", {}).get(
            source.surface_name, getattr(system_module, "ATOM_SYMBOLS", None)
        )
        if native_order is not None and symbols != tuple(native_order):
            raise ValueError(f"{record.key} expects native atom order {','.join(native_order)}")
    if record.variable_atom_count and len(signature.split(",")) == 6:
        atom_count = len(symbols)
        if atom_count > 10000:
            raise ValueError("native PES work array supports at most 10000 atoms")
    if source.system_name == "WaterCluster" and (
        not 6 <= atom_count <= 3000 or symbols != ("O", "H", "H") * (atom_count // 3)
    ):
        raise ValueError("native CCpol23+ requires 2–1000 monomers in O,H,H order")
    if len(symbols) != atom_count:
        raise ValueError(
            "native socket export requires {} atom symbols, found {}".format(
                atom_count,
                len(symbols),
            )
        )
    symbol_values = ", &\n            & ".join(
        ", ".join("'{}'".format(symbol) for symbol in symbols[start:start+12])
        for start in range(0, len(symbols), 12)
    )
    with source.path.open(encoding="utf-8", errors="replace") as evaluator:
        derivative_match = DERIVATIVE_PATTERN.search(evaluator.read(5000))
    # Legacy headers can omit implemented derivatives. Newer headers also count numerical gradients.
    native_gradient = record.analytic_gradient or (
        derivative_match is not None and int(derivative_match.group(1)) >= 1
    )
    gradient = ".true." if entry_point == "pes" and native_gradient else ".false."
    diabatic_gradient = ".true." if entry_point == "dpem" and native_gradient else ".false."
    coupling = ".true." if entry_point == "pes" and record.nonadiabatic_coupling else ".false."
    diabatic = ".true." if entry_point == "dpem" else ".false."
    interface = evaluator_interface(entry_point, signature)
    species_counts = tuple(
        symbols.count(symbol)
        for symbol in species_symbols(signature, len(signature.split(",")))
    )
    body = native_evaluator_body(
        entry_point,
        signature,
        species_counts,
    )
    return """\
!> @brief Register {system}/{surface} with the native CHEMPESLIB provider contract.
module chempeslib_generated_provider_registry
    use chempeslib_contract, only: pes_metadata_t, pes_request_t, pes_result_t
    use chempeslib_kinds, only: wp
    use chempeslib_provider_registry, only: pes_provider_evaluator, pes_provider_t
    use chempeslib_status, only: chempeslib_status_t
    use chempeslib_units, only: bohr_to_angstrom, electronvolt_to_hartree, &
        ev_per_angstrom_to_hartree_per_bohr
    implicit none
    private
    integer, parameter :: natoms  = {atom_count}
    integer, parameter :: nstates = {state_count}
    public :: create_registered_provider

    contains

    !> @brief Bind the generated PES metadata and normalized evaluator.
    subroutine create_registered_provider( provider, status )
        type(pes_provider_t), intent(out)        :: provider
        type(chempeslib_status_t), intent(inout)  :: status
        type(pes_metadata_t)                     :: metadata
        procedure(pes_provider_evaluator), pointer :: evaluator
        metadata%system_name                        = '{system}'
        metadata%surface_name                       = '{surface}'
        metadata%state_count                        = nstates
        metadata%capabilities%gradient              = {gradient}
        metadata%capabilities%nonadiabatic_coupling = {coupling}
        metadata%capabilities%diabatic_matrix       = {diabatic}
        metadata%capabilities%diabatic_gradient     = {diabatic_gradient}
        allocate(metadata%atom_symbols(natoms))
        metadata%atom_symbols = [character(len=3) :: {symbol_values}]
        evaluator => evaluate_registered_surface
        call provider%bind(metadata, evaluator, status)
    end subroutine create_registered_provider

    !> @brief Evaluate the registered historical entry point in atomic units.
    subroutine evaluate_registered_surface( coordinates, request, result, status )
        real(wp), intent(in)                    :: coordinates(:,:)
        type(pes_request_t), intent(in)         :: request
        type(pes_result_t), intent(inout)       :: result
        type(chempeslib_status_t), intent(inout) :: status
        real(wp)                                :: coordinates_angstrom(natoms,3)
{interface}
{body}
    end subroutine evaluate_registered_surface
end module chempeslib_generated_provider_registry
""".format(
        system=source.system_name,
        surface=source.surface_name,
        atom_count=atom_count,
        state_count=state_count,
        gradient=gradient,
        diabatic_gradient=diabatic_gradient,
        coupling=coupling,
        diabatic=diabatic,
        symbol_values=symbol_values,
        interface=interface,
        body=body,
    )


def species_symbols(signature: str, argument_count: int) -> tuple[str, ...]:
    """Infer variable-composition element symbols from legacy count names."""

    if argument_count not in {8, 9} or not signature.startswith("xyz,"):
        return ()
    symbols = []
    for name in signature.split(",")[1:-5]:
        token = name[1:] if name.startswith("n") else name
        symbols.append(token[:1].upper() + token[1:].lower())
    return tuple(symbols)


def native_evaluator_body(
    entry_point: str,
    signature: str,
    species_counts: Sequence[int] = (),
) -> str:
    """Return the normalized allocation, legacy call, and unit conversion."""

    arguments = signature.split(",")
    derivative_order = "merge(1, 0, request%gradient)"
    if entry_point == "pes":
        derivative_order = (
            "merge(2, merge(1, 0, request%gradient), "
            "request%nonadiabatic_coupling)"
        )
        declarations = """\
        real(wp) :: energy_ev(nstates), gradient_ev(nstates,natoms,3)
        real(wp) :: coupling_per_angstrom(nstates,nstates,natoms,3)
        integer  :: derivative_order"""
        if len(arguments) == 5:
            call = "call pes(coordinates_angstrom, derivative_order, energy_ev, gradient_ev, coupling_per_angstrom)"
        elif len(arguments) == 6 and arguments[2] == "path":
            declarations += "\n        character(len=*), parameter :: data_path = ''"
            call = (
                "call pes(coordinates_angstrom, derivative_order, data_path, "
                "energy_ev, gradient_ev, coupling_per_angstrom)"
            )
        elif len(arguments) == 6:
            declarations += "\n        real(wp), allocatable :: workspace(:,:)"
            call = (
                "allocate(workspace(10000,3)); workspace = 0.0_wp\n"
                "        workspace(1:natoms,:) = coordinates_angstrom\n"
                "        call pes(workspace, natoms, derivative_order, energy_ev, "
                "gradient_ev, coupling_per_angstrom)"
            )
        elif len(arguments) in {8, 9}:
            if len(species_counts) != len(arguments)-6:
                raise ValueError(
                    "could not infer variable-composition counts for {}".format(
                        signature
                    )
                )
            declarations += "\n        real(wp), allocatable :: workspace(:,:)"
            counts = ", ".join(str(value) for value in species_counts)
            call = (
                "allocate(workspace(10000,3)); workspace = 0.0_wp\n"
                "        workspace(1:natoms,:) = coordinates_angstrom\n"
                "        call pes(workspace, {}, natoms, derivative_order, energy_ev, "
                "gradient_ev, coupling_per_angstrom)".format(counts)
            )
        else:
            raise ValueError(
                "native socket export does not yet support {}({})".format(
                    entry_point,
                    signature,
                )
            )
        return """\
{declarations}
        if( status%failed() ) return
        coordinates_angstrom = coordinates*bohr_to_angstrom
        derivative_order = {derivative_order}
        {call}
        allocate(result%energy(nstates))
        result%energy = energy_ev*electronvolt_to_hartree
        if( request%gradient )then
            allocate(result%gradient(nstates,natoms,3))
            result%gradient = gradient_ev*ev_per_angstrom_to_hartree_per_bohr
        endif
        if( request%nonadiabatic_coupling )then
            allocate(result%nonadiabatic_coupling(nstates,nstates,natoms,3))
            result%nonadiabatic_coupling = coupling_per_angstrom*bohr_to_angstrom
        endif""".format(
            declarations=declarations,
            derivative_order=derivative_order,
            call=call,
        )
    if entry_point == "dpem" and len(arguments) == 4:
        return """\
        real(wp) :: matrix_ev(nstates,nstates)
        real(wp) :: gradient_ev(nstates,nstates,natoms,3)
        integer  :: derivative_order
        if( status%failed() ) return
        coordinates_angstrom = coordinates*bohr_to_angstrom
        derivative_order = {derivative_order}
        call dpem(coordinates_angstrom, derivative_order, matrix_ev, gradient_ev)
        allocate(result%diabatic_matrix(nstates,nstates))
        result%diabatic_matrix = matrix_ev*electronvolt_to_hartree
        if( request%gradient )then
            allocate(result%diabatic_gradient(nstates,nstates,natoms,3))
            result%diabatic_gradient = gradient_ev*ev_per_angstrom_to_hartree_per_bohr
        endif""".format(derivative_order=derivative_order)
    if entry_point == "dpem" and len(arguments) == 8:
        return """\
        real(wp) :: energy_ev(nstates), gradient_ev(nstates,natoms,3)
        real(wp) :: coupling_per_angstrom(nstates,nstates,natoms,3)
        real(wp) :: transform(nstates,nstates), matrix_ev(nstates,nstates)
        real(wp) :: matrix_gradient_ev(nstates,nstates,natoms,3)
        integer  :: derivative_order
        if( status%failed() ) return
        coordinates_angstrom = coordinates*bohr_to_angstrom
        derivative_order = {derivative_order}
        call dpem(coordinates_angstrom, derivative_order, energy_ev, gradient_ev, &
            coupling_per_angstrom, transform, matrix_ev, matrix_gradient_ev)
        allocate(result%diabatic_matrix(nstates,nstates))
        result%diabatic_matrix = matrix_ev*electronvolt_to_hartree
        if( request%gradient )then
            allocate(result%diabatic_gradient(nstates,nstates,natoms,3))
            result%diabatic_gradient = matrix_gradient_ev*ev_per_angstrom_to_hartree_per_bohr
        endif""".format(derivative_order=derivative_order)
    raise ValueError(
        "native socket export does not yet support {}({})".format(
            entry_point,
            signature,
        )
    )


def native_server_program() -> str:
    """Return a small native TCP listener for the generated provider."""

    return """\
!> @brief Serve the statically linked PES through ChemPESLib protocol version 2.
program chempeslib_native_socket_server
    use chempeslib_generated_provider_registry, only: create_registered_provider
    use chempeslib_provider_registry, only: pes_provider_t
    use chempeslib_socket_server, only: serve_native_provider
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    type(pes_provider_t)       :: provider
    type(chempeslib_status_t)   :: status
    character(len=64)          :: argument
    character(len=128)         :: host
    integer                    :: maximum_clients, port
    host = '127.0.0.1'
    port = 8021
    maximum_clients = huge(maximum_clients)
    if( command_argument_count() >= 1 ) call get_command_argument(1, host)
    if( command_argument_count() >= 2 )then
        call get_command_argument(2, argument)
        read(argument, *) port
    endif
    if( command_argument_count() >= 3 )then
        call get_command_argument(3, argument)
        read(argument, *) maximum_clients
    endif
    call create_registered_provider(provider, status)
    call serve_native_provider(provider, trim(host), port, status, maximum_clients)
    if( status%failed() )then
        write(*, '(a)') trim(status%message)
        error stop 1
    endif
end program chempeslib_native_socket_server
"""


def evaluator_body(entry_point: str, signature: str) -> str:
    """Return declarations and a call for the historical public interface."""

    arguments = signature.split(",")
    if entry_point == "pes" and len(arguments) == 5:
        return """\
        real(wp) :: energy(nstates), gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        call pes( coordinates, 0, energy, gradient, coupling )
        values = energy"""
    if entry_point == "pes" and len(arguments) == 6 and arguments[2] == "path":
        return """\
        real(wp) :: energy(nstates), gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        call pes( coordinates, 0, data_path, energy, gradient, coupling )
        values = energy"""
    if entry_point == "pes" and len(arguments) == 6:
        return """\
        real(wp) :: workspace(10000,3), energy(nstates)
        real(wp) :: gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        workspace = 0.0_wp; workspace(1:natoms,:) = coordinates
        call pes( workspace, natoms, 0, energy, gradient, coupling )
        values = energy"""
    if entry_point == "pes" and len(arguments) == 8:
        return """\
        real(wp) :: workspace(10000,3), energy(nstates)
        real(wp) :: gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        workspace = 0.0_wp; workspace(1:natoms,:) = coordinates
        call pes( workspace, 1, 2, natoms, 0, energy, gradient, coupling )
        values = energy"""
    if entry_point == "pes" and len(arguments) == 9:
        return """\
        real(wp) :: workspace(10000,3), energy(nstates)
        real(wp) :: gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        workspace = 0.0_wp; workspace(1:natoms,:) = coordinates
        call pes( workspace, 1, 1, 1, natoms, 0, energy, gradient, coupling )
        values = energy"""
    if entry_point == "dpem" and len(arguments) == 4:
        return """\
        real(wp) :: matrix(nstates,nstates)
        real(wp) :: matrix_gradient(nstates,nstates,natoms,3)
        call dpem( coordinates, 0, matrix, matrix_gradient )
        values = reshape(matrix, [nvalues])"""
    if entry_point == "dpem" and len(arguments) == 8:
        return """\
        real(wp) :: energy(nstates), gradient(nstates,natoms,3)
        real(wp) :: coupling(nstates,nstates,natoms,3)
        real(wp) :: transform(nstates,nstates), matrix(nstates,nstates)
        real(wp) :: matrix_gradient(nstates,nstates,natoms,3)
        call dpem( coordinates, 0, energy, gradient, coupling, transform, matrix, matrix_gradient )
        values = reshape(matrix, [nvalues])"""
    raise ValueError("unsupported standalone interface: {}({})".format(
        entry_point, signature
    ))


def evaluator_interface(entry_point: str, signature: str) -> str:
    """Return an explicit interface for the exported external evaluator."""

    arguments = signature.split(",")
    if entry_point == "pes" and len(arguments) == 5:
        return """\
        interface
            subroutine pes( x, igrad, energy, gradient, coupling )
                import :: wp, natoms, nstates
                integer, intent(in)   :: igrad
                real(wp), intent(in)  :: x(natoms,3)
                real(wp), intent(out) :: energy(nstates), gradient(nstates,natoms,3)
                real(wp), intent(out) :: coupling(nstates,nstates,natoms,3)
            end subroutine pes
        end interface"""
    if entry_point == "pes" and len(arguments) == 6 and arguments[2] == "path":
        return """\
        interface
            subroutine pes( x, igrad, path, energy, gradient, coupling )
                import :: wp, natoms, nstates
                integer, intent(in)          :: igrad
                real(wp), intent(in)         :: x(natoms,3)
                character(len=*), intent(in) :: path
                real(wp), intent(out)        :: energy(nstates), gradient(nstates,natoms,3)
                real(wp), intent(out)        :: coupling(nstates,nstates,natoms,3)
            end subroutine pes
        end interface"""
    if entry_point == "pes" and len(arguments) == 6:
        return """\
        interface
            subroutine pes( workspace, atom_count, igrad, energy, gradient, coupling )
                import :: wp, natoms, nstates
                integer, intent(in)   :: atom_count, igrad
                real(wp), intent(in)  :: workspace(10000,3)
                real(wp), intent(out) :: energy(nstates), gradient(nstates,natoms,3)
                real(wp), intent(out) :: coupling(nstates,nstates,natoms,3)
            end subroutine pes
        end interface"""
    if entry_point == "pes" and len(arguments) in {8, 9}:
        species_arguments = len(arguments)-6
        species_names = ["species_{}".format(index) for index in range(1, species_arguments+1)]
        names = ", ".join(species_names)
        return """\
        interface
            subroutine pes( workspace, {names}, atom_count, igrad, energy, gradient, coupling )
                import :: wp, natoms, nstates
                integer, intent(in)   :: {names}, atom_count, igrad
                real(wp), intent(in)  :: workspace(10000,3)
                real(wp), intent(out) :: energy(nstates), gradient(nstates,natoms,3)
                real(wp), intent(out) :: coupling(nstates,nstates,natoms,3)
            end subroutine pes
        end interface""".format(names=names)
    if entry_point == "dpem" and len(arguments) == 4:
        return """\
        interface
            subroutine dpem( x, igrad, matrix, matrix_gradient )
                import :: wp, natoms, nstates
                integer, intent(in)   :: igrad
                real(wp), intent(in)  :: x(natoms,3)
                real(wp), intent(out) :: matrix(nstates,nstates)
                real(wp), intent(out) :: matrix_gradient(nstates,nstates,natoms,3)
            end subroutine dpem
        end interface"""
    if entry_point == "dpem" and len(arguments) == 8:
        return """\
        interface
            subroutine dpem( x, igrad, energy, gradient, coupling, transform, matrix, matrix_gradient )
                import :: wp, natoms, nstates
                integer, intent(in)   :: igrad
                real(wp), intent(in)  :: x(natoms,3)
                real(wp)              :: energy(nstates), gradient(nstates,natoms,3)
                real(wp)              :: coupling(nstates,nstates,natoms,3)
                real(wp)              :: transform(nstates,nstates)
                real(wp), intent(out) :: matrix(nstates,nstates)
                real(wp), intent(out) :: matrix_gradient(nstates,nstates,natoms,3)
            end subroutine dpem
        end interface"""
    raise ValueError("unsupported standalone interface: {}({})".format(
        entry_point, signature
    ))


def example_driver(
    source: SurfaceSource,
    geometry_count: int,
    difference_step: float,
) -> str:
    """Return a program reporting values and finite-difference derivatives."""

    entry_point, signature, atom_count, state_count = surface_interface(source)
    value_count = state_count if entry_point == "pes" else state_count*state_count
    path_argument = "path" in signature.split(",")
    geometry_blocks = []
    for geometry_index in range(1, geometry_count + 1):
        reference_index = (
            (geometry_index-1) % REGRESSION_GEOMETRY_COUNT
        )+1
        geometry_blocks.append(
            "    coordinates = 0.0_wp\n{}\n"
            "    call report_geometry({}, coordinates)".format(
                assignments(
                    atom_count,
                    reference_index,
                    "coordinates",
                    system_name=SURFACE_GEOMETRY_SYSTEMS.get((source.system_name, source.surface_name), source.system_name),
                ),
                geometry_index,
            )
        )
    data_declaration = "    character(len=1024) :: data_path\n" if path_argument else ""
    data_setup = ""
    if path_argument:
        data_setup = """\
    data_path = '.'
    if( command_argument_count() >= 1 ) call get_command_argument(1, data_path)
    if( len_trim(data_path) > 0 )then
        if( data_path(len_trim(data_path):len_trim(data_path)) /= '/' ) data_path = trim(data_path)//'/'
    endif
"""
    value_label = "energy" if entry_point == "pes" else "diabatic_matrix_element"
    return """\
! ChemPESLib example for {system}/{surface}.
! The companion {surface}_standalone.f90 includes the PES and dependency notices.

{notices}

program chempeslib_standalone_example
    use chempeslib_finite_difference, only: central_finite_difference
    use chempeslib_kinds,             only: wp
    use chempeslib_status,            only: chempeslib_status_t
    implicit none
    integer, parameter :: natoms  = {atom_count}
    integer, parameter :: nstates = {state_count}
    integer, parameter :: nvalues = {value_count}
    real(wp), parameter :: difference_step = {difference_step:.17e}_wp
    real(wp)            :: coordinates(natoms,3)
{data_declaration}{data_setup}{geometry_blocks}
    contains
    subroutine evaluate_values( coordinates, values, status )
        implicit none
        real(wp), intent(in)                    :: coordinates(:,:)
        real(wp), intent(out)                   :: values(:)
        type(chempeslib_status_t), intent(inout) :: status
{evaluator_interface}
{evaluator_body}
        if( status%failed() ) values = 0.0_wp
    end subroutine evaluate_values

    subroutine report_geometry( geometry_index, coordinates )
        implicit none
        integer, intent(in)                    :: geometry_index
        real(wp), intent(in)                   :: coordinates(natoms,3)
        real(wp)                               :: base(nvalues)
        real(wp), allocatable                  :: numerical_gradient(:,:)
        real(wp), allocatable                  :: numerical_hessian(:,:,:)
        type(chempeslib_status_t)               :: status
        integer                                :: coordinate_i, coordinate_j, value_index
        allocate(numerical_gradient(nvalues,3*natoms), numerical_hessian(nvalues,3*natoms,3*natoms))
        call central_finite_difference(evaluate_values, coordinates, difference_step, base, numerical_gradient, &
            numerical_hessian, status)
        if( status%failed() )then
            write(*,'(A,1X,I0,2A)') 'geometry', geometry_index, ' failed: ', trim(status%message)
            return
        endif
        write(*,'(A,1X,I0)') 'geometry', geometry_index
        do value_index=1, nvalues
            write(*,'(A,1X,I0,1X,ES26.17E3)') '{value_label}', value_index, base(value_index)
            do coordinate_i=1, 3*natoms
                write(*,'(A,2(1X,I0),1X,ES26.17E3)') &
                    'numerical_gradient', value_index, coordinate_i, numerical_gradient(value_index,coordinate_i)
                do coordinate_j=1, 3*natoms
                    write(*,'(A,3(1X,I0),1X,ES26.17E3)') 'numerical_hessian', value_index, coordinate_i, &
                        coordinate_j, numerical_hessian(value_index,coordinate_i,coordinate_j)
                enddo
            enddo
        enddo
    end subroutine report_geometry
end program chempeslib_standalone_example
""".format(
        system=source.system_name,
        surface=source.surface_name,
        notices=export_notices((source.path,)),
        atom_count=atom_count,
        state_count=state_count,
        value_count=value_count,
        difference_step=difference_step,
        data_declaration=data_declaration,
        data_setup=data_setup,
        geometry_blocks="\n".join(geometry_blocks),
        evaluator_interface=evaluator_interface(entry_point, signature),
        evaluator_body=evaluator_body(entry_point, signature),
        value_label=value_label,
    )


def export_surface(
    source: SurfaceSource,
    output_directory: Path,
    with_driver: bool,
    geometry_count: int,
    difference_step: float,
    with_socket_server: bool = False,
    atom_symbols: Optional[Sequence[str]] = None,
) -> tuple[Path, ...]:
    """Write the requested standalone artifacts and return their paths."""

    output_directory.mkdir(parents=True, exist_ok=True)
    source_output = output_directory / (source.surface_name + "_standalone.f90")
    source_output.write_text(combined_source(
        source,
        include_validation=with_driver,
        include_socket_server=with_socket_server,
        atom_symbols=atom_symbols,
    ), encoding="utf-8")
    outputs = [source_output]
    if with_driver:
        driver_output = output_directory / (source.surface_name + "_example.f90")
        driver_output.write_text(example_driver(
            source, geometry_count, difference_step
        ), encoding="utf-8")
        outputs.append(driver_output)
    return tuple(outputs)


def main() -> int:
    """Run the standalone exporter."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--surface", required=True)
    parser.add_argument("--output", type=Path, default=Path("standalone"))
    parser.add_argument("--with-driver", action="store_true")
    parser.add_argument("--with-socket-server", action="store_true")
    parser.add_argument(
        "--atoms",
        help="comma-separated atom symbols for variable-composition systems",
    )
    parser.add_argument("--geometries", type=int, default=2)
    parser.add_argument("--difference-step", type=float, default=1.0e-3)
    args = parser.parse_args()
    if args.geometries < 1:
        parser.error("--geometries must be positive")
    if args.difference_step <= 0.0:
        parser.error("--difference-step must be positive")
    try:
        source = select_surface(args.surface)
        atom_symbols = None
        if args.atoms is not None:
            atom_symbols = tuple(
                symbol.strip()
                for symbol in args.atoms.split(",")
                if symbol.strip()
            )
            if not atom_symbols:
                parser.error("--atoms must contain at least one symbol")
        outputs = export_surface(
            source,
            args.output,
            args.with_driver,
            args.geometries,
            args.difference_step,
            args.with_socket_server,
            atom_symbols,
        )
    except ValueError as error:
        parser.error(str(error))
    for output in outputs:
        print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
