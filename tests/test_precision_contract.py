"""Tests for the centralized Fortran working-precision contract."""

import re
import unittest
from pathlib import Path


WORKING_PRECISION_CORE_SOURCES = (
    "chempeslib_atomic_elements.f90",
    "chempeslib_blas.f90",
    "chempeslib_contract.f90",
    "chempeslib_dispersion.f90",
    "chempeslib_dsyev.f90",
    "chempeslib_finite_difference.f90",
    "chempeslib_geometry.f90",
    "chempeslib_internal_coordinates.f90",
    "chempeslib_interpolation.f90",
    "chempeslib_linear_algebra.f90",
    "chempeslib_neural_network.f90",
    "chempeslib_polynomials.f90",
    "chempeslib_rkhs.f90",
    "chempeslib_legacy_coordinates.f90",
    "chempeslib_legacy_units.f90",
    "chempeslib_constants.f90",
    "chempeslib_units.f90",
)
WIRE_BINARY64_SOURCES = {
    "chempeslib_socket_server.f90",
    "chempeslib_socket_wire.f90",
}


class PrecisionContractTests( unittest.TestCase ):
    @classmethod
    def setUpClass( cls ) -> None:
        cls.repository = Path(__file__).resolve().parents[1]
        cls.core = cls.repository / "chempeslib" / "core"

    @staticmethod
    def executable_fortran( source: str ) -> str:
        """Return Fortran code with comments and character contents removed."""

        output = []
        quote = ""
        index = 0
        while index < len(source):
            character = source[index]
            if quote:
                if character == quote:
                    if index+1 < len(source) and source[index+1] == quote:
                        output.extend("  ")
                        index += 2
                        continue
                    quote = ""
                output.append("\n" if character == "\n" else " ")
            elif character in {"'", '"'}:
                quote = character
                output.append(" ")
            elif character == "!":
                while index < len(source) and source[index] != "\n":
                    output.append(" ")
                    index += 1
                continue
            else:
                output.append(character)
            index += 1
        return "".join(output)

    def test_working_precision_defaults_to_portable_double( self ) -> None:
        source = (self.core / "chempeslib_kinds.f90").read_text()
        self.assertRegex(
            source,
            r"integer, parameter, public :: dp\s*=\s*"
            r"selected_real_kind\(\s*15,\s*307\s*\)",
        )
        self.assertRegex(
            source,
            r"integer, parameter, public :: qp\s*=\s*"
            r"selected_real_kind\(\s*33,\s*4931\s*\)",
        )
        self.assertRegex(
            source,
            r"integer, parameter, public :: wp\s*=\s*dp",
        )

    def test_shared_numerical_core_uses_working_precision( self ) -> None:
        hard_wired_kind = re.compile(
            r"\bdouble\s+precision\b|\breal\s*\(\s*8\s*\)|"
            r"\breal\s*\(\s*real64\s*\)|_real64\b",
            flags=re.IGNORECASE,
        )
        for source_name in WORKING_PRECISION_CORE_SOURCES:
            with self.subTest(source=source_name):
                source = self.executable_fortran(
                    (self.core / source_name).read_text()
                )
                self.assertIn("wp", source)
                self.assertIsNone(hard_wired_kind.search(source))

    def test_catalog_uses_only_the_shared_working_precision( self ) -> None:
        hard_wired_precision = re.compile(
            r"\bdouble\s*precision|\breal\s*\*\s*8\b|"
            r"\breal\s*\(\s*(?:kind\s*=\s*)?8\s*\)|"
            r"\breal\s*\(\s*real64\s*\)|_real64\b|"
            r"\breal\s*\([^\n)]*,\s*(?:kind\s*=\s*)?8\s*\)|"
            r"(?<![A-Za-z0-9_])(?:\d+\.\d*|\.\d+|\d+)[dD][+-]?\d+|"
            r"(?<![A-Za-z0-9_])(?:\d+\.\d*|\.\d+|\d+)"
            r"(?:[eE][+-]?\d+)?_dp\b|"
            r"\b(?:dabs|dacos|dasin|datan2|datan|dcosh|dcos|dexp|"
            r"dlog10|dlog|dmax1|dmin1|dsin|dsqrt|dtanh|dtan|dble|"
            r"dcmplx)\s*\(",
            flags=re.IGNORECASE,
        )
        for source in sorted(self.repository.glob("chempeslib/**/*.f90")):
            if source == self.core / "chempeslib_kinds.f90":
                continue
            if source.parent == self.core and source.name in WIRE_BINARY64_SOURCES:
                continue
            if source.parent.name == "save":
                continue
            with self.subTest(source=str(source.relative_to(self.repository))):
                self.assertIsNone(
                    hard_wired_precision.search(self.executable_fortran(
                        source.read_text(errors="replace")
                    ))
                )

    def test_socket_protocol_uses_explicit_ieee_binary64_on_the_wire(
        self,
    ) -> None:
        forbidden_legacy_kind = re.compile(
            r"\bdouble\s*precision|\breal\s*\*\s*8\b|"
            r"\breal\s*\(\s*(?:kind\s*=\s*)?8\s*\)",
            flags=re.IGNORECASE,
        )
        for source_name in sorted(WIRE_BINARY64_SOURCES):
            with self.subTest(source=source_name):
                source = (self.core / source_name).read_text()
                executable = self.executable_fortran(source)
                self.assertIn("real64", executable)
                self.assertIsNone(forbidden_legacy_kind.search(executable))
        server = (self.core / "chempeslib_socket_server.f90").read_text()
        self.assertIn('"dtype":"float64"', server)

    def test_catalog_uses_shared_hartree_to_kilocalorie_conversion(
        self,
    ) -> None:
        legacy_conversion = re.compile(r"(?<![A-Za-z0-9_])627\.509\d*")
        for source in sorted(self.repository.glob("chempeslib/**/*.f90")):
            if source.parent == self.core:
                continue
            with self.subTest(source=str(source.relative_to(self.repository))):
                executable = self.executable_fortran(
                    source.read_text(errors="replace")
                )
                self.assertIsNone(legacy_conversion.search(executable))

    def test_internal_linear_algebra_uses_working_precision( self ) -> None:
        blas = (self.core / "chempeslib_blas.f90").read_text().lower()
        dsyev = (self.core / "chempeslib_dsyev.f90").read_text().lower()
        self.assertIn("real(wp)", blas)
        self.assertIn("real(wp)", dsyev)
        self.assertNotIn("double precision", self.executable_fortran(blas))
        self.assertNotIn("real(8)", self.executable_fortran(dsyev))


if __name__ == "__main__":
    unittest.main()
