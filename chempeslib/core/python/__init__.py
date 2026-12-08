"""Python implementation of the shared CHEMPESLIB core."""

from .adapters import LegacyAdiabaticF2PyAdapter
from .contract import (
    PESCapabilities,
    PESContractError,
    PESMetadata,
    PESRequest,
    PESResult,
    PotentialEnergySurface,
    Representation,
)
from .derivatives import (
    NumericalHessianEvaluation,
    evaluate_with_numerical_hessian,
)
from .catalog import (
    CatalogSurfaceRecord,
    SurfaceCatalogError,
    get_surface_record,
    resolve_atom_symbols,
    surface_catalog,
)
from .ipi import IPIDriver, IPIProtocolError
from .geometry import reorder_geometry, reverse_order, reverse_order_dpem
from .mdi import MDIBridgeError, MDIEngine, initialize_mdi
from .providers import (
    CatalogPotentialEnergySurface,
    StateEvaluation,
    create_surface,
    evaluate_state,
)
from .registry import SurfaceSource, discover_surface_sources
from .runtime import LegacyRuntime, SurfaceRuntimeError

__all__ = [
    "LegacyAdiabaticF2PyAdapter",
    "LegacyRuntime",
    "CatalogPotentialEnergySurface",
    "CatalogSurfaceRecord",
    "IPIDriver",
    "IPIProtocolError",
    "MDIBridgeError",
    "MDIEngine",
    "NumericalHessianEvaluation",
    "PESCapabilities",
    "PESContractError",
    "PESMetadata",
    "PESRequest",
    "PESResult",
    "PotentialEnergySurface",
    "Representation",
    "SurfaceSource",
    "SurfaceRuntimeError",
    "StateEvaluation",
    "SurfaceCatalogError",
    "create_surface",
    "discover_surface_sources",
    "evaluate_state",
    "evaluate_with_numerical_hessian",
    "get_surface_record",
    "initialize_mdi",
    "reorder_geometry",
    "resolve_atom_symbols",
    "reverse_order",
    "reverse_order_dpem",
    "surface_catalog",
]
