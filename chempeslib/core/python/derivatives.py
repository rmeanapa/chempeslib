"""Numerical derivative utilities for local and remote PES providers."""

from __future__ import annotations

from dataclasses import dataclass, replace
import math

import numpy as np

from .contract import (
    PESContractError,
    PESRequest,
    PESResult,
    PotentialEnergySurface,
    Representation,
    validate_coordinates,
)


@dataclass(frozen=True)
class NumericalHessianEvaluation:
    """Store a requested PES result and its Cartesian numerical Hessian."""

    result: PESResult
    hessian: np.ndarray


def evaluate_with_numerical_hessian(
    surface: PotentialEnergySurface,
    coordinates_bohr: np.ndarray,
    request: PESRequest,
    step_bohr: float = 1.0e-3,
) -> NumericalHessianEvaluation:
    """Evaluate a PES and differentiate its gradients by central differences."""

    if not math.isfinite(step_bohr) or step_bohr <= 0.0:
        raise PESContractError("step_bohr must be a positive finite value")
    coordinates = validate_coordinates(coordinates_bohr, surface.metadata)
    gradient_request = replace(
        request,
        gradient=True,
        nonadiabatic_coupling=False,
    )
    result_request = replace(request, gradient=True)
    result = surface.evaluate(coordinates, result_request)
    reference_gradient = _requested_gradient(result, request.representation)
    hessian = np.empty(
        reference_gradient.shape+coordinates.shape,
        dtype=np.float64,
    )
    for atom_index in range(coordinates.shape[0]):
        for direction_index in range(3):
            displaced_plus = coordinates.copy()
            displaced_minus = coordinates.copy()
            displaced_plus[atom_index, direction_index] += step_bohr
            displaced_minus[atom_index, direction_index] -= step_bohr
            plus = surface.evaluate(displaced_plus, gradient_request)
            minus = surface.evaluate(displaced_minus, gradient_request)
            hessian[..., atom_index, direction_index] = (
                _requested_gradient(plus, request.representation)
                - _requested_gradient(minus, request.representation)
            )/(2.0*step_bohr)
    coordinate_axis = reference_gradient.ndim-2
    leading_axes = tuple(range(coordinate_axis))
    transposed_axes = leading_axes+(
        coordinate_axis+2,
        coordinate_axis+3,
        coordinate_axis,
        coordinate_axis+1,
    )
    hessian = 0.5*(hessian+hessian.transpose(transposed_axes))
    return NumericalHessianEvaluation(result=result, hessian=hessian)


def _requested_gradient(
    result: PESResult,
    representation: Representation,
) -> np.ndarray:
    """Return the gradient array associated with an electronic representation."""

    if representation is Representation.ADIABATIC:
        if result.gradient is None:
            raise PESContractError("adiabatic gradient was not returned")
        return np.asarray(result.gradient, dtype=np.float64)
    if result.diabatic_gradient is None:
        raise PESContractError("diabatic gradient was not returned")
    return np.asarray(result.diabatic_gradient, dtype=np.float64)
