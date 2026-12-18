"""GPT-based continuous-adjoint differentiation and symplecticity checks."""

from .api import (
    AdjointResult, ForwardResult, GptRunError, check_symplectic, gradient,
    run_forward,
)
from .deck import (
    ConvertedDeck, DeckConversionError, SUPPORTED, convert_deck,
)
from .io import (
    Trajectory, read_gradient, read_state_jacobian, read_trajectory, write_seed,
)
from .symplectic import (
    SymplecticReport, check_from_arrays, check_jacobian_file, check_matrices,
    check_gdf_time_slices, fit_linear_map, metrics_for_matrix,
)

__all__ = [
    "AdjointResult", "ForwardResult", "GptRunError", "check_symplectic",
    "gradient", "run_forward", "ConvertedDeck", "DeckConversionError",
    "SUPPORTED", "convert_deck", "Trajectory", "read_gradient",
    "read_state_jacobian", "read_trajectory", "write_seed", "SymplecticReport",
    "check_from_arrays", "check_jacobian_file", "check_matrices",
    "check_gdf_time_slices", "fit_linear_map", "metrics_for_matrix",
]
