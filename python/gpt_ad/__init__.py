"""GPT-based continuous-adjoint/reverse-perturbation gradients and symplecticity checks."""

__version__ = "0.4.0"

from .api import (
    AdjointResult, ForwardResult, GptRunError, check_symplectic, gradient,
    run_forward,
)
from .config import Config, ConfigError, load_config
from .deck import (
    ConvertedDeck, DeckConversionError, FIELD_MAPS, RF_SUPPORTED,
    SPACE_CHARGE, SPACE_CHARGE_WEAK, STOCK_REVERSE_SPACE_CHARGE,
    SUPPORTED, convert_deck, expand_selectors,
)
from .io import (
    Trajectory, read_base_canonical, read_gradient, read_state_jacobian,
    read_trajectory, write_seed,
)
from .reverse import ReverseResult, gradient_reverse
from .symplectic import (
    SymplecticReport, check_from_arrays, check_jacobian_file, check_matrices,
    check_gdf_time_slices, fit_linear_map, metrics_for_matrix,
)

__all__ = [
    "__version__",
    "AdjointResult", "ForwardResult", "GptRunError", "check_symplectic",
    "gradient", "run_forward", "Config", "ConfigError", "load_config",
    "ConvertedDeck", "DeckConversionError", "SUPPORTED", "FIELD_MAPS",
    "SPACE_CHARGE", "SPACE_CHARGE_WEAK", "STOCK_REVERSE_SPACE_CHARGE",
    "RF_SUPPORTED", "convert_deck",
    "expand_selectors",
    "Trajectory", "read_gradient", "read_base_canonical",
    "read_state_jacobian", "read_trajectory", "write_seed", "SymplecticReport",
    "check_from_arrays", "check_jacobian_file", "check_matrices",
    "check_gdf_time_slices", "fit_linear_map", "metrics_for_matrix",
    "ReverseResult", "gradient_reverse",
]
