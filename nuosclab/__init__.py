from importlib.metadata import PackageNotFoundError, version

from .core import ExplorerConfig, ExplorerCurves, compute_curves
from .degeneracy import (
    EtauDegeneracyConfig,
    EtauDegeneracyMap,
    EtauProfileMap,
    compute_etau_degeneracy,
    compute_etau_profile,
)
from .engines import (
    ENGINE_REGISTRY,
    EngineCapabilities,
    EngineMetadata,
    EngineRegistry,
    NuFastEngine,
    NumpyReferenceEngine,
    NuprobeEngine,
    OscillationEngine,
    get_engine,
)
from .parameters import ParameterSet, parameter_sets, published
from .physics import NSIParams, PMNSParams, oscillation_probabilities, pmns_matrix
from .presets import DUNE, NOVA, PRESETS, T2K, ExperimentPreset
from .rust_engine import RustEngine, SterileParams
from .themes import (
    THEME_REGISTRY,
    AppTheme,
    get_theme,
    list_themes,
)

try:
    __version__ = version("nuosclab")
except PackageNotFoundError:  # pragma: no cover - source checkout without install
    __version__ = "1.1.0"

__all__ = [
    "__version__",
    "PMNSParams", "NSIParams", "oscillation_probabilities", "pmns_matrix",
    "ParameterSet", "parameter_sets", "published",
    "NOVA", "DUNE", "T2K", "PRESETS", "ExperimentPreset",
    "ExplorerConfig", "ExplorerCurves", "compute_curves",
    "EtauDegeneracyConfig", "EtauDegeneracyMap", "EtauProfileMap",
    "compute_etau_degeneracy", "compute_etau_profile",
    "ENGINE_REGISTRY", "EngineCapabilities", "EngineMetadata", "EngineRegistry",
    "NuFastEngine", "NuprobeEngine", "NumpyReferenceEngine", "OscillationEngine",
    "get_engine", "RustEngine", "SterileParams",
    "AppTheme", "THEME_REGISTRY", "get_theme", "list_themes",
]
