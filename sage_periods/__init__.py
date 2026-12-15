r"""A SageMath package for computing D-finite equations of rational diagonals and period integrals"""

import importlib.metadata
__version__ = "0.2.0"

# Checks if ore_algebra is installed
import importlib.util

# Check if ore_algebra is installed
spec = importlib.util.find_spec("ore_algebra")
_is_ore_algebra_installed = spec is not None

# Prevents mac-only bug relating to worker spawning in probe_reduction_order.
# TODO: find a more elegant way to address this, later.
import platform
if platform.system() == 'Darwin':
    import sage.all


# Functions to be exported for users
from .picard_fuchs import (
    compute_homogenization,
    compute_prepared_fraction,
    compute_period_annihilator,
    compute_diagonal_annihilator
)

from .certificates import (PeriodCertificate,verify_certificate,get_certified_operator)

__all__ = [
    "compute_homogenization",
    "compute_prepared_fraction",
    "compute_period_annihilator",
    "compute_diagonal_annihilator",
    "PeriodCertificate",
    "verify_certificate",
    "get_certified_operator"
]

# TODO for v0.2.0 and beyond: Add "minimize", for a general series guessing routine, to the user-level API
