"""NEMO: Nonsense-mediated decay Escape MOdel (output column NMDNemo)."""
from .features import Structure, after_removal, load_structures, mutant_stop, ptc_features, stop_status  # noqa: F401
from .model import FEATURES, Nemo, load_open, nmdnemo  # noqa: F401

__version__ = "0.2.0"
