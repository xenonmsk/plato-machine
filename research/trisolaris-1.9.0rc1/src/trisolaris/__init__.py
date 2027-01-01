"""Numerical generation of planar equal-mass brake orbit candidates.

Developed with AI assistance from Astra 6.2, Astra 6.3 and Sol 6.2.
"""

from ._native import BuildError, ConvergenceError
from .bootstrap import correct_seed
from .diagnostics import euler_seed, prepare_candidate, verify_orbit
from .generator import generate, search
from .seeds import analyze_seed, generate_from_seed

__all__ = [
    "BuildError",
    "ConvergenceError",
    "correct_seed",
    "generate",
    "search",
    "analyze_seed",
    "generate_from_seed",
    "verify_orbit",
    "prepare_candidate",
    "euler_seed",
]
