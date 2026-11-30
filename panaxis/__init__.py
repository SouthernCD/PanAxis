"""A reference-independent gene-level coordinate system for pangenomics."""

from .coordinates import GeneLocus, build_coordinates

__version__ = "0.1.0"
__all__ = ["GeneLocus", "build_coordinates"]
