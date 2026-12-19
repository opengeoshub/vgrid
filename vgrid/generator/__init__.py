"""
Generator module for vgrid.

This module provides functions to generate discrete global grid systems (DGGS)
for various coordinate systems and geographic areas.
"""

# Main grid generation functions
from .h3gen import h3gen, h3gen_cli
from .s2gen import s2gen, s2gen_cli
from .a5gen import a5gen, a5gen_cli
from .rhealpixgen import rhealpixgen, rhealpixgen_cli
from .isea4tgen import isea4tgen, isea4tgen_cli
from .isea3hgen import isea3hgen, isea3hgen_cli
from .easegen import easegen, easegen_cli
from .dggridgen import dggridgen, dggridgen_cli
from .dggalgen import dggalgen, dggalgen_cli
from .qtmgen import qtmgen, qtmgen_cli
from .olcgen import olcgen, olcgen_cli
from .geohashgen import geohashgen, geohashgen_cli
from .georefgen import georefgen, georefgen_cli
from .mgrsgen import mgrsgen, mgrsgen_cli
from .tilecodegen import tilecodegen, tilecodegen_cli
from .quadkeygen import quadkeygen, quadkeygen_cli
from .maidenheadgen import maidenheadgen, maidenheadgen_cli
from .garsgen import garsgen, garsgen_cli
from .digipingen import digipingen, digipingen_cli

__all__ = [
    "h3gen",
    "h3gen_cli",
    "s2gen",
    "s2gen_cli",
    "a5gen",
    "a5gen_cli",
    "rhealpixgen",
    "rhealpixgen_cli",
    "isea4tgen",
    "isea4tgen_cli",
    "isea3hgen",
    "isea3hgen_cli",
    "easegen",
    "easegen_cli",
    "dggridgen",
    "dggridgen_cli",
    "dggalgen",
    "dggalgen_cli",
    "qtmgen",
    "qtmgen_cli",
    "olcgen",
    "olcgen_cli",
    "geohashgen",
    "geohashgen_cli",
    "georefgen",
    "georefgen_cli",
    "mgrsgen",
    "mgrsgen_cli",
    "tilecodegen",
    "tilecodegen_cli",
    "quadkeygen",
    "quadkeygen_cli",
    "maidenheadgen",
    "maidenheadgen_cli",
    "garsgen",
    "garsgen_cli",
    "digipingen",
    "digipingen_cli",
]
