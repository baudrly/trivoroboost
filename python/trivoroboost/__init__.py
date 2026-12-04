"""Adaptive binning of Hi-C contact maps on the Delaunay graph of their non-empty pixels.

>>> import trivoroboost as tvb
>>> contacts = tvb.load("a.mcool", "b.hic", resolution=10_000, region="chr2L:1-5,000,000")
>>> result = tvb.bin(contacts, threshold=20, runs=20)
>>> image = result.raster(result.log2_ratio)        # 2-D float32 array
>>> table = tvb.to_frame(result)                    # pandas DataFrame, one row per non-empty pixel
"""

import numpy as np

from ._core import Contacts, Result, bin, describe, from_coo
from ._core import load as _load

__all__ = ["Contacts", "Result", "bin", "describe", "from_coo", "from_dense", "from_sparse", "load", "to_frame"]


def load(*paths, resolution=None, region=None, region2=None, bins=None, format=None, symmetric="auto"):
    """Read one map, or several maps of the same region, from files or URLs.

    Formats are detected: .cool, .mcool, .hic (local or http), 4DN .pairs, .bg2, HiC-Pro (pass the
    ``*_abs.bed`` table as ``bins``), sparse or dense text (optionally gzipped) and .npy.

    ``resolution`` is the bin size in base pairs (needed for .mcool, .hic and .pairs). ``region`` is
    ``"chrom"`` or ``"chrom:start-end"``; without it the whole genome is read. ``region2`` selects
    different columns, for a rectangular extract. ``format`` forces a text flavour (``"pairs"``,
    ``"bg2"`` or ``"matrix"``). ``symmetric`` is ``"auto"``, ``"yes"`` or ``"no"``.
    """
    return _load([str(p) for p in paths], resolution, region, region2, None if bins is None else str(bins), format, symmetric)


def from_sparse(*matrices, symmetric="auto"):
    """Contacts from SciPy sparse matrices of equal shape, one per map."""
    coo = [m.tocoo() for m in matrices]
    rows = np.concatenate([m.row for m in coo]).astype(np.uint32)
    cols = np.concatenate([m.col for m in coo]).astype(np.uint32)
    counts, start = [], 0
    for m in coo:
        channel = np.zeros(len(rows))
        channel[start : start + m.nnz] = m.data
        counts.append(channel)
        start += m.nnz
    return from_coo(rows, cols, counts, coo[0].shape, symmetric)


def from_dense(*matrices, symmetric="auto"):
    """Contacts from 2-D arrays of raw counts of equal shape, one per map."""
    arrays = [np.asarray(m, dtype=float) for m in matrices]
    rows, cols = np.nonzero(np.any([a > 0 for a in arrays], axis=0))
    return from_coo(rows.astype(np.uint32), cols.astype(np.uint32), [np.ascontiguousarray(a[rows, cols]) for a in arrays], arrays[0].shape, symmetric)


def to_frame(result):
    """The per-pixel results as a pandas DataFrame (genomic coordinates included when known)."""
    import pandas as pd

    c = result.contacts
    columns = {}
    if c.axes:
        (chrom1, start1, step1), (chrom2, start2, step2) = c.axes
        columns.update(chrom1=chrom1, start1=start1 + c.row.astype(np.int64) * step1, chrom2=chrom2, start2=start2 + c.col.astype(np.int64) * step2)
    columns.update(row=c.row, col=c.col, bin=result.labels)
    for name, counts, density in zip("ab", c.counts, result.density):
        columns[f"count_{name}"] = counts
        columns[f"density_{name}"] = density
    if len(c.counts) > 1:
        columns.update(log2_ratio=result.log2_ratio, log2_ratio_sd=result.log2_ratio_sd, z=result.z)
    columns["bin_area"] = result.bin_area
    return pd.DataFrame(columns)
