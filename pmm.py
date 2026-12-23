"""Local probability-matched mean (Ebert 2001; Clark 2017), fast enough for every product, window and hour.

The ensemble mean decides where precipitation falls; the amounts are replaced, rank for rank, by the pooled values of all
members in the surrounding region. Sorting 62 members around every point would take hours per run. Here each 2-degree tile
gets a histogram of the mean and of the pooled members over the ~14 degrees around it, the two are matched as cumulative
distributions, and each cell blends the maps of its four nearest tiles, so there are no seams.
"""
from __future__ import annotations
import numpy as np

TILE, REACH = 8, 3                                   # cells per tile side; tiles added on every side
EDGES = np.concatenate([[0.0], np.geomspace(1.0, 70000.0, 700)])          # storage counts (see shard.py)
LOG0, STEP = np.log(EDGES[1]), np.log(EDGES[2] / EDGES[1])
K = len(EDGES)


def _bin(v):
    """Index k with EDGES[k-1] < v <= EDGES[k] (0 for dry)."""
    out = np.zeros(v.shape, np.int64)
    wet = v >= 0.5
    out[wet] = np.clip(np.ceil((np.log(v[wet]) - LOG0) / STEP - 1e-6).astype(np.int64) + 1, 1, K - 1)
    return out


def _region_cdf(counts):
    """Tile histograms -> cumulative distribution over each tile's region."""
    ty, tx, _ = counts.shape
    s = np.zeros((ty + 1, tx + 1, K))
    s[1:, 1:] = counts.cumsum(0).cumsum(1)
    y0, y1 = np.clip(np.arange(ty) - REACH, 0, ty), np.clip(np.arange(ty) + REACH + 1, 0, ty)
    x0, x1 = np.clip(np.arange(tx) - REACH, 0, tx), np.clip(np.arange(tx) + REACH + 1, 0, tx)
    box = s[np.ix_(y1, x1)] - s[np.ix_(y0, x1)] - s[np.ix_(y1, x0)] + s[np.ix_(y0, x0)]
    c = box.cumsum(2)
    return c / c[:, :, -1:], c[:, :, -1]


class LocalPMM:
    def __init__(self, ny, nx):
        self.ny, self.nx = ny, nx
        self.ty, self.tx = -(-ny // TILE), -(-nx // TILE)
        self.tile = (np.arange(ny)[:, None] // TILE * self.tx + np.arange(nx)[None] // TILE).ravel()
        def corners(n, t):
            f = np.clip((np.arange(n) + 0.5) / TILE - 0.5, 0, t - 1)
            i = np.minimum(f.astype(int), max(t - 2, 0))
            return i, np.minimum(i + 1, t - 1), f - i
        self.y, self.x = corners(ny, self.ty), corners(nx, self.tx)

    def _hist(self, v):
        """v: (cells,) or (members, cells)."""
        b = _bin(v)
        return np.bincount((self.tile * K + b).ravel(), minlength=self.ty * self.tx * K).reshape(self.ty, self.tx, K)

    def __call__(self, members):
        """members: (n, ny * nx) counts -> matched field (ny, nx), counts."""
        mean = members.mean(0)
        if not (mean >= 0.5).any():
            return np.zeros((self.ny, self.nx))
        cm, n = _region_cdf(self._hist(mean))
        cp, _ = _region_cdf(self._hist(members))
        table = np.empty_like(cm)
        ramp = 1e-13 * np.arange(K)          # keeps the distribution strictly increasing where nothing falls in a bin
        for i in range(self.ty):
            for j in range(self.tx):
                used = np.flatnonzero(np.diff(cm[i, j], prepend=0) > 0.1 / n[i, j])          # bins that hold values of the mean
                p = np.minimum(cm[i, j, used], 1 - 0.37 / n[i, j])          # the average of the top block of an exponential tail
                q = np.interp(p, cp[i, j] + ramp, EDGES) * (p > cp[i, j, 0])
                table[i, j] = np.interp(np.arange(K), used, q)
        v = mean.reshape(self.ny, self.nx)
        f = np.where(v >= 1, (np.log(np.maximum(v, 1)) - LOG0) / STEP + 1, np.clip(v, 0, 1))
        k = np.minimum(f.astype(int), K - 2)
        w = f - k
        (y0, y1, wy), (x0, x1, wx) = self.y, self.x
        at = lambda y, x: table[y[:, None], x[None], k] * (1 - w) + table[y[:, None], x[None], k + 1] * w
        wy, wx = wy[:, None], wx[None]
        out = (at(y0, x0) * (1 - wx) + at(y0, x1) * wx) * (1 - wy) + (at(y1, x0) * (1 - wx) + at(y1, x1) * wx) * wy
        return np.where(v >= 0.5, out, 0)
