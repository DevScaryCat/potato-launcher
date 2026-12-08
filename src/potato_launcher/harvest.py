"""Potatoes on their own: many individuals of the whole law, laid out on one table.

    seed_k ← (seed, k),   θ_k ~ μ_T = Σ_c π_c^{(T)} Π_* N_nat(θ_c, Σ),   skin_k ~ uniform

:func:`harvest` grows ``n`` potatoes with :meth:`PotatoParams.random`
through the whole pipeline (no class or cultivar is chosen by hand), and
:func:`lay_out` sets them in rows on the table z = 0, each in its stable
resting pose (docs/MATH.md §8), so one picture shows the variety the law
produces.  Every potato can be grown again alone from its seed:
``potato-launcher generate --random --seed <seed_k> --temperature <T> --detail <level>``.
"""

from __future__ import annotations

import math

import numpy as np

from .mesh import Mesh
from .potato import Potato, PotatoParams, generate

__all__ = ["seeds", "harvest", "lay_out"]


def seeds(seed: int, n: int) -> list[int]:
    """Independent 31-bit seeds for the potatoes of a harvest (``SeedSequence([seed, k])``)."""
    return [int(np.random.SeedSequence([int(seed), k]).generate_state(1)[0] >> 1) for k in range(n)]


def harvest(n: int, seed: int = 0, temperature: float = math.inf, spread: float = 1.0, detail: int = 6,
            log=None, **overrides) -> list[Potato]:
    """``n`` potatoes drawn from the whole law; ``overrides`` go to every :class:`PotatoParams`."""
    kw = dict(conformal_uv=False, analysis=False)
    kw.update(overrides)
    out = []
    for k, s in enumerate(seeds(seed, n)):
        pot = generate(PotatoParams.random(s, temperature=temperature, spread=spread, detail=detail, **kw))
        out.append(pot)
        if log:
            log(pot, k)
    return out


def lay_out(meshes: list[Mesh], columns: int | None = None, gap: float = 0.22) -> list[Mesh]:
    """Rows of ``columns`` on the table: translated copies of meshes that rest on z = 0, centred in x and y.

    The cells of a row are as wide as the longest tuber of the whole harvest
    and as deep as the widest of that row, plus ``gap`` times the mean
    length; a short last row is centred.  Translations only, so each tuber
    keeps its resting pose and the boxes of different tubers never overlap.
    """
    n = len(meshes)
    if n == 0:
        return []
    columns = columns or max(1, round(math.sqrt(1.6 * n)))
    lo = np.array([m.vertices.min(0) for m in meshes])
    hi = np.array([m.vertices.max(0) for m in meshes])
    ext = hi - lo
    pad = gap * float(ext[:, 0].mean())
    cw = float(ext[:, 0].max()) + pad
    rows = [list(range(i, min(n, i + columns))) for i in range(0, n, columns)]
    depth = [float(ext[r, 1].max()) + pad for r in rows]
    y0 = 0.5 * sum(depth)
    out: list[Mesh] = [None] * n                                   # type: ignore[list-item]
    for r, row in enumerate(rows):
        yc = y0 - sum(depth[:r]) - 0.5 * depth[r]                   # the first row is the farthest
        for j, i in enumerate(row):
            xc = (j - 0.5 * (len(row) - 1)) * cw
            shift = np.array([xc, yc, 0.0]) - np.array([0.5 * (lo[i, 0] + hi[i, 0]), 0.5 * (lo[i, 1] + hi[i, 1]),
                                                         lo[i, 2]])
            m = meshes[i]
            out[i] = Mesh(m.vertices + shift, m.faces, m.colors, name=m.name, material=m.material)
    return out
