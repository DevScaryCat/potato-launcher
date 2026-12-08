import numpy as np
import pytest

from potato_launcher import PotatoParams, generate
from potato_launcher.mesh import icosphere_hierarchy
from potato_launcher.random_fields import real_sph_harm

_POTATOES: dict = {}


def sphere(level=4):
    H = icosphere_hierarchy(level)
    return H.vertices[: H.counts[level]].copy(), H.faces[level]


@pytest.fixture(scope="session")
def lumpy():
    """A star-shaped surface with random low-degree harmonic lumps (level 4)."""
    U, F = sphere(4)
    rng = np.random.default_rng(42)
    Y = real_sph_harm(5, U)
    r = np.exp(0.15 * Y[:, 4:] @ rng.standard_normal(Y.shape[1] - 4))
    return U * r[:, None] * np.array([1.6, 1.0, 0.8]), F


def potato(variety="russet", seed=1, **kw):
    key = (variety, seed, tuple(sorted(kw.items())))
    if key not in _POTATOES:
        _POTATOES[key] = generate(PotatoParams.preset(variety, seed=seed, detail=5, **kw))
    return _POTATOES[key]
