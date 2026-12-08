"""Potato launcher — mathematical potatoes: one shape formula, a law on its parameters, and the geometry on top.

>>> from potato_launcher import PotatoParams, generate
>>> potato = generate(PotatoParams.preset("russet", seed=7))
>>> potato.stats["poincare_hopf_sum"]
2
>>> generate(PotatoParams.preset("sumi", shape="reniform", seed=1)).stats["shape_class"]
'reniform'
"""

from .morphospace import SHAPES, Shape
from .potato import Eye, Potato, PotatoParams, generate
from .varieties import VARIETIES

__all__ = ["generate", "PotatoParams", "Potato", "Eye", "VARIETIES", "Shape", "SHAPES"]
__version__ = "0.1.0"
