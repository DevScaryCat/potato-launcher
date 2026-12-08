"""Cultivar-inspired presets.

Values are *inspired by* the look of common cultivar groups, not measured
data.  The macro fields are the mean point θ of the shape formula
(:class:`potato_launcher.morphospace.Shape`): ``width_ratio`` = W/L, ``flatness`` =
T/W, ``egg`` the Legendre P₁ coefficient, ``bend`` and ``twist`` total angles in
radians.  Every individual is a sample of the law around this mean.  Colours
are sRGB.
"""

from __future__ import annotations

VARIETIES: dict[str, dict] = {
    # long, blocky, russeted skin, many shallow eyes (Russet Burbank type)
    "russet": dict(
        length=118.0, width_ratio=0.56, flatness=0.84, bluntness=2.7, egg=0.05, spindle=0.04,
        bend=0.10, twist=0.12, grs_sigma=0.025, warp=0.03,
        lump_amp=0.009, undulation_amp=0.0022,
        n_eyes=15, eye_radius=0.016, eye_depth=0.0065, brow_height=0.0035, eye_elongation=1.6,
        skin_color=(0.55, 0.39, 0.26), skin_color2=(0.62, 0.46, 0.31), eye_color=(0.32, 0.21, 0.13),
        russet=1.0, russet_cell=2.4, russet_relief=0.07, lenticel_density=0.0, mottling=0.07,
    ),
    # round-oval, smooth yellow skin, pink eyes (Yukon Gold type)
    "yukon_gold": dict(
        length=86.0, width_ratio=0.84, flatness=0.83, bluntness=2.15, egg=0.07,
        bend=0.04, twist=0.08, grs_sigma=0.025,
        lump_amp=0.010, undulation_amp=0.0022,
        n_eyes=10, eye_radius=0.019, eye_depth=0.009, brow_height=0.0040, eye_elongation=1.5,
        skin_color=(0.85, 0.71, 0.45), skin_color2=(0.80, 0.64, 0.40), eye_color=(0.76, 0.42, 0.44),
        russet=0.30, russet_cell=3.0, russet_relief=0.03, lenticel_density=1.4, lenticel_color=(0.93, 0.83, 0.62),
        lenticel_strength=0.35, mottling=0.08,
    ),
    # round, red skin, slightly deeper eyes (Red Pontiac / Red Bliss type)
    "red": dict(
        length=78.0, width_ratio=0.88, flatness=0.89, bluntness=2.05, egg=0.04,
        bend=0.0, twist=0.06, grs_sigma=0.02, grs_index=4.5,
        lump_amp=0.010, undulation_amp=0.0018, micro_amp=0.0003,
        n_eyes=9, eye_radius=0.022, eye_depth=0.013, brow_height=0.0050, eye_elongation=1.4,
        skin_color=(0.58, 0.17, 0.18), skin_color2=(0.66, 0.23, 0.22), eye_color=(0.38, 0.08, 0.10),
        russet=0.0, lenticel_density=1.5, lenticel_color=(0.78, 0.52, 0.46), lenticel_strength=0.40, mottling=0.10,
    ),
    # deep purple skin (Purple Majesty type)
    "purple": dict(
        length=92.0, width_ratio=0.66, flatness=0.85, bluntness=2.3, egg=0.06,
        bend=0.06, twist=0.10, grs_sigma=0.025,
        lump_amp=0.010, undulation_amp=0.0022,
        n_eyes=11, eye_radius=0.019, eye_depth=0.010, brow_height=0.0042, eye_elongation=1.5,
        skin_color=(0.17, 0.08, 0.21), skin_color2=(0.24, 0.11, 0.27), eye_color=(0.10, 0.04, 0.10),
        russet=0.0, lenticel_density=1.4, lenticel_color=(0.45, 0.30, 0.40), lenticel_strength=0.45, mottling=0.10,
    ),
    # thin, curved, knobbly (fingerling type)
    "fingerling": dict(
        length=88.0, width_ratio=0.34, flatness=0.88, bluntness=2.2, egg=0.12,
        bend=0.40, sickle=0.25, twist=0.24, grs_sigma=0.03, warp=0.04,
        lump_amp=0.014, undulation_amp=0.003, knobbiness=0.45, knob_size=0.075,
        n_eyes=11, eye_radius=0.017, eye_depth=0.008, brow_height=0.0038, eye_elongation=1.3,
        skin_color=(0.80, 0.60, 0.38), skin_color2=(0.78, 0.50, 0.38), eye_color=(0.62, 0.36, 0.30),
        russet=0.2, russet_cell=2.6, russet_relief=0.03, lenticel_density=1.2, lenticel_color=(0.90, 0.78, 0.60),
        lenticel_strength=0.35, mottling=0.10,
    ),
    # 수미 (Superior) – the most widely grown cultivar in Korea: oval, light buff skin
    "sumi": dict(
        length=88.0, width_ratio=0.80, flatness=0.83, bluntness=2.2, egg=0.06,
        bend=0.04, twist=0.08, grs_sigma=0.025,
        lump_amp=0.010, undulation_amp=0.0022,
        n_eyes=10, eye_radius=0.018, eye_depth=0.0085, brow_height=0.0040, eye_elongation=1.5,
        skin_color=(0.86, 0.74, 0.54), skin_color2=(0.80, 0.67, 0.48), eye_color=(0.60, 0.45, 0.31),
        russet=0.40, russet_cell=2.8, russet_relief=0.035, lenticel_density=1.2, lenticel_color=(0.92, 0.84, 0.68),
        lenticel_strength=0.35, mottling=0.08,
    ),
}
