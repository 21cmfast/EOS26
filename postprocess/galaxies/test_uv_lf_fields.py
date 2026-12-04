"""Checks of the field counts of uv_luminosity_functions.py (numpy, scipy and astropy only, ~1 s).

    python postprocess/galaxies/test_uv_lf_fields.py
"""
import sys
from pathlib import Path

import numpy as np
from astropy import constants as const
from astropy import units as un
from astropy.cosmology import Planck18
from scipy.integrate import quad

sys.path.insert(1, str(Path(__file__).resolve().parent))
import uv_luminosity_functions as uvlf  # noqa: E402

EDGES = uvlf.FIELD_MUV_EDGES
NB = EDGES.size - 1


def main():
    # 1. field sizes: COSMOS-Web (0.54 deg^2) at z = 8, against the comoving distance integrated here
    side, depth = uvlf.field_size(0.54, 8.0, Planck18)
    hubble_distance = (const.c / Planck18.H0).to_value(un.Mpc)
    def distance(z):
        return hubble_distance * quad(lambda x: 1 / Planck18.efunc(x), 0, z)[0]
    print(f"COSMOS-Web at z = 8: {side:.1f}^2 x {depth:.1f} cMpc^3")
    assert abs(side / (distance(8.0) * np.radians(np.sqrt(0.54))) - 1) < 1e-4
    assert abs(depth / (distance(8.5) - distance(7.5)) - 1) < 1e-4

    # 2. galaxies at known positions: 8 x 8 x 3 fields of 120^2 x 300 cMpc^3 in a 1000 cMpc box
    box_len, side, depth = 1000.0, 120.0, 300.0
    pos = np.array([[130, 250, 610], [0, 0, 0], [959.9, 959.9, 899.9],  # in fields (1,2,2), (0,0,0), (7,7,2)
                    [130, 250, 610], [130, 250, 610], [130, 250, 610],  # same field, magnitudes outside the bins
                    [965, 10, 10], [10, 10, 905]], np.float32)          # beyond the tiled part of the box
    muv = np.array([-20.2, -24.0, -16.01, -24.01, -16.0, np.inf, -20, -20])
    n = uvlf.field_counts(pos, muv, side, depth, box_len)
    assert n.shape == (8, 8, 3, NB) and n.sum() == 3
    assert n[1, 2, 2, 7] == 1 and n[0, 0, 0, 0] == 1 and n[7, 7, 2, NB - 1] == 1  # -20.2 in [-20.5, -20)
    print("known positions: ok")

    # 3. uniform galaxies: every galaxy of the tiled part counted once, Poisson scatter between fields
    rng = np.random.default_rng(1)
    pos = rng.uniform(0, box_len, (2_000_000, 3)).astype(np.float32)
    muv = rng.uniform(-25, -15, pos.shape[0])
    n = uvlf.field_counts(pos, muv, side, depth, box_len)
    tiled = (pos[:, 0] < 960) & (pos[:, 1] < 960) & (pos[:, 2] < 900) & (muv >= EDGES[0]) & (muv < EDGES[-1])
    assert n.sum() == tiled.sum()
    per_field = n.reshape(-1, NB)
    expected = pos.shape[0] * side**2 * depth / box_len**3 * 0.5 / 10  # 0.5 mag of the 10 mag drawn
    mean, var = per_field.mean(0), per_field.var(0, ddof=1)
    print(f"uniform: mean {mean.mean():.1f} per field and bin (expected {expected:.1f}), var/mean {np.mean(var / mean):.2f}")
    assert np.all(np.abs(mean / expected - 1) < 4 / np.sqrt(expected * per_field.shape[0]))
    assert abs(np.mean(var / mean) - 1) < 0.1

    # 4. a field larger than the box: no fields
    n = uvlf.field_counts(pos, muv, 1200.0, depth, box_len)
    assert n.shape == (0, 0, 3, NB) and n.sum() == 0
    print("all checks passed")


if __name__ == "__main__":
    main()
