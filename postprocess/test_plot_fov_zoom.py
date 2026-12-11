"""Tests of postprocess/plot_fov_zoom.py: python -m pytest postprocess/test_plot_fov_zoom.py"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_fov_zoom as pfz  # noqa: E402


def test_rect_plane_with_the_rsd_extension():
    """rect_plane gives the box plane that 21cmFAST's RectilinearLightconer.coeval_subselect takes for each released
    slice of a lightcone made on distances extended for the RSDs (tuesday's rsd_lightconer), whose index_offset stays
    at the released number of slices."""
    cell, n = 1.5, 64
    released = 9000.0 + cell * np.arange(100)  # more slices than planes: the planes wrap
    extended = 9000.0 + cell * np.arange(-5, 100 + pfz.RSD_FAR_SLICES)  # extended at both ends
    index_offset = len(released)  # kept by attrs.evolve
    box = np.arange(n)  # plane p of the box holds p

    def coeval_subselect(lcd):  # 21cmFAST 4.3 lightconers.py, RectilinearLightconer.coeval_subselect (pixels)
        lcidx = int(extended.max() / cell - lcd + 1)
        return box.take(-lcidx + index_offset, mode="wrap")

    planes = [pfz.rect_plane(released, k, cell, n) for k in range(len(released))]
    assert planes == [coeval_subselect(d / cell) for d in released]
    assert planes[50] == 47  # slice k shows plane k - 3, as measured on EOS26 (postprocess/sam_handoff/make_sets.py)
