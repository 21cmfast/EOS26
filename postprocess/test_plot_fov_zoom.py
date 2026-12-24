"""Tests of postprocess/plot_fov_zoom.py: python -m pytest postprocess/test_plot_fov_zoom.py"""
import sys
from pathlib import Path

import numpy as np
import pytest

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


def test_line_intensity_slab_from_its_own_lightcone(tmp_path, monkeypatch):
    """load_rect_slice reads cii_* quantities from the line-intensity lightcones (eos_lightcones.lim_out_dir). Their
    slices are at the distances of the main ones, with redshift labels ~1e-4 lower (21cmFAST interpolates them over
    each lightcone's range, z <= 15 there): the same slab is read. Above their last slice it stops."""
    import types

    import h5py
    from astropy import units

    cache = tmp_path / "EOS26_cache"
    inputs = types.SimpleNamespace(simulation_options=types.SimpleNamespace(cell_size=1.5 * units.Mpc),
                                   cosmo_params=types.SimpleNamespace(cosmo=None))
    run = types.SimpleNamespace(cache_dir=cache, tag="test", inputs=inputs)
    monkeypatch.setitem(sys.modules, "eos_boxes", types.SimpleNamespace(Run=lambda test: run))
    monkeypatch.setenv("EOS26_LIM_DIR", str(tmp_path / "lim"))
    dist, z = 7948.826 + 1.5 * np.arange(300), np.linspace(5.0, 9.0, 300)
    cii = "cii_brightness_deLooze14_with_rsds"

    def write(d, q, n, dz):  # slice k holds k
        d.mkdir(parents=True, exist_ok=True)
        with h5py.File(d / f"{q}.h5", "w") as f:
            f["lightcone"] = np.broadcast_to(np.arange(n, dtype=np.float32), (4, 4, n))
            f["lightcone_distances"], f["lightcone_redshifts"] = dist[:n], z[:n] + dz
            f.attrs["complete"] = True

    for q in ("neutral_fraction", "sfrd_acg", "density"):
        write(tmp_path / "main", q, 300, 0.0)
    write(tmp_path / "lim" / cache.name / "rect", cii, 200, -2.5e-4)

    def slab(k):
        a = types.SimpleNamespace(production=True, lightcone=str(tmp_path / "main"), what="figure", inset_bands=[cii],
                                  freq=pfz.NU21 / (1 + z[k]), slab=8, halos=None, save_slice=None)
        return pfz.load_rect_slice(a, ["neutral_fraction"]).fields

    fields = slab(150)
    assert np.all(fields[cii] == fields["neutral_fraction"]) and np.all(fields[cii] == 150.5)  # slices 147-154
    with pytest.raises(SystemExit, match="no slice at z"):
        slab(250)
