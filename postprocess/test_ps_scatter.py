"""Checks of ps_scatter.py: a brute-force estimator, the mean signal along the line of sight, Gaussian fields."""
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ps_scatter as ps  # noqa: E402

rng = np.random.default_rng(1)
cell = 1.5


def grf(shape, slope=-2.0, amp=100.0):
    kx = [2 * np.pi * np.fft.fftfreq(n, d=cell) for n in shape[:2]]
    kz = 2 * np.pi * np.fft.rfftfreq(shape[2], d=cell)
    k = np.sqrt(kx[0][:, None, None] ** 2 + kx[1][None, :, None] ** 2 + kz[None, None, :] ** 2)
    pk = np.where(k > 0, amp * np.maximum(k, 1e-3) ** slope, 0)
    w = rng.normal(size=shape)
    return np.fft.irfftn(np.fft.rfftn(w) * np.sqrt(pk), s=shape, axes=(0, 1, 2)).astype(np.float32)


def brute_force(f, edges, e_perp, e_par):
    """Delta^2 per |k| and (k_perp, k_par) bin from the full FFT, modes with any k_i = 0 left out."""
    nt, _, nl = f.shape
    F = np.fft.fftn(f.astype(np.float64))
    kt, kl = 2 * np.pi * np.fft.fftfreq(nt, d=cell), 2 * np.pi * np.fft.fftfreq(nl, d=cell)
    KX, KY, KZ = np.meshgrid(kt, kt, kl, indexing="ij")
    keep = (KX != 0) & (KY != 0) & (KZ != 0)
    k, kp, kq = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2), np.sqrt(KX ** 2 + KY ** 2), np.abs(KZ)
    d = k ** 3 * np.abs(F) ** 2 * cell ** 6 / (2 * np.pi ** 2 * f.size * cell ** 3)
    with np.errstate(invalid="ignore"):
        d1 = np.array([d[keep & (k >= a) & (k < b)].mean() if (keep & (k >= a) & (k < b)).any() else np.nan
                       for a, b in zip(edges[:-1], edges[1:])])
        n1 = np.array([(keep & (k >= a) & (k < b)).sum() / 2 for a, b in zip(edges[:-1], edges[1:])])
        d2 = np.array([[d[m].mean() if (m := keep & (kp >= a) & (kp < b) & (kq >= c) & (kq < e)).any() else np.nan
                        for c, e in zip(e_par[:-1], e_par[1:])] for a, b in zip(e_perp[:-1], e_perp[1:])])
    return d1, n1, d2


# 1. the estimator against the brute-force one, on two boxes with an even and an odd depth
for shape in ((24, 24, 20), (24, 24, 17)):
    f = np.stack([grf(shape), grf(shape)])
    e, ep, eq = ps.log_edges(shape[2], cell, 8), ps.log_edges(shape[2], cell, 4), ps.log_edges(shape[2], cell, 3)
    d1, d2, kmean, c1, c2 = ps.spectra(f, cell, e, ep, eq)
    for j in range(2):
        r1, n1, r2 = brute_force(f[j], e, ep, eq)
        ok, ok2 = np.isfinite(r1), np.isfinite(r2)
        assert np.allclose(d1[j][ok], r1[ok], rtol=1e-4) and np.all(np.isnan(d1[j][~ok]))
        assert np.allclose(d2[j][ok2], r2[ok2], rtol=1e-4) and np.all(np.isnan(d2[j][~ok2]))
    assert np.allclose(c1, n1)
    print(f"{shape}: |k| and cylindrical Delta^2 and mode counts agree with the brute-force estimator")

# 2. a signal that changes only along the line of sight (the mean of each slice) gives no power
g = grf((24, 24, 20))[None]
f = g + np.linspace(-100, -20, 20, dtype=np.float32)
e, ep, eq = ps.log_edges(20, cell, 8), ps.log_edges(20, cell, 4), ps.log_edges(20, cell, 3)
a, b = ps.spectra(f, cell, e, ep, eq)[0], ps.spectra(g, cell, e, ep, eq)[0]
assert np.allclose(a[np.isfinite(a)], b[np.isfinite(b)], rtol=1e-4)
print("adding a mean that changes along the line of sight (-100 to -20 mK) leaves Delta^2 unchanged")

# 3. a fake lightcone: scatter of the tiles vs the Gaussian expectation
d = Path("/tmp/lc_test/rect")
d.mkdir(parents=True, exist_ok=True)
nf, nl = 240, 200
lc = grf((nf, nf, nl), slope=-1.5, amp=200.0)
with h5py.File(d / "brightness_temp_dvdr_with_rsds.h5", "w") as h:
    h["lightcone"] = lc
    h["lightcone_redshifts"] = np.linspace(6, 9, nl)
    h.attrs["complete"] = True
subprocess.run([sys.executable, str(Path(__file__).resolve().parent / "ps_scatter.py"), "--dir", "/tmp/lc_test",
                "--redshifts", "7.5", "--sizes", "120", "60", "30", "--box", str(nf * cell)], check=True)
r = np.load("/tmp/lc_test/power_spectra/scatter_brightness_temp_dvdr_with_rsds.npz")
for L in (120, 60, 30):
    d2, full, modes = r[f"delta2_{L}"][0], r[f"full_{L}"][0], r[f"modes_{L}"][0]
    good = modes >= 10
    ratio = (np.nanstd(d2, 0) / np.nanmean(d2, 0))[good] * np.sqrt(modes[good])
    print(f"L={L}: {d2.shape[0]} tiles; scatter / Gaussian expectation (bins with >= 10 modes): {np.round(ratio, 2)}")
    print(f"   mean tile / whole face: {np.round((np.nanmean(d2, 0) / full)[good], 2)}")
    assert np.all(np.abs(ratio - 1) < 4 / np.sqrt(d2.shape[0]) + 0.1)

# 4. --depth-mhz: every sub-volume and the whole face as deep as the slices within the band
subprocess.run([sys.executable, str(Path(__file__).resolve().parent / "ps_scatter.py"), "--dir", "/tmp/lc_test",
                "--redshifts", "6.8", "8.2", "--sizes", "120", "30", "--depth-mhz", "10", "--box", str(nf * cell)],
               check=True)
r = np.load("/tmp/lc_test/power_spectra/scatter_brightness_temp_dvdr_with_rsds_10MHz.npz")
zs = np.linspace(6, 9, nl)
nu = 1420.405751768 / (1 + zs)
assert float(r["depth_mhz"]) == 10
depths = []
for j, z in enumerate((6.8, 8.2)):
    band = np.abs(nu - nu[np.argmin(np.abs(zs - z))]) <= 5
    depths.append(band.sum())
    assert np.allclose(r["z_lo"][j], zs[band].min()) and np.allclose(r["z_hi"][j], zs[band].max())
    for L in (120, 30):
        d2, modes, k = r[f"delta2_{L}"][j], r[f"modes_{L}"][j], r[f"k_{L}"][j]
        k_min = 2 * np.pi / (cell * np.array([L / cell, L / cell, band.sum()]))  # the smallest k_i of a sub-volume
        assert k[np.isfinite(k)].min() >= np.sqrt((k_min ** 2).sum()) * (1 - 1e-6)
        good = modes >= 10
        ratio = (np.nanstd(d2, 0) / np.nanmean(d2, 0))[good] * np.sqrt(modes[good])
        print(f"z={z}, L={L}, 10 MHz = {band.sum()} slices: {d2.shape[0]} tiles; scatter / Gaussian: "
              f"{np.round(ratio, 2)}")
        assert np.all(np.abs(ratio - 1) < 4 / np.sqrt(d2.shape[0]) + 0.1)
assert depths[0] != depths[1]  # the case that failed on Gadi: depths that differ between redshifts
# 5. --full-box: the whole box as a cube, centred on the slice where it fits, else at an end of the lightcone
d5 = Path("/tmp/lc_test_box/rect")
d5.mkdir(parents=True, exist_ok=True)
nb, nl5 = 48, 120
lc5 = grf((nb, nb, nl5))
z5 = np.linspace(6, 9, nl5)
with h5py.File(d5 / "brightness_temp_dvdr_with_rsds.h5", "w") as h:
    h["lightcone"] = lc5
    h["lightcone_redshifts"] = z5
    h.attrs["complete"] = True
subprocess.run([sys.executable, str(Path(__file__).resolve().parent / "ps_scatter.py"), "--dir", "/tmp/lc_test_box",
                "--redshifts", "6.4", "7.5", "8.7", "--sizes", "24", "--full-box", "--box", str(nb * cell)], check=True)
r = np.load("/tmp/lc_test_box/power_spectra/scatter_brightness_temp_dvdr_with_rsds.npz")
e, ep, eq = ps.log_edges(nb, cell, 8, np.sqrt(3)), ps.log_edges(nb, cell, 16, np.sqrt(2)), ps.log_edges(nb, cell, 8)
for j, z in enumerate((6.4, 7.5, 8.7)):
    ic = int(np.argmin(np.abs(z5 - z)))
    a = min(max(ic - nb // 2, 0), nl5 - nb)
    d1, d2, *_ = ps.spectra(lc5[None, :, :, a:a + nb], cell, e, ep, eq)
    assert np.allclose(r["box"][j], d1[0], rtol=1e-5, equal_nan=True)
    assert np.allclose(r["box_2d"][j], d2[0], rtol=1e-5, equal_nan=True)
    assert np.isclose(r["z_lo_box"][j], z5[a]) and np.isclose(r["z_hi_box"][j], z5[a + nb - 1])
print(f"whole box: slices from {r['z_lo_box'].round(2)} to {r['z_hi_box'].round(2)} (clipped at both ends)")
print("all tests passed")
