"""Checks of ps_scatter.py on Gaussian random fields."""
import subprocess, sys
from pathlib import Path
import h5py, numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import ps_scatter as ps

rng = np.random.default_rng(1)
cell = 1.5

def grf(shape, slope=-2.0, amp=100.0):
    kx = [2*np.pi*np.fft.fftfreq(n, d=cell) for n in shape[:2]]
    kz = 2*np.pi*np.fft.rfftfreq(shape[2], d=cell)
    k = np.sqrt(kx[0][:,None,None]**2 + kx[1][None,:,None]**2 + kz[None,None,:]**2)
    pk = np.where(k > 0, amp * np.maximum(k, 1e-3)**slope, 0)
    w = rng.normal(size=shape)
    return np.fft.irfftn(np.fft.rfftn(w) * np.sqrt(pk), s=shape, axes=(0, 1, 2)).astype(np.float32)

# 1. the cube estimator and the face estimator agree on one cube
f = grf((40, 40, 40))
e = ps.bin_edges(40, cell, 8)
a, km, modes = ps.binned_delta2(f[None], cell, e)
b = ps.face_delta2(f, cell, e)
print("cube vs face estimator, max rel diff:", np.nanmax(np.abs(a[0]/b - 1)))
assert np.allclose(a[0], b, rtol=1e-5, equal_nan=True)
# independent modes: total = (n^3 - 1)/2 within the Nyquist sphere? check against a full fftn count
k = np.sqrt(sum(g**2 for g in np.meshgrid(*(2*np.pi*np.fft.fftfreq(40, d=cell),)*3, indexing="ij")))
full_counts = np.histogram(k[k > 0], bins=e)[0] / 2
print("modes vs full-fftn count / 2, max diff:", np.max(np.abs(modes - full_counts)))
assert np.allclose(modes, full_counts)
# Parseval: sum over all modes of P/V equals the variance (no binning cut): check with one bin covering all
e_all = np.array([1e-9, 10.0])
kk, w = ps.k_grid(40, cell)
F = np.fft.rfftn(f - f.mean())
var_modes = 2 * np.sum(w * np.abs(F)**2) / 40**6
print("Parseval: 2 sum w|F|^2/N^2 =", var_modes, " var =", f.var())

# 2. a fake lightcone: scatter of the tiles vs the Gaussian expectation
d = Path("/tmp/lc_test/rect"); d.mkdir(parents=True, exist_ok=True)
nf, nl = 240, 200
lc = grf((nf, nf, nl), slope=-1.5, amp=200.0)
with h5py.File(d / "brightness_temp_dvdr_with_rsds.h5", "w") as h:
    h["lightcone"] = lc
    h["lightcone_redshifts"] = np.linspace(6, 9, nl)
    h.attrs["complete"] = True
subprocess.run([sys.executable, str(Path(__file__).parent / "ps_scatter.py"), "--dir", "/tmp/lc_test",
                "--redshifts", "7.5", "--sizes", "120", "60", "30", "--box", str(nf * cell)], check=True)
r = np.load("/tmp/lc_test/power_spectra/scatter_brightness_temp_dvdr_with_rsds.npz")
for L in (120, 60, 30):
    d2, full, modes, k = r[f"delta2_{L}"][0], r[f"full_{L}"][0], r[f"modes_{L}"], r[f"k_{L}"]
    ratio = np.nanmean(d2, 0) / full
    rel_sd = np.nanstd(d2, 0) / np.nanmean(d2, 0)
    print(f"L={L}: {d2.shape[0]} tiles; k = {np.round(k, 3)}")
    print("   mean tile / full:", np.round(ratio, 2))
    print("   rel. scatter    :", np.round(rel_sd, 2))
    print("   1/sqrt(modes)   :", np.round(1/np.sqrt(modes), 2))
