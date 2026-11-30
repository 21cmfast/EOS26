"""Scatter of the 21-cm power spectrum across sub-volumes of an EOS26 rectilinear lightcone (Sect. 4.4).

    source envs/use.sh v4.3_post
    python postprocess/ps_scatter.py                                   # EOS26, 21-cm signal with RSDs
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/ps_scatter.py --redshifts 8 10

At each of --redshifts, takes the part of <lightcone dir>/rect/<quantity>.h5 centred on the slice nearest that
redshift and cuts it into sub-volumes of side L, L x L across and L along the line of sight, for each L of --sizes
(default: the SKA-Low station beam at 150 MHz, 480 cMpc; a LIM field, 330 cMpc; and simulation boxes of 500, 100
and 20 cMpc). The sub-volumes tile the face without overlap, (n_face // n)^2 of them for n = L / cell cells.
Each gets Delta^2(k) = k^3 P(k) / (2 pi^2) of the field minus its own mean, averaged over the modes of each log k
bin (--bins-per-decade, from the fundamental mode 2 pi / L to the Nyquist k pi / cell; k = 0 left out). The whole
face, with the same depth L, is binned the same way as the reference. Writes
<lightcone dir>/power_spectra/scatter_<quantity>.npz with
    z, z_lo, z_hi     redshift of the centre slice, and of the first and last slices of each L (n_z, n_L)
    sizes             L [cMpc] (n_L)
    k_<L>             mean k of the modes in each bin of one sub-volume [1/cMpc] (n_k)
    delta2_<L>        Delta^2 per redshift, sub-volume and k bin (n_z, n_tiles, n_k) [mK^2]
    full_<L>          Delta^2 of the whole face, same depth and bins (n_z, n_k)
    modes_<L>         independent modes per bin of one sub-volume (n_k): the Gaussian error of one
                      sub-volume is Delta^2 / sqrt(modes)
with <L> the size in cMpc as an integer.
"""
import argparse
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from scipy import fft

HERE = Path(__file__).resolve().parent
RSD = "brightness_temp_dvdr_with_rsds"


def k_grid(n: int, cell: float) -> tuple[np.ndarray, np.ndarray]:
    """|k| [1/cMpc] of the rfftn modes of an n^3 box, and the weight of each mode as independent modes.

    A real field has F(-k) = F(k)*, so rfftn keeps half of the modes: each mode with 0 < k_z < k_Nyquist
    stands for one independent mode (itself and its conjugate), and the k_z = 0 and k_z = k_Nyquist planes,
    which hold both members of each pair, count one half per mode.
    """
    kx = 2 * np.pi * fft.fftfreq(n, d=cell)
    kz = 2 * np.pi * fft.rfftfreq(n, d=cell)
    k = np.sqrt(kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz[None, None, :] ** 2)
    w = np.ones(kz.size)
    w[0] = 0.5
    if n % 2 == 0:
        w[-1] = 0.5
    return k, np.broadcast_to(w, k.shape)


def bin_edges(n: int, cell: float, per_decade: int) -> np.ndarray:
    """Log k bin edges from the fundamental mode 2 pi / (n cell) to the Nyquist k pi / cell, both included."""
    n_bins = max(1, int(np.ceil(per_decade * np.log10(n / 2))))
    edges = np.geomspace(2 * np.pi / (n * cell), np.pi / cell, n_bins + 1)
    edges[0] *= 1 - 1e-6
    edges[-1] *= 1 + 1e-6
    return edges


def binned_delta2(fields: np.ndarray, cell: float, edges: np.ndarray, workers: int = -1):
    """Delta^2 per k bin of each field of fields (m, n, n, n_los), each minus its own mean.

    Returns delta2 (m, n_k), the mean k of the modes of each bin (n_k) and the independent modes per bin (n_k).
    The field is in its own units (e.g. mK), so Delta^2 is in units^2.
    """
    m, nx, ny, nz = fields.shape
    if not nx == ny == nz:
        raise ValueError(f"sub-volumes must be cubes, got {fields.shape[1:]}")
    k, w = k_grid(nx, cell)
    idx = np.digitize(k.ravel(), edges) - 1  # bin of each mode; -1 or n_k: outside
    ok = (idx >= 0) & (idx < edges.size - 1) & (k.ravel() > 0)
    idx, wk, kk = idx[ok], w.ravel()[ok], k.ravel()[ok]
    n_k = edges.size - 1
    modes = np.bincount(idx, weights=wk, minlength=n_k)
    k_mean = np.bincount(idx, weights=wk * kk, minlength=n_k) / np.maximum(modes, 1e-30)
    volume = (nx * cell) ** 3
    # Delta^2 of one mode: k^3 |F|^2 / (2 pi^2 V), with F the continuous Fourier transform (sum * cell^3)
    factor = (wk * kk ** 3 * cell ** 6 / (2 * np.pi ** 2 * volume))
    out = np.empty((m, n_k))
    group = max(1, int(5e7 // nx ** 3))  # sub-volumes per FFT call, ~0.4 GB of complex modes
    for a in range(0, m, group):
        f = fields[a:a + group].astype(np.float64)
        f -= f.mean(axis=(1, 2, 3), keepdims=True)
        p = np.abs(fft.rfftn(f, axes=(1, 2, 3), workers=workers)) ** 2
        p = p.reshape(p.shape[0], -1)[:, ok]
        for j in range(p.shape[0]):
            out[a + j] = np.bincount(idx, weights=factor * p[j], minlength=n_k) / np.maximum(modes, 1e-30)
    out[:, modes == 0] = np.nan
    return out, k_mean, modes


def tiles(chunk: np.ndarray, n: int) -> np.ndarray:
    """The (n_face // n)^2 non-overlapping n x n columns of chunk (n_face, n_face, n_los), as (m, n, n, n_los)."""
    nt = chunk.shape[0] // n
    c = chunk[: nt * n, : nt * n]
    return c.reshape(nt, n, nt, n, -1).transpose(0, 2, 1, 3, 4).reshape(nt * nt, n, n, -1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dir", default=None, help="lightcone directory (default: that of the run of $EOS26_TEMPLATE)")
    p.add_argument("--quantity", default=RSD)
    p.add_argument("--redshifts", nargs="+", type=float, default=[6.0, 7.0, 7.7, 8.9, 10.8, 13.0])
    p.add_argument("--sizes", nargs="+", type=float, default=[480.0, 330.0, 500.0, 100.0, 20.0],
                   help="sub-volume sides L [cMpc]")
    p.add_argument("--bins-per-decade", type=int, default=8)
    p.add_argument("--box", type=float, default=2250.0, help="transverse box size, cMpc (default 2250)")
    p.add_argument("--out", default=None, help="output file (default <dir>/power_spectra/scatter_<quantity>.npz)")
    args = p.parse_args()

    if args.dir:
        lc_dir = Path(args.dir)
    else:
        sys.path.insert(1, str(HERE.parent / "run_scripts"))
        sys.path.insert(1, str(HERE / "lightcone"))
        import eos_lightcones as el
        import settings

        lc_dir = el.default_out_dir(settings.inputs_for_run(False, False)[0])
    path = lc_dir / "rect" / f"{args.quantity}.h5"
    out = Path(args.out) if args.out else lc_dir / "power_spectra" / f"scatter_{args.quantity}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    with h5py.File(path, "r") as h:
        if not h.attrs.get("complete", False):
            sys.exit(f"{path} is not complete")
        ds = h["lightcone"]
        zs = h["lightcone_redshifts"][:]
        n_face = ds.shape[0]
        cell = args.box / n_face
        ns = [int(round(s / cell)) for s in args.sizes]
        res = {f"{key}_{int(round(s))}": [] for s in args.sizes for key in ("delta2", "full")}
        z_c, z_lo, z_hi = [], [], []
        for z in args.redshifts:
            ic = int(np.argmin(np.abs(zs - z)))
            n_max = max(ns)
            i0 = ic - n_max // 2
            if i0 < 0 or i0 + n_max > zs.size:
                sys.exit(f"z = {z}: the {n_max}-slice chunk around slice {ic} leaves the lightcone")
            chunk = np.asarray(ds[:, :, i0:i0 + n_max], dtype=np.float32)
            z_c.append(zs[ic])
            lo, hi = [], []
            for s, n in zip(args.sizes, ns):
                a = ic - n // 2 - i0
                sub = chunk[:, :, a:a + n]
                lo.append(zs[i0 + a])
                hi.append(zs[i0 + a + n - 1])
                edges = bin_edges(n, cell, args.bins_per_decade)
                d2, k_mean, modes = binned_delta2(tiles(sub, n), cell, edges)
                # whole face: same depth, binned with the same edges (a 2-D face, so not a cube: own k grid)
                full = face_delta2(sub, cell, edges)
                key = int(round(s))
                res[f"delta2_{key}"].append(d2.astype(np.float32))
                res[f"full_{key}"].append(full)
                res.setdefault(f"k_{key}", k_mean)
                res.setdefault(f"modes_{key}", modes)
                print(f"z = {zs[ic]:.2f}, L = {s:g} cMpc: {d2.shape[0]} sub-volumes of {n}^3 cells "
                      f"({time.time() - t0:.0f} s)", flush=True)
                del sub
            z_lo.append(lo)
            z_hi.append(hi)
            del chunk
    np.savez(out, z=np.array(z_c), z_lo=np.array(z_lo), z_hi=np.array(z_hi), sizes=np.array(args.sizes),
             cell=cell, quantity=args.quantity, **{k: np.array(v) for k, v in res.items()})
    print(f"wrote {out}")


def face_delta2(chunk: np.ndarray, cell: float, edges: np.ndarray, workers: int = -1) -> np.ndarray:
    """Delta^2 per k bin of the whole chunk (n_face, n_face, n_los), minus its mean."""
    nx, ny, nz = chunk.shape
    kx = 2 * np.pi * fft.fftfreq(nx, d=cell)
    kz = 2 * np.pi * fft.rfftfreq(nz, d=cell)
    w = np.ones(kz.size)
    w[0] = 0.5
    if nz % 2 == 0:
        w[-1] = 0.5
    f = chunk.astype(np.float32) - chunk.mean(dtype=np.float64)
    F = fft.rfftn(f, workers=workers)
    del f
    n_k = edges.size - 1
    num, den = np.zeros(n_k), np.zeros(n_k)
    volume = nx * ny * nz * cell ** 3
    for i in range(nx):  # one plane at a time, to keep memory low
        k = np.sqrt(kx[i] ** 2 + kx[:, None] ** 2 + kz[None, :] ** 2)
        idx = np.digitize(k, edges) - 1
        ok = (idx >= 0) & (idx < n_k) & (k > 0)
        wk = np.broadcast_to(w, k.shape)[ok]
        d2 = k[ok] ** 3 * np.abs(F[i][ok]) ** 2 * cell ** 6 / (2 * np.pi ** 2 * volume)
        num += np.bincount(idx[ok], weights=wk * d2, minlength=n_k)
        den += np.bincount(idx[ok], weights=wk, minlength=n_k)
    with np.errstate(invalid="ignore"):
        return num / den


if __name__ == "__main__":
    main()
