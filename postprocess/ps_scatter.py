"""Scatter of the 21-cm power spectrum across sub-volumes of an EOS26 rectilinear lightcone (Sect. 4.4).

    source envs/use.sh v4.3_post
    python postprocess/ps_scatter.py                                   # EOS26, 21-cm signal with RSDs
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/ps_scatter.py --redshifts 8 10
    python postprocess/ps_scatter.py --depth-mhz 10                    # every sub-volume 10 MHz deep
    python postprocess/ps_scatter.py --full-box                        # also the whole box as one cube

At each of --redshifts, takes the part of <lightcone dir>/rect/<quantity>.h5 centred on the slice nearest that
redshift and cuts it into sub-volumes of side L, L x L across and L along the line of sight (cubes), or, with
--depth-mhz, as deep as the slices within that bandwidth centred on the slice (e.g. 10 MHz, about the bandwidth of
the power spectrum of an interferometer: 15.36 MHz bands tapered to ~9 MHz for the MWA), for each L of --sizes
(default: the SKA-Low primary beam at 150 MHz, 480 cMpc; a FYST/EoR-Spec field, 330 cMpc; and the boxes of Lumina,
500 cMpc, of THESAN, 100 cMpc, and of SPHINX, 20 cMpc). The sub-volumes tile the face without overlap,
(n_face // n)^2 of them for n = L / cell cells. Each gets Delta^2 = k^3 P(k) / (2 pi^2), averaged over the modes of
each bin, in log |k| bins (--bins-per-decade, from the smallest |k| of a sub-volume of depth D,
sqrt(2 (2 pi / L)^2 + (2 pi / D)^2), sqrt(3) 2 pi / L for a cube) and in cylindrical log (k_perp, k_par) bins
(--bins-2d per decade, from sqrt(2) 2 pi / L and 2 pi / D; for a 300 cMpc cube
as many as the 32 x 16 bins of Breitman et al. 2025), all to the Nyquist k pi / cell. As in tuesday's calculate_ps
(powerbox's ignore_zero_ki), modes with any k_i = 0 are left out: among them the k_perp = 0 modes, which carry the
evolution of the mean signal along the line of sight (the slice means, which interferometers do not measure), and
the k_par = 0 modes. The whole face, with the same depth, is binned the same way as the reference. With
--full-box, the whole box as a cube (n_face slices deep, 2250 cMpc for EOS26, as tuesday's default chunks) is
added, centred on the slice where the lightcone allows, otherwise its first or last n_face slices. Writes
<lightcone dir>/power_spectra/scatter_<quantity>.npz (with --depth-mhz: scatter_<quantity>_<depth>MHz.npz):
    z, z_lo, z_hi     redshift of the centre slice, and of the first and last slices of each L (n_z, n_L)
    depth_mhz         --depth-mhz (0: cubes)
    sizes             L [cMpc] (n_L)
    k_<L>             mean |k| of the modes in each bin of one sub-volume [1/cMpc] (n_z, n_k)
    delta2_<L>        Delta^2 per redshift, sub-volume and k bin (n_z, n_tiles, n_k) [mK^2]
    full_<L>          Delta^2 of the whole face, same depth and bins (n_z, n_k)
    modes_<L>         independent modes per bin of one sub-volume (n_z, n_k): the Gaussian error of one
                      sub-volume is Delta^2 / sqrt(modes)
    kperp_<L>, kpar_<L>   edges of the cylindrical bins [1/cMpc]
    delta2_2d_<L>, full_2d_<L>, modes_2d_<L>   the same in cylindrical bins, (..., n_kperp, n_kpar)
with <L> the size in cMpc as an integer, and with --full-box
    box, box_2d       Delta^2 of the whole box as a cube, (n_z, n_k) and (n_z, n_kperp, n_kpar)
    k_box, modes_box, modes_2d_box, kperp_box, kpar_box   as above, for the cube
    z_box, z_lo_box, z_hi_box   redshift of its middle, first and last slice (n_z)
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
NU21 = 1420.405751768  # MHz


def log_edges(n: int, cell: float, per_decade: float, first: float = 1.0) -> np.ndarray:
    """Log bin edges from first times the fundamental mode 2 pi / (n cell) to the Nyquist k pi / cell, both
    included. With the modes with any k_i = 0 left out, the smallest |k| in a cube is sqrt(3) 2 pi / (n cell)
    and the smallest k_perp is sqrt(2) 2 pi / (n cell)."""
    k0 = first * 2 * np.pi / (n * cell)
    n_bins = max(1, int(np.ceil(per_decade * np.log10(np.pi / cell / k0))))
    edges = np.geomspace(k0, np.pi / cell, n_bins + 1)
    edges[0] *= 1 - 1e-6
    edges[-1] *= 1 + 1e-6
    return edges


def spectra(fields: np.ndarray, cell: float, edges, edges_perp, edges_par, workers: int = -1):
    """Delta^2 of each box of fields (m, n_t, n_t, n_los), the line of sight last, in |k| bins and in
    (k_perp, k_par) bins. Modes with any k_i = 0 are left out (see the module docstring).

    Returns d1 (m, n_k), d2 (m, n_perp, n_par), the mean |k| per |k| bin (n_k) and the independent modes
    per bin, (n_k) and (n_perp, n_par). A real field has F(-k) = F(k)*, so rfftn keeps half of the modes:
    each mode with 0 < k_par < k_Nyquist stands for one independent mode (itself and its conjugate), and
    the k_par = k_Nyquist plane, which holds both members of each pair, counts one half per mode.
    """
    m, nt, nt2, nl = fields.shape
    if nt != nt2:
        raise ValueError(f"sub-volumes must be square across, got {fields.shape[1:]}")
    kt = 2 * np.pi * fft.fftfreq(nt, d=cell)
    kl = 2 * np.pi * fft.rfftfreq(nl, d=cell)
    wl = np.ones(kl.size)
    wl[0] = 0.0  # k_par = 0 left out
    if nl % 2 == 0:
        wl[-1] = 0.5
    n1, n_perp, n_par = edges.size - 1, edges_perp.size - 1, edges_par.size - 1
    factor = cell ** 6 / (2 * np.pi ** 2 * nt * nt * nl * cell ** 3)  # Delta^2 = k^3 |F|^2 cell^6 / (2 pi^2 V)
    s1, s2 = np.zeros((m, n1)), np.zeros((m, n_perp * n_par))
    c1, c2, ksum = np.zeros(n1), np.zeros(n_perp * n_par), np.zeros(n1)
    ky = kt[1:]  # k_y = 0 left out
    group = max(1, int(5e7 // (nt * nt * nl)))  # boxes per FFT call
    for a in range(0, m, group):
        F = fft.rfftn(fields[a:a + group], axes=(1, 2, 3), workers=workers)
        g = F.shape[0]
        tile = np.arange(g)[:, None]
        for i in range(1, nt):  # k_x = 0 left out
            k_perp = np.sqrt(kt[i] ** 2 + ky ** 2)[:, None] * np.ones(kl.size)
            k_par = np.ones(ky.size)[:, None] * kl
            k = np.sqrt(k_perp ** 2 + k_par ** 2)
            w = np.broadcast_to(wl, k.shape)
            i1 = np.digitize(k, edges) - 1
            ip, iq = np.digitize(k_perp, edges_perp) - 1, np.digitize(k_par, edges_par) - 1
            ok1 = (w > 0) & (i1 >= 0) & (i1 < n1)
            ok2 = (w > 0) & (ip >= 0) & (ip < n_perp) & (iq >= 0) & (iq < n_par)
            d = (np.abs(F[:, i, 1:, :]).astype(np.float64) ** 2) * (w * k ** 3 * factor)  # (g, n_y - 1, n_par)
            s1[a:a + g] += np.bincount((tile * n1 + i1[ok1]).ravel(), weights=d[:, ok1].ravel(),
                                       minlength=g * n1).reshape(g, n1)
            i2 = ip * n_par + iq
            s2[a:a + g] += np.bincount((tile * n_perp * n_par + i2[ok2]).ravel(), weights=d[:, ok2].ravel(),
                                       minlength=g * n_perp * n_par).reshape(g, -1)
            if a == 0:
                c1 += np.bincount(i1[ok1], weights=w[ok1], minlength=n1)
                ksum += np.bincount(i1[ok1], weights=(w * k)[ok1], minlength=n1)
                c2 += np.bincount(i2[ok2], weights=w[ok2], minlength=n_perp * n_par)
        del F
    with np.errstate(invalid="ignore", divide="ignore"):
        d1, d2, kmean = s1 / c1, s2 / c2, ksum / c1
    return d1, d2.reshape(m, n_perp, n_par), kmean, c1, c2.reshape(n_perp, n_par)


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
    p.add_argument("--bins-per-decade", type=float, default=8)
    p.add_argument("--bins-2d", nargs=2, type=float, default=[16, 8], help="k_perp and k_par bins per decade")
    p.add_argument("--depth-mhz", type=float, default=0.0,
                   help="depth of the sub-volumes and the whole face: the slices within this bandwidth [MHz] "
                        "centred on the slice (default 0: L, cubes)")
    p.add_argument("--full-box", action="store_true",
                   help="also the whole box as a cube, n_face slices deep (about 14 GB in memory for EOS26)")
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
    tag = f"_{args.depth_mhz:g}MHz" if args.depth_mhz else ""
    out = Path(args.out) if args.out else lc_dir / "power_spectra" / f"scatter_{args.quantity}{tag}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    res = {}
    with h5py.File(path, "r") as h:
        if not h.attrs.get("complete", False):
            sys.exit(f"{path} is not complete")
        ds = h["lightcone"]
        zs = h["lightcone_redshifts"][:]
        cell = args.box / ds.shape[0]
        ns = [int(round(s / cell)) for s in args.sizes]
        ics = [int(np.argmin(np.abs(zs - z))) for z in args.redshifts]
        spans_z = []  # per redshift, the (first slice, depth) of the sub-volumes of each L
        for ic in ics:
            if args.depth_mhz:  # every sub-volume spans the slices within the band
                nu = NU21 / (1 + zs)
                band = np.flatnonzero(np.abs(nu - nu[ic]) <= args.depth_mhz / 2)
                spans_z.append([(band[0], band.size)] * len(ns))
            else:  # cubes centred on the slice
                spans_z.append([(ic - n // 2, n) for n in ns])
        # the bins of each L, the same at every redshift: |k| from the smallest |k| of its deepest sub-volume, so
        # that the whole face is compared over the same range (its own modes below it all have k_par = 2 pi /
        # depth), and k_par from 2 pi / that depth
        bins = []
        for j, n in enumerate(ns):
            nl = max(spans[j][1] for spans in spans_z)
            bins.append((log_edges(n, cell, args.bins_per_decade, np.sqrt(2 + (n / nl) ** 2)),
                         log_edges(n, cell, args.bins_2d[0], np.sqrt(2)), log_edges(nl, cell, args.bins_2d[1])))
        z_c, z_lo, z_hi = [], [], []
        for z, ic, spans in zip(args.redshifts, ics, spans_z):
            i0, i1 = min(a for a, _ in spans), max(a + nl for a, nl in spans)
            if i0 < 0 or i1 > zs.size:
                sys.exit(f"z = {z}: slices {i0}-{i1} around slice {ic} leave the lightcone")
            chunk = np.asarray(ds[:, :, i0:i1], dtype=np.float32)
            z_c.append(zs[ic])
            lo, hi = [], []
            for s, n, (a, nl), (edges, e_perp, e_par) in zip(args.sizes, ns, spans, bins):
                sub = chunk[:, :, a - i0:a - i0 + nl]
                lo.append(zs[a])
                hi.append(zs[a + nl - 1])
                d1, d2, kmean, c1, c2 = spectra(tiles(sub, n), cell, edges, e_perp, e_par)
                f1, f2, *_ = spectra(sub[None], cell, edges, e_perp, e_par)  # the whole face, same depth
                key = int(round(s))
                for name, value in ((f"delta2_{key}", d1), (f"full_{key}", f1[0]),
                                    (f"delta2_2d_{key}", d2), (f"full_2d_{key}", f2[0])):
                    res.setdefault(name, []).append(value.astype(np.float32))
                for name, value in ((f"k_{key}", kmean), (f"modes_{key}", c1), (f"modes_2d_{key}", c2)):
                    res.setdefault(name, []).append(value)  # these depend on the depth, so on z with --depth-mhz
                res.update({f"kperp_{key}": e_perp, f"kpar_{key}": e_par})
                print(f"z = {zs[ic]:.2f}, L = {s:g} cMpc: {d1.shape[0]} sub-volumes of {n}^2 x {nl} cells "
                      f"({time.time() - t0:.0f} s)", flush=True)
                del sub
            z_lo.append(lo)
            z_hi.append(hi)
            del chunk
            if args.full_box:  # the whole box as a cube: centred on the slice where it fits
                nb = ds.shape[0]
                a = min(max(ic - nb // 2, 0), zs.size - nb)
                box = np.asarray(ds[:, :, a:a + nb], dtype=np.float32)
                edges = log_edges(nb, cell, args.bins_per_decade, np.sqrt(3))
                e_perp = log_edges(nb, cell, args.bins_2d[0], np.sqrt(2))
                e_par = log_edges(nb, cell, args.bins_2d[1])
                d1, d2, kmean, c1, c2 = spectra(box[None], cell, edges, e_perp, e_par)
                del box
                for name, value in (("box", d1[0].astype(np.float32)), ("box_2d", d2[0].astype(np.float32)),
                                    ("z_box", zs[a + nb // 2]), ("z_lo_box", zs[a]), ("z_hi_box", zs[a + nb - 1])):
                    res.setdefault(name, []).append(value)
                res.update({"k_box": kmean, "modes_box": c1, "modes_2d_box": c2, "kperp_box": e_perp,
                            "kpar_box": e_par})
                print(f"z = {zs[ic]:.2f}: the whole box, {nb}^3 cells, z = {zs[a]:.2f}-{zs[a + nb - 1]:.2f} "
                      f"({time.time() - t0:.0f} s)", flush=True)
    np.savez(out, z=np.array(z_c), z_lo=np.array(z_lo), z_hi=np.array(z_hi), sizes=np.array(args.sizes),
             depth_mhz=args.depth_mhz, cell=cell, quantity=args.quantity, **{k: np.array(v) for k, v in res.items()})
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
