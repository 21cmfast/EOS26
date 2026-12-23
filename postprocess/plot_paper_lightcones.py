"""Paper figures of the EOS26 lightcones: the angular plane as a to-scale arc, and lightcone bands.

    python postprocess/plot_paper_lightcones.py arc          # the fiducial run (EOS26_TEMPLATE, default EOS26)
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/plot_paper_lightcones.py bands
    python postprocess/plot_paper_lightcones.py arc --quantities density neutral_fraction --width 90

arc    The angular plane (the lightcone on the equator of the observer at the box centre),
       drawn to scale: the distance from the observer is the comoving distance, from z = 5
       (7.95 cGpc) to z = 35 (11.78 cGpc), and the angle on the page is the longitude. The
       --width degrees around longitude 0 (the centre of the HEALPix patch) are split into one
       sector per quantity. The page ends --crop cGpc below the arc's ends (the observer is not
       drawn); a small to-scale map of the observable Universe (top left) shows where the arc is.
       Inside the arc, the whole sky of --sky-quantity at --sky-z (Mollweide, HEALPix N_side 1024)
       with, at its centre, a lens: --sky-zoom degrees of the patch (N_side 4096) enlarged, both in
       the colours of that quantity's sector; a yellow line marks that redshift on the arc. Input: <lightcone dir>/angular_plane/<quantity>.h5 and, for the
       sky, figure_data.h5 (postprocess/export_figure_data.py). Output: plots/arc_<run>.{png,pdf}.
bands  One plane of the rectilinear lightcone of each quantity (box cells x = 0, the first
       --band-width cMpc in y), z = 5-35 from left to right. Input: rect/<quantity> of
       <lightcone dir>/figure_data.h5 (postprocess/export_figure_data.py).
       Output: plots/bands_<run>.{png,pdf}. The whole width of the box in bands as tall as those of
       the 350 cMpc figure: --band-width 2250 --vscale 0.1556.
releases  The 21-cm signal of EOS16 (faint galaxies), EOS21 and the fiducial EOS26 run, one under the other, in
       comoving distance, at the full transverse size of each box, on the colour scale of EOS16, with one colour bar. EOS16: the strip of Mesinger et al. (2016, Fig. 4)
       (plots/EOS16, the image, not the data); EOS21: plots/EOS21/Lightcones, x = 0; EOS26: rect/ of figure_data.h5.
       The three are aligned in redshift (axis: the comoving distance of EOS26). Output: plots/releases_21cm.{png,pdf}.

bands and releases are to scale unless --vscale (the vertical scale relative to the horizontal one) is not 1.
eor    Full width: the neutral fraction of both EOS26 runs (fiducial and early EoR), EOS21 (plots/EOS21) and EOS16
       (plots/EOS16, 1024^3 runs), with the observations and the Qin et al. (2025) band (postprocess/xhi_data.py,
       as plot_xHI_history.ipynb). Output: plots/eor_history_<run>.{png,pdf}. Prints the Thomson optical depth
       tau_e (as 21cmFAST's compute_tau) and the redshifts of x_HI = 0.5 and 0.05 of both EOS26 runs.
global21  Full width, 1 x 2: the mean 21-cm brightness temperature of the fiducial EOS26 run, with the 16-84 and
       2.5-97.5 percentiles of its angular-plane cells, and the 21-cm power at k = 0.1/cMpc of the snapshots
       (power_spectra/ of postprocess/power_spectra.py --coeval, with the dv/dr term), with EOS21 and EOS16. Output: plots/global21_<run>.{png,pdf}.
       eor and global21 use box means at the node redshifts (global_mean of the angular-plane stores) and read
       the runs' lightcone directories (not --dir).
sfrd   One column: the star formation rate density (SFRD) of ACGs, MCGs and both, box means of the fiducial run
       (and both, of the early-EoR run), against z, and that of the galaxies brighter than M_UV = -18 at the redshifts
       of their UV LFs (<cache>/uv_luminosity_functions.npz), computed as observers do: the UV luminosity density times
       1.15e-28 M_sun/yr/(erg/s/Hz). With the Madau & Dickinson (2014) fit (z <= 8) and the spectroscopic lower limits
       of Harikane et al. (2024, Table 4; M_UV < -18). Output: plots/sfrd_<run>.{png,pdf}.
thermal  Full width: violins of the gas temperature of the fully ionised and the neutral (x_HI >= 0.95) cells of
       the fiducial run (EOS26_cache/gas_temperature.npz of postprocess/gas_temperature.py) at --violin-z, with the
       temperature at the mean density of the fully ionised cells, the median temperature of the neutral cells,
       T_CMB and the Lya-forest T_0 of Gaikwad et al. (2020). Output: plots/thermal_<run>.{png,pdf}.

<lightcone dir> is --dir, else that of the run of $EOS26_TEMPLATE (postprocess/lightcone): on the
laptop <cache>/lightcones, e.g. EOS26_earlyEoR_cache/lightcones. Each image pixel is the mean of
the lightcone samples that fall in it (empty pixels: the nearest sample). The [C II] quantities (cii_*)
are read from the line-intensity lightcones, --lim-dir, else eos_lightcones.lim_out_dir (on the laptop
<cache>/lightcones_lim): angular_plane/<q>.h5 for the arc and figure_data.h5 (export_figure_data.py --dir
<that dir>) for the bands. They need the slices of the other quantities: the [C II] lightcone of the
figures covers z = 5-35 (the [C II] lightcones of the release stop at z = 15).
"""
import argparse
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from matplotlib import colormaps, colors

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / "run_scripts").is_dir())
NU21 = 1420.405751768  # MHz
RSD = "brightness_temp_dvdr_with_rsds"
#: The [C II] surface brightness shown (postprocess/lim): the optimistic model, with RSDs as the 21-cm signal,
#: from its lightcone of z = 5-35 (lightcone/README.md, "Figures").
CII = "cii_brightness_deLooze14_with_rsds"
CII_QUANTITIES = [f"cii_brightness_{m}{s}" for m in ("deLooze14", "Vallini15") for s in ("_with_rsds", "")]
SECONDS_PER_YEAR = 3.15576e7
KM_PER_MPC = 3.0856776e19


#: Colour limits of the [C II] maps, log10 Jy/sr, the same for both models (per 1.5 cMpc cell, De Looze et al. 2014:
#: 1st percentile -0.6 at z = 5 and -1.4 at z = 10, 99.5th 4.1 at z = 5)
CII_LIMITS = (-1, 4)


def is_line(q):
    """Whether q is a line intensity of postprocess/lim (read from the line-intensity lightcones)."""
    return q.startswith("cii_")


def physical(q, values, z):
    """los_velocity in km/s: 21cmFAST stores (1 + z) times the peculiar velocity, in Mpc/s (the RSD
    displacement is v / H); the other quantities as they are. z: the redshift of the last axis."""
    if q != "los_velocity":
        return values
    return values * KM_PER_MPC / (1 + np.asarray(z))

# quantity: (name, colour-bar label, colour map, scale, limits, factor). Scales: lin, log (log10 of
# the values; values below the lower limit get its colour), log1p (log10(1 + x)). The factor
# converts the stored values to the units of the label.
SPEC = {
    "density": ("Density", r"$\log_{10}(1+\delta)$", "magma", "log1p", (-0.45, 0.45), 1),
    "los_velocity": ("Line-of-sight velocity", r"$v_\parallel$ [km s$^{-1}$]", "RdBu_r", "lin", (-400, 400), 1),
    "sfrd_acg": ("Star formation (ACGs)", r"$\log_{10}\,\dot\rho_\ast$ [$M_\odot$ yr$^{-1}$ cMpc$^{-3}$]",
                 "afmhot", "log", (-4, 0), SECONDS_PER_YEAR),
    "sfrd_mcg": ("Star formation (MCGs)", r"$\log_{10}\,\dot\rho_{\ast,\rm MCG}$ [$M_\odot$ yr$^{-1}$ cMpc$^{-3}$]",
                 "afmhot", "log", (-6, -2.5), SECONDS_PER_YEAR),
    # n_ion: ionising photons emitted into the IGM per baryon (21cmFAST: f_esc N_gamma M_* / (rho_crit Omega_b));
    # xray_emissivity: soft-band (< 2 keV) X-ray emissivity in units of 1e38 erg/s/cMpc^3
    "n_ion": ("Ionising photons", r"$\log_{10} N_{\rm ion}$ [per baryon]", "viridis", "log", (-2.5, 1.5), 1),
    "xray_emissivity": ("X-ray emissivity", r"$\log_{10}\,\epsilon_{\rm X}$ [$10^{38}$ erg s$^{-1}$ cMpc$^{-3}$]",
                        "inferno", "log", (-2, 2), 1),
    "J_21_LW": ("Lyman–Werner background", r"$\log_{10} J_{\rm LW,21}$", "Blues_r", "log", (-2, 1.5), 1),
    "ionisation_rate_G12": ("Photoionisation rate", r"$\log_{10}\,\Gamma_{12}$", "cividis", "log", (-2, 0.5), 1),
    "kinetic_temp_neutral": ("Neutral-gas temperature", r"$\log_{10} T_{\rm K}$ [K]", "inferno", "log", (0.7, 3.4), 1),
    "gas_temperature": ("Gas temperature", r"$\log_{10} T$ [K]", "Qin25", "log", (1.0, 4.6), 1),
    "spin_temperature": ("Spin temperature", r"$\log_{10} T_{\rm S}$ [K]", "plasma", "log", (0.7, 3.4), 1),
    "neutral_fraction": ("Neutral fraction", r"$x_{\rm HI}$", "gray", "lin", (0, 1), 1),
    "cumulative_recombinations": ("Recombinations", r"$N_{\rm rec}$", "Reds_r", "lin", (0, 3), 1),
    "brightness_temp": ("21-cm signal, no velocity terms", r"$\delta T_{\rm b}$ [mK]", "EoR", "lin", (-150, 30), 1),
    RSD: ("21-cm signal", r"$\delta T_{\rm b}$ [mK]", "EoR", "lin", (-150, 30), 1),
    **{q: ("[C II] line", r"$\log_{10} I_{\rm [C\,II]}$ [Jy sr$^{-1}$]", "cividis", "log", CII_LIMITS, 1)
       for q in CII_QUANTITIES},
}
# arc labels: the quantity name (on one side of its sector, NAME_POS) and, after a newline, the units of the
# colour bar's tick labels (with the colour bar, on the other side) (log quantities are labelled
# with their values, not their logarithms)
ARC_NAME = {"density": "Density\n" r"$1+\delta$", "sfrd_acg": "Star formation\n" r"[$M_\odot$ yr$^{-1}$ cMpc$^{-3}$]",
            "J_21_LW": "Lyman–Werner\n" r"$J_{\rm LW,21}$", "kinetic_temp_neutral": "Neutral-gas temperature\n[K]",
            "gas_temperature": "Gas temperature\n[K]",
            "spin_temperature": "Spin temperature\n[K]", RSD: "21-cm signal\n[mK]", "brightness_temp": "21-cm signal\n[mK]",
            "neutral_fraction": "Neutral fraction",
            **{q: "[C II] line\n" r"[Jy sr$^{-1}$]" for q in CII_QUANTITIES}}
ARC = ["density", CII, "gas_temperature", RSD, "neutral_fraction"]
# n_ion and xray_emissivity are left out of the figure: they follow the star formation of ACGs
BANDS = ["density", "los_velocity", CII, "sfrd_mcg", "J_21_LW", "ionisation_rate_G12", "gas_temperature",
         "spin_temperature", "neutral_fraction", "cumulative_recombinations", RSD]


# The gas-temperature colour map of Qin et al. (2025, Fig. 11): white, red at two thirds, dark red (fitted to their
# colour bar, rms 0.016 in RGB).
QIN25_TEMPERATURE = colors.LinearSegmentedColormap.from_list(
    "Qin25", [(0.0, "white"), (0.67, "red"), (1.0, (0.36, 0.0, 0.0))])


def eor_colormap(vmin, vmax):
    """tuesday's eor_colormap: white-yellow-orange-maroon for absorption, black at 0, blue for emission."""
    zero = min(max(-vmin / (vmax - vmin), 0.0), 1.0)
    cols = [(zero * i / 4, c) for i, c in enumerate(["white", "yellow", "orange", "maroon"])] + [(zero, "black")]
    cols += [(zero + (1 - zero) * (i + 1) / 2, c) for i, c in enumerate(["#1f77b4", "skyblue"])]
    return colors.LinearSegmentedColormap.from_list("EoR", cols)


def colour_scale(q, values=None):
    """(cmap, norm, transform) of q; limits from the 1st and 99.5th percentiles if SPEC has none."""
    _, _, cmap, scale, lim, factor = SPEC[q]

    def transform(v):
        v = np.asarray(v, dtype=np.float64) * factor
        if scale == "log":
            return np.log10(np.where(v > 0, v, np.nan))
        if scale == "log1p":
            return np.log10(np.clip(1 + v, 1e-3, None))
        return v

    if lim is None:
        t = transform(values)
        lim = tuple(np.nanpercentile(t[np.isfinite(t)], [1, 99.5]))
    cm = eor_colormap(*lim) if cmap == "EoR" else QIN25_TEMPERATURE if cmap == "Qin25" else colormaps[cmap]
    cm = cm.with_extremes(bad=cm(0.0))  # zeros of log quantities: the lowest colour
    return cm, colors.Normalize(*lim), transform


def rgb(q, values, scale=None):
    cm, norm, transform = scale or colour_scale(q, values)
    return cm(norm(transform(values)))[..., :3]


def style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # STIX: the Times-like font of A&A's text (as Fig. 1, plot_fov_zoom.py)
    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    return plt


def lightcone_dir(args):
    if args.dir:
        return Path(args.dir)
    sys.path.insert(1, str(REPO / "run_scripts"))
    sys.path.insert(1, str(REPO / "postprocess" / "lightcone"))
    import eos_lightcones as el
    import settings

    return el.default_out_dir(settings.inputs_for_run(False, False)[0])


def lim_dir(args):
    """The line-intensity lightcones of the run (--lim-dir, else eos_lightcones.lim_out_dir)."""
    if args.lim_dir:
        return Path(args.lim_dir)
    sys.path.insert(1, str(REPO / "run_scripts"))
    sys.path.insert(1, str(REPO / "postprocess" / "lightcone"))
    import eos_lightcones as el
    import settings

    return el.lim_out_dir(settings.inputs_for_run(False, False)[0])


def store(directory, q):
    """The open angular-plane store of q (brightness_temp if finalise has not made RSD yet)."""
    for name in (q, "brightness_temp") if q == RSD else (q,):
        p = directory / f"{name}.h5"
        if p.exists():
            h = h5py.File(p, "r")
            if h.attrs.get("complete", False):
                if name != q:
                    print(f"{q}: not made yet, showing {name}")
                return h
            h.close()
    sys.exit(f"no complete {q}.h5 in {directory}")


# ====================================================================== the arc
def arc(args):
    plt = style()
    t0 = time.time()
    src = lightcone_dir(args) / "angular_plane"
    src_lim = lim_dir(args) / "angular_plane"
    qs = args.quantities or ARC
    n = len(qs)
    edges = np.linspace(-args.width / 2, args.width / 2, n + 1)  # longitudes [deg], left to right

    with store(src_lim if is_line(qs[0]) else src, qs[0]) as h:
        dist = h["lightcone_distances"][:] / 1e3  # cGpc
        zs = h["lightcone_redshifts"][:]
        n_lon = h["lightcone"].shape[0]
    keep = (zs >= args.zmin) & (zs <= args.zmax)
    k0, k1 = np.flatnonzero(keep)[[0, -1]]
    k1 += 1
    d = dist[k0:k1]
    r_in, r_out = d[0], d[-1]
    z_of_r = lambda r: np.interp(r, dist, zs)  # noqa: E731
    r_of_z = lambda z: np.interp(z, zs, dist)  # noqa: E731

    # page: x to the right, y up, observer at (0, 0), longitude 0 straight up, cGpc
    half = np.radians(args.width / 2)
    W = args.fig_width

    def rings(pt):
        """Radii of the labels for a page scale pt (one point in cGpc): the name baseline, the colour bar, the
        units baseline, and the outermost radius used. NAME_POS "sector": colour bar, tick labels and units
        above the sector, name under it; "above": name above the sector, colour bar, tick labels and units
        under it."""
        if NAME_POS == "above":
            rn = r_out + 0.08 + 0.3 * FS["name"] * pt
            rb1 = r_in - 0.12
            rb0 = rb1 - 0.2
            r_u = rb0 - 0.1 - (1.35 * FS["cbar"] + 0.8 * FS["unit"]) * pt
            return rn, rb0, rb1, r_u, rn + 1.0 * FS["name"] * pt + 0.15
        rb0 = r_out + 0.12
        rb1 = rb0 + 0.2
        r_u = rb1 + 0.1 + (1.35 * FS["cbar"] + 0.3 * FS["unit"]) * pt
        return None, rb0, rb1, r_u, r_u + 1.0 * FS["unit"] * pt + 0.15

    # the labels are sized in points, so the page scale is found by iteration
    x_max = r_out * np.sin(half) + 0.5
    for _ in range(6):
        pt = 2 * x_max / (W * 72)
        x_max = rings(pt)[-1] * np.sin(half) + 0.5
    rn, rb0, rb1, r_u, r_top = rings(pt)
    y_lo, y_hi = r_in * np.cos(half) - args.crop, r_top  # down to just below the edge labels
    nx = args.pixels
    px = 2 * x_max / nx
    ny = int(np.ceil((y_hi - y_lo) / px))
    img = np.ones((ny, nx, 3))
    # the (distance, longitude) of each pixel
    X = (np.arange(nx) + 0.5) * px - x_max
    Y = y_hi - (np.arange(ny) + 0.5) * px
    R = np.hypot(X[None, :], Y[:, None]).ravel()
    TH = np.degrees(np.arctan2(X[None, :], Y[:, None])).ravel()
    inside = (R >= r_in) & (R <= r_out)
    # page angle (clockwise from up) = minus the longitude: east to the left, as on the sky maps
    lon = -((np.arange(n_lon) * 360 / n_lon + 180) % 360 - 180)
    scales = []
    for i, q in enumerate(qs):
        rows = np.flatnonzero((lon >= edges[i]) & (lon < edges[i + 1]))
        with store(src_lim if is_line(q) else src, q) as h:  # read as contiguous runs of rows
            ds = h["lightcone"]
            dq = h["lightcone_distances"][k0:k1] / 1e3
            if dq.shape != d.shape or not np.allclose(dq, d):
                sys.exit(f"{q}: other slices than {qs[0]} from z = {args.zmin:g} to {args.zmax:g}")
            runs = np.split(rows, np.flatnonzero(np.diff(rows) != 1) + 1)
            block = np.concatenate([ds[r[0]:r[-1] + 1, k0:k1] for r in runs]).astype(np.float64)
        order = np.argsort(lon[rows])
        block, lon_s = physical(q, block[order], zs[k0:k1]), lon[rows][order]
        # mean of the samples in each pixel
        th = np.radians(lon_s)[:, None]
        ix = ((d[None, :] * np.sin(th) + x_max) / px).astype(np.int64)
        iy = ((y_hi - d[None, :] * np.cos(th)) / px).astype(np.int64)
        flat = (iy * nx + ix).ravel()
        sel = inside & (TH >= edges[i]) & (TH < edges[i + 1])
        tot = np.bincount(flat, weights=block.ravel(), minlength=nx * ny)[sel]
        cnt = np.bincount(flat, minlength=nx * ny)[sel]
        del flat, ix, iy
        vals = np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)
        empty = cnt == 0
        if empty.any():  # the nearest sample
            ia = np.clip(np.searchsorted(lon_s, TH[sel][empty]), 0, lon_s.size - 1)
            ib = np.clip(np.searchsorted(d, R[sel][empty]), 0, d.size - 1)
            vals[empty] = block[ia, ib]
        sc = colour_scale(q, block[:, ::7])
        scales.append(sc)
        img.reshape(-1, 3)[sel] = rgb(q, vals, sc)
        print(f"{q}: {rows.size} longitudes x {d.size} slices, {empty.mean():.1%} empty pixels "
              f"({time.time() - t0:.0f} s)")
    del R, TH, inside

    # ------------------------------------------------------------------ figure
    ax_h = W * (y_hi - y_lo) / (2 * x_max)
    fig = plt.figure(figsize=(W, ax_h))
    ax = fig.add_axes([0, 0, 1, 1])
    # square pixels: the image is ny whole pixels tall, so it may reach below y_lo by less than one
    ax.imshow(img, extent=[-x_max, x_max, y_hi - ny * px, y_hi], interpolation="nearest", origin="upper",
              rasterized=True)
    ax.set_xlim(-x_max, x_max)
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect("equal")
    ax.axis("off")
    t = np.radians(np.linspace(-args.width / 2, args.width / 2, 400))
    for e in np.radians(edges):  # sector edges
        ax.plot([r_in * np.sin(e), r_out * np.sin(e)], [r_in * np.cos(e), r_out * np.cos(e)], color="w", lw=0.8)
    for r in (r_in, r_out):
        ax.plot(r * np.sin(t), r * np.cos(t), color="k", lw=0.6)
    for z in args.z_arcs:  # faint arcs of constant redshift
        r = r_of_z(z)
        ax.plot(r * np.sin(t), r * np.cos(t), color="w", lw=0.4, alpha=0.6, ls=(0, (4, 3)))
    for e in np.radians(edges[[0, -1]]):
        ax.plot([r_in * np.sin(e), r_out * np.sin(e)], [r_in * np.cos(e), r_out * np.cos(e)], color="k", lw=0.6)

    def edge_ticks(a_deg, side, ticks, title):
        """Ticks on the left (side -1) or right (+1) edge: (radius, label) pairs; title along the edge."""
        a = np.radians(a_deg)
        nrm = side * np.array([np.cos(a), -np.sin(a)])  # outward normal
        for r, lab in ticks:
            p = np.array([r * np.sin(a), r * np.cos(a)])
            ax.plot(*np.c_[p, p + 3 * pt * nrm], color="k", lw=0.6)
            ax.text(*(p + 5 * pt * nrm), lab, ha="right" if side < 0 else "left", va="center", fontsize=FS["tick"])
        rm = 0.5 * (r_in + r_out)
        p = np.array([rm * np.sin(a), rm * np.cos(a)]) + (8 + 2.2 * FS["tick"]) * pt * nrm
        ax.text(*p, title, ha="center", va="center", rotation=90 - a_deg - (180 if side < 0 else 0), fontsize=FS["title"])

    edge_ticks(edges[0], -1, [(r_of_z(z), f"{z:g}") for z in (5, 6, 8, 10, 15, 35)], "Redshift")
    edge_ticks(edges[-1], 1, [(r_of_z(NU21 / nu - 1), f"{nu}") for nu in (50, 100, 150, 200)],
               "Frequency [MHz]")
    # each sector: a curved colour bar with its tick labels and units on one side, the name on the other
    # (NAME_POS); names and units at the largest size (at most FS["name"], FS["unit"]) at which they fit across
    # their sector, 1 deg to spare
    names = [ARC_NAME.get(q, SPEC[q][0]).split("\n") + [""] for q in qs]
    span = np.radians(edges[1] - edges[0] - 1)

    def fit(lines, cap, r_of_size):
        size = cap
        while size > 6 and max(token_widths(ax, ln, size)[1].sum() for ln in lines) > span * r_of_size(size):
            size -= 0.25
        return size

    r_name = (lambda sz: rn) if NAME_POS == "above" else (lambda sz: r_in - 0.1 - sz * pt)  # noqa: E731
    size_n = fit([nm[0] for nm in names], FS["name"], r_name)
    size_u = [fit([nm[1]], FS["unit"], lambda sz: r_u) for nm in names]  # each units line on its own
    print(f"names at {size_n:g} pt, units at {size_u} pt")
    for i, (q, (cm, norm, _)) in enumerate(zip(qs, scales)):
        m = np.degrees(np.radians(0.5 * (edges[i] + edges[i + 1])))
        inside = NAME_POS == "above"  # the bar under the sector: a shorter arc, so wider margins and fewer ticks
        curved_colour_bar(ax, q, cm, norm, edges[i] + (3 if inside else 2), edges[i + 1] - (3 if inside else 2),
                          rb0, rb1, inside=inside)
        curved_text(ax, names[i][0], r_name(size_n), m, size_n)
        if names[i][1]:
            curved_text(ax, names[i][1], r_u, m, size_u[i])
    # the box size (top right), the sky inside the arc, and where the arc is in the observable Universe (top left)
    L = args.box / 1e3
    xb, yb = x_max - 0.3, y_hi - 0.6
    ax.plot([xb - L, xb], [yb, yb], color="k", lw=1.2, solid_capstyle="butt")
    ax.text(xb, yb - 0.12, f"Box size, {L:g} cGpc", ha="right", va="top", fontsize=FS["note"])
    fd = lightcone_dir(args) / "figure_data.h5"
    if args.sky and fd.exists():
        sky_inside(ax, args, fd, r_u - 0.45, r_of_z, edges)
    elif args.sky:
        print(f"no {fd}: no sky")
    scale_map(fig, args, r_in, r_out, dist[-1], zs[-1])
    out = Path(args.out) if args.out else REPO / "plots" / f"arc_{args.run}"
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf ({time.time() - t0:.0f} s)")


YELLOW = "#ffd54f"  # the sky's redshift on the arc and the angular plane on the sky
COSMO = dict(H0=67.66, Om0=0.30964144154550644, Ob0=0.04897468161869667)  # EOS26 (Planck 2018, m_nu 0.06 eV)
Y_HE = 0.24  # helium mass fraction of EOS26 (21cmFAST's default)
LIN_TICKS = {"neutral_fraction": [0, 0.5, 1], RSD: [-100, -50, 0], "brightness_temp": [-100, -50, 0],
             "cumulative_recombinations": [0, 1, 2, 3], "los_velocity": [-400, 0, 400]}


def ticks(q, norm, nmax=4):
    """Tick positions (in the units of the colour scale) and labels: values, also for log scales; at most nmax."""
    lo, hi = norm.vmin, norm.vmax
    scale = SPEC[q][3]
    if scale == "log":  # whole powers of ten, at most four
        e = np.arange(np.ceil(lo - 1e-9), np.floor(hi + 1e-9) + 1)
        e = e[:: int(np.ceil(e.size / nmax))]
        lab = {0: "1", 1: "10"}
        return e, [lab.get(int(k), f"$10^{{{int(k)}}}$") for k in e]
    if scale == "log1p":
        v = np.array([v for v in (0.3, 0.5, 1, 2, 3, 5) if lo <= np.log10(v) <= hi])
        return np.log10(v), [f"{x:g}" for x in v]
    from matplotlib.ticker import MaxNLocator

    t = LIN_TICKS.get(q) or MaxNLocator(nmax).tick_values(lo, hi)
    t = [x for x in t if lo - 1e-9 <= x <= hi + 1e-9]
    return np.array(t), [f"{x:g}".replace("-", "−") for x in t]


FS = {"tick": 9.5, "title": 11, "name": 11, "unit": 10, "note": 10, "cbar": 9}  # arc font sizes [pt]; names, units: at most
NAME_POS = "above"  # "above": name above the sector, colour bar under it; "sector": name under, colour bar above


def token_widths(ax, s, size):
    """The characters (and $...$ groups) of s and their widths in page units at a font size."""
    import re

    from matplotlib.font_manager import FontProperties

    renderer = ax.figure.canvas.get_renderer()
    prop = FontProperties(family="STIXGeneral", size=size)
    per_px = (ax.transData.inverted().transform((1, 0)) - ax.transData.inverted().transform((0, 0)))[0]
    tokens = re.findall(r"\$[^$]*\$|.", s)
    w = np.array([renderer.get_text_width_height_descent(t, prop, ismath=t.startswith("$"))[0] for t in tokens])
    return tokens, w * per_px


def curved_text(ax, s, r, a_mid, size):
    """s along the arc of radius r (page units), centred on the page angle a_mid (degrees clockwise from up),
    baseline on the arc, reading left to right. Each character (or $...$ group) is placed on its own."""
    tokens, w = token_widths(ax, s, size)
    centres = np.cumsum(w) - w / 2 - w.sum() / 2  # arc length of each token's centre
    for t, c in zip(tokens, centres):
        a = np.radians(a_mid) + c / r
        ax.text(r * np.sin(a), r * np.cos(a), t, ha="center", va="baseline", rotation=-np.degrees(a),
                rotation_mode="anchor", fontsize=size)


def curved_colour_bar(ax, q, cm, norm, a0, a1, r0, r1, n=256, inside=False):
    """A colour bar along an arc of the page (angles a0 < a1 in degrees, clockwise from up; radii r0 < r1),
    values increasing clockwise, with ticks and labels on its outer side (inside: on its inner side)."""
    a = np.radians(np.linspace(a0, a1, n + 1))
    r = np.array([r0, r1])
    X, Y = r[:, None] * np.sin(a)[None, :], r[:, None] * np.cos(a)[None, :]
    v = np.linspace(norm.vmin, norm.vmax, n)
    ax.pcolormesh(X, Y, v[None, :], cmap=cm, norm=norm, shading="flat", rasterized=True)
    for rr in r:
        ax.plot(rr * np.sin(a), rr * np.cos(a), color="k", lw=0.4)
    for aa in a[[0, -1]]:
        ax.plot(r * np.sin(aa), r * np.cos(aa), color="k", lw=0.4)
    size = FS["cbar"] - (1 if inside else 0)
    last = None  # arc position and half width of the last label drawn: labels that would touch it are left out
    for t, lab in zip(*ticks(q, norm, 3 if inside else 4)):
        aa = np.radians(a0 + (t - norm.vmin) / (norm.vmax - norm.vmin) * (a1 - a0))
        rl = (r0 - 0.1) if inside else (r1 + 0.1)
        half = 0.5 * token_widths(ax, lab, size)[1].sum()
        if last is not None and aa * rl - last[0] < last[1] + half + 0.1:
            continue
        last = (aa * rl, half)
        re, sgn = (r0, -1) if inside else (r1, 1)
        ax.plot([re * np.sin(aa), (re + sgn * 0.07) * np.sin(aa)], [re * np.cos(aa), (re + sgn * 0.07) * np.cos(aa)],
                color="k", lw=0.4)
        ax.text(rl * np.sin(aa), rl * np.cos(aa), lab, ha="center", va="top" if inside else "bottom",
                rotation=-np.degrees(aa), rotation_mode="anchor", fontsize=size)


def sky_inside(ax, args, path, top, r_of_z, edges):
    """Inside the arc, below the page height top: the whole sky of args.sky_quantity at the exported slice nearest
    args.sky_z (Mollweide, its half-width args.sky_size on the page) and, at its centre, a lens: args.sky_zoom
    degrees of the patch (gnomonic) enlarged in a disc of radius args.lens; both in the colours of that quantity's
    sector. Yellow: the redshift of the sky on the arc. For the
    21-cm signal with RSDs, the patch has only brightness_temp (no velocity terms) for the lens."""
    import healpy as hp

    q = args.sky_quantity
    with h5py.File(path, "r") as f:
        zsl = f["slice_redshift"][:]
        i = int(np.argmin(np.abs(zsl - args.sky_z)))
        z = float(zsl[i])
        full = f[f"healpix/{q}"][i].astype(np.float64)
        qp = q if f"patch/{q}" in f else "brightness_temp"
        patch, pix = f[f"patch/{qp}"][i].astype(np.float64), f["patch/pixels"][:]
        nside_p = int(f.attrs["patch_nside"])
    cm, norm, transform = colour_scale(q, full)
    cm = cm.with_extremes(bad="none")
    a = args.sky_size
    yc = top - a / 2
    mw = hp.projector.MollweideProj(xsize=1600)
    img = mw.projmap(full, lambda x, y, zz: hp.vec2pix(hp.npix2nside(full.size), x, y, zz))
    img = np.where(np.isfinite(img) & (img > -1e30), img, np.nan)
    ax.imshow(transform(img), cmap=cm, norm=norm, origin="lower", extent=[-a, a, yc - a / 2, yc + a / 2],
              interpolation="nearest", rasterized=True, zorder=3)
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(a * np.cos(t), yc + a / 2 * np.sin(t), color="k", lw=0.5, zorder=4)
    # the lens: a disc of the patch around (lon, lat) = (0, 0), east to the left as on the Mollweide
    R, s2 = args.lens, args.sky_zoom / 2
    g = np.radians(np.linspace(-s2, s2, 900))
    GX, GY = np.meshgrid(g, g)
    ip = hp.vec2pix(nside_p, np.ones_like(GX), GX, GY)
    j = np.clip(np.searchsorted(pix, ip), 0, pix.size - 1)
    zoom = np.where((pix[j] == ip) & (np.hypot(GX, GY) <= np.radians(s2)), patch[j], np.nan)
    ax.imshow(transform(zoom), cmap=cm, norm=norm, origin="lower", extent=[R, -R, yc - R, yc + R],
              interpolation="nearest", rasterized=True, zorder=6)
    for lw, c in ((2.2, "w"), (0.8, "k")):
        ax.plot(R * np.cos(t), yc + R * np.sin(t), color=c, lw=lw, zorder=7)
    r = r_of_z(z)
    tt = np.radians(np.linspace(edges[0], edges[-1], 400))
    ax.plot(r * np.sin(tt), r * np.cos(tt), color=YELLOW, lw=1.0, zorder=5)
    if qp != q:
        print(f"lens: patch/{qp} (no patch/{q})")


def scale_map(fig, args, r_in, r_out, d_lc, z_lc):
    """Top left: the observer, z = 5 and 35, the CMB and the horizon to scale, with the arc's wedge in yellow, each
    named in the diagram, and "To scale" under it.
    The distances beyond the lightcone use the EOS26 cosmology (COSMO), checked against the lightcone's."""
    from astropy.cosmology import Planck18
    from matplotlib.patches import Circle
    from scipy.integrate import quad

    cosmo = Planck18.clone(**COSMO)
    dh = 299792.458 / cosmo.H0.value / 1e3  # c/H0 [cGpc]
    chi = lambda la: quad(lambda x: dh / (np.exp(x) * cosmo.efunc(np.exp(-x) - 1)), la, 0, limit=400)[0]  # noqa: E731
    if abs(chi(-np.log1p(z_lc)) / d_lc - 1) > 1e-3:
        print(f"scale map: the cosmology gives {chi(-np.log1p(z_lc)):.4f} cGpc at z = {z_lc:.2f}, the lightcone {d_lc:.4f}")
    r_cmb, r_hor = chi(-np.log1p(1100.0)), chi(np.log(1e-12))
    ins = fig.add_axes([0.01, 0.68, 0.15, 0.31])
    ins.set_aspect("equal")
    ins.axis("off")
    th = np.radians(np.linspace(90 - args.width / 2, 90 + args.width / 2, 100))
    ins.fill(np.r_[r_in * np.cos(th), r_out * np.cos(th[::-1])], np.r_[r_in * np.sin(th), r_out * np.sin(th[::-1])],
             color=YELLOW, lw=0)
    # the CMB and the horizon are 0.28 cGpc apart (< 1 pt on the page): thicker, the red on top of the black
    for r, c, lw, zo in ((r_in, "0.5", 0.6, 2), (r_out, "0.5", 0.6, 2), (r_hor, "k", 1.4, 2), (r_cmb, "#c8433f", 1.0, 3)):
        ins.add_patch(Circle((0, 0), r, fill=False, color=c, lw=lw, zorder=zo))
    ins.plot(0, 0, "o", color="k", ms=2)
    fs = FS["note"] - 3.5
    ins.text(0, -0.6, "Observer", ha="center", va="top", fontsize=fs)
    for r, lab in ((r_in, "$z=5$"), (r_out, "$z=35$")):  # on the lower half, which the wedge leaves free
        ins.text(0, -r + 0.35, lab, ha="center", va="bottom", fontsize=fs, color="0.35")
    ins.text(0, r_hor + 0.3, "CMB", ha="center", va="bottom", fontsize=fs, color="#c8433f")
    a = np.radians(-38)
    ins.text((r_hor + 0.25) * np.cos(a), (r_hor + 0.25) * np.sin(a), "Horizon", ha="left", va="top", fontsize=fs)
    ins.set_xlim(-1.02 * r_hor, 1.02 * r_hor)
    ins.set_ylim(-1.02 * r_hor, 1.14 * r_hor)  # room for "CMB" above
    ins.text(0, -1.06 * r_hor, "To scale", ha="center", va="top", fontsize=FS["note"] - 2)


# ====================================================================== the bands
BAND_FS = {"label": 10, "cbar": 9, "axis": 12}  # font sizes of the bands figures [pt], at the full page width
BAND_LABEL_W = 0.32  # inches for the vertical labels right of the colour bars (two lines)
ROMAN = ["i", "ii", "iii", "iv", "v", "vi", "vii", "viii", "ix", "x", "xi", "xii", "xiii", "xiv", "xv"]
# Short labels of the bands figure (the caption names the quantities and gives the other units; log is log10)
BAND_LABELS = {"density": r"$\log(1+\delta)$", "los_velocity": "$v_\\parallel$\n[km s$^{-1}$]",
               "sfrd_acg": r"$\log\dot\rho_\ast^{\rm ACG}$", "sfrd_mcg": r"$\log\dot\rho_\ast^{\rm MCG}$",
               "n_ion": r"$\log N_{\rm ion}$", "xray_emissivity": r"$\log\epsilon_{\rm X}$", "J_21_LW": r"$\log J_{21}$",
               "ionisation_rate_G12": r"$\log\Gamma_{12}$", "kinetic_temp_neutral": "$\\log T_{\\rm K}$\n[K]",
               "gas_temperature": "$\\log T$\n[K]",
               "spin_temperature": "$\\log T_{\\rm S}$\n[K]", "neutral_fraction": r"$x_{\rm HI}$",
               "cumulative_recombinations": r"$N_{\rm rec}$", RSD: "$\\delta T_{\\rm b}$\n[mK]",
               **{q: "$\\log I_{\\rm [C\\,II]}$\n[Jy sr$^{-1}$]" for q in CII_QUANTITIES}}


def draw_bands(plt, entries, args, out, label_size=BAND_FS["label"], label_w=BAND_LABEL_W):
    """Bands of lightcone planes, one under the other, to scale in comoving distance (transverse width
    --band-width cMpc), z = --zmin to --zmax, each with its colour bar and, right of it, its label (label_w inches
    wide; a newline puts the units on a second line), and its roman numeral on the left, by which the text refers
    to it.
    entries: [(label, colour-scale quantity, plane (n_cells, n_slices) in physical units, distances [cGpc], z)]."""
    W, n = args.fig_width, len(entries)
    cbw, cb_pad, tick_w = 0.012, 0.006, 0.42  # colour bar: width, gap (figure fractions), tick labels (inches)
    num_w = 0.34  # inches: the roman numerals left of the bands
    left = 0.035 + num_w / W  # left edge of the bands; the right one leaves room for the colour bars and the labels
    right = 1 - cb_pad - cbw - (tick_w + label_w + 0.02) / W
    spans = []
    for _, _, _, dist, zs in entries:
        keep = (zs >= args.zmin) & (zs <= args.zmax)
        spans.append((keep, dist[keep][0], dist[keep][-1]))
    d0, d1 = min(s[1] for s in spans), max(s[2] for s in spans)
    band_h = args.vscale * W * (right - left) * (args.band_width / 1e3) / (d1 - d0)  # inches
    gap, top, bottom = 0.05, 0.5, 0.5
    H = top + bottom + n * band_h + (n - 1) * gap
    fig = plt.figure(figsize=(W, H))
    for i, ((label, q, plane, dist, zs), (keep, a0, a1)) in enumerate(zip(entries, spans)):
        y0 = 1 - (top + (i + 1) * band_h + i * gap) / H
        ax = fig.add_axes([left, y0, right - left, band_h / H])
        cm, norm, transform = colour_scale(q, plane[:, keep])
        ax.imshow(transform(plane[:, keep]), extent=[a0, a1, 0, args.band_width], origin="lower", cmap=cm, norm=norm,
                  aspect="auto", interpolation=interpolation(plane.shape[0], band_h, args.dpi), rasterized=True)
        ax.set_xlim(d0, d1)
        ax.set_yticks([])
        cax = fig.add_axes([right + cb_pad, y0, cbw, band_h / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax)
        cb.ax.tick_params(labelsize=BAND_FS["cbar"], length=1.5, pad=1)
        cb.set_label(label, fontsize=label_size, linespacing=1.15, labelpad=3)
        fig.text(left - 0.06 / W, y0 + 0.5 * band_h / H, f"({ROMAN[i]})", ha="right", va="center",
                 fontsize=BAND_FS["label"])
        cb.outline.set_linewidth(0.4)
        # the two ends of the colour scale, their labels aligned inwards so that they do not touch those of the
        # next band
        cb.set_ticks([norm.vmin, norm.vmax], labels=[f"{norm.vmin:g}".replace("-", "\u2212"), f"{norm.vmax:g}".replace("-", "\u2212")])
        lo, hi = cb.ax.get_yticklabels()
        lo.set_va("bottom")
        hi.set_va("top")
        zt = [z for z in (5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 35) if d0 <= np.interp(z, zs, dist) <= d1]
        ax.set_xticks(np.interp(zt, zs, dist))
        ax.set_xticklabels([f"{z:g}" for z in zt] if i == n - 1 else [])
        if i == 0:
            top_ax = ax.secondary_xaxis("top", functions=(lambda x: x, lambda x: x))
            nus = [nu for nu in (50, 60, 75, 100, 125, 150, 200) if d0 <= np.interp(NU21 / nu - 1, zs, dist) <= d1]
            top_ax.set_xticks(np.interp([NU21 / nu - 1 for nu in nus], zs, dist))
            top_ax.set_xticklabels([str(nu) for nu in nus])
            top_ax.set_xlabel("Frequency [MHz]", fontsize=BAND_FS["axis"])
            top_ax.tick_params(labelsize=BAND_FS["axis"])
        ax.tick_params(length=2, labelsize=BAND_FS["axis"])
    ax.set_xlabel("Redshift", fontsize=BAND_FS["axis"])
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf: {n} bands of {args.band_width:g} cMpc")


def bands(args):
    """One plane of the rect lightcone of each quantity (box cells x = 0, the first --band-width cMpc in y)."""
    path = lightcone_dir(args) / "figure_data.h5"
    if not path.exists():
        sys.exit(f"no {path}: run postprocess/export_figure_data.py on Gadi and copy its output here")
    path_lim = lim_dir(args) / "figure_data.h5"  # the line intensities (their own slices)
    n_cells = int(round(args.band_width / args.cell))
    entries, missing = [], []
    for q in args.quantities or BANDS:
        p = path_lim if is_line(q) else path
        if not p.exists():
            missing.append(q)
            continue
        with h5py.File(p, "r") as f:
            if f"rect/{q}" not in f:
                missing.append(q)
                continue
            dist = f["lightcone_distances"][:] / 1e3  # cGpc
            zs = f["lightcone_redshifts"][:]
            entries.append((BAND_LABELS.get(q, SPEC[q][1]), q, physical(q, f[f"rect/{q}"][:n_cells], zs), dist, zs))
    if missing:
        print(f"not in {path} or {path_lim}: {missing}")
    draw_bands(style(), entries, args, Path(args.out) if args.out else REPO / "plots" / f"bands_{args.run}")


def interpolation(rows, height, dpi):
    """nearest when the image has fewer rows than the band has pixels, else antialiased (no aliasing)."""
    return "antialiased" if rows > height * dpi else "nearest"


# EOS16 (Mesinger et al. 2016, Fig. 4): the strip of the faint-galaxies model made by delT_make_light_rectangle.m in
# plots/EOS16: three 1600 Mpc light-travel boxes from z = 5 to 86.52, linear in comoving distance (h = 0.678,
# Omega_m = 0.308 give the redshifts of the box ends to 0.1%) between the axes frame at pixels (x0, x1, y0, y1)
EOS16_STRIP = REPO / "plots" / "EOS16" / "SmallHII_1024" / "Pics" / "Strips" / "delT_SmallHII_1024.png"
EOS16_FRAME = (287, 4254, 103, 1285)
EOS16_TRIM = 8  # pixels inside the frame left out at the top and bottom: the tick marks
EOS16_DEPTH, EOS16_BOX = 4800.0, 1600.0  # Mpc
EOS16_TB = (-200, 30)  # mK


def eos16_colormap():
    """The 21-cm colour map of EOS16 (delT_make_light_rectangle.m: 1 mK per colour from -200 to 30 mK)."""
    seg = [((1, 1, 1), (1, 1, 0), 50), ((1, 1, 0), (1, 0.5, 0), 50), ((1, 0.5, 0), (1, 0, 0), 50),
           ((1, 0, 0), (0, 0, 0), 50), ((0, 0, 0), (0, 0, 1), 10), ((0, 0, 1), (0, 1, 1), 20)]
    return colors.ListedColormap(np.concatenate([np.linspace(a, b, n) for a, b, n in seg]), "EOS16")


def eos16_strip(z):
    """The columns of the EOS16 strip at redshifts z (nearest pixel), rows from the top, and the transverse range
    they cover (Mpc)."""
    from astropy.cosmology import FlatLambdaCDM
    from PIL import Image

    im = np.asarray(Image.open(EOS16_STRIP).convert("RGB"))
    x0, x1, y0, y1 = EOS16_FRAME
    d = FlatLambdaCDM(H0=67.8, Om0=0.308).comoving_distance([5.0, *z]).value
    cols = np.rint(x0 + (d[1:] - d[0]) / EOS16_DEPTH * (x1 - x0)).astype(int)
    t = EOS16_TRIM
    return im[y0 + t:y1 - t + 1][:, cols], (t / (y1 - y0) * EOS16_BOX, (1 - t / (y1 - y0)) * EOS16_BOX)


def releases(args):
    """The 21-cm signal of EOS16, EOS21 and EOS26, one under the other, aligned in redshift, on the EOS16 colours."""
    plt = style()
    with h5py.File(lightcone_dir(args) / "figure_data.h5", "r") as f:
        dist = f["lightcone_distances"][:]  # cMpc
        zs = f["lightcone_redshifts"][:]
        eos26 = f[f"rect/{RSD}"][:]
    W, fs = args.fig_width, {"tick": 10, "label": 11.5, "name": 9}  # font sizes [pt]
    left, right = 0.66, 0.92  # inches: the transverse axis; the colour bar and its labels
    pw = W - left - right
    d0, d1 = np.interp([args.zmin, args.zmax], zs, dist)
    d_out = np.linspace(d0, d1, int(pw * args.dpi))
    z_out = np.interp(d_out, dist, zs)
    cols = lambda z: np.rint(np.interp(z_out, z, np.arange(z.size))).astype(int)  # noqa: E731
    rgb16, (lo16, hi16) = eos16_strip(z_out)
    d21 = REPO / "plots" / "EOS21" / "Lightcones"
    z21 = np.fromfile(d21 / "lightcone_redshifts.bin")
    n21 = int(round(np.sqrt((d21 / "lightcone_brightness_temp.bin").stat().st_size / 4 / z21.size)))
    lc21 = np.memmap(d21 / "lightcone_brightness_temp.bin", dtype=np.float32, mode="r").reshape(n21, n21, z21.size)
    cell21 = np.diff(np.fromfile(d21 / "lightcone_distances.bin")[:2])[0]
    panels = [("EOS16 (faint galaxies)", rgb16, (lo16, hi16)),
              ("EOS21", np.array(lc21[0])[:, cols(z21)], (0, n21 * cell21)),
              ("EOS26", eos26[:, cols(zs)], (0, eos26.shape[0] * args.cell))]
    spans = [extent for _, _, extent in panels]
    heights = [args.vscale * pw * (hi - lo) / (d1 - d0) for lo, hi in spans]  # inches
    gap, top, bottom = 0.08, 0.58, 0.55
    H = top + bottom + sum(heights) + gap * (len(panels) - 1)
    fig = plt.figure(figsize=(W, H))
    cm, norm = eos16_colormap(), colors.Normalize(*EOS16_TB)
    zt = [z for z in (5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 35) if args.zmin <= z <= args.zmax]
    nus = [nu for nu in (40, 50, 60, 75, 100, 125, 150, 200) if args.zmin <= NU21 / nu - 1 <= args.zmax]
    y = H - top
    for i, ((name, img, extent), (lo, hi), h) in enumerate(zip(panels, spans, heights)):
        y -= h
        ax = fig.add_axes([left / W, y / H, pw / W, h / H])
        interp = interpolation(img.shape[0], h, args.dpi)
        if img.ndim == 3:  # EOS16: the image, rows from the top
            ax.imshow(img, extent=[d0, d1, *extent[::-1]], aspect="auto", interpolation=interp, rasterized=True)
        else:
            ax.imshow(img, extent=[d0, d1, *extent], origin="lower", cmap=cm, norm=norm, aspect="auto",
                      interpolation=interp, rasterized=True)
        ax.set_ylim(lo, hi)
        ax.set_yticks([v for v in range(0, 2251, 500) if lo <= v <= hi])
        ax.set_ylabel("cMpc", fontsize=fs["label"], labelpad=2)
        ax.text(0.008, 0.96, name, transform=ax.transAxes, ha="left", va="top", color="w", fontsize=fs["name"])
        ax.set_xlim(d0, d1)
        ax.set_xticks(np.interp(zt, zs, dist), [f"{z:g}" for z in zt] if i == len(panels) - 1 else [])
        ax.tick_params(length=2.5, labelsize=fs["tick"])
        if i == 0:
            top_ax = ax.secondary_xaxis("top")
            top_ax.set_xticks(np.interp([NU21 / nu - 1 for nu in nus], zs, dist), [str(nu) for nu in nus])
            top_ax.tick_params(length=2.5, labelsize=fs["tick"])
            top_ax.set_xlabel("Frequency [MHz]", fontsize=fs["label"])
        y -= gap
    ax.set_xlabel("Redshift", fontsize=fs["label"])
    cax = fig.add_axes([(W - right + 0.1) / W, bottom / H, 0.12 / W, (H - top - bottom) / H])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), cax=cax, ticks=np.arange(-180, 31, 30))
    cb.set_label(r"$\delta T_{\rm b}$ [mK]", fontsize=fs["label"])
    cb.ax.tick_params(labelsize=fs["tick"], length=2.5)
    cb.outline.set_linewidth(0.4)
    out = Path(args.out) if args.out else REPO / "plots" / "releases_21cm"
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf")


# ====================================================================== global histories
# One colour per release (Dani, 25 Nov: EOS26 black, EOS21 #F1CD00, EOS16 #006C9A or #3DF0AE); within a release
# the fiducial run is solid and the variant dashed; EOS26 lines thicker. "EOS26": the fiducial run in the figures
# without the early-EoR run.
EOS_STYLE = {"EOS26": dict(color="k", lw=1.8, ls="-", zorder=6),
             "EOS26 fiducial": dict(color="k", lw=1.8, ls="-", zorder=6),
             "EOS26 early EoR": dict(color="k", lw=1.8, ls="--", zorder=5),
             "EOS21": dict(color="#F1CD00", lw=1.4, ls="-", zorder=4),
             "EOS16 faint galaxies": dict(color="#006C9A", lw=1.2, ls="-", zorder=4),
             "EOS16 bright galaxies": dict(color="#006C9A", lw=1.2, ls="--", zorder=4)}
EOS16_RUNS = {"EOS16 faint galaxies": "SmallHII_1024", "EOS16 bright galaxies": "LargeHII_1024"}
K_PS = 0.1  # 1/cMpc, the scale of the power-spectrum panel
GFS = {"label": 12, "tick": 10.5, "legend": 9.5}  # font sizes of the global figure [pt]
COLUMN_WIDTH = 3.46  # inches: the A&A column (88 mm)
SHORT_NAMES = {"EOS16 faint galaxies": "EOS16 faint", "EOS16 bright galaxies": "EOS16 bright"}  # legends inside a panel
COLUMN_FS = {"label": 10.5, "tick": 9.5, "legend": 9}  # font sizes of a one-column figure, printed at full size [pt]


def delta2_at(k, d2, k0=K_PS):
    """Delta^2 at k0 by log-log interpolation over the finite bins (rows of d2: redshifts; k shared or per row)."""
    d2 = np.atleast_2d(d2)
    out = []
    for kr, row in zip(np.broadcast_to(k, d2.shape), d2):
        ok = np.isfinite(row) & (row > 0) & (kr > 0)
        out.append(10 ** np.interp(np.log10(k0), np.log10(kr[ok]), np.log10(row[ok])) if ok.sum() > 1 else np.nan)
    return np.array(out)


def run_lc_dir(cache_name):
    """Lightcone directory of a cache, as postprocess/lightcone makes it (laptop: <repo>/<cache>/lightcones)."""
    sys.path.insert(1, str(REPO / "run_scripts"))
    sys.path.insert(1, str(REPO / "postprocess" / "lightcone"))
    import eos_lightcones as el
    import settings

    return el.default_out_dir(settings.DATA_ROOT / cache_name)


def store_means(lc, qs):
    """{q: (z, box mean)} at the node redshifts from the complete angular-plane stores in lc."""
    out = {}
    for q in qs:
        p = lc / "angular_plane" / f"{q}.h5"
        if p.exists():
            with h5py.File(p, "r") as h:
                if h.attrs.get("complete", False):
                    out[q] = (h["node_redshifts"][:], h["global_mean"][:])
    return out


def ps_curve(lc):
    """(z, Delta^2 at K_PS) of the snapshots (power_spectra.py --coeval): with the dv/dr term if made, else the
    snapshots without it (coeval_brightness_temp.npz, from the first version of --coeval); None if neither."""
    for name in ("coeval_brightness_temp_dvdr", "coeval_brightness_temp"):
        p = lc / "power_spectra" / f"{name}.npz"
        if p.exists():
            if name == "coeval_brightness_temp":
                print(f"{p}: snapshots without the dv/dr term")
            d = np.load(p)
            return d["z"], delta2_at(d["k"], d["delta2"])
    return None


def run_means(cache_name):
    """{quantity: (z, box mean)} of x_HI and T_b from the angular-plane stores of an EOS26 run, and (z, Delta^2 at
    K_PS) from its power spectra."""
    lc = run_lc_dir(cache_name)
    out = store_means(lc, ["neutral_fraction", "brightness_temp"])
    ps = ps_curve(lc)
    if ps:
        out["delta2"] = ps
    return out


def other_releases():
    """{release: {quantity: (z, values)}} of EOS21 (plots/EOS21) and EOS16 (plots/EOS16, 1024^3 runs)."""
    import re

    rel = {}
    d21 = REPO / "plots" / "EOS21"
    if d21.exists():
        z = np.fromfile(d21 / "Global" / "node_redshifts.bin")
        g = lambda n: np.fromfile(d21 / "Global" / f"global_{n}.bin")  # noqa: E731
        # the snapshot power spectra (unsorted redshifts); their k values were halved locally on 2 Dec 2026 (the
        # released ones are twice too large; original in Claude outputs/ps_bumps/)
        k = np.fromfile(d21 / "Power" / "1pt5Gpc_EOS_coeval_pow_kbins.bin")
        zc = np.fromfile(d21 / "Power" / "1pt5Gpc_EOS_coeval_pow_zlist.bin")
        p = np.fromfile(d21 / "Power" / "1pt5Gpc_EOS_coeval_pow_P21.bin").reshape(zc.size, k.size)
        o = np.argsort(zc)
        rel["EOS21"] = {"brightness_temp": (z, g("brightness_temp")), "neutral_fraction": (z, g("xH")),
                        "delta2": (zc[o], delta2_at(k, p[o]))}
    for name, run in EOS16_RUNS.items():
        d = REPO / "plots" / "EOS16" / run / "Output_files"
        if not d.exists():
            continue
        rows = []  # power-spectrum files: z, neutral fraction and mean T_b in the name, (k, Delta^2, error) inside
        for f in (d / "Deldel_T_power_spec").glob("ps_no_halos_z*_1024_1600Mpc_v3"):
            m = re.search(r"_z([\d.]+)_nf([\d.]+)_.*_aveTb(-?[\d.]+)_", f.name)
            kk, d2 = np.loadtxt(f, usecols=(0, 1), unpack=True)
            rows.append((float(m[1]), float(m[2]), float(m[3]), delta2_at(kk, d2)[0]))
        z, nf, tb, d2 = np.array(sorted(rows)).T
        rel[name] = {"brightness_temp": (z, tb), "neutral_fraction": (z, nf), "delta2": (z, d2)}
    return rel


def lines(ax, models, key, **kw):
    """Plot quantity key of every model that has it."""
    for name, d in models.items():
        if key in d:
            ax.plot(*d[key], **{**EOS_STYLE[name], **kw})


def finish(fig, plt, axs, models, args, name, top, extra=(), legend_ax=None, fs=None):
    """The models (and extra (handle, label) pairs) above the panels, or inside legend_ax, font sizes (fs, default
    GFS), and the files plots/<name>_<run>.{png,pdf}."""
    fs = fs or GFS
    handles = [plt.Line2D([], [], **{k: v for k, v in EOS_STYLE[n].items() if k != "zorder"}) for n in models]
    names = list(models) if legend_ax is None else [SHORT_NAMES.get(n, n) for n in models]  # inside: short names
    entries = (handles + [h for h, _ in extra], names + [lab for _, lab in extra])
    if legend_ax is None:
        fig.legend(*entries, loc="upper center", ncol=3, fontsize=fs["legend"] + 0.5, frameon=False, handlelength=2.4,
                   columnspacing=1.5)
    else:
        legend_ax.legend(*entries, loc="lower right", fontsize=fs["legend"], frameon=False, handlelength=1.3,
                         labelspacing=0.3, borderaxespad=0.3)
    for ax in axs:
        ax.tick_params(labelsize=fs["tick"], length=2.5)
        ax.yaxis.label.set_size(fs["label"])
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel("Redshift", fontsize=fs["label"])
    fig.tight_layout(pad=0.3, w_pad=1.0, h_pad=0.4, rect=(0, 0, 1, top))
    out = Path(args.out) if args.out else REPO / "plots" / f"{name}_{args.run}"
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf")


KAPPA_UV = 1.15e-28  # M_sun/yr per erg/s/Hz: Madau & Dickinson (2014), Salpeter IMF; also 21cmFAST's
# Harikane et al. (2024, Table 4): spectroscopic 1-sigma lower limits on log rho_SFR,UV [M_sun/yr/Mpc^3], M_UV < -18,
# Salpeter, no dust correction: (z_ave, value, +err, -err)
HARIKANE24 = [(8.90, -2.94, 0.23, 0.27), (10.04, -3.38, 0.38, 0.39), (11.97, -3.59, 0.23, 0.31)]


def madau14(z):
    """The cosmic SFRD fit of Madau & Dickinson (2014, Eq. 15), M_sun/yr/Mpc^3 (Salpeter)."""
    return 0.015 * (1 + z) ** 2.7 / (1 + ((1 + z) / 2.9) ** 5.6)


def uv_sfrd(path, muv_lim=-18.0):
    """(z, SFRD) of the galaxies brighter than muv_lim in uv_luminosity_functions.npz: KAPPA_UV times their UV
    luminosity density (intrinsic M_UV, AB)."""
    d = np.load(path)
    centre = 0.5 * (d["muv_edges"][1:] + d["muv_edges"][:-1])
    lum = 10 ** ((51.63 - centre) / 2.5)  # erg/s/Hz
    return d["z"], KAPPA_UV * (d["counts"] * lum * (centre < muv_lim)).sum(axis=1) / d["volume"]


def sfrd(args):
    """One column: the SFRD of both EOS26 runs (box means), that of their bright galaxies, and the observations."""
    plt = style()
    runs = {"EOS26 fiducial": "EOS26_cache", "EOS26 early EoR": "EOS26_earlyEoR_cache"}
    fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, 3.0))
    for name, cache in runs.items():
        m = store_means(run_lc_dir(cache), ["sfrd_acg", "sfrd_mcg"])
        z, acg = m["sfrd_acg"]
        o = np.argsort(z)
        z, acg = z[o], acg[o]
        zm, mcg = m["sfrd_mcg"]
        mcg = np.interp(z, zm[np.argsort(zm)], mcg[np.argsort(zm)])
        st = {k: v for k, v in EOS_STYLE[name].items() if k != "zorder"}
        if name == "EOS26 fiducial":
            ax.semilogy(z, (acg + mcg) * SECONDS_PER_YEAR, **st, label="ACGs + MCGs")
            ax.semilogy(z, acg * SECONDS_PER_YEAR, color="k", lw=1.0, ls="--", label="ACGs")
            ax.semilogy(z, mcg * SECONDS_PER_YEAR, color="k", lw=1.0, ls=":", label="MCGs")
            zu, su = uv_sfrd(REPO / cache / "uv_luminosity_functions.npz")
            ax.semilogy(zu, su, "o-", color="k", ms=3.5, lw=0.8, label=r"$M_{\rm UV}<-18$")
        else:
            ax.semilogy(z, (acg + mcg) * SECONDS_PER_YEAR, color="0.55", lw=1.2, ls="-", label="early EoR")
    zz = np.linspace(5, 8, 50)
    ax.semilogy(zz, madau14(zz), color="#d08c2c", lw=1.6, label="Madau & Dickinson (2014)")
    for z0, v, up, lo in HARIKANE24:
        ax.errorbar(z0, 10 ** v, yerr=[[10 ** v - 10 ** (v - lo)], [10 ** (v + up) - 10 ** v]], fmt="^",
                    color="#3b6fb6", ms=5, lw=0.9, capsize=1.5)
    ax.plot([], [], "^", color="#3b6fb6", ms=5, label="Harikane et al. (2024), lower limits")
    ax.set_xlim(args.zmin, args.zmax)
    ax.set_ylim(1e-9, 0.2)
    ax.set_xlabel("Redshift", fontsize=COLUMN_FS["label"])
    ax.set_ylabel(r"SFRD [$M_\odot$ yr$^{-1}$ cMpc$^{-3}$]", fontsize=COLUMN_FS["label"])
    ax.tick_params(labelsize=COLUMN_FS["tick"], length=2.5)
    ax.legend(loc="lower left", fontsize=COLUMN_FS["legend"] - 1, frameon=False, handlelength=1.8, labelspacing=0.3)
    fig.tight_layout(pad=0.3)
    out = Path(args.out) if args.out else REPO / "plots" / f"sfrd_{args.run}"
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf; M_UV < -18:", dict(zip(np.round(zu, 2), np.round(np.log10(su), 2))))


def tau_e(z, x_hi, z_he=3.0):
    """Thomson optical depth of a reionisation history (box-mean x_HI at z), as 21cmFAST's compute_tau: x_HI
    interpolated linearly in z, fully ionised below the lowest z, helium singly ionised like hydrogen and doubly
    below z_he, flat LCDM without radiation (COSMO)."""
    from astropy import constants as const
    from astropy import units as un

    o = np.argsort(z)
    z, x_hi = np.asarray(z)[o], np.asarray(x_hi)[o]
    h0 = (COSMO["H0"] * un.km / un.s / un.Mpc).to_value(1 / un.s)
    n_h = 3 * h0**2 * COSMO["Ob0"] * (1 - Y_HE) / (8 * np.pi * const.G.cgs.value * const.m_p.cgs.value)  # cm^-3
    f_he = Y_HE / (4 * (1 - Y_HE))  # helium atoms per hydrogen atom
    zz = np.linspace(0, z[-1], 20001)
    x_ion = np.where(zz < z[0], 1.0, np.clip(1 - np.interp(zz, z, x_hi), 0, 1))
    electrons = x_ion * (1 + np.where(zz < z_he, 2, 1) * f_he)  # per hydrogen atom
    hubble = h0 * np.sqrt(COSMO["Om0"] * (1 + zz) ** 3 + 1 - COSMO["Om0"])
    integrand = electrons * (1 + zz) ** 2 / hubble
    return const.sigma_T.cgs.value * const.c.cgs.value * n_h * np.trapezoid(integrand, zz)


def eor_history(args):
    """Full width: the neutral fraction of both EOS26 runs, EOS21 and EOS16, with the observations and the
    Qin et al. (2025) band (postprocess/xhi_data.py, as plot_xHI_history.ipynb)."""
    plt = style()
    from matplotlib.patches import Patch

    sys.path.insert(1, str(REPO / "postprocess"))
    import xhi_data

    models = {"EOS26 fiducial": run_means("EOS26_cache"), "EOS26 early EoR": run_means("EOS26_earlyEoR_cache"),
              **other_releases()}
    for name in ("EOS26 fiducial", "EOS26 early EoR"):
        if "neutral_fraction" in models[name]:
            z, x = models[name]["neutral_fraction"]
            o = np.argsort(z)
            z_at = {lev: np.interp(lev, np.maximum.accumulate(x[o]), z[o]) for lev in (0.5, 0.05)}
            print(f"{name}: tau_e = {tau_e(z, x):.4f}, x_HI = 0.5 at z = {z_at[0.5]:.2f}, "
                  f"0.05 at z = {z_at[0.05]:.2f}")
    fig, ax = plt.subplots(figsize=(args.fig_width, 3.4))
    methods = xhi_data.draw_constraints(ax, ms=4, lw=0.8)
    lines(ax, models, "neutral_fraction")
    ax.set_xlim(5, 15)
    ax.set_ylim(-0.04, 1.04)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel(r"$\overline{x}_{\rm HI}$")
    ax.legend(handles=methods, loc="lower right", fontsize=GFS["legend"], frameon=False, handlelength=1.0,
              handletextpad=0.4, borderaxespad=0.4, labelspacing=0.25)
    qin = (Patch(color=xhi_data.QIN25_COLOR, alpha=0.25, lw=0), Patch(color=xhi_data.QIN25_COLOR, alpha=0.6, lw=0))
    finish(fig, plt, [ax], models, args, "eor_history", top=0.86, extra=[(qin, "Qin et al. (2025)")])


def global_21cm(args):
    """One column, 2 x 1: the mean 21-cm brightness temperature of the fiducial run, with the spread of its cells
    (top), and the 21-cm power at k = 0.1/cMpc of its snapshots with the dv/dr term (power_spectra/ of
    postprocess/power_spectra.py --coeval; without it until that is made) (bottom), vs z, with EOS21 and EOS16
    (their snapshot power spectra); the legend inside the top panel."""
    plt = style()
    models = {"EOS26": run_means("EOS26_cache"), **other_releases()}
    fig, (ax_tb, ax_ps) = plt.subplots(2, 1, sharex=True, figsize=(COLUMN_WIDTH, 4.6))

    # the spread of the cells: the 16-84 and 2.5-97.5 percentiles of the fiducial run's angular plane
    p = run_lc_dir("EOS26_cache") / "angular_plane" / "brightness_temp.h5"
    if p.exists():
        with h5py.File(p, "r") as h:
            zl = h["lightcone_redshifts"][::args.every]
            cells = h["lightcone"][:, ::args.every].astype(np.float64)
        lo2, lo1, hi1, hi2 = np.nanpercentile(cells, [2.5, 16, 84, 97.5], axis=0)
        ax_tb.fill_between(zl, lo2, hi2, color="k", alpha=0.08, lw=0, zorder=1)
        ax_tb.fill_between(zl, lo1, hi1, color="k", alpha=0.16, lw=0, zorder=1)
    lines(ax_tb, models, "brightness_temp")
    ax_tb.axhline(0, color="0.6", lw=0.5, zorder=0)
    ax_tb.set_ylabel(r"$\overline{\delta T}_{\rm b}$ [mK]")
    lines(ax_ps, models, "delta2")
    ax_ps.set_yscale("log")
    ax_ps.set_ylim(top=1e3)
    ax_ps.set_ylabel(r"$\Delta^2_{21}$ [mK$^2$]")
    ax_ps.text(0.97, 0.95, rf"$k = {K_PS:g}$ cMpc$^{{-1}}$", transform=ax_ps.transAxes, ha="right", va="top",
               fontsize=COLUMN_FS["legend"])
    for ax in (ax_tb, ax_ps):
        ax.set_xlim(args.zmin, args.zmax)
    finish(fig, plt, [ax_tb, ax_ps], models, args, "global21", top=1.0, legend_ax=ax_tb, fs=COLUMN_FS)


GAIKWAD20 = dict(z=[5.4, 5.6, 5.8], T0=[11000, 10500, 12000], err=[1600, 2100, 2200])  # their abstract
PHASE_COLOR = {"ionised": "#b2182b", "neutral": "#01665e"}  # crimson, dark teal


def phase_temperatures(d):
    """Median log10 T, at every node, of the fully ionised cells at the mean density (|log(1+delta)| < 0.02) and of
    the neutral cells at all densities (phases 0 and 1 of gas_temperature.py; most neutral cells are in voids once
    reionisation is under way); NaN where a phase has < 1% of the cells it is taken from."""
    lt = 0.5 * (d["logT_edges"][1:] + d["logT_edges"][:-1])
    lr = 0.5 * (d["logrho_edges"][1:] + d["logrho_edges"][:-1])
    at_mean = d["counts"][..., np.abs(lr) < 0.02].sum(axis=-1).astype(float)  # (n_z, phase, n_T)
    everywhere = d["counts"].sum(axis=-1).astype(float)
    out = {}
    for phase, c in (("ionised", at_mean[:, 0] / at_mean.sum(axis=(1, 2))[:, None]),
                     ("neutral", everywhere[:, 1] / everywhere.sum(axis=(1, 2))[:, None])):
        cdf = np.cumsum(c, axis=1) / np.maximum(c.sum(1, keepdims=True), 1e-300)
        out[phase] = np.where(c.sum(1) >= 0.01, lt[np.argmax(cdf >= 0.5, axis=1)], np.nan)
    return out


def thermal(args):
    """Full width: violins of log T of the fully ionised and the neutral cells (all densities) of the fiducial run at
    --violin-z. Lines: the temperature at the mean density of the fully ionised cells and the median temperature of
    the neutral cells, T_CMB; points: Gaikwad et al. (2020). Legend inside."""
    plt = style()
    p = REPO / "EOS26_cache" / "gas_temperature.npz"
    if not p.exists():
        sys.exit(f"no {p}: run postprocess/gas_temperature.py on Gadi and copy its output here")
    d = np.load(p)
    fig, ax = plt.subplots(figsize=(args.fig_width, 2.9))
    lt = 0.5 * (d["logT_edges"][1:] + d["logT_edges"][:-1])
    hist = d["counts"][:, :2].sum(axis=(1, 3)).astype(float)  # fully ionised + neutral cells, all densities
    for zv in args.violin_z:
        i = int(np.argmin(np.abs(d["z"] - zv)))
        cdf = np.cumsum(hist[i]) / hist[i].sum()
        keep = (cdf >= 0.005) & (cdf <= 0.995)  # the central 99% of these cells
        w = hist[i][keep] / hist[i][keep].max() * args.violin_width
        ax.fill_betweenx(10 ** lt[keep], d["z"][i] - w, d["z"][i] + w, where=w > 0,  # the phases apart
                         facecolor="0.82", edgecolor="0.25", lw=0.4, zorder=2)
    tm = phase_temperatures(d)
    for phase in ("ionised", "neutral"):
        ax.plot(d["z"], 10 ** tm[phase], color=PHASE_COLOR[phase], lw=1.5, zorder=4)
    zz = np.linspace(args.zmin, args.zmax, 100)
    ax.plot(zz, 2.7255 * (1 + zz), color="0.35", lw=0.9, ls=":", zorder=3)
    g = GAIKWAD20
    ax.errorbar(g["z"], g["T0"], yerr=g["err"], fmt="s", ms=3.5, mfc="w", mec="k", ecolor="k", elinewidth=0.8,
                capsize=1.5, zorder=5)
    ax.set_yscale("log")
    ax.set_xlim(args.zmin - 0.6, args.zmax + 0.6)
    ax.set_ylim(5, 1e5)
    ax.set_ylabel(r"$T$ [K]")
    extra = [(plt.Line2D([], [], color=PHASE_COLOR["ionised"], lw=1.5), r"$T$ at mean density, fully ionised"),
             (plt.Line2D([], [], color=PHASE_COLOR["neutral"], lw=1.5), r"median $T$, neutral"),
             (plt.Line2D([], [], color="0.35", lw=0.9, ls=":"), r"$T_{\rm CMB}$"),
             (plt.Line2D([], [], ls="", marker="s", ms=3.5, mfc="w", mec="k"), "Gaikwad et al. (2020)")]
    handles, labels = zip(*extra)
    ax.legend(handles, labels, loc="upper right", ncol=2, fontsize=GFS["legend"], frameon=False, handlelength=2.0,
              columnspacing=1.2, borderaxespad=0.4)
    ax.tick_params(labelsize=GFS["tick"], length=2.5)
    ax.yaxis.label.set_size(GFS["label"])
    ax.set_xlabel("Redshift", fontsize=GFS["label"])
    fig.tight_layout(pad=0.3)
    out = Path(args.out) if args.out else REPO / "plots" / f"thermal_{args.run}"
    for ext in ("png", "pdf"):
        fig.savefig(out.with_suffix(f".{ext}"), dpi=args.dpi)
    print(f"wrote {out}.png/.pdf")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("arc", "bands", "releases", "eor", "global21", "sfrd", "thermal"))
    p.add_argument("--dir", default=None, help="lightcone directory (default: that of the run)")
    p.add_argument("--lim-dir", default=None,
                   help="line-intensity lightcone directory (default: eos_lightcones.lim_out_dir of the run)")
    p.add_argument("--quantities", nargs="+", default=None)
    p.add_argument("--width", type=float, default=133, help="arc: longitudes shown, deg (default 133: 19 deg per sector)")
    p.add_argument("--zmin", type=float, default=5.0)
    p.add_argument("--zmax", type=float, default=35.0)
    p.add_argument("--pixels", type=int, default=5000, help="arc: image width in pixels (default 5000)")
    p.add_argument("--fig-width", type=float, default=7.0, help="figure width, inches (default 7)")
    p.add_argument("--dpi", type=int, default=600)
    p.add_argument("--box", type=float, default=2250, help="box size, cMpc")
    p.add_argument("--z-arcs", nargs="*", type=float, default=[6, 8, 10, 15, 20],
                   help="arc: redshifts of the faint arcs (default 6 8 10 15 20)")
    p.add_argument("--no-sky", dest="sky", action="store_false", help="arc: without the sky inside the arc")
    p.add_argument("--crop", type=float, default=2.0, help="arc: page bottom, cGpc below the arc's ends (default 2)")
    p.add_argument("--sky-size", type=float, default=4.0, help="arc: half-width of the whole sky, cGpc (default 4)")
    p.add_argument("--lens", type=float, default=1.25, help="arc: radius of the lens, cGpc (default 1.25)")
    p.add_argument("--sky-quantity", default="neutral_fraction", help="arc: quantity of the sky maps")
    p.add_argument("--sky-z", type=float, default=7.7,
                   help="arc: redshift of the sky maps (nearest exported; default 7.7, the fiducial run's midpoint)")
    p.add_argument("--sky-zoom", type=float, default=4, help="arc: diameter of the lens on the sky, deg (default 4)")
    p.add_argument("--band-width", type=float, default=350, help="bands: transverse width, cMpc (default 350)")
    p.add_argument("--cell", type=float, default=1.5, help="cell size, cMpc")
    p.add_argument("--vscale", type=float, default=1.0,
                   help="bands, releases: vertical scale relative to the horizontal one (default 1: to scale)")
    p.add_argument("--every", type=int, default=4, help="global21: every n-th slice for the spread (default 4)")
    p.add_argument("--violin-z", nargs="+", type=float, default=[5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35],
                   help="thermal: redshifts of the violins (nearest nodes)")
    p.add_argument("--violin-width", type=float, default=0.42, help="thermal: half-width of the violins in z (default 0.42)")
    p.add_argument("--run", default=None, help="name in the output file (default $EOS26_TEMPLATE or EOS26)")
    p.add_argument("--out", default=None, help="output file without suffix")
    args = p.parse_args(argv)
    import os

    args.run = args.run or os.environ.get("EOS26_TEMPLATE", "EOS26")
    {"arc": arc, "bands": bands, "releases": releases, "eor": eor_history, "global21": global_21cm, "sfrd": sfrd,
     "thermal": thermal}[args.what](args)


if __name__ == "__main__":
    main()
