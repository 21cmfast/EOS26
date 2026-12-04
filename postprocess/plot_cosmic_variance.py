"""Figures of Sect. 4.4 (cosmic variance on survey scales): the 21-cm power spectrum across sub-volumes, and MCGs.

    python postprocess/plot_cosmic_variance.py ps                          # plots/ps_scatter_EOS26.png/.pdf
    python postprocess/plot_cosmic_variance.py ps --cubes                  # plots/ps_scatter_cubes_EOS26.png/.pdf
    python postprocess/plot_cosmic_variance.py ps --run EOS26_earlyEoR --redshifts 13 8.9 7
    python postprocess/plot_cosmic_variance.py mcg                         # plots/mcg_EOS26.png/.pdf

ps   One column per --redshifts. Top: for each sub-volume side L of --sizes, the 16-84 per cent range of the
     Delta^2(k) of the 21-cm signal with RSDs across the sub-volumes (shaded), all --depth-mhz deep (10 MHz), and
     Delta^2 of the whole face of the box as deep (black). With --cubes, the simulation boxes (the sizes that are
     not experiment fields, FIELDS) are cubes, L deep, and the black line is the whole face REF_DEPTH (330 cMpc)
     deep, about the depth of the cubes in which a ~300 cMpc simulation is analysed; the experiment fields keep
     the bandwidth of an observation. Bottom: the relative scatter across the sub-volumes, sigma / mean (solid),
     and the Gaussian expectation 1 / sqrt(N_modes) (dashed). Input: scatter_<quantity>.npz (cubes) and
     scatter_<quantity>_<depth>MHz.npz (ps_scatter.py --depth-mhz) in <run cache>/lightcones/power_spectra/, and,
     for the mean neutral fraction in each panel, figure_data.h5 next to it.
mcg  Left: the MCGs brighter than M_UV = -8 Poisson-sampled in a --zoom cMpc square of the image plane at
     --image-z (bigger red dots: brighter than --bright-muv), over the neutral fraction of that plane (dark grey:
     ionised), with the galaxies of the catalogue brighter than --star-muv as yellow stars; the redshift and a
     legend inside the image. Middle: the number density of MCGs brighter than --muv-limits (thick and thin lines,
     labelled on the curves) against z, in the whole volume, in neutral cells (x_HI >= 0.95),
     and in the 10 per cent of the volume with the highest delta T_b (left out where delta T_b is nearly uniform,
     at the start and the end).
     Right: their M_UV distributions at --dist-z.
     Input: <run cache>/mcg_counts.npz (postprocess/galaxies/mcg_counts.py).
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# STIX: the Times-like font of A&A's text (as the other paper figures)
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / "run_scripts").is_dir() and (p / "postprocess").is_dir())
RSD = "brightness_temp_dvdr_with_rsds"
SIZE_STYLE = {  # sub-volume side [cMpc]: (label, colour)
    480: ("SKA-Low primary beam, 480 cMpc", "#08306b"),
    500: ("500 cMpc box", "#2171b5"),
    330: ("FYST/EoR-Spec field, 330 cMpc", "#1b9e77"),
    100: ("100 cMpc box", "#e6550d"),
    20: ("20 cMpc box", "#a50f15"),
}
FIELDS = (480, 330)  # experiment fields: their sub-volumes always span the bandwidth of an observation
REF_DEPTH = 330  # cMpc: the depth of the whole face drawn with --cubes (a size of the cube run)
# Fig. 7 (without --cubes): the labels of each redshift (x, y in axes coordinates, ha, va) and the panel that holds the
# legend (redshift, loc, anchor), in the space the curves leave free
TEXT_AT = {10.8: (0.96, 0.96, "right", "top"), 7.7: (0.96, 0.04, "right", "bottom"), 6.0: (0.96, 0.96, "right", "top")}
LEGEND_IN = (10.8, "lower left", (0.0, 0.0))
CLASS_STYLE = {  # MCG subsets: (label, colour, line style)
    "all": ("whole volume", "k", "-"),
    "neutral": (r"neutral cells ($x_{\rm HI}\geq0.95$)", "#01665e", "--"),
    "peaks": (r"highest $\delta T_{\rm b}$, 10% of the volume", "#b2182b", ":"),
}


def mean_xhi(path: Path, z: float):
    """Box-mean neutral fraction at z from figure_data.h5 (None if it isn't there)."""
    if not path.exists():
        return None
    import h5py

    with h5py.File(path, "r") as f:
        if "global_mean/neutral_fraction" not in f:
            return None
        zn, x = f["node_redshifts"][:], f["global_mean/neutral_fraction"][:]
    o = np.argsort(zn)
    return float(np.interp(z, zn[o], x[o]))


def ps(args):
    import warnings

    from matplotlib.patches import Patch

    warnings.simplefilter("ignore", RuntimeWarning)  # empty bins (NaN) of the shallower sub-volumes
    lc = REPO / f"{args.run}_cache" / "lightcones"
    rd = np.load(lc / "power_spectra" / f"scatter_{RSD}_{args.depth_mhz:g}MHz.npz")  # the bandwidth of an observation
    rc = np.load(lc / "power_spectra" / f"scatter_{RSD}.npz") if args.cubes else None  # cubes
    zs = rd["z"]
    if args.cubes and not np.allclose(rc["z"], zs):
        raise SystemExit("the two ps_scatter.py runs are at different redshifts")
    cols = [int(np.argmin(np.abs(zs - z))) for z in args.redshifts]
    fig, axs = plt.subplots(2, len(cols), sharex=True, sharey="row", figsize=(args.fig_width, 4.6),
                            gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.06, wspace=0.06, top=0.86))
    axs = np.atleast_2d(axs).reshape(2, -1)
    for c, iz in enumerate(cols):
        top, bot = axs[0, c], axs[1, c]
        for s in args.sizes:
            key = int(round(s))
            r = rc if args.cubes and key not in FIELDS else rd
            colour = SIZE_STYLE.get(key, (None, "0.5"))[1]
            k, d2, modes = r[f"k_{key}"][iz], r[f"delta2_{key}"][iz], r[f"modes_{key}"][iz]
            ok = modes >= args.min_modes
            lo, hi = np.nanpercentile(d2, [16, 84], axis=0)
            top.fill_between(k[ok], np.maximum(lo[ok], 1e-6), hi[ok], color=colour, alpha=0.3, lw=0)
            mean = np.nanmean(d2, axis=0)
            bot.loglog(k[ok], (np.nanstd(d2, axis=0) / mean)[ok], "-", color=colour, lw=1.1)
            bot.loglog(k[ok], 1 / np.sqrt(modes[ok]), "--", color=colour, lw=0.8)
        # the whole face: as deep as the sub-volumes, or with --cubes REF_DEPTH deep
        r, key = (rc, REF_DEPTH) if args.cubes else (rd, int(round(max(args.sizes))))
        ok = r[f"modes_{key}"][iz] >= args.min_modes
        top.loglog(r[f"k_{key}"][iz][ok], r[f"full_{key}"][iz][ok], "k-", lw=1.2, zorder=5)
        j = list(r["sizes"].astype(int)).index(key)
        note = rf"depth: $z={r['z_lo'][iz][j]:.2f}$–${r['z_hi'][iz][j]:.2f}$"
        x = mean_xhi(lc / "figure_data.h5", zs[iz])
        tx, ty, ha, va = (0.04, 0.05, "left", "bottom") if args.cubes else TEXT_AT.get(
            round(float(zs[iz]), 1), (0.96, 0.04, "right", "bottom"))
        top.text(tx, ty, f"$z={zs[iz]:.1f}$" + (rf", $\bar x_{{\rm HI}}={x:.2f}$" if x is not None else "") + "\n"
                 + note, transform=top.transAxes, ha=ha, va=va, bbox=dict(fc="w", ec="none", alpha=0.8, pad=1))
        bot.set_xlabel(r"$k$ [cMpc$^{-1}$]")
        top.set_xlim(args.kmin, args.kmax)
    axs[0, 0].set_ylabel(r"$\Delta^2_{21}$ [mK$^2$]")
    axs[1, 0].set_ylabel(r"$\sigma(\Delta^2_{21})\,/\,\langle\Delta^2_{21}\rangle$")
    if not args.cubes:  # the 10 MHz bands lie above 0.2 mK^2, and the scatter below 0.8
        axs[0, 0].set_ylim(0.2, 25)
        axs[1, 0].set_ylim(3e-3, 1.2)
    else:
        axs[1, 0].set_ylim(3e-3, 5)
    styles = [SIZE_STYLE.get(int(round(s)), (f"{int(round(s))} cMpc", "0.5")) for s in args.sizes]
    handles = [Patch(color=c, alpha=0.3, lw=0) for _, c in styles] + [plt.Line2D([], [], color="k", lw=1.2)]
    labels = [lab for lab, _ in styles]
    labels += [f"EOS26, {REF_DEPTH} cMpc deep" if args.cubes else f"EOS26, {args.depth_mhz:g} MHz deep"]
    gauss = ([plt.Line2D([], [], color="0.3", lw=0.8, ls="--")], [r"Gaussian, $1/\sqrt{N_{\rm modes}}$"])
    if args.cubes:
        handles += [plt.Line2D([], [], color="0.3", lw=1.1)] + gauss[0]
        labels += ["scatter across sub-volumes"] + gauss[1]
        fig.legend(handles, labels, loc="upper center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 1.0))
    else:  # in the panels: the sub-volumes and EOS26 in one of the top row, the Gaussian expectation below
        zl, loc, anchor = LEGEND_IN
        c = int(np.argmin(np.abs(np.array([zs[iz] for iz in cols]) - zl)))
        axs[0, c].legend(handles, labels, loc=loc, bbox_to_anchor=anchor, fontsize=6.5, frameon=False,
                         handlelength=1.6, labelspacing=0.3, borderaxespad=0.3)
        axs[1, 0].legend(*gauss, loc="lower left", fontsize=6.5, frameon=False, handlelength=1.6)
        fig.subplots_adjust(top=0.97)
    name = "ps_scatter_cubes" if args.cubes else "ps_scatter"
    save(fig, args.out or REPO / "plots" / f"{name}_{args.run}", args.dpi)


def mcg_subsets(r, iz, top=0.1):
    """Expected MCG counts per M_UV bin and Eulerian volume of: all cells, neutral cells, and the fraction top of
    the volume with the highest delta T_b. The delta T_b class at that boundary is included in proportion to the
    volume it adds (MCGs taken as uniform within it); where it holds more than half of the volume (delta T_b nearly
    uniform, at the start and the end) that subset is left out (volume 0)."""
    c, v = r["counts"][iz], r["volume"][iz]  # (2, n_t, n_m), (2, n_t)
    vt, ct = v.sum(axis=0), c.sum(axis=0)
    above = np.concatenate([[0.0], np.cumsum(vt[::-1])])[:-1][::-1]  # volume of the classes above each class
    w = np.clip((top * vt.sum() - above) / np.where(vt > 0, vt, np.inf), 0, 1)  # share of each class taken
    boundary = int(np.argmax((w > 0) & (w < 1))) if np.any((w > 0) & (w < 1)) else int(np.argmax(w))
    peaks_vol = (w * vt).sum() if vt[boundary] <= 0.5 * vt.sum() else 0.0
    return {"all": (ct.sum(axis=0), vt.sum()), "neutral": (c[1].sum(axis=0), v[1].sum()),
            "peaks": ((w[:, None] * ct).sum(axis=0), peaks_vol)}


def mcg(args):
    r = np.load(REPO / f"{args.run}_cache" / "mcg_counts.npz")
    e, z = r["muv_edges"], r["z"]
    fig = plt.figure(figsize=(args.fig_width, 2.55))
    ax_im = fig.add_axes([0.035, 0.16, 0.29, 0.29 * args.fig_width / 2.55])
    ax_n = fig.add_axes([0.405, 0.16, 0.235, 0.78])
    ax_d = fig.add_axes([0.76, 0.16, 0.235, 0.78])

    # left: the Poisson-sampled MCGs of the image plane, over the plane's x_HI, and the catalogue galaxies
    i = int(np.argmin(np.abs(r["image_z"] - args.image_z)))
    cell = float(r["cell"])
    n = int(np.ceil(args.zoom / cell)) + 1  # cell (j, k) is centred on (j, k) * cell
    xhi = r[f"image_planes_{i}"][1, :n, :n].T  # rows: z (vertical), columns: y
    ax_im.imshow(xhi, origin="lower", extent=(-cell / 2, (n - 0.5) * cell, -cell / 2, (n - 0.5) * cell), cmap="Greys_r",
                 vmin=-0.6, vmax=1.0, interpolation="nearest", rasterized=True)  # ionised: dark grey, neutral: white
    pts = r[f"image_{i}"]
    sel = (pts[:, 0] < args.zoom) & (pts[:, 1] < args.zoom)
    p = pts[sel]
    faint = p[:, 2] >= args.bright_muv
    muv = rf"$M_{{\rm UV}}<{r['image_muv']:g}$"
    ax_im.scatter(p[faint, 0], p[faint, 1], s=0.15, c="#4d4d4d", lw=0, rasterized=True)
    ax_im.scatter(p[~faint, 0], p[~faint, 1], s=3, c="#b2182b", lw=0, rasterized=True)
    g = r[f"image_galaxies_{i}"]
    g = g[(g[:, 0] < args.zoom) & (g[:, 1] < args.zoom) & (g[:, 2] < args.star_muv)]
    ax_im.scatter(g[:, 0], g[:, 1], s=28, marker="*", c="#ffd400", edgecolors="k", linewidths=0.4, zorder=5)
    box = dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85)
    ax_im.text(0.03, 0.97, rf"$z={r['image_z'][i]:.1f}$", transform=ax_im.transAxes, ha="left", va="top",
               fontsize=8.5, bbox=box, zorder=6)
    handles = [plt.Line2D([], [], ls="", marker="o", ms=2.2, mfc="#4d4d4d", mec="none"),
               plt.Line2D([], [], ls="", marker="o", ms=3.2, mfc="#b2182b", mec="none"),
               plt.Line2D([], [], ls="", marker="*", ms=7, mfc="#ffd400", mec="k", mew=0.4)]
    leg = ax_im.legend(handles, ["MCGs, " + muv, "MCGs, " + rf"$M_{{\rm UV}}<{args.bright_muv:g}$",
                                 "galaxies, " + rf"$M_{{\rm UV}}<{args.star_muv:g}$"],
                       loc="upper right", fontsize=6.5, handletextpad=0.2, borderpad=0.35, labelspacing=0.25,
                       borderaxespad=0.3, frameon=True, fancybox=True)
    leg.get_frame().update(dict(facecolor="white", edgecolor="none", alpha=0.85))
    leg.set_zorder(6)
    ax_im.set_xlim(0, args.zoom)
    ax_im.set_ylim(0, args.zoom)
    ax_im.set_aspect("equal")
    ax_im.set_xlabel("cMpc")
    ax_im.tick_params(labelsize=7)

    # middle: number density of MCGs brighter than each limit against z, each limit labelled above its curves
    for lim, lw in zip(args.muv_limits, (1.3, 0.8)):
        k = int(np.searchsorted(e, lim)) - 1
        for key, (label, colour, ls) in CLASS_STYLE.items():
            n = []
            for iz in range(z.size):
                cnt, vol = mcg_subsets(r, iz)[key]
                n.append(cnt[:k].sum() / vol if vol > 0 else np.nan)
            ax_n.semilogy(z, n, ls, color=colour, lw=lw, label=label if lim == args.muv_limits[0] else None)
            if key == "all":
                o = np.argsort(z)
                ax_n.text(21, 6 * np.interp(21, z[o], np.asarray(n)[o]), rf"$M_{{\rm UV}}<{lim:g}$", ha="center", va="bottom",
                          fontsize=7.5)
    ax_n.set_xlabel("Redshift")
    ax_n.set_ylabel(r"$n(<M_{\rm UV})$ [cMpc$^{-3}$]")
    ax_n.set_xlim(5, 25)
    ax_n.legend(loc="lower center", fontsize=6.5, frameon=False)

    # right: M_UV distributions
    centre = 0.5 * (e[1:] + e[:-1])
    width = np.diff(e)
    for zt, lw in zip(args.dist_z, (1.3, 0.8, 0.5)):
        iz = int(np.argmin(np.abs(z - zt)))
        for key, (label, colour, ls) in CLASS_STYLE.items():
            cnt, vol = mcg_subsets(r, iz)[key]
            if vol > 0:
                ax_d.semilogy(centre[:-1], (cnt / vol / width)[:-1], ls, color=colour, lw=lw)
        ax_d.plot([], [], "k-", lw=lw, label=rf"$z={z[iz]:.1f}$")
    ax_d.set_xlim(-12.5, -4)
    ax_d.set_ylim(1e-6, 1e2)
    ax_d.set_xlabel(r"$M_{\rm UV}$")
    ax_d.set_ylabel(r"${\rm d}n/{\rm d}M_{\rm UV}$ [cMpc$^{-3}$ mag$^{-1}$]")
    ax_d.legend(loc="upper left", fontsize=7, frameon=False)
    save(fig, args.out or REPO / "plots" / f"mcg_{args.run}", args.dpi)


def save(fig, out, dpi):
    out = Path(out)
    fig.savefig(out.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    print(f"wrote {out}.png/.pdf")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("ps", "mcg"))
    p.add_argument("--run", default="EOS26", help="EOS26 (fiducial) or EOS26_earlyEoR")
    p.add_argument("--redshifts", nargs="+", type=float, default=[10.8, 7.7, 6.0], help="ps: one column each")
    p.add_argument("--sizes", nargs="+", type=float, default=[480, 330, 100, 20], help="ps: sub-volume sides [cMpc]")
    p.add_argument("--min-modes", type=float, default=3, help="ps: leave out k bins with fewer modes")
    p.add_argument("--depth-mhz", type=float, default=10,
                   help="ps: the bandwidth of the run of ps_scatter.py --depth-mhz (default 10 MHz)")
    p.add_argument("--cubes", action="store_true",
                   help="ps: the simulation boxes as cubes, with the whole face REF_DEPTH deep")
    p.add_argument("--kmin", type=float, default=0.012)
    p.add_argument("--kmax", type=float, default=2.2)
    p.add_argument("--image-z", type=float, default=8.9, help="mcg: redshift of the image")
    p.add_argument("--zoom", type=float, default=200, help="mcg: side of the image [cMpc]")
    p.add_argument("--bright-muv", type=float, default=-10)
    p.add_argument("--star-muv", type=float, default=-18, help="mcg: catalogue galaxies brighter than this as stars")
    p.add_argument("--muv-limits", nargs=2, type=float, default=[-8, -10])
    p.add_argument("--dist-z", nargs="+", type=float, default=[15, 10, 7])
    p.add_argument("--fig-width", type=float, default=7.0)
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--out", default=None, help="output file without suffix")
    args = p.parse_args()
    {"ps": ps, "mcg": mcg}[args.what](args)


if __name__ == "__main__":
    main()
