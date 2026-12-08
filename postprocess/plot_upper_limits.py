# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "eor-limits @ git+https://github.com/EoRImaging/eor_limits@b988f66cc399bbe82db65d55170c8998e29746f0",
#     "h5py",
# ]
# ///
"""Published upper limits on the 21-cm power spectrum against redshift, with the EOS models (EOS26 paper, Sect. 4.3).

Adapted from the upper-limits figure of Breitman et al. (25 Nov 2026 version). The limits come from the
eor-limits package (https://github.com/EoRImaging/eor_limits, pinned above to the commit of 20 Nov 2026). For
every paper, eor-limits draws the lowest limit at each redshift. Each paper has its own colour from the rainbow
colour map, in order of publication; the grey of each marker outline gives the k bin of that limit (h/Mpc,
colour bar; --outline for a continuous grey or viridis scale). The lines are the 21-cm power at
k = K_PS = 0.1/cMpc in 10 MHz bands of the lightcones (postprocess/power_spectra.py --depth-mhz 10) of the
fiducial EOS26 model (with the velocity terms) and of EOS21 (--raw-lightcone, with the dv/dr term), and the
snapshot power spectra of the two EOS16 models (with the dv/dr term), which have no lightcone on disk.
With --comparison: EOS26's lightcone in 382.5 cMpc chunks with and without the velocity terms, its
snapshots without velocity terms and with the dv/dr term (--coeval), and the snapshot power spectra of EOS21 and EOS16
(both with the dv/dr term). A missing file is left out.

eor-limits needs Python >= 3.12, so this script runs outside the 21cmFAST environments. With uv, which reads
the dependencies in the header, from the repository root:

    uv run postprocess/plot_upper_limits.py         # the limits of the caption -> plots/upper_limits/upper_limits.{pdf,png}
    uv run postprocess/plot_upper_limits.py --all   # every limit in eor-limits -> plots/upper_limits/upper_limits_all.{pdf,png}

Without uv, install eor-limits (pip install git+https://github.com/EoRImaging/eor_limits) and h5py in an
environment with Python >= 3.12 and run python postprocess/plot_upper_limits.py.
"""
import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import eor_limits
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.collections import PathCollection
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.font_manager import FontProperties
from matplotlib.text import Text
from matplotlib.ticker import MultipleLocator

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from plot_paper_lightcones import EOS_STYLE, K_PS, REPO, delta2_at, other_releases  # noqa: E402

OUT = REPO / "plots/upper_limits"
#: The lines: name -> (power spectra of postprocess/power_spectra.py, line style), and the title of their legend.
PS_DIR = REPO / "EOS26_cache/lightcones/power_spectra"
RSD = "brightness_temp_dvdr_with_rsds"
MODELS = {"EOS26": (PS_DIR / f"{RSD}_10MHz.npz", EOS_STYLE["EOS26"]),
          "EOS21": (REPO / "plots/EOS21/Lightcones/power_spectra/lightcone_brightness_temp_10MHz.npz", EOS_STYLE["EOS21"])}
Z_RANGE = (5, 35)  # the redshifts of the EOS26 lightcones, as in Figs. 4 and 5
MODELS_TITLE = rf"EOS models, $k = {K_PS:g}$ cMpc$^{{-1}}$"
COMPARISON = {"EOS26 lightcone": (PS_DIR / f"{RSD}.npz", dict(color="k", lw=1.8, ls="-", zorder=6)),
              "EOS26 lightcone, no vel.": (PS_DIR / "brightness_temp.npz", dict(color="k", lw=1.4, ls="--", zorder=6)),
              "EOS26 snapshots, no vel.": (PS_DIR / "coeval_brightness_temp.npz", dict(color="k", lw=1.4, ls=":", zorder=6)),
              "EOS26 snapshots, dv/dr": (PS_DIR / "coeval_brightness_temp_dvdr.npz", dict(color="0.5", lw=1.4, ls="-.", zorder=6))}
COMPARISON_TITLE = rf"$k = {K_PS:g}$ cMpc$^{{-1}}$; EOS21, EOS16: snapshots"


def eos16_models():
    """The snapshot power spectra of the two EOS16 models (plot_paper_lightcones.other_releases)."""
    return {n: (q["delta2"], EOS_STYLE[n]) for n, q in other_releases().items() if n.startswith("EOS16")}


def comparison_models():
    """COMPARISON and the snapshot power spectra of EOS21 and EOS16 (plot_paper_lightcones.other_releases)."""
    short = {"EOS16 faint galaxies": "EOS16 faint", "EOS16 bright galaxies": "EOS16 bright"}
    return COMPARISON | {short.get(n, n): (q["delta2"], EOS_STYLE[n]) for n, q in other_releases().items()}

# The papers in the caption of Fig. 1, as keys of eor_limits.KNOWN_LIMITS: those of the placeholder, and
# Nunhokee et al. (2025), added on 25 Nov 2026 (Daniela).
# Placeholder legend -> key: NenuFAR (Munshi, 2023) -> Munshi2024 (A&A 681, A62); HERA (HERA, 2025) -> HERA2026
# (ApJ 998, 33; bibliography key HERA25); MWA (Trott, 2025) -> Trott2025.
LIMITS = [
    "Paciga2013",  # GMRT
    "Dillon2014", "Dillon2015", "Ewall-Wice2016", "Beardsley2016", "Barry2019", "Li2019", "Trott2020",
    "Yoshiura2021", "Rahimi2021", "Nunhokee2025", "Trott2025",  # MWA
    "Patil2017", "Mertens2020", "Mertens2025",  # LOFAR
    "Gehlot2019",  # LOFAR-LBA
    "Kolopanis2019",  # PAPER
    "Eastwood2019",  # OVRO-LWA
    "Gehlot2020",  # AARTFAAC
    "HERA2022", "HERA2023", "HERA2026",  # HERA
    "Munshi2024", "Munshi2025",  # NenuFAR
]
# In eor-limits but not in the caption; plotted with --all.
EXTRA_LIMITS = ["Parsons2014", "Pal2021", "Garsden2021", "Wilensky2023", "Acharya2024"]

# mK^2. eor-limits drops limits outside this range.
DSQ_RANGE = (1e-1, 1e9)
DSQ_RANGE_ALL = (1e-1, 1e13)  # with --all: Pal et al. (2021) and Garsden et al. (2021) lie above 1e9

# eor-limits gives MWA, LOFAR, HERA, GMRT and PAPER their own markers and circles to the other telescopes.
# These give every telescope of the figure its own marker.
TELESCOPE_MARKERS = {"NenuFAR": "P", "AARTFAAC": "X", "OVRO-LWA": "*"}
# Legend labels are "telescope (first author, year)" from eor-limits, apart from these. The first author and
# year are those of the paper's bibliography (checked against paper/aanda.bbl on 25 Nov 2026: the other
# labels already match), and LOFAR-LBA is named as in the caption.
LABELS = {"Gehlot2019": "LOFAR-LBA (Gehlot, 2019)",
          "HERA2022": "HERA (HERA Coll., 2022b)",  # HERA22; 2022a is HERA22a
          "HERA2023": "HERA (HERA Coll., 2023)",  # HERA23
          "HERA2026": "HERA (HERA Coll., 2026)"}  # HERA25

FIG_WIDTH = 7.0  # inches; A&A figure* is 17 cm wide
FIG_HEIGHT = 6.2
# Figure fractions: left edge and width of the axes, gap and width of the colour bar, space above the axes and
# between the legend and the axes (for the redshift label).
AXES_MARGINS = {"left": 0.105, "width": 0.765, "cbar_pad": 0.012, "cbar_width": 0.018, "top": 0.02, "bottom": 0.10}
LEGEND_NCOL = 3
# The legend of the EOS models, inside the axes, in the gap between the models and the limits, in two columns
# against the right edge, between the grid lines at 1e3 and 1e5 mK^2 (no background). With more than four lines
# it takes the font size of the other legend, so that it clears the limits at z ~ 10.
MODEL_LEGEND = {"loc": "center right", "bbox_to_anchor": (0.99, 0.5), "ncol": 2, "handlelength": 1.6,
                "columnspacing": 0.9, "frameon": False}
LEGEND_FONTSIZE = 10.5  # with 3 columns and the short HERA labels; 11 is too wide for the page
MODEL_LEGEND_FONTSIZE = LEGEND_FONTSIZE + 1
FONT_SCALE = 1.4  # the other texts: 1.4 times the sizes eor-limits gives a two-column figure (10 -> 14 pt)
# Marker fill: one colour per paper from PAPER_CMAP, in order of publication (as in the placeholder; within a
# year alternating between telescopes), so that papers of the same telescope, which share a marker, get
# distant colours. Marker outline: k (colour bar), in one of OUTLINES (--outline). eor-limits draws the
# outline with a continuous colour map; for "grey-bins" the outline colours and the colour bar are replaced
# by K_LEVELS in the k bins K_EDGES.
PAPER_CMAP = "rainbow"
OUTLINES = {"viridis": "viridis",
            "grey": LinearSegmentedColormap.from_list("k_grey", ["0.82", "0.0"]),
            "grey-bins": "Greys"}
OUTLINE = "grey-bins"  # chosen by Daniela, 25 Nov 2026
K_EDGES = (0.0, 0.1, 0.2, 0.3, 0.5)  # h/Mpc; the last bin runs to the largest k, at least 1
K_LEVELS = ("0.8", "0.6", "0.4", "0.2", "0.0")  # grey of each bin, light (low k) to black (high k)
MARKER_SIZE = 55  # points^2 (eor-limits: 25 for publication)
OUTLINE_WIDTH = 1.4  # points
# Serif STIX type of the other paper figures (experiment_comparison_plots.SERIF_RC).
SERIF = ["STIXGeneral", "DejaVu Serif"]


def use_paper_fonts(fig):
    """Give every text of the figure the serif STIX type of the other paper figures, keeping its size.

    eor-limits sets the font of each label, tick label and legend entry itself (DejaVu Sans, or Times through
    LaTeX, which needs a TeX installation), so changing rcParams alone does not reach them."""
    plt.rcParams.update({"text.usetex": False, "font.family": "serif", "font.serif": SERIF,
                         "mathtext.fontset": "stix"})
    for text in fig.findobj(Text):
        old = text.get_fontproperties()
        new = FontProperties(family=SERIF, size=old.get_size_in_points() * FONT_SCALE, weight=old.get_weight(),
                             style=old.get_style())
        new.set_math_fontfamily("stix")
        text.set_fontproperties(new)


def colour_order(limits, datasets):
    """The order of the papers along PAPER_CMAP: by year and, within a year, alternating between telescopes
    (e.g. Nunhokee et al. and Trott et al. 2025, both MWA, are not neighbours)."""
    order = []
    for year in sorted({datasets[key].year for key in limits}):
        by_telescope = {}
        for key in limits:
            if datasets[key].year == year:
                by_telescope.setdefault(datasets[key].telescope, []).append(key)
        while any(by_telescope.values()):
            order += [keys.pop(0) for keys in by_telescope.values() if keys]
    return order


def outline_k_bins(ax, datasets, labels):
    """Redraw the marker outlines of the limits in the grey levels K_LEVELS of the k bins K_EDGES.

    The k of each marker is that of the limit eor-limits plots at its redshift, the lowest one of the paper
    (DataSet.select_lowest_delta_squared). Returns the mappable for the colour bar."""
    key_of = {labels[key]: key for key in datasets}
    k_markers = {}  # collection -> k of each of its markers
    for collection in ax.collections:
        key = key_of.get(collection.get_label())
        if key is None:  # shading of the models
            continue
        lowest = datasets[key].drop_nan().select_lowest_delta_squared(per_z=True, per_tag=False)
        z = np.asarray(lowest.data.z)
        k = np.array([k_z[0] for k_z in lowest.data.k])
        index = [np.argmin(np.abs(z - z_point)) for z_point in collection.get_offsets()[:, 0]]
        assert np.allclose(z[index], collection.get_offsets()[:, 0])
        k_markers[collection] = k[index]
    k_max = max(k.max() for k in k_markers.values())
    edges = list(K_EDGES) + [max(1.0, np.ceil(k_max * 10) / 10)]
    mappable = ScalarMappable(norm=BoundaryNorm(edges, len(K_LEVELS)), cmap=ListedColormap(K_LEVELS))
    for collection, k in k_markers.items():
        collection.set_edgecolor(mappable.to_rgba(k))
    return mappable


def make_figure(limits=LIMITS, delta_squared_range=DSQ_RANGE, outline=OUTLINE, models=MODELS, title=MODELS_TITLE):
    """The figure for the eor-limits keys in limits, with the EOS models. Returns the figure.

    eor-limits draws the limits, models, axes and colour bar. Its legend, placed below the axes, is wider than
    the page with this many papers, so it is replaced by a legend in LEGEND_NCOL columns and the layout is set
    here."""
    limits = list(limits)
    datasets = {key: eor_limits.load_limit_data(key) for key in limits}
    labels = {key: LABELS.get(key, f"{d.telescope} ({d.author}, {d.year})") for key, d in datasets.items()}
    # A facecolor in the style fills the marker; the colour eor-limits gives from k then only draws its edge.
    by_year = colour_order(limits, datasets)
    fills = plt.get_cmap(PAPER_CMAP)(np.linspace(0, 1, len(by_year)))
    styles = {key: {"facecolor": fill, "s": MARKER_SIZE, "linewidths": OUTLINE_WIDTH}
              for key, fill in zip(by_year, fills, strict=True)}
    for key, d in datasets.items():
        if d.telescope in TELESCOPE_MARKERS:
            styles[key]["marker"] = TELESCOPE_MARKERS[d.telescope]
    fig = eor_limits.plot_vs_z(
        limits=list(limits),
        limit_styles=styles,
        aspoints=list(limits),  # Dillon et al. (2014) has 11 redshifts and would otherwise be a line
        legend_labeler=labels,
        colormap=OUTLINES[outline],
        delta_squared_range=delta_squared_range,
        publication=True,  # sizes of a two-column figure
        publication_font="dejavu",  # no LaTeX; replaced by use_paper_fonts
    )
    ax = fig.axes[0]
    ax.get_legend().remove()
    for name, (src, style) in models.items():  # src: a power-spectrum file, or (z, Delta^2 at K_PS)
        if isinstance(src, Path):
            if not src.exists():
                continue
            d = np.load(src)
            src = (d["z"], delta2_at(d["k"], d["delta2"]))
        ax.plot(*src, label=name, **style)
    cax = next(other for other in fig.axes if other is not ax)
    if outline == "grey-bins":
        mappable = outline_k_bins(ax, datasets, labels)
        label, size = cax.get_ylabel(), cax.yaxis.label.get_size()
        cax.clear()
        colorbar = fig.colorbar(mappable, cax=cax, spacing="uniform", ticks=mappable.norm.boundaries)
        colorbar.set_label(label, size=size)
        colorbar.ax.tick_params(labelsize=ax.xaxis.get_ticklabels()[0].get_size())
    fig.set_size_inches(FIG_WIDTH, FIG_HEIGHT)
    use_paper_fonts(fig)

    handles, entries = ax.get_legend_handles_labels()
    lines = [(h, e) for h, e in zip(handles, entries) if e in models]
    handles, entries = zip(*[(h, e) for h, e in zip(handles, entries) if e not in models])
    if lines:
        size = MODEL_LEGEND_FONTSIZE if len(lines) <= 4 else LEGEND_FONTSIZE
        ax.legend(*zip(*lines), **MODEL_LEGEND, fontsize=size, title=title, title_fontsize=size)
    legend = fig.legend(handles, entries, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=LEGEND_NCOL,
                        frameon=False, fontsize=LEGEND_FONTSIZE, handlelength=2.0, handletextpad=0.4,
                        columnspacing=1.0, labelspacing=0.35, borderaxespad=0.2)
    for handle in legend.legend_handles:  # fill colour only: the outline varies with k within a paper
        if isinstance(handle, PathCollection):
            handle.set_edgecolor(handle.get_facecolor())

    ax.set_xlim(*Z_RANGE)
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_minor_locator(MultipleLocator(1))

    # Axes above the legend, with room for the tick labels and the redshift label, and the colour bar next to
    # the axes with its ticks and label on the right (eor-limits puts them on the left, between the two).
    cax.yaxis.set_ticks_position("right")
    cax.yaxis.set_label_position("right")
    cax.set_axes_locator(None)  # the colour bar's own locator and aspect would shorten it
    cax.set_box_aspect(None)
    fig.canvas.draw()
    if legend.get_window_extent().width > fig.bbox.width:
        print("Warning: the legend is wider than the figure; lower LEGEND_FONTSIZE or raise LEGEND_NCOL")
    bottom = legend.get_window_extent().y1 / fig.bbox.height + AXES_MARGINS["bottom"]
    height = 1 - AXES_MARGINS["top"] - bottom
    ax.set_position([AXES_MARGINS["left"], bottom, AXES_MARGINS["width"], height])
    cax.set_position([AXES_MARGINS["left"] + AXES_MARGINS["width"] + AXES_MARGINS["cbar_pad"], bottom,
                      AXES_MARGINS["cbar_width"], height])
    return fig


def by_telescope(keys):
    """The eor-limits keys grouped by telescope in the order of the caption, and by year within a telescope."""
    order = ["GMRT", "MWA", "LOFAR", "PAPER", "OVRO-LWA", "AARTFAAC", "HERA", "NenuFAR"]
    datasets = {key: eor_limits.load_limit_data(key) for key in keys}
    return sorted(keys, key=lambda key: (order.index(datasets[key].telescope), datasets[key].year))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--all", action="store_true",
                        help="add the limits of eor-limits that are not in the caption (EXTRA_LIMITS)")
    parser.add_argument("--outline", choices=list(OUTLINES), default=OUTLINE,
                        help=f"colours of the marker outline, which give k (default {OUTLINE})")
    parser.add_argument("--comparison", action="store_true",
                        help="the EOS26 power spectra of COMPARISON instead of the EOS models")
    args = parser.parse_args()

    missing = [key for key in LIMITS + EXTRA_LIMITS if key not in eor_limits.KNOWN_LIMITS]
    if missing:
        raise SystemExit(f"Not in this version of eor-limits: {missing}")
    limits = by_telescope(LIMITS + EXTRA_LIMITS) if args.all else LIMITS
    stem = OUT / ("upper_limits_all" if args.all else "upper_limits")
    if args.outline != OUTLINE:
        stem = stem.with_name(f"{stem.name}_{args.outline}")
    if args.comparison:
        stem = stem.with_name(f"{stem.name}_ps_comparison")
    OUT.mkdir(parents=True, exist_ok=True)

    fig = make_figure(limits, DSQ_RANGE_ALL if args.all else DSQ_RANGE, args.outline,
                      *((comparison_models(), COMPARISON_TITLE) if args.comparison
                        else (MODELS | eos16_models(), MODELS_TITLE)))
    fig.savefig(stem.with_suffix(".pdf"))
    fig.savefig(stem.with_suffix(".png"), dpi=200)
    plt.close(fig)
    print(f"{len(limits)} limits -> {stem}.{{pdf,png}}")


if __name__ == "__main__":
    main()
