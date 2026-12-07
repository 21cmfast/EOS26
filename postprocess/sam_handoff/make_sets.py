"""Lightcone sets for Sam: density, neutral fraction and the galaxies brighter than an M_UV limit in
columns of 300 x 300 cMpc between z = 5 and 9, cut out of an EOS26 run's rectilinear lightcone.

    source envs/use.sh v4.3_post
    python postprocess/sam_handoff/make_sets.py --sets 0 24 48
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/sam_handoff/make_sets.py --sets 0 24 48

Inputs (on Gadi): the rect lightcone stores of postprocess/lightcone/ (<lightcone dir>/rect/<q>.h5 for the
QUANTITIES, shape (1500, 1500, n_slices), slices 1.5 cMpc apart along the last axis), the
PerturbedHaloCatalogs of postprocess/galaxies/galaxy_properties.py and, for the check of the box planes,
the cached PerturbedField density at the node redshifts.

Sets: the transverse plane of the box is cut into a grid of squares of --side cMpc (7 x 7 squares of
200 cells; the last 150 cMpc of each axis are not used). Set n is the square (n // 7, n % 7): box cells
x in [200 (n // 7), 200 (n // 7 + 1)) and y in [200 (n % 7), 200 (n % 7 + 1)). Every set has the slices
with --zmin <= z <= --zmax (970 slices for z = 5-9). Output in --out (default <lightcone dir>/sam_handoff):

    set_<n>/lightcone.h5  the QUANTITIES, (side, side, n_slices) float32; lightcone_distances [cMpc],
                          lightcone_redshifts, box_planes (the box plane of each slice), node_redshifts
    set_<n>/galaxies.h5   one column per property (GALAXY_COLUMNS), sorted by distance
    sets.csv              where each set lies, and its number of galaxies
    README.md             README_for_Sam.md

Galaxies: slice k of the rect lightcone is plane box_planes[k] of the boxes at the two node redshifts
around it, interpolated linearly. Each slice takes the galaxies of that plane from the PerturbedHaloCatalog
of the node redshift nearest to it in comoving distance, so every galaxy appears once. Its line-of-sight
position is the slice's distance plus its offset from the centre of the plane, and its redshift is that
of this distance (no peculiar velocities). The planes are measured, not taken from 21cmFAST's formula:
for each slice, the plane of the node's coeval density (box row x = --check-row) that correlates best
with the lightcone's row, within 8 planes of the slice index. The script stops if a match is poor.

Galaxy properties, as the paper's UV LFs (postprocess/galaxies/uv_luminosity_functions.py): SFR and stellar
mass of ACGs and MCGs added up; M_UV from the SFR with K_UV of Nikolic et al. (2026) at the node redshift,
no dust. Metallicity: 21cmFAST's of the ACGs (Davies et al. 2025, Eqs. 14-15), in solar units.

Memory: ~2 x 155 MB per set, plus ~3 GB. Reads ~9 GB per lightcone quantity and the halo catalogues of
the ~27 node redshifts at z = 5-9 (~30 bytes per halo, ~2.4e10 halos).
"""
import argparse
import csv
import shutil
import sys
import time
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
SEC_PER_YR = 3.15576e7  # 21cmFAST's physconst.s_per_yr
QUANTITIES = {  # rect lightcone quantity: (unit, description)
    "density": ("", "matter overdensity delta, (x, y, slice)"),
    "neutral_fraction": ("", "neutral hydrogen fraction x_HI, (x, y, slice)"),
}
GALAXY_COLUMNS = {
    "x": ("cMpc", "position across the line of sight, from the set's corner (first lightcone axis)"),
    "y": ("cMpc", "position across the line of sight, from the set's corner (second lightcone axis)"),
    "distance": ("cMpc", "comoving distance from the observer (third lightcone axis)"),
    "redshift": ("", "cosmological redshift at that distance"),
    "node_redshift": ("", "redshift of the halo catalogue the galaxy comes from"),
    "halo_mass": ("Msun", "halo mass"),
    "stellar_mass": ("Msun", "stellar mass (ACG + MCG)"),
    "sfr": ("Msun/yr", "star formation rate (ACG + MCG)"),
    "muv": ("mag", "absolute UV magnitude (AB), no dust; K_UV of Nikolic et al. (2026)"),
    "metallicity": ("Zsun", "gas metallicity of the ACG (21cmFAST; Davies et al. 2025, Eqs. 14-15)"),
}
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f} s] {msg}", flush=True)


def set_corner(n, ncell, ngrid):
    """Box cells (x0, y0) of the corner of set n."""
    return (n // ngrid) * ncell, (n % ngrid) * ncell


def crop_fields(path, ks, sets, ncell, ngrid, row):
    """The columns of the sets in one rect lightcone store, for the consecutive slices ks, and the
    store's row x = row (all y, slices ks) for the plane check. Reads blocks of whole slices."""
    k0, k1 = int(ks[0]), int(ks[-1]) + 1
    cubes = {n: np.empty((ncell, ncell, k1 - k0), np.float32) for n in sets}
    with h5py.File(path, "r") as h:
        if not h.attrs.get("complete", False):
            sys.exit(f"{path}: store not complete")
        ds = h["lightcone"]
        rows = np.empty((ds.shape[1], k1 - k0), np.float32)
        step = ds.chunks[2] if ds.chunks else 32
        for a in range((k0 // step) * step, k1, step):
            a0, a1 = max(a, k0), min(a + step, k1)
            block = ds[:, :, a0:a1]
            if np.isnan(block).any():
                sys.exit(f"{path}: NaN in slices {a0}-{a1 - 1}")
            for n in sets:
                x0, y0 = set_corner(n, ncell, ngrid)
                cubes[n][:, :, a0 - k0:a1 - k0] = block[x0:x0 + ncell, y0:y0 + ncell]
            rows[:, a0 - k0:a1 - k0] = block[row]
    return cubes, rows


def find_planes(rows, ks, node_of_slice, box_rows, n, smax=8):
    """The box plane of each slice ks[i]: the plane (ks[i] + s) mod n, |s| <= smax, of the coeval row
    box_rows[node_of_slice[i]] ([y, plane]) that correlates best with the lightcone row rows[:, i].

    Slices without a box or with a constant row take the shift of the nearest measured slice.
    Returns the planes, the shifts and the best correlations (NaN where not measured)."""
    s_try = np.arange(-smax, smax + 1)
    shifts = np.zeros(len(ks), np.int64)
    best = np.full(len(ks), np.nan)

    def zscore(v):
        sd = v.std(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return (v - v.mean(axis=0)) / sd

    for i, k in enumerate(ks):
        b = box_rows.get(int(node_of_slice[i]))
        if b is None or rows[:, i].std() == 0:
            continue
        corr = zscore(rows[:, i]) @ zscore(b[:, (k + s_try) % n]) / rows.shape[0]
        if np.isfinite(corr).any():
            j = int(np.nanargmax(corr))
            shifts[i], best[i] = s_try[j], corr[j]
    measured = np.flatnonzero(np.isfinite(best))
    if not measured.size:
        sys.exit("box planes: no slice could be matched to a coeval box")
    for i in np.flatnonzero(~np.isfinite(best)):
        shifts[i] = shifts[measured[np.abs(measured - i).argmin()]]
    return (np.asarray(ks) + shifts) % n, shifts, best


def metallicity(sfr, stellar_mass, z):
    """21cmFAST's gas metallicity [Zsun] (get_halo_metallicity; Davies et al. 2025, Eqs. 14-15); SFR in Msun/yr."""
    term = np.ones_like(sfr)
    ok = (sfr > 0) & (stellar_mass > 0)
    term[ok] = (1 + (stellar_mass[ok] / (1.28825e10 * sfr[ok] ** 0.56)) ** -2.1) ** -0.148
    return 1.23 * term * 10 ** (-0.056 * z + 0.064)


def uv_magnitude(sfr, stellar_mass, z):
    """M_UV without dust, as the paper's UV LFs: tuesday's sfr_to_uv_magnitude with K_UV of Nikolic+26."""
    from astropy import units as un
    from tuesday.core import sfr_to_uv_magnitude
    from uv_luminosity_functions import nikolic26_kuv

    return sfr_to_uv_magnitude(sfr * un.Msun / un.yr, kuv=nikolic26_kuv, stellar_mass=stellar_mass * un.Msun,
                               redshift=z).to_value(un.mag)


def node_candidates(path, own, slice_of_plane, dist, cell, n, ncell, ngrid, wanted, block=20_000_000):
    """The halos of one PerturbedHaloCatalog that lie in one of the node's own box planes (own[plane])
    and in a wanted set, with their set, position in the set and properties (None if there are none)."""
    L = n * cell
    parts = []
    with h5py.File(path, "r") as h:
        g = h[next(iter(h))]["OutputFields"]
        nh = int(g.attrs.get("n_halos", g["halo_masses"].shape[0]))
        names = ["halo_masses", "sfr_acg", "stellar_masses_acg"] + (
            ["sfr_mcg", "stellar_masses_mcg"] if "sfr_mcg" in g else [])
        for i0 in range(0, nh, block):
            i1 = min(nh, i0 + block)
            c = np.mod(g["halo_coords"][i0:i1].astype(np.float64), L)
            q = np.minimum((c / cell).astype(np.int64), n - 1)
            wx, wy = q[:, 0] // ncell, q[:, 1] // ncell
            sid = np.where((wx < ngrid) & (wy < ngrid), wx * ngrid + wy, 0)
            idx = np.flatnonzero(own[q[:, 2]] & (wx < ngrid) & (wy < ngrid) & wanted[sid])
            if not idx.size:
                continue

            v = {k: g[k][i0:i1][idx].astype(np.float64) for k in names}
            p = {"set": sid[idx],
                 "x": c[idx, 0] - wx[idx] * ncell * cell,
                 "y": c[idx, 1] - wy[idx] * ncell * cell,
                 "distance": dist[slice_of_plane[q[idx, 2]]] + (c[idx, 2] / cell - q[idx, 2] - 0.5) * cell,
                 "halo_mass": v["halo_masses"],
                 "sfr_acg": v["sfr_acg"] * SEC_PER_YR,
                 "stellar_mass_acg": v["stellar_masses_acg"]}
            p["sfr"] = p["sfr_acg"] + v.get("sfr_mcg", 0) * SEC_PER_YR
            p["stellar_mass"] = p["stellar_mass_acg"] + v.get("stellar_masses_mcg", 0)
            parts.append(p)
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]} if parts else None


def galaxies_of_node(cand, z_node, z_of_d, muv_limit, muv_fn=uv_magnitude):
    """The candidates brighter than muv_limit, with the columns of GALAXY_COLUMNS (and their set)."""
    muv = muv_fn(cand["sfr"], cand["stellar_mass"], z_node)
    k = muv < muv_limit
    out = {c: cand[c][k] for c in ("set", "x", "y", "distance", "halo_mass", "stellar_mass", "sfr")}
    out["redshift"] = z_of_d(out["distance"])
    out["node_redshift"] = np.full(k.sum(), z_node)
    out["muv"] = muv[k]
    out["metallicity"] = metallicity(cand["sfr_acg"][k], cand["stellar_mass_acg"][k], z_node)
    return out


def write_h5(path, datasets, attrs):
    """Write {name: (array, unit, description)} and attrs to path, under a temporary name first."""
    tmp = path.with_name(path.name + ".part")
    with h5py.File(tmp, "w") as h:
        h.attrs.update(attrs)
        for name, (v, unit, desc) in datasets.items():
            d = h.create_dataset(name, data=v)
            d.attrs["unit"], d.attrs["description"] = unit, desc
    tmp.rename(path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sets", nargs="+", type=int, required=True, help="squares of the 7 x 7 grid (0-48)")
    p.add_argument("--side", type=float, default=300.0, help="side of the columns, cMpc (default 300)")
    p.add_argument("--zmin", type=float, default=5.0)
    p.add_argument("--zmax", type=float, default=9.0)
    p.add_argument("--muv-limit", type=float, default=-16.0, help="keep galaxies with M_UV below this")
    p.add_argument("--lightcone", default=None, help="rect lightcone directory (default: the run's)")
    p.add_argument("--out", default=None, help="output directory (default <lightcone dir>/sam_handoff)")
    p.add_argument("--check-row", type=int, default=750, help="box row x of the plane check")
    p.add_argument("--test", action="store_true", help="the HII_DIM=200 test run")
    a = p.parse_args()

    for d in (HERE.parents[1] / "run_scripts", HERE.parent, HERE.parent / "lightcone", HERE.parent / "galaxies"):
        sys.path.insert(1, str(d))
    import eos_boxes as eb
    import eos_lightcones as el
    import galaxy_properties as gp
    import settings

    run = eb.Run(test=a.test)
    n, cell = run.n, run.cell
    ncell = round(a.side / cell)
    ngrid = n // ncell
    sets = sorted(set(a.sets))
    if bad := [s for s in sets if not 0 <= s < ngrid**2]:
        sys.exit(f"sets {bad} not in the {ngrid} x {ngrid} grid (0-{ngrid**2 - 1})")
    lc_dir = Path(a.lightcone) if a.lightcone else el.default_out_dir(run.cache_dir) / "rect"
    out = Path(a.out) if a.out else lc_dir.parent / "sam_handoff"
    with h5py.File(lc_dir / "density.h5", "r") as h:
        dist_all, z_all = h["lightcone_distances"][()], h["lightcone_redshifts"][()]
    ks = np.flatnonzero((z_all >= a.zmin) & (z_all <= a.zmax))
    dist, zs = dist_all[ks], z_all[ks]
    nodes = np.array(run.redshifts)
    cosmo = run.inputs.cosmo_params.cosmo
    jn = np.abs(dist[:, None] - cosmo.comoving_distance(nodes).to_value("Mpc")[None, :]).argmin(axis=1)
    zg = np.linspace(a.zmin - 0.1, a.zmax + 0.1, 4001)
    dg = cosmo.comoving_distance(zg).to_value("Mpc")

    def z_of_d(d):
        return np.interp(d, dg, zg)

    cats = {int(j): gp.output_path(run.cache_dir, run.inputs, nodes[j]) for j in np.unique(jn)}
    if missing := [str(c) for c in cats.values() if not c.exists()]:
        sys.exit(f"no PerturbedHaloCatalog (galaxy_properties.py) at {missing}")
    if missing := [q for q in QUANTITIES if not (lc_dir / f"{q}.h5").exists()]:
        sys.exit(f"no rect lightcone store of {missing} in {lc_dir}")
    log(f"{settings.RUN_NAME}: sets {sets} ({ncell} cells, {ncell * cell:g} cMpc), {len(ks)} slices "
        f"z = {zs[0]:.4f}-{zs[-1]:.4f}, nodes {nodes[min(cats)]:.3f}-{nodes[max(cats)]:.3f} ({len(cats)})")

    cubes, rows = {}, {}
    for q in QUANTITIES:
        cubes[q], rows[q] = crop_fields(lc_dir / f"{q}.h5", ks, sets, ncell, ngrid, a.check_row)
        log(f"{q}: cropped")

    box_rows = {}
    for j in cats:
        path = run.path("PerturbedField", nodes[j])
        if path is None:
            log(f"no PerturbedField at z = {nodes[j]:.4f}: its slices take the plane shift of their neighbours")
        else:
            box_rows[j] = eb.read_plane(path, "PerturbedField", "density", x0=a.check_row)
    planes, shifts, best = find_planes(rows["density"], ks, jn, box_rows, n)
    vals, counts = np.unique(shifts, return_counts=True)
    log(f"box planes: plane - slice index = {dict(zip(vals.tolist(), counts.tolist()))}; correlation of the "
        f"best plane min {np.nanmin(best):.4f}, median {np.nanmedian(best):.4f}; measured {np.isfinite(best).sum()}"
        f" of {len(ks)} slices")
    if np.nanmin(best) < 0.9:
        sys.exit("box planes: a slice matches no plane of its coeval box well (correlation < 0.9)")
    if len(np.unique(planes)) != len(planes):
        sys.exit("box planes: two slices take the same plane")

    slice_of_plane = np.full(n, -1)
    slice_of_plane[planes] = np.arange(len(ks))
    wanted = np.zeros(ngrid**2, bool)
    wanted[sets] = True
    gal = {s: [] for s in sets}
    for j, path in cats.items():
        own = np.zeros(n, bool)
        own[planes[jn == j]] = True
        cand = node_candidates(path, own, slice_of_plane, dist, cell, n, ncell, ngrid, wanted)
        if cand is None:
            continue
        g = galaxies_of_node(cand, float(nodes[j]), z_of_d, a.muv_limit)
        for s in sets:
            m = g["set"] == s
            gal[s].append({c: g[c][m] for c in GALAXY_COLUMNS})
        log(f"z = {nodes[j]:.4f} ({own.sum()} planes): {len(cand['set'])} halos in the sets, {len(g['set'])} with "
            f"M_UV < {a.muv_limit:g}")

    out.mkdir(parents=True, exist_ok=True)
    common = {"run": settings.RUN_NAME, "cell_size_cMpc": cell, "box_len_cMpc": n * cell, "side_cMpc": ncell * cell,
              "zmin": a.zmin, "zmax": a.zmax, "lightcone_dir": str(lc_dir)}
    index = []
    for s in sets:
        x0, y0 = set_corner(s, ncell, ngrid)
        attrs = {**common, "set": s, "corner_cells": (x0, y0), "corner_cMpc": (x0 * cell, y0 * cell)}
        d = out / f"set_{s:02d}"
        d.mkdir(exist_ok=True)
        write_h5(d / "lightcone.h5", {
            **{q: (cubes[q][s], *QUANTITIES[q]) for q in QUANTITIES},
            "lightcone_distances": (dist, "cMpc", "comoving distance of each slice from the observer"),
            "lightcone_redshifts": (zs, "", "redshift of each slice"),
            "box_planes": (planes, "", "plane of the simulation box (last axis) that each slice shows"),
            "node_redshifts": (nodes, "", "redshifts of the simulation's snapshots (the slices interpolate them)"),
        }, attrs)
        g = {c: np.concatenate([p[c] for p in gal[s]]) if gal[s] else np.zeros(0) for c in GALAXY_COLUMNS}
        o = np.argsort(g["distance"], kind="stable")
        write_h5(d / "galaxies.h5", {c: (g[c][o].astype(np.float32), *GALAXY_COLUMNS[c]) for c in GALAXY_COLUMNS},
                 {**attrs, "muv_limit": a.muv_limit})
        index.append((s, x0 * cell, y0 * cell, len(o)))
        log(f"set {s}: {len(o)} galaxies -> {d}")
    with open(out / "sets.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["set", "x0_cMpc", "y0_cMpc", "n_galaxies"])
        w.writerows(index)
    shutil.copyfile(HERE / "README_for_Sam.md", out / "README.md")
    log(f"done: {out}")


if __name__ == "__main__":
    main()
