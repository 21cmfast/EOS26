"""Checks of make_sets.py on a small synthetic lightcone and halo catalogues (needs only numpy and h5py).

    python postprocess/sam_handoff/test_make_sets.py

A 40^3 box of 1.5 cMpc cells with 4 node redshifts; the lightcone slices show box plane
(k + SHIFT) mod 40, interpolated between the boxes of the two nodes around each slice, as the rect
lightconer does. Checks the crops, the measured planes (with a node without a box and a constant
slice), and that every halo of the lightcone lands in the right set at the right position, once.
"""
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(1, str(Path(__file__).resolve().parent))
import make_sets as ms

N, CELL, NCELL = 40, 1.5, 10  # box cells, cell size, cells per set side -> 4 x 4 sets
NGRID = N // NCELL
SHIFT = -3
rng = np.random.default_rng(1)


def lightcone(d_nodes, dist):
    """Node boxes (correlated, as growing structure) and the rect lightcone of slices at dist."""
    base = rng.normal(size=(N, N, N))
    boxes = [(base + 0.15 * rng.normal(size=base.shape)).astype(np.float32) for _ in d_nodes]
    lc = np.empty((N, N, len(dist)), np.float32)
    for k, d in enumerate(dist):
        j = min(np.searchsorted(d_nodes, d, side="right") - 1, len(d_nodes) - 2)
        w = (d - d_nodes[j]) / (d_nodes[j + 1] - d_nodes[j])
        p = (k + SHIFT) % N
        lc[:, :, k] = (1 - w) * boxes[j][:, :, p] + w * boxes[j + 1][:, :, p]
    return boxes, lc


def write_catalogue(path, nh, pad):
    """A PerturbedHaloCatalog-like file of nh random halos plus pad rows of padding."""
    c = rng.uniform(-0.5, N * CELL + 0.5, size=(nh, 3))  # some outside [0, L): wrapped by the script
    props = {"halo_masses": 10 ** rng.uniform(9.7, 12, nh), "sfr_acg": 10 ** rng.uniform(-10, -7, nh),
             "stellar_masses_acg": 10 ** rng.uniform(6, 10, nh), "sfr_mcg": 10 ** rng.uniform(-13, -10, nh),
             "stellar_masses_mcg": 10 ** rng.uniform(3, 6, nh)}
    with h5py.File(path, "w") as h:
        g = h.create_group("PerturbedHaloCatalog").create_group("OutputFields")
        g.attrs["n_halos"] = nh
        g["halo_coords"] = np.vstack([c, np.zeros((pad, 3))]).astype(np.float32)
        for k, v in props.items():
            g[k] = np.concatenate([v, np.zeros(pad)]).astype(np.float32)
    with h5py.File(path, "r") as h:  # the values as stored (float32)
        g = h["PerturbedHaloCatalog/OutputFields"]
        return g["halo_coords"][:nh].astype(np.float64), {k: g[k][:nh].astype(np.float64) for k in props}


def main():
    tmp = Path(tempfile.mkdtemp())
    d_nodes = np.array([100.0, 131.0, 160.0, 192.0])
    dist_all = 100.0 + CELL * np.arange(61)
    boxes, lc = lightcone(d_nodes, dist_all)
    lc[:, :, 30] = 0.5  # a constant slice (as a fully ionised x_HI slice): no plane can be measured
    store = tmp / "density.h5"
    with h5py.File(store, "w") as h:
        h.attrs["complete"] = True
        h.create_dataset("lightcone", data=lc, chunks=(N, N, 7))
    ks = np.arange(2, 41)  # fewer slices than box planes, as in EOS26 (971 < 1500)
    dist = dist_all[ks]
    sets = [0, 6, 15]

    # crops and the check row
    cubes, rows = ms.crop_fields(store, ks, sets, NCELL, NGRID, row=17)
    for s in sets:
        x0, y0 = ms.set_corner(s, NCELL, NGRID)
        assert np.array_equal(cubes[s], lc[x0:x0 + NCELL, y0:y0 + NCELL, ks]), f"crop of set {s}"
    assert np.array_equal(rows, lc[17][:, ks]), "check row"

    # planes: node 2 has no box; slice 30 is constant
    jn = np.abs(dist[:, None] - d_nodes[None, :]).argmin(axis=1)
    box_rows = {j: boxes[j][17] for j in (0, 1, 3)}
    planes, _, best = ms.find_planes(rows, ks, jn, box_rows, N)
    assert np.array_equal(planes, (ks + SHIFT) % N) and len(set(planes)) == len(ks), "planes"
    assert np.isnan(best[ks == 30]).all() and np.isnan(best[jn == 2]).all(), "unmeasured slices"
    assert np.nanmin(best) > 0.95, f"best correlation {np.nanmin(best)}"
    # the shifts are relative to the slice indices given
    _, other, _ = ms.find_planes(rows, ks + 2, jn, box_rows, N)
    assert (other == SHIFT - 2).all(), "shift relative to the slice index"

    # galaxies: every halo in a lightcone plane of its own node and in a wanted set, once, at the right place
    slice_of_plane = np.full(N, -1)
    slice_of_plane[planes] = np.arange(len(ks))
    wanted = np.zeros(NGRID**2, bool)
    wanted[sets] = True
    L = N * CELL
    n_found = 0
    for j in np.unique(jn):
        path = tmp / f"halos_{j}.h5"
        c, props = write_catalogue(path, nh=5000, pad=300)
        own = np.zeros(N, bool)
        own[planes[jn == j]] = True
        cand = ms.node_candidates(path, own, slice_of_plane, dist, CELL, N, NCELL, NGRID, wanted, block=777)
        cw = np.mod(c, L)
        q = np.minimum((cw / CELL).astype(int), N - 1)
        sid = (q[:, 0] // NCELL) * NGRID + q[:, 1] // NCELL
        inside = (q[:, 0] < NGRID * NCELL) & (q[:, 1] < NGRID * NCELL)
        exp = own[q[:, 2]] & inside & np.isin(sid, sets)
        assert len(cand["set"]) == exp.sum(), f"node {j}: number of halos"
        o = np.lexsort((cand["distance"], cand["y"], cand["x"]))
        e = np.flatnonzero(exp)
        exp_d = dist[slice_of_plane[q[e, 2]]] + (cw[e, 2] / CELL - q[e, 2] - 0.5) * CELL
        exp_x = cw[e, 0] - (q[e, 0] // NCELL) * NCELL * CELL
        exp_y = cw[e, 1] - (q[e, 1] // NCELL) * NCELL * CELL
        oe = np.lexsort((exp_d, exp_y, exp_x))
        assert np.array_equal(cand["set"][o], sid[e][oe]), f"node {j}: sets"
        for name, v in (("x", exp_x), ("y", exp_y), ("distance", exp_d)):
            assert np.allclose(cand[name][o], v[oe], atol=1e-9), f"node {j}: {name}"
        assert np.all((cand["x"] >= 0) & (cand["x"] < NCELL * CELL)), f"node {j}: x inside the set"
        # the line-of-sight position lies within half a cell of its slice and within the node's slices
        k_of = slice_of_plane[np.minimum((np.mod(c[e, 2], L) / CELL).astype(int), N - 1)]
        assert np.all(jn[k_of] == j) and np.all(np.abs(exp_d - dist[k_of]) <= 0.75 + 1e-9), f"node {j}: slices"
        assert np.allclose(cand["sfr"][o], (props["sfr_acg"][e] + props["sfr_mcg"][e])[oe] * ms.SEC_PER_YR), "sfr"
        assert np.allclose(cand["stellar_mass"][o],
                           (props["stellar_masses_acg"][e] + props["stellar_masses_mcg"][e])[oe]), "stellar mass"

        # the M_UV cut and the columns (a stand-in for the Nikolic+26 conversion)
        g = ms.galaxies_of_node(cand, 6.5, lambda d: d / 100, -17.0,
                                muv_fn=lambda sfr, ms_, z: 51.63 - 2.5 * np.log10(sfr / 1.15e-28))
        bright = 51.63 - 2.5 * np.log10(cand["sfr"] / 1.15e-28) < -17
        assert len(g["muv"]) == bright.sum() > 0 and np.all(g["muv"] < -17), "M_UV cut"
        assert set(g) == set(ms.GALAXY_COLUMNS) | {"set"}, "columns"
        assert np.allclose(g["redshift"], g["distance"] / 100) and np.all(g["node_redshift"] == 6.5), "redshifts"
        n_found += len(cand["set"])

    # metallicity: 21cmFAST's formula at a few values
    z = 7.0
    sfr, mstar = np.array([0.0, 1.0, 0.1]), np.array([1e8, 1e9, 0.0])
    m0 = 1.28825e10 * 1.0 ** 0.56
    ref = 1.23 * 10 ** (-0.056 * z + 0.064) * np.array([1.0, (1 + (1e9 / m0) ** -2.1) ** -0.148, 1.0])
    assert np.allclose(ms.metallicity(sfr, mstar, z), ref), "metallicity"
    print(f"all checks passed ({n_found} halos placed)")


if __name__ == "__main__":
    main()
