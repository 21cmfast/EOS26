"""Checks of mcg_counts.py against 21cmFAST's own functions (needs py21cmfast >= 4.3.2).

    python postprocess/galaxies/test_mcg_counts.py [template]     # default: the HII_DIM=200 test template
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(1, str(Path(__file__).resolve().parent))
import mcg_counts as mc  # noqa: E402


def main(template):
    import py21cmfast as p21c
    from py21cmfast.c_21cmfast import ffi, lib
    from py21cmfast.drivers._global_initialization import c_state
    from py21cmfast.wrapper import cfuncs

    inputs = p21c.InputParameters.from_template(template)
    rng = np.random.default_rng(0)
    n = 2000
    for z in (8.0, 12.0, 18.0):
        # 1. turnover masses: the vectorised copy against cfuncs.compute_mturns
        j21 = rng.uniform(0, 10, n).astype(np.float32) * (rng.random(n) < 0.8)
        vcb = rng.uniform(0, 60, n).astype(np.float32)
        g12 = rng.uniform(0, 2, n).astype(np.float32) * (rng.random(n) < 0.5)
        zre = np.where(rng.random(n) < 0.5, rng.uniform(z, z + 6, n), rng.uniform(0, z, n)).astype(np.float32)
        a_ref, m_ref = cfuncs.compute_mturns(inputs=inputs, redshifts=np.full(n, z), J_LW_21=j21, v_cb=vcb,
                                             ionisation_rate_G12=g12, z_reion=zre)
        a, m, m_atom = mc.turnover_masses(inputs, z, j21, vcb, g12, zre)
        da, dm = np.max(np.abs(a / a_ref - 1)), np.max(np.abs(m / m_ref - 1))
        print(f"z={z}: M_turn ACG max rel diff {da:.1e}, MCG {dm:.1e}")
        assert da < 1e-5 and dm < 1e-5

        # 2. per-halo MCG stellar mass and SFR against 21cmFAST's test_halo_props
        dim = inputs.simulation_options.HII_DIM
        cell = inputs.simulation_options.BOX_LEN / dim
        grids = {k: np.ascontiguousarray(rng.uniform(lo, hi, (dim,) * 3), dtype=np.float32)
                 for k, lo, hi in (("vcb", 0, 60), ("J21", 0, 3), ("zre", 0, 0), ("G12", 0, 0))}
        mass = np.exp(rng.uniform(np.log(1e5), np.log(5e9), n)).astype(np.float32)
        coords = rng.uniform(0, dim * cell * 0.999, (n, 3)).astype(np.float32)
        star_rng, sfr_rng, xray_rng = (rng.standard_normal(n).astype(np.float32) for _ in range(3))
        for zero_sfr_rng in (True, False):
            r = np.zeros(n, np.float32) if zero_sfr_rng else sfr_rng
            out = np.zeros((n, 11), np.float32)
            with c_state(inputs, broadcast_inputs=True, ps=True):
                lib.test_halo_props(z, *(ffi.cast("float *", grids[k].ctypes.data) for k in ("vcb", "J21", "zre", "G12")),
                                    n, *(ffi.cast("float *", x.ctypes.data) for x in (mass, coords.ravel(), star_rng, r, xray_rng)),
                                    ffi.cast("float *", out.ctypes.data))
            ms, sfr = mc.mcg_properties(inputs, z, mass.astype(np.float64), out[:, 9].astype(np.float64), m_atom,
                                        star_rng.astype(np.float64), r.astype(np.float64),
                                        m_turn_acg=out[:, 8].astype(np.float64))
            on = out[:, 6] > 1e-30 * mass
            d_ms = np.max(np.abs(ms[on] / out[on, 6] - 1))
            d_sfr = np.max(np.abs(sfr[on] / (out[on, 7] * mc.SECONDS_PER_YEAR) - 1))
            print(f"   test_halo_props ({'r = 0' if zero_sfr_rng else 'r random'}): {on.sum()} MCGs, "
                  f"M* max rel diff {d_ms:.1e}, SFR {d_sfr:.1e}")
            assert d_ms < 1e-4
            assert d_sfr < 1e-4
            # the cell's turnover masses: the vectorised copy on the grid values
            ix = np.floor(coords / cell).astype(int)
            g = {k: v[ix[:, 0], ix[:, 1], ix[:, 2]] for k, v in grids.items()}
            a2, m2, _ = mc.turnover_masses(inputs, z, g["J21"], g["vcb"], g["G12"], g["zre"])
            assert np.allclose(m2, out[:, 9], rtol=1e-5) and np.allclose(a2, out[:, 8], rtol=1e-5)

    # 3. the CHMF table: haloes per cell against 21cmFAST's own number integral (evaluate_condition_integrals
    # integrates from the sampler's lower mass limit, so compare n(> M) on the table's mass grid directly)
    z = 10.0
    tab = mc.Tables(inputs, z, m_atom=float(cfuncs.get_atomic_cooling_mass_threshold(inputs=inputs, redshifts=z)),
                    delta_range=(-0.3, 0.3), n_delta=7, n_mturn=5, n_mass=400)
    print("haloes per cell at delta = -0.3..0.3:", np.round(tab.dn.sum(axis=1), 1))
    print("MCG count per cell (all M_UV), l10 M_turn = 4..10:", np.round(tab.counts[3].sum(axis=-1), 1))
    # 4. the M_UV distribution of the table against a brute-force Monte Carlo of the per-halo relations
    ln_m = np.linspace(np.log(mc.M_MIN_INTEGRAL), np.log(inputs.simulation_options.SAMPLER_MIN_MASS), 400)
    w = tab.dn[3] / tab.dn[3].sum()  # halo mass distribution at delta = 0
    m_atom = float(cfuncs.get_atomic_cooling_mass_threshold(inputs=inputs, redshifts=z))
    for j in (1, 2, 3):
        n_mc = 2_000_000
        mm = np.exp(ln_m[rng.choice(ln_m.size, n_mc, p=w)])
        _, sfr = mc.mcg_properties(inputs, z, mm, 10 ** tab.l10_mturn[j], m_atom, rng.standard_normal(n_mc),
                                   rng.standard_normal(n_mc))
        h = np.histogram(np.clip(mc.muv_from_sfr(sfr), -19.9, 9.9), bins=mc.MUV_EDGES)[0] / n_mc
        p = tab.counts[3, j] / tab.counts[3, j].sum()
        cum_mc, cum_tab = np.cumsum(h), np.cumsum(p)
        sel = cum_tab > 1e-4
        print(f"l10 M_turn = {tab.l10_mturn[j]}: brightest bin with P > 1e-6: table {mc.MUV_EDGES[np.argmax(p > 1e-6)]}, "
              f"MC {mc.MUV_EDGES[np.argmax(h > 1e-6)]}; max |cum. diff| {np.max(np.abs(cum_mc - cum_tab)):.1e}, "
              f"max rel. diff of P(<M_UV) where > 1e-4: {np.max(np.abs(cum_mc[sel] / cum_tab[sel] - 1)):.2f}")
        assert np.max(np.abs(cum_mc - cum_tab)) < 2e-3
    print("all tests passed")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[2] / "EOS26.toml"))
