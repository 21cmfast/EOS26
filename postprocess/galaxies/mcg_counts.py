"""Molecular-cooling galaxies (MCGs) of an EOS26 run, per M_UV and per class of the 21-cm field (Sect. 4.4).

    source envs/use.sh v4.3_post
    python postprocess/galaxies/mcg_counts.py --log-file logs/mcg_counts.log            # EOS26
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/galaxies/mcg_counts.py --log-file ...
    python postprocess/galaxies/mcg_counts.py --test --log-file ...                     # HII_DIM=200 test

MCGs live in haloes below SAMPLER_MIN_MASS (5e9 Msun), which are not in the halo catalogue: 21cmFAST
adds their emission to each cell as an integral over the conditional halo mass function (CHMF) of the
cell's Lagrangian density. This script takes the same integral apart by halo mass and M_UV. In a
Lagrangian cell of mass M_cell and linear density delta (the IC lowres_density times the growth factor),
the expected number of haloes per ln M is M_cell * conditional_hmf(M | delta, M_cell) (21cmFAST's CHMF),
for M_MIN_INTEGRAL = 1e5 Msun < M < SAMPLER_MIN_MASS, the mass range 21cmFAST integrates. Each halo hosts
an MCG with 21cmFAST's per-halo relations (get_halo_stellar_mass, get_halo_sfr):
    M* = min(1, f_*7 (M/1e7)^alpha_* exp(-M_turn,MCG/M - M/M_atom + s sigma_*)) (Omega_b/Omega_m) M,
    SFR = M* / (t_* t_H(z)) exp(r sigma_SFR),   M_UV = 51.63 - 2.5 log10(SFR [Msun/yr] / 1.15e-28),
with s, r standard normal, sigma_SFR set by the total (ACG + MCG) stellar mass of the halo, and no MCG
where M_turn,ACG > M_atom (photoheating feedback).
The turnover masses are 21cmFAST's (compute_mturns, with the Lyman-Werner, relative-velocity and
photoheating feedback from the TsBox and IonizedBox of the previous node redshift, as in the run), read
at the Lagrangian cell as the run does. The expected number per cell and M_UV bin is tabulated on a grid
of (delta, log10 M_turn,MCG), integrating over s by Gauss-Hermite quadrature (--n-scatter nodes) and over r
exactly (M_UV is Gaussian in r at fixed s), and interpolated bilinearly to each cell. Each cell is then moved to its Eulerian position as 21cmFAST moves its
emission (1LPT and 2LPT displacements of the IC velocities; nearest cell) and classed by the 21-cm
brightness temperature and neutral fraction there (BrightnessTemp and IonizedBox of the node redshift).

At every --step-th node redshift in [--zmin, --zmax], on --slabs evenly spaced Lagrangian planes
x = const. Writes <cache>/mcg_counts.npz (or --out) with
    z           node redshifts (n_z)
    muv_edges   M_UV bin edges [mag] (n_m + 1); the last bin also holds all fainter MCGs
    tb_edges    edges of the delta T_b classes [mK] (n_t + 1, -inf and +inf at the ends)
    counts      expected MCGs per redshift, neutral (x_HI >= 0.95) or not, delta T_b class and M_UV bin,
                in the sampled cells (n_z, 2, n_t, n_m)
    volume      Eulerian volume of those cells per class [cMpc^3] (n_z, 2, n_t): sum of V_cell / (1 + delta_E)
                at the cells they land in, so that counts / volume is a number density
    total_volume  volume of the sampled cells, n_cells V_cell [cMpc^3] (n_z)
    sfr_mcg     expected MCG SFR of the sampled cells with 21cmFAST's integral convention (mean SFR boosted
                by exp(sigma_*^2/2 + sigma_SFR,lim^2/2)) [Msun/yr] (n_z), and sfr_mcg_run, the run's sfrd_mcg
                (EmissivityFields) summed over the same planes [Msun/yr] (n_z), as a check of the integral
    m_turn_mcg  median M_turn,MCG of the sampled cells [Msun] (n_z), and m_atom (n_z)
For each of --image-redshifts (nearest node), the MCGs brighter than --image-muv in the Eulerian plane
x = --image-plane, Poisson-sampled from the expected numbers of the Lagrangian planes within
--image-buffer cells of it, uniformly within their cell, together with that plane of the snapshot and the
galaxies of the catalogue in it (the PerturbedHaloCatalog of galaxy_properties.py, Eulerian positions with
rint(x / cell) = --image-plane, as for the MCGs) brighter than --image-bright-muv, with
M_UV = 51.63 - 2.5 log10(SFR / 1.15e-28) of their ACG + MCG SFR (as in Fig. 1, plot_fov_zoom.py):
    image_z (n_i), image_<i> (n, 3): y, z [cMpc] and M_UV of each MCG
    image_planes_<i>  delta T_b [mK], x_HI and density delta of the plane (3, HII_DIM, n_los); cell (j, k)
                      is centred on (j, k) * cell, as the MCG positions
    image_galaxies_<i> (m, 3): y, z [cMpc] and M_UV of the catalogue galaxies (empty if the catalogue is missing)
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.special import ndtr

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parents[1] / "run_scripts"))
sys.path.insert(1, str(HERE.parent))
sys.path.insert(1, str(HERE))
import settings  # noqa: E402
from eos_boxes import Run  # noqa: E402
from galaxy_properties import plan_nodes  # noqa: E402

SECONDS_PER_YEAR = 3.15576e7
K_UV = 1.15e-28  # Msun/yr / (erg/s/Hz), 21cmFAST's and tuesday's
M_MIN_INTEGRAL = 1e5  # Msun, 21cmFAST's lower limit of the CHMF integrals with MCGs (hmf.h)
NEUTRAL = 0.95  # x_HI of neutral cells, as in gas_temperature.py (21cmEMU)
MUV_EDGES = np.round(np.arange(-20.0, 10.001, 0.25), 2)
TB_EDGES = np.concatenate([[-np.inf], np.arange(-300.0, 100.001, 2.0), [np.inf]])


# ----------------------------------------------------------------------------- model
def turnover_masses(inputs, z: float, j21, vcb, gamma12, z_re):
    """21cmFAST's turnover masses of ACGs and MCGs [Msun] (thermochem.c compute_mturns), vectorised.

    cfuncs.compute_mturns gives the same per cell, but far too slowly for 1e7 cells.
    """
    from py21cmfast.wrapper import cfuncs

    ap = inputs.astro_params.cdict
    j21, vcb, gamma12, z_re = (np.asarray(a, dtype=np.float64) for a in (j21, vcb, gamma12, z_re))
    m_atom = float(cfuncs.get_atomic_cooling_mass_threshold(inputs=inputs, redshifts=z))
    m_acg = np.full(j21.shape, max(m_atom, ap["M_TURN_STELLAR_FEEDBACK"]))
    sigma_vcb = inputs.cosmo_tables.V_CB_AVG * np.sqrt(3 * np.pi / 8)
    m_mcg = (3.314e7 * (1 + z) ** -1.5 * (1 + ap["A_LW"] * j21 ** ap["BETA_LW"])
             * (1 + ap["A_VCB"] * vcb / sigma_vcb) ** ap["BETA_VCB"])
    m_mcg = np.maximum(m_mcg, ap["M_TURN_STELLAR_FEEDBACK"])
    if inputs.astro_options.USE_REIONIZATION_PHOTOHEATING_FEEDBACK:
        # Sobacchi & Mesinger (2013), with 21cmFAST's constants (thermochem.c reionization_feedback)
        with np.errstate(invalid="ignore", divide="ignore"):
            m_r = (3e9 * (2.0 * gamma12) ** 0.17 * ((1 + z) / 10) ** -2.1
                   * (1 - ((1 + z) / (1 + z_re)) ** 2.0) ** 2.5)
        m_r = np.where(z > z_re, 1e-40, np.nan_to_num(m_r))
        m_acg = np.maximum(m_acg, m_r)
        m_mcg = np.maximum(m_mcg, m_r)
    return m_acg.astype(np.float32), m_mcg.astype(np.float32), m_atom


def hubble_time(inputs, z: float) -> float:
    """1/H(z) [s], as 21cmFAST's t_hubble."""
    c = inputs.cosmo_params.cdict
    h = c["hlittle"] * 3.2407e-18 * np.sqrt(c["OMm"] * (1 + z) ** 3 + c["OMr"] * (1 + z) ** 4 + c["OMl"])
    return 1 / h


def mcg_properties(inputs, z: float, m_halo, m_turn_mcg, m_atom: float, star_rng, sfr_rng, m_turn_acg=None):
    """Stellar mass [Msun] and SFR [Msun/yr] of the MCG of haloes of mass m_halo (broadcast together).

    21cmFAST's get_halo_stellar_mass and get_halo_sfr for the MCG component (HALO_SCALING_RELATIONS_MEDIAN:
    no mean correction). The scatter of the SFR depends on the total stellar mass, ACG and MCG, so the ACG
    stellar mass is computed too, with M_turn,ACG = M_atom by default: wherever MCGs form, M_turn,ACG is
    M_atom (it can only be raised by the photoheating feedback, which then removes the MCGs).
    """
    ap = inputs.astro_params.cdict
    cp = inputs.cosmo_params.cdict
    if not inputs.astro_options.HALO_SCALING_RELATIONS_MEDIAN:
        raise NotImplementedError("written for HALO_SCALING_RELATIONS_MEDIAN = true")
    baryons = m_halo * cp["OMb"] / cp["OMm"]
    scatter = np.exp(star_rng * ap["SIGMA_STAR"])
    f_mcg = (ap["F_STAR7_MCG"] * (m_halo / 1e7) ** ap["ALPHA_STAR_MCG"]
             * np.exp(-m_turn_mcg / m_halo - m_halo / m_atom) * scatter)
    m_star = np.minimum(f_mcg, 1.0) * baryons
    sigma_sfr = 0.0
    if ap["SIGMA_SFR_LIM"] > 0:
        a, a_up, pivot = ap["ALPHA_STAR_ACG"], ap["UPPER_STELLAR_TURNOVER_INDEX"], ap["UPPER_STELLAR_TURNOVER_MASS"]
        if inputs.astro_options.USE_UPPER_STELLAR_TURNOVER and a > a_up:
            ratio = (pivot / 1e10) ** a + (pivot / 1e10) ** a_up
            mu_acg = ap["F_STAR10_ACG"] * ratio / ((m_halo / pivot) ** -a + (m_halo / pivot) ** -a_up)
        else:
            mu_acg = ap["F_STAR10_ACG"] * (m_halo / 1e10) ** a
        m_turn_acg = m_atom if m_turn_acg is None else m_turn_acg
        m_star_acg = np.minimum(mu_acg * np.exp(-m_turn_acg / m_halo) * scatter, 1.0) * baryons
        with np.errstate(divide="ignore"):
            sigma_sfr = np.maximum(ap["SIGMA_SFR_INDEX"] * (np.log10(m_star_acg + m_star) - 10)
                                   + ap["SIGMA_SFR_LIM"], ap["SIGMA_SFR_LIM"])
    with np.errstate(invalid="ignore", over="ignore"):  # M* = 0 (underflow): sigma_SFR = inf, SFR = 0
        sfr = m_star / (ap["t_STAR"] * hubble_time(inputs, z)) * np.exp(sfr_rng * sigma_sfr) * SECONDS_PER_YEAR
    return m_star, np.where(m_star > 0, sfr, 0.0)


def muv_from_sfr(sfr):
    with np.errstate(divide="ignore"):
        return 51.63 - 2.5 * np.log10(sfr / K_UV)


class Tables:
    """Expected MCGs per Lagrangian cell and M_UV bin, and their SFR, on a (delta, log10 M_turn,MCG) grid."""

    def __init__(self, inputs, z: float, m_atom: float, delta_range, n_delta=120, l10_mturn=(4.0, 10.0),
                 n_mturn=121, n_mass=400, n_scatter=24):
        from py21cmfast.wrapper import cfuncs

        so = inputs.simulation_options
        cp = inputs.cosmo_params.cdict
        self.cell_volume = (so.BOX_LEN / so.HII_DIM) ** 3
        # 21cmFAST's cell mass: RHOcrit * OMm * cell volume, RHOcrit = 2.775e11 h^2 Msun/Mpc^3 (Constants.h)
        self.m_cell = 2.775e11 * cp["hlittle"] ** 2 * cp["OMm"] * self.cell_volume
        self.delta = np.linspace(*delta_range, n_delta)
        self.l10_mturn = np.linspace(*l10_mturn, n_mturn)
        ln_m = np.linspace(np.log(M_MIN_INTEGRAL), np.log(so.SAMPLER_MIN_MASS), n_mass)
        m = np.exp(ln_m)
        w = np.full(n_mass, ln_m[1] - ln_m[0])  # trapezoid in ln M
        w[[0, -1]] /= 2
        # haloes per ln M per cell: M_cell * conditional_hmf, (n_delta, n_mass)
        chmf = cfuncs.return_chmf_value(inputs=inputs, redshift=z, mass_values=m, delta_values=self.delta,
                                        condmass_values=np.array([self.m_cell]))[:, 0, :]
        self.dn = np.clip(np.nan_to_num(chmf), 0, None) * self.m_cell * w  # haloes per cell in each mass step
        # beyond 21cmFAST's critical density the integral is replaced by one halo of the cell mass, whose MCG
        # is suppressed by exp(-M_cell/M_atom): none
        sigma_cell = float(cfuncs.evaluate_sigma(inputs=inputs, masses=np.array([self.m_cell]))[0][0])
        growth = float(cfuncs.get_growth_factor(inputs=inputs, redshift=z))
        delta_crit = cfuncs.get_delta_crit_nu(inputs.matter_options.cdict["HMF"], sigma_cell, growth)
        self.dn[self.delta > 0.99 * delta_crit] = 0  # MAX_DELTAC_FRAC = 0.99 (hmf.h)
        # P(M_UV bin | M, M_turn): Gauss-Hermite quadrature over the stellar-mass variable s; given s, M_UV is
        # Gaussian in the SFR variable r, with sigma = M_UV(s, r=0) - M_UV(s, r=1) mag
        s, ws = hermegauss(n_scatter)
        ws = ws / np.sqrt(2 * np.pi)
        edges = np.concatenate([[-np.inf], MUV_EDGES[1:-1], [np.inf]])  # first and last bins open
        n_m = MUV_EDGES.size - 1
        prob = np.zeros((n_mass, n_mturn, n_m))
        # the run's mean MCG SFR per halo: the median times exp(sigma_*^2 / 2 + sigma_SFR,lim^2 / 2), as
        # 21cmFAST's integrals (mimic_scatter_in_consts), to check the CHMF integral against the run
        ap = inputs.astro_params.cdict
        boost = np.exp(ap["SIGMA_STAR"] ** 2 / 2 + ap["SIGMA_SFR_LIM"] ** 2 / 2)
        self.run_sfr = np.zeros((n_mass, n_mturn))
        for j, l10 in enumerate(self.l10_mturn):
            _, sfr0 = mcg_properties(inputs, z, m[:, None], 10 ** l10, m_atom, s[None, :], 0.0)
            _, sfr1 = mcg_properties(inputs, z, m[:, None], 10 ** l10, m_atom, s[None, :], 1.0)
            mu = muv_from_sfr(sfr0)  # (n_mass, n_s), inf where there is no MCG
            with np.errstate(invalid="ignore"):
                sig = np.where(np.isfinite(mu), mu - muv_from_sfr(sfr1), 1.0)
            cdf = ndtr((edges[None, None, :] - np.where(np.isfinite(mu), mu, 1e30)[..., None]) / sig[..., None])
            prob[:, j] = np.einsum("msk,s->mk", np.diff(cdf, axis=-1), ws)
            prob[:, j, -1] += 1 - prob[:, j].sum(axis=-1)  # quadrature round-off and no-MCG haloes: faintest bin
            _, sfr_med = mcg_properties(inputs, z, m, 10 ** l10, m_atom, 0.0, 0.0)
            self.run_sfr[:, j] = sfr_med * boost
        self.counts = np.einsum("dm,mjk->djk", self.dn, prob)  # (n_delta, n_mturn, n_m)
        self.sfr = self.dn @ self.run_sfr  # Msun/yr per cell, (n_delta, n_mturn)

    def weights(self, delta, l10_mturn):
        """Bilinear interpolation: the four grid corners (flat index into (n_delta, n_mturn)) and weights."""
        out = []
        for x, grid in ((delta, self.delta), (l10_mturn, self.l10_mturn)):
            f = np.clip((x - grid[0]) / (grid[1] - grid[0]), 0, grid.size - 1 - 1e-9)
            i = f.astype(np.int64)
            out.append((i, f - i))
        (i, fi), (j, fj) = out
        n_j = self.l10_mturn.size
        corners = [(i * n_j + j, (1 - fi) * (1 - fj)), ((i + 1) * n_j + j, fi * (1 - fj)),
                   (i * n_j + j + 1, (1 - fi) * fj), ((i + 1) * n_j + j + 1, fi * fj)]
        return corners


# ----------------------------------------------------------------------------- boxes
def field(path, kind: str, name: str, x):
    """Planes x (an int, or a sorted array of ints) of a field of a cached box, as float32."""
    with h5py.File(path, "r") as f:
        return np.asarray(f[f"{kind}/OutputFields/{name}"][x], dtype=np.float32)


def lagrangian_planes(run: Run, z: float, z_prev: float, xs, growth: float, growth_init: float):
    """Per cell of the Lagrangian planes xs: delta, log10 M_turn,MCG (None where M_turn,ACG > M_atom), and
    the Eulerian cell (ix, iy, iz) it moves to."""
    inputs = run.inputs
    ics = run.path("InitialConditions")
    ts, ion = run.path("TsBox", z_prev), run.path("IonizedBox", z_prev)
    if ics is None or ts is None or ion is None:
        raise SystemExit(f"z={z}: InitialConditions, or TsBox/IonizedBox at z={z_prev}, missing")
    xs = np.asarray(xs)
    delta = field(ics, "InitialConditions", "lowres_density", xs) * growth
    vcb = field(ics, "InitialConditions", "lowres_vcb", xs)
    j21 = field(ts, "TsBox", "J_21_LW", xs)
    gamma12 = field(ion, "IonizedBox", "ionisation_rate_G12", xs)
    z_re = field(ion, "IonizedBox", "z_reion", xs)
    m_acg, m_mcg, m_atom = turnover_masses(inputs, z, j21, vcb, gamma12, z_re)
    l10 = np.where(m_acg > m_atom * 1.001, np.nan, np.log10(m_mcg))
    # Eulerian position as in 21cmFAST's move_integral_emissivities (map_mass.c), cell i centred on i
    n, n_los, box = run.n, run.n_los, run.inputs.simulation_options.BOX_LEN
    pos = np.stack(np.meshgrid(xs, np.arange(n), np.arange(n_los), indexing="ij")).astype(np.float64)
    two_lpt = inputs.matter_options.PERTURB_ALGORITHM == "2LPT"
    f1 = (growth - growth_init) / box * n
    f2 = -3 / 7 * (growth ** 2 - growth_init ** 2) / box * n
    for a, ax in enumerate("xyz"):
        pos[a] += field(ics, "InitialConditions", f"lowres_v{ax}", xs) * f1
        if two_lpt:
            pos[a] -= field(ics, "InitialConditions", f"lowres_v{ax}_2LPT", xs) * f2
    cells = np.rint(pos).astype(np.int64)
    cells[0] %= n
    cells[1] %= n
    cells[2] %= n_los
    return delta, l10, cells, m_atom, float(np.nanmedian(m_mcg))


def eulerian_values(run: Run, z: float, cells):
    """delta T_b [mK], x_HI and the density delta of the Eulerian cells (3, ...) at node redshift z."""
    planes = np.unique(cells[0])
    pos = np.searchsorted(planes, cells[0])
    out = []
    for kind, name in (("BrightnessTemp", "brightness_temp"), ("IonizedBox", "neutral_fraction"),
                       ("PerturbedField", "density")):
        path = run.path(kind, z)
        if path is None:
            raise SystemExit(f"z={z}: {kind} missing")
        out.append(field(path, kind, name, planes)[pos, cells[1], cells[2]])
    return out


def run_sfrd_mcg(run: Run, z: float, xs) -> float:
    """The run's MCG SFR summed over the Eulerian planes xs [Msun/yr] (EmissivityFields sfrd_mcg)."""
    path = run.path("EmissivityFields", z)
    if path is None:
        return np.nan
    sfrd = field(path, "EmissivityFields", "sfrd_mcg", np.asarray(xs))  # Msun/s/Mpc^3
    return float(sfrd.sum(dtype=np.float64)) * run.cell ** 3 * SECONDS_PER_YEAR


# ----------------------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    settings.add_common_args(p)  # --log-file, --test (the HII_DIM=200 test run), --compare
    p.add_argument("--zmin", type=float, default=5.0)
    p.add_argument("--zmax", type=float, default=25.0)
    p.add_argument("--step", type=int, default=2, help="every step-th node redshift (default 2)")
    p.add_argument("--slabs", type=int, default=4, help="Lagrangian planes per redshift (default 4)")
    p.add_argument("--n-scatter", type=int, default=24,
                   help="Gauss-Hermite nodes for the stellar-mass scatter (default 24)")
    p.add_argument("--image-redshifts", nargs="*", type=float, default=[8.9, 10.8, 13.0])
    p.add_argument("--image-plane", type=int, default=0)
    p.add_argument("--image-buffer", type=int, default=8, help="Lagrangian planes on each side of the image plane")
    p.add_argument("--image-bright-muv", type=float, default=-17.0,
                   help="faintest M_UV of the catalogue galaxies saved with each image (default -17)")
    p.add_argument("--image-muv", type=float, default=-8.0,
                   help="faintest M_UV of the image MCGs (default -8: ~1e7 MCGs in a 1500^2 plane at z ~ 10)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", default=None)
    args = p.parse_args()
    log = settings.setup_logging(args.log_file)

    from py21cmfast.c_21cmfast import lib
    from py21cmfast.drivers._global_initialization import c_state

    run = Run(test=args.test, compare=args.compare)
    out = Path(args.out) if args.out else Path(run.cache_dir) / "mcg_counts.npz"
    stats = plan_nodes(run.inputs, args.zmin, args.zmax)[:: args.step]
    image_nodes = {run.nearest_z(z) for z in args.image_redshifts}
    plan = [(z, zp) for z, zp in plan_nodes(run.inputs) if (z, zp) in stats or z in image_nodes]
    if any(zp is None for _, zp in plan):
        raise SystemExit("a planned node redshift has no previous node (above Z_HEAT_MAX)")
    xs = np.linspace(0, run.n, args.slabs, endpoint=False).astype(int)
    n_t, n_m = TB_EDGES.size - 1, MUV_EDGES.size - 1
    rng = np.random.default_rng(args.seed)
    res = {k: [] for k in ("z", "counts", "volume", "total_volume", "sfr_mcg", "sfr_mcg_run", "m_turn_mcg",
                           "m_atom")}
    images, image_planes, image_galaxies = {}, {}, {}
    t0 = time.perf_counter()
    with c_state(run.inputs, broadcast_inputs=True):
        growth_init = lib.dicke(run.inputs.simulation_options.INITIAL_REDSHIFT)
    for z, z_prev in plan:
        with c_state(run.inputs, broadcast_inputs=True):
            growth = lib.dicke(z)
        in_stats = (z, z_prev) in stats
        planes = list(xs) if in_stats else []
        if z in image_nodes:
            b = args.image_buffer
            img = [(args.image_plane + d) % run.n for d in range(-b, b + 1)]
            planes = sorted(set(planes) | set(img))
        delta, l10, cells, m_atom, m_turn_med = lagrangian_planes(run, z, z_prev, planes, growth, growth_init)
        tab = Tables(run.inputs, z, m_atom, (float(delta.min()) * 1.001 - 1e-6, float(delta.max()) * 1.001 + 1e-6),
                     n_scatter=args.n_scatter)
        ok = np.isfinite(l10)
        corners = tab.weights(delta, np.nan_to_num(l10, nan=tab.l10_mturn[0]))
        if in_stats:
            sel = np.isin(np.asarray(planes), xs)
            tb, xhi, dens = eulerian_values(run, z, cells[:, sel])
            cls = (np.clip(np.searchsorted(TB_EDGES, tb, side="right") - 1, 0, n_t - 1)
                   + n_t * (xhi >= NEUTRAL))
            n_g = tab.delta.size * tab.l10_mturn.size
            wgrid = np.zeros(2 * n_t * n_g)
            for flat, w in corners:
                wgrid += np.bincount((cls * n_g + flat[sel]).ravel(), weights=(w * ok)[sel].ravel(),
                                     minlength=wgrid.size)
            counts = np.einsum("cg,gk->ck", wgrid.reshape(2 * n_t, n_g),
                               tab.counts.reshape(n_g, n_m)).reshape(2, n_t, n_m)
            volume = np.bincount(cls.ravel(), weights=(tab.cell_volume / (1 + dens)).ravel(),
                                 minlength=2 * n_t).reshape(2, n_t)
            sfr = sum(float(np.sum(w[sel] * ok[sel] * tab.sfr.ravel()[flat[sel]])) for flat, w in corners)
            res["z"].append(z)
            res["counts"].append(counts)
            res["volume"].append(volume)
            res["total_volume"].append(sel.sum() * run.n * run.n_los * tab.cell_volume)
            res["sfr_mcg"].append(sfr)
            res["sfr_mcg_run"].append(run_sfrd_mcg(run, z, xs))
            res["m_turn_mcg"].append(m_turn_med)
            res["m_atom"].append(m_atom)
            log.info(f"z={z:.3f}: {counts.sum():.3e} MCGs ({counts[..., :-1].sum():.3e} brighter than "
                     f"M_UV={MUV_EDGES[-2]}) in {sel.sum()} planes; MCG SFR {sfr:.3e} Msun/yr "
                     f"(run: {res['sfr_mcg_run'][-1]:.3e}); median M_turn,MCG {m_turn_med:.2e}, "
                     f"M_atom {m_atom:.2e} ({time.perf_counter() - t0:.0f} s)")
        if z in image_nodes:
            images[z] = sample_image(run, tab, planes, cells, corners, ok, args, rng)
            image_planes[z] = np.stack([
                field(run.path(kind, z), kind, name, args.image_plane)
                for kind, name in (("BrightnessTemp", "brightness_temp"), ("IonizedBox", "neutral_fraction"),
                                   ("PerturbedField", "density"))])
            image_galaxies[z] = plane_galaxies(run, z, args.image_plane, args.image_bright_muv, log)
            log.info(f"z={z:.3f}: image plane {args.image_plane}: {images[z].shape[0]} MCGs brighter than "
                     f"M_UV={args.image_muv}, {image_galaxies[z].shape[0]} catalogue galaxies brighter than "
                     f"{args.image_bright_muv}")
    extra = {}
    for i, z in enumerate(sorted(images)):
        extra.update({f"image_{i}": images[z], f"image_planes_{i}": image_planes[z],
                      f"image_galaxies_{i}": image_galaxies[z]})
    np.savez(out, muv_edges=MUV_EDGES, tb_edges=TB_EDGES, neutral=NEUTRAL, image_z=np.array(sorted(images)),
             image_muv=args.image_muv, image_bright_muv=args.image_bright_muv, image_plane=args.image_plane,
             cell=run.cell,
             **{k: np.array(v) for k, v in res.items()}, **extra)
    log.info(f"wrote {out} ({time.perf_counter() - t0:.0f} s)")


def plane_galaxies(run: Run, z: float, plane: int, muv_max: float, log, chunk: int = 50_000_000):
    """Catalogue galaxies brighter than muv_max in the Eulerian plane x = plane at node z: (m, 3) y, z [cMpc], M_UV.

    Read in chunks from the PerturbedHaloCatalog of galaxy_properties.py (Eulerian halo_coords in cMpc,
    sfr_acg and sfr_mcg in Msun/s, cut to the n_halos attribute). Empty if the file is missing.
    """
    from galaxy_properties import output_path

    path = output_path(run.cache_dir, run.inputs, z)
    if not path.exists():
        log.warning(f"z={z:.3f}: no {path}: no catalogue galaxies in the image")
        return np.zeros((0, 3), np.float32)
    parts = []
    with h5py.File(path, "r") as f:
        g = f[next(iter(f))]["OutputFields"]
        n_halos = int(g.attrs.get("n_halos", g["halo_masses"].shape[0]))
        for a in range(0, n_halos, chunk):
            b = min(a + chunk, n_halos)
            c = g["halo_coords"][a:b]
            sel = np.rint(c[:, 0] / run.cell).astype(np.int64) % run.n == plane
            if not sel.any():
                continue
            sfr = (g["sfr_acg"][a:b][sel].astype(np.float64) + g["sfr_mcg"][a:b][sel]) * SECONDS_PER_YEAR
            muv = muv_from_sfr(sfr)
            keep = muv < muv_max
            parts.append(np.column_stack([c[sel][keep, 1], c[sel][keep, 2], muv[keep]]).astype(np.float32))
    return np.concatenate(parts) if parts else np.zeros((0, 3), np.float32)


def sample_image(run: Run, tab: Tables, planes, cells, corners, ok, args, rng):
    """MCGs brighter than --image-muv that land in the Eulerian plane --image-plane: (n, 3) y, z [cMpc], M_UV."""
    k_max = int(np.searchsorted(MUV_EDGES, args.image_muv, side="right")) - 1  # bins 0..k_max-1 are brighter
    bright = tab.counts[..., :k_max].reshape(-1, k_max)  # (n_grid, k_max)
    bright_total = bright.sum(axis=1)
    lam = sum(w * bright_total[flat] for flat, w in corners) * ok
    lam = np.where(cells[0] == args.image_plane, lam, 0)
    n = rng.poisson(lam)
    idx = np.nonzero(n)
    reps = n[idx]
    # M_UV: a bin drawn from the distribution at the nearest grid node, then uniform within the bin
    p = bright[np.repeat(_nearest_flat(corners)[idx], reps)]
    p = p / p.sum(axis=1, keepdims=True)
    u = rng.random(p.shape[0])
    k = np.minimum((np.cumsum(p, axis=1) < u[:, None]).sum(axis=1), k_max - 1)
    muv = MUV_EDGES[k] + rng.random(k.size) * (MUV_EDGES[k + 1] - MUV_EDGES[k])
    y = (np.repeat(cells[1][idx], reps) + rng.random(reps.sum()) - 0.5) * run.cell
    zz = (np.repeat(cells[2][idx], reps) + rng.random(reps.sum()) - 0.5) * run.cell
    return np.column_stack([y % (run.n * run.cell), zz % (run.n_los * run.cell), muv]).astype(np.float32)


def _nearest_flat(corners):
    """Flat grid index of the corner with the largest weight, per cell."""
    flats = np.stack([c[0] for c in corners])
    ws = np.stack([c[1] for c in corners])
    return np.take_along_axis(flats, ws.argmax(axis=0)[None], axis=0)[0]


if __name__ == "__main__":
    main()
