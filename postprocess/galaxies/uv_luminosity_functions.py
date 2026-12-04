"""UV luminosity functions of an EOS26 run's galaxies at a few redshifts, in the whole box and in
survey-sized fields, for the UV LF figure.

    qsub postprocess/galaxies/uv_luminosity_functions_job.sh    # Gadi; other runs: see the job script
    source envs/use.sh v4.3_post      # tuesday with its UV LF code (PR #141)
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/galaxies/uv_luminosity_functions.py
    python postprocess/galaxies/uv_luminosity_functions.py --test --redshifts 6 10

At the node redshifts nearest --redshifts, reads the PerturbedHaloCatalog of galaxy_properties.py
(every galaxy above SAMPLER_MIN_MASS, with the run's feedback), turns it into a tuesday catalogue
and computes its UV luminosity function with tuesday, as tuesday's calculate_uvlf does (the SFRs
and stellar masses of ACGs and MCGs added up), but with K_UV = SFR/L_UV from the BPASS table of
Nikolic et al. (2026) (postprocess/interpolation_table.npy, as in plot_all_summaries.ipynb)
instead of 21cmFAST's constant. Writes <cache>/uv_luminosity_functions.npz (or --out) with
    z, z_request     node redshifts read, and the requested redshifts
    muv_edges        M_UV bin edges [mag] (0.05 mag, -26 to -10)
    counts           galaxies per redshift and M_UV bin, (n_z, n_muv)
    counts_near_min  the same for the galaxies in haloes within --near dex above SAMPLER_MIN_MASS,
                     below which the catalogue has none (for the completeness of the faint end)
    volume           box volume [cMpc^3]
It also counts the galaxies of survey-sized fields, for the field-to-field scatter of the UV LF
(cosmic variance): squares of the area of COSMOS-3D, COSMOS-Web and COSMOS (FIELDS) on the x-y face
of the box, at the comoving distance of the snapshot, with the comoving depth of FIELD_DZ = 1
around the snapshot redshift along z. The fields tile the box without overlap from its corner, and
the galaxies in the rest of the box are not counted. Writes uv_lf_fields.npz next to the first file:
    names, areas       the footprints and their areas [deg^2]
    z, z_request       as above
    muv_edges          M_UV bin edges [mag] (FIELD_MUV_EDGES: 0.5 mag, -24 to -16)
    side, depth        side and depth of the fields [cMpc], (n_names, n_z); dz, box_len
    counts_<name>_<i>  galaxies per field and M_UV bin at the i-th redshift, (n_x, n_y, n_depth, n_muv)
No dust: the figure script applies it, so the dust model can change without reading the
catalogues again. Memory: the whole catalogue of one redshift (~1e9 galaxies at z = 6; 164 GB
peak measured without the fields, which add an estimated ~50 GB).
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
from astropy import units as un
from scipy.interpolate import RegularGridInterpolator

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parents[1] / "run_scripts"))
sys.path.insert(1, str(HERE))
import settings  # noqa: E402
from galaxy_properties import output_path  # noqa: E402

MUV_EDGES = np.round(np.arange(-26.0, -9.999, 0.05), 2) * un.mag
TABLE = HERE.parent / "interpolation_table.npy"  # L_UV/SFR on (z, M*, SFR) grids, from Nikolic et al. (2026)
FIELDS = {"COSMOS-3D": 0.33, "COSMOS-Web": 0.54, "COSMOS": 2.0}  # survey areas [deg^2]
FIELD_DZ = 1.0  # redshift depth of a field, centred on the snapshot redshift
FIELD_MUV_EDGES = np.arange(-24.0, -15.99, 0.5)  # M_UV bins of the field counts [mag]


def nikolic26_kuv(sfr, stellar_mass, redshift):
    """K_UV = SFR/L_UV from the BPASS table of Nikolic et al. (2026), for tuesday's sfr_to_uv_magnitude.

    SFR in Msun/yr, stellar mass in Msun; linear interpolation in the table, whose inputs
    are clipped to its range, as in plot_all_summaries.ipynb. Returns Msun/yr / (erg/s/Hz).
    """
    t = np.load(TABLE)
    zs = np.linspace(5, 15, t.shape[0])
    z = float(np.clip(redshift, zs[0], zs[-1]))
    i = min(int(np.searchsorted(zs, z, side="right")) - 1, zs.size - 2)
    w = (z - zs[i]) / (zs[i + 1] - zs[i])
    table = RegularGridInterpolator((np.logspace(3, 13, t.shape[1]), np.logspace(-5, 5, t.shape[2])),
                                    (1 - w) * t[i] + w * t[i + 1])
    return 1 / table(np.column_stack([np.clip(stellar_mass, 1e3, 1e13), np.clip(sfr, 1e-5, 1e5)]))


def field_size(area, z, cosmo):
    """Side and depth [cMpc] of a field of `area` deg^2 at redshift z, FIELD_DZ deep (flat cosmology)."""
    d = cosmo.comoving_distance([z - FIELD_DZ / 2, z, z + FIELD_DZ / 2]).to_value(un.Mpc)
    return d[1] * np.radians(np.sqrt(area)), d[2] - d[0]


def field_counts(positions, muv, side, depth, box_len):
    """Galaxies per field and FIELD_MUV_EDGES bin, (n_x, n_y, n_depth, n_muv).

    The fields are side x side x depth [cMpc], with the depth along z, tiled without overlap from
    the corner of the box (positions [cMpc] from 0 to box_len).
    """
    shape = (int(box_len // side), int(box_len // side), int(box_len // depth), FIELD_MUV_EDGES.size - 1)
    m = np.digitize(muv, FIELD_MUV_EDGES) - 1
    ok = (m >= 0) & (m < shape[3])
    ijk = np.floor(positions[ok] / [side, side, depth]).astype(np.int64)
    inside = ((ijk >= 0) & (ijk < shape[:3])).all(axis=1)
    flat = np.ravel_multi_index((*ijk[inside].T, m[ok][inside]), shape)
    return np.bincount(flat, minlength=np.prod(shape)).reshape(shape)


def save(path, **arrays):
    """np.savez through a .part file, so that a file at path is complete."""
    tmp = path.with_name(path.name + ".part")
    with open(tmp, "wb") as fh:
        np.savez(fh, **arrays)
    tmp.rename(path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--redshifts", nargs="+", type=float, default=[6, 8, 10, 11, 12, 14])
    p.add_argument("--test", action="store_true", help="the HII_DIM=200 test run")
    p.add_argument("--near", type=float, default=0.05, help="dex above SAMPLER_MIN_MASS for counts_near_min")
    p.add_argument("--out", default=None, help="output file (default <cache>/uv_luminosity_functions.npz)")
    args = p.parse_args()

    import py21cmfast as p21c
    from py21cmfast.io.h5 import read_output_struct
    from tuesday.core import bin_number_density, sfr_to_uv_magnitude
    from tuesday.simulators.py21cmfast.catalogs import catalog_from_halo_catalog

    t0 = time.time()
    cache_dir, overrides = settings.inputs_for_run(args.test, False)
    inputs = p21c.InputParameters.from_template(settings.TEMPLATE_NAME, **overrides)
    nodes = np.array(inputs.node_redshifts)
    zs = [float(nodes[np.argmin(np.abs(nodes - z))]) for z in args.redshifts]
    paths = [output_path(cache_dir, inputs, z) for z in zs]
    if missing := [str(q) for q in paths if not q.exists()]:
        sys.exit(f"no PerturbedHaloCatalog files (galaxy_properties.py) at: {missing}")
    near_min = inputs.simulation_options.SAMPLER_MIN_MASS * 10**args.near * un.Msun

    box_len = inputs.simulation_options.BOX_LEN
    counts, counts_near, fields = [], [], {}
    sizes = np.zeros((2, len(FIELDS), len(zs)))  # side and depth of the fields
    for i, (z, path) in enumerate(zip(zs, paths)):
        catalog = catalog_from_halo_catalog(read_output_struct(path))
        kinds = ["acg", "mcg"] if inputs.astro_options.USE_MCGS else ["acg"]
        sfr = sum(catalog[f"sfr_{k}"].astype(np.float64) for k in kinds)
        stellar_mass = sum(catalog[f"stellar_mass_{k}"].astype(np.float64) for k in kinds)
        muv = sfr_to_uv_magnitude(sfr, kuv=nikolic26_kuv, stellar_mass=stellar_mass, redshift=catalog.redshift)
        del sfr, stellar_mass
        catalog = catalog.with_features(uv_magnitude=muv)
        lf = bin_number_density(catalog, "uv_magnitude", MUV_EDGES)
        near = bin_number_density(catalog.select(catalog["halo_mass"] < near_min), "uv_magnitude", MUV_EDGES)
        counts.append(lf.counts)
        counts_near.append(near.counts)
        print(f"[{time.time() - t0:7.1f} s] z = {z:.3f}: {len(catalog)} galaxies, {lf.counts.sum()} in the "
              f"M_UV bins, {near.counts.sum()} of them in haloes below {near_min:.3g}", flush=True)
        for j, (name, area) in enumerate(FIELDS.items()):
            sizes[:, j, i] = field_size(area, z, inputs.cosmo_params.cosmo)
            n = fields[f"counts_{name}_{i}"] = field_counts(catalog.positions.to_value(un.Mpc),
                                                            muv.to_value(un.mag), *sizes[:, j, i], box_len)
            print(f"[{time.time() - t0:7.1f} s]   {name}: {np.prod(n.shape[:3])} fields of "
                  f"{sizes[0, j, i]:.0f}^2 x {sizes[1, j, i]:.0f} cMpc^3, {n.sum()} galaxies", flush=True)
        del catalog, muv

    out = Path(args.out) if args.out else Path(cache_dir) / "uv_luminosity_functions.npz"
    save(out, z=zs, z_request=args.redshifts, muv_edges=MUV_EDGES.value, counts=np.array(counts),
         counts_near_min=np.array(counts_near), volume=box_len ** 3)
    save(out.with_name("uv_lf_fields.npz"), names=list(FIELDS), areas=list(FIELDS.values()), dz=FIELD_DZ,
         z=zs, z_request=args.redshifts, muv_edges=FIELD_MUV_EDGES, side=sizes[0], depth=sizes[1],
         box_len=box_len, **fields)
    print(f"[{time.time() - t0:7.1f} s] wrote {out} and uv_lf_fields.npz")


if __name__ == "__main__":
    main()
