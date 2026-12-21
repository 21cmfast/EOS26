"""[CII] surface-brightness boxes of an EOS26 run at its node redshifts, for the [CII] lightcones.

    python postprocess/lim/cii_boxes.py --log-file logs/cii_boxes.log
    python postprocess/lim/cii_boxes.py --models Vallini15 --zmin 7.2 --zmax 7.2 --log-file ...  # z = 7.24
    python postprocess/lim/cii_boxes.py --test --log-file ...                        # HII_DIM=200 test

For every [CII] model in --models and every node redshift from --zmin to --zmax, plus the
first one above --zmax (the lightcones up to --zmax need it), tuesday's gen_coeval grids the
[CII] of the run's galaxies: the halos of the HaloCatalog, with the properties 21cmFAST
computed for them in the run (perturb_halo_catalog, with the feedback of the previous node
redshift), and the halos below SAMPLER_MIN_MASS that 21cmFAST adds to the EmissivityFields
(include_unresolved). Only atomic-cooling galaxies emit [CII] (tuesday uses sfr_acg). The box
is converted to the [CII] surface brightness at the node redshift (Jy/sr, tuesday's
cii_surface_brightness) and written in float32 to <boxes>/cii_brightness_<model>/z<z>.h5
(eos_lightcones.boxes_dir and box_path). The lightcone scripts then make lightcones of
cii_brightness_<model> from these boxes like any coeval field (postprocess/lightcone/README.md).

The scatter of each model is drawn with numpy's default_rng([SEED, node index, model]), so a
box is the same whatever the job or z range that computes it. tuesday averages over the
scatter of the halos below SAMPLER_MIN_MASS with its own fixed seed.

Resumable: complete boxes are skipped; each box is written under a temporary name and renamed
once complete. It only reads the cache, and stops first if a box it needs is missing.
"""
from __future__ import annotations

import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent / "lightcone"))
sys.path.insert(1, str(HERE.parent / "galaxies"))

import eos_lightcones as el  # noqa: E402

#: The [CII] models (tuesday's names): an optimistic and a pessimistic case.
MODELS = ("deLooze14", "Vallini15")
#: Highest redshift of the [CII] lightcones: the [CII] LIM experiments observe z < 15.
ZMAX = 15.0
SEED = 2026


def plan_nodes(inputs, zmin: float | None, zmax: float | None) -> list[tuple[int, float, float | None]]:
    """(node index, z, previous node redshift or None), high to low redshift.

    The node redshifts from zmin to zmax and the first one above zmax. The node index counts
    from the highest node redshift of the run.
    """
    from galaxy_properties import plan_nodes as galaxy_plan

    zs = sorted(inputs.node_redshifts, reverse=True)
    if zmax is not None:
        above = [z for z in zs if z > zmax + 1e-6]
        zmax = above[-1] if above else zmax
    return [(zs.index(z), z, z_prev) for z, z_prev in galaxy_plan(inputs, zmin, zmax)]


def brightness_per_flux(inputs, z: float) -> float:
    """Jy/sr of a cell with 1 Jy km/s of [CII] at z (tuesday's cii_surface_brightness)."""
    import numpy as np
    from astropy import units as un
    from tuesday.core.postprocessing.line_intensities import (
        FLUX_UNIT,
        cii_surface_brightness,
    )

    cosmo = inputs.cosmo_params.cosmo
    distance = np.atleast_1d(cosmo.comoving_distance(z).to(un.Mpc))
    one = np.ones(1) * FLUX_UNIT
    return float(cii_surface_brightness(one, distance, inputs.simulation_options.cell_size, cosmo)[0]
                 .to_value(un.Jy / un.sr))


def write_box(path: Path, box, attrs: dict, planes: int = 50) -> None:
    """Write box in float32 under a temporary name, then rename it."""
    import h5py
    import numpy as np

    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".partial")
    tmp.unlink(missing_ok=True)
    with h5py.File(tmp, "w") as f:
        dset = f.create_dataset("box", shape=box.shape, dtype=np.float32)
        for i in range(0, box.shape[0], planes):
            dset[i:i + planes] = box[i:i + planes]
        f.attrs.update(attrs)
    os.replace(tmp, path)


def run_boxes(inputs, cache_dir: str | Path, models=MODELS, zmin=None, zmax=ZMAX, clobber=False,
              log=None, rss=None) -> list[Path]:
    """Write the [CII] box of every model at every planned node redshift; return the files written."""
    import contextlib
    import gc
    import logging

    import numpy as np
    import py21cmfast as p21c
    import tuesday
    from galaxy_properties import missing_boxes
    from py21cmfast.io.caching import RunCache
    from tuesday.simulators.py21cmfast.postprocessing.cii_lightcone import gen_coeval

    log = log or logging.getLogger(__name__)
    run = RunCache.from_inputs(inputs, cache=p21c.OutputCache(str(cache_dir)))
    plan = plan_nodes(inputs, zmin, zmax)
    if not plan:
        raise SystemExit(f"no node redshift in [{zmin}, {zmax}]")
    missing = missing_boxes(run, [(z, z_prev) for _, z, z_prev in plan])
    if missing:
        raise SystemExit(f"{len(missing)} cached boxes missing in {cache_dir}, e.g. {missing[0]}")
    boxes = el.boxes_dir(cache_dir)
    log.info(f"{len(plan)} node redshifts ({plan[-1][1]:.4f} to {plan[0][1]:.4f}), models {list(models)} "
             f"-> {boxes}")

    written = []
    for k, (node, z, _) in enumerate(plan, 1):
        factor = brightness_per_flux(inputs, z)
        for model in models:
            quantity = f"cii_brightness_{model}"
            path = el.box_path(boxes, quantity, z)
            if path.exists() and not clobber:
                log.info(f"[{k}/{len(plan)}] z={z:.4f} {model}: complete")
                continue
            t0 = time.perf_counter()
            sampler = rss() if rss else contextlib.nullcontext()
            with sampler:
                rng = np.random.default_rng([SEED, node, *model.encode()])
                box = gen_coeval(z, model, cache_dir, seed=rng, inputs=inputs,
                                 include_unresolved=True).cii_intensity
                box *= factor
                write_box(path, box, {
                    "quantity": quantity, "model": model, "units": "Jy/sr", "redshift": z,
                    "node_index": node, "seed": SEED, "include_unresolved": True,
                    "py21cmfast": p21c.__version__, "tuesday": tuesday.__version__,
                })
            log.info(f"[{k}/{len(plan)}] z={z:.4f} {model}: mean {float(np.mean(box, dtype=np.float64)):.4e} "
                     f"Jy/sr in {time.perf_counter() - t0:.1f}s"
                     + (f" (peak RSS {sampler.format_peak()})" if rss else ""))
            written.append(path)
            del box
            gc.collect()
    log.info(f"wrote {len(written)} boxes")
    return written


def main() -> None:
    import argparse
    import gc

    sys.path.insert(1, str(HERE.parents[1] / "run_scripts"))
    import settings  # noqa: E402

    gc.collect()
    gc.disable()
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    settings.add_common_args(parser)
    parser.add_argument("--models", nargs="+", default=list(MODELS), help=f"[CII] models (default {MODELS})")
    parser.add_argument("--zmin", type=float, default=None, help="lowest node redshift (default: all)")
    parser.add_argument("--zmax", type=float, default=ZMAX, help=f"highest lightcone redshift (default {ZMAX})")
    parser.add_argument("--clobber", action="store_true", help="compute complete boxes again")
    args = parser.parse_args()
    logger = settings.setup_logging(args.log_file)

    import py21cmfast as p21c
    import sim_steps

    t0 = time.perf_counter()
    overrides_rt = sim_steps.apply_coeval_runtime_overrides()  # $EOS26_RUN_THREADS
    cache_dir, overrides = settings.inputs_for_run(args.test, args.compare)
    inputs = p21c.InputParameters.from_template(settings.TEMPLATE_NAME, **overrides)
    logger.info(f"{settings.RUN_NAME}{' TEST' if args.test else ''}: [CII] boxes "
                f"(py21cmfast {p21c.__version__}), cache {cache_dir}; run-time {overrides_rt or 'template'}")
    run_boxes(inputs, cache_dir, models=args.models, zmin=args.zmin, zmax=args.zmax,
              clobber=args.clobber, log=logger, rss=settings.RssSampler)
    logger.info(f"Completed in {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
