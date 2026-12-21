"""Check postprocess/lim/cii_boxes.py and the [CII] lightcones on a small run.

    python postprocess/lim/test_cii_boxes.py --cache /tmp/lc_test   # ~10 min on 2 cores, plus the coevals if not cached

Uses the 32^3 'minihalos-discrete' + 'size-tiny' run of
postprocess/lightcone/test_against_21cmfast.py (the same cache; made here if missing). For
two models and the node redshifts that the lightcones from z = 6.0 to 6.5 need:

* each box is tuesday's gen_coeval (same seed) times the surface brightness of 1 Jy km/s per
  cell at its node redshift, in float32;
* a box made by a job of one node redshift equals the one made with the others;
* a rerun writes nothing;
* make_quantity makes the rect and angular-plane lightcones of cii_brightness_<model> from
  the boxes, with the box means as global means;
* with the los_velocity lightcones in the same directory, finalise makes
  cii_brightness_<model>_with_rsds: the RSD shift changes the maps and keeps their total
  (the integral along each line of sight, up to what leaves through the ends);
* finalise links them all into lightcone files that LightCone.from_file reads.
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE))
sys.path.insert(1, str(HERE.parent / "lightcone"))

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--cache", required=True, help="cache directory (reused if it has the boxes)")
args = parser.parse_args()

warnings.simplefilter("ignore")
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
log = logging.getLogger("21cmFAST")

import cii_boxes  # noqa: E402
import eos_lightcones as el  # noqa: E402
import h5py  # noqa: E402
import py21cmfast as p21c  # noqa: E402
from tuesday.core.lightcones.store import LightconeStore  # noqa: E402
from tuesday.simulators.py21cmfast.postprocessing.cii_lightcone import gen_coeval  # noqa: E402

inputs = p21c.InputParameters.from_template(
    ["minihalos-discrete", "size-tiny"], random_seed=1, HII_DIM=32, BOX_LEN=48.0,
    ZPRIME_STEP_FACTOR=1.03, Z_HEAT_MAX=35.0, N_THREADS=1, KEEP_3D_VELOCITIES=True)
cache = p21c.OutputCache(args.cache)
if not any(Path(args.cache).rglob("BrightnessTemp.h5")):
    log.info("making the coevals")
    p21c.run_lightcone(lightconer=p21c.RectilinearLightconer.between_redshifts(
        min_redshift=6.0, max_redshift=34.0, resolution=inputs.simulation_options.cell_size,
        cosmo=inputs.cosmo_params.cosmo, quantities=["density", "brightness_temp"]),
        inputs=inputs, cache=cache, write=p21c.CacheConfig(), progressbar=False)

MODELS = ("Vallini15", "deLooze14")
ZMIN, ZMAX = 6.0, 6.5
failures = []


def check(label, ok, detail=""):
    print(f"{label:60s} {detail} {'ok' if ok else 'FAIL'}")
    if not ok:
        failures.append(label)


work = Path(tempfile.mkdtemp(prefix="cii_boxes_test_"))
os.environ["EOS26_BOXES_DIR"] = str(work / "boxes")
opts = el.default_options(zmin=ZMIN, zmax=ZMAX, plane_n_lon=64)  # RSD distances, as EOS26
# the node redshifts the lightcones need: the lowest one at or below their first slice
lowest = el.lightconers(inputs, "rect", opts)["rect"].lc_redshifts.min()
zmin_nodes = max(z for z in inputs.node_redshifts if z <= lowest)
written = cii_boxes.run_boxes(inputs, args.cache, models=MODELS, zmin=zmin_nodes, zmax=ZMAX)
boxes = el.boxes_dir(args.cache)
plan = cii_boxes.plan_nodes(inputs, zmin_nodes, ZMAX)
check("boxes written", len(written) == len(plan) * len(MODELS), f"({len(written)} for {len(plan)} nodes)")
check("rerun writes nothing", cii_boxes.run_boxes(inputs, args.cache, models=MODELS, zmin=zmin_nodes, zmax=ZMAX) == [])

node, z, _ = plan[len(plan) // 2]
for model in MODELS:
    rng = np.random.default_rng([cii_boxes.SEED, node, *model.encode()])
    ref = gen_coeval(z, model, args.cache, seed=rng, inputs=inputs, include_unresolved=True).cii_intensity
    ref = (ref * cii_boxes.brightness_per_flux(inputs, z)).astype(np.float32)
    with h5py.File(el.box_path(boxes, f"cii_brightness_{model}", z), "r") as f:
        box, units = f["box"][()], f.attrs["units"]
    check(f"{model} z={z:.3f}: box = gen_coeval x brightness", np.array_equal(box, ref) and units == "Jy/sr",
          f"(mean {box.mean():.3e} Jy/sr)")

# the same box from a job of that node redshift alone
os.environ["EOS26_BOXES_DIR"] = str(work / "boxes_one")
alone = cii_boxes.run_boxes(inputs, args.cache, models=MODELS[1:], zmin=z, zmax=z - 1e-3)
with h5py.File(alone[0], "r") as a, h5py.File(el.box_path(boxes, f"cii_brightness_{MODELS[1]}", z), "r") as b:
    check(f"{MODELS[1]} z={z:.3f}: same box in a job of its own", len(alone) == 1 and np.array_equal(a["box"][()], b["box"][()]))
os.environ["EOS26_BOXES_DIR"] = str(work / "boxes")

out = work / "lightcones"
for model in MODELS:
    q = f"cii_brightness_{model}"
    files = el.make_quantity(inputs, args.cache, q, ["rect", "angular_plane"], out, opts)
    for g, path in files.items():
        with LightconeStore.open(path) as s:
            lc, means, nodes, complete = s.lightcone[()], s.global_mean[()], s.node_redshifts[()], s.complete
        means_ok = True
        for zn, m in zip(nodes, means, strict=True):
            p = el.box_path(boxes, q, zn)
            if p.exists():
                with h5py.File(p, "r") as f:
                    means_ok &= bool(np.isclose(m, f["box"][()].mean(dtype=np.float64), rtol=1e-6))
        check(f"{q} {g}: complete, finite, box means", complete and np.isfinite(lc).all() and (lc >= 0).all() and means_ok,
              f"(shape {lc.shape}, mean {lc.mean():.3e})")
el.make_quantity(inputs, args.cache, "los_velocity", ["rect", "angular_plane"], out, opts)
links = el.finalise(out, inputs, opts)
for g in ("rect", "angular_plane"):
    with LightconeStore.open(out / g / "los_velocity.h5") as s:
        sign = s.metadata.get("los_velocity_sign")
    check(f"los_velocity {g}: positive away from the observer", g == "rect" or sign == "away", f"({sign})")
    for model in MODELS:
        q = f"cii_brightness_{model}"
        with LightconeStore.open(out / g / f"{q}.h5") as a, LightconeStore.open(out / g / f"{q}_with_rsds.h5") as b:
            real, rsd, complete = a.lightcone[()].astype(np.float64), b.lightcone[()].astype(np.float64), b.complete
        rel = abs(rsd.sum() / real.sum() - 1)
        changed = float(np.abs(rsd - real).max() / np.abs(real).max())
        check(f"{q}_with_rsds {g}: complete, total kept", complete and rel < 1e-2 and changed > 1e-3,
              f"(total {rel:.1e}, max change {changed:.2f} of the max)")
expected = {f"cii_brightness_{m}{suffix}" for m in MODELS for suffix in ("", "_with_rsds")} | {"los_velocity"}
for name, link in links.items():
    lc = p21c.LightCone.from_file(link)
    check(f"linked file {name}", set(lc.lightcones) == expected,
          f"({sorted(lc.lightcones)}, z = {lc.lightcone_redshifts.min():.2f}-{lc.lightcone_redshifts.max():.2f})")

print(f"\n{len(failures)} failure(s)" + (f": {failures}" if failures else "; all ok") + f" (files in {work})")
sys.exit(1 if failures else 0)
