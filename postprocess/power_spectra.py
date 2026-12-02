"""Spherically averaged power spectra of an EOS26 run's rectilinear lightcones, in chunks along the line of sight.

    source envs/use.sh v4.3_post
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/power_spectra.py         # 21-cm signal with RSDs
    python postprocess/power_spectra.py --quantities brightness_temp          # 21-cm signal without velocity terms
    python postprocess/power_spectra.py --quantities neutral_fraction density --chunk 300 --step 150
    python postprocess/power_spectra.py --coeval --workers 5                  # snapshot boxes of the 21-cm signal
(or qsub postprocess/power_spectra_job.sh, which has the resources).

Reads <lightcone dir>/rect/<quantity>.h5 one chunk at a time (the whole 2.25 cGpc face and --chunk cMpc along
the line of sight, 2.3 GB at 382.5 cMpc) and writes <lightcone dir>/power_spectra/<quantity>.npz with
    z         redshift of the middle slice of each chunk
    z_lo, z_hi  redshifts of its first and last slice
    k         bin centres [1/cMpc]
    delta2    dimensionless power Delta^2 = k^3 P / (2 pi^2) per chunk and k bin [unit^2, e.g. mK^2], (n_z, n_k)
    n_modes   modes per bin
The chunks are --chunk cMpc long and start every --step cMpc (defaults 382.5 and 191.25: EOS21's chunk length,
half overlapping). The power spectrum is tuesday's calculate_ps (log k bins, modes with any k_i = 0 left out).
brightness_temp_dvdr_with_rsds is replaced by brightness_temp (with a message) if finalise has not made it.

With --coeval, the same power spectrum of the whole snapshot box of brightness_temp (BrightnessTemp, without
velocity terms) at each node redshift of the run, read from its cache, in --workers processes (about 16 times
the box, ~230 GB each at HII_DIM = 1500, and ~15 min per box). Each box is written to
power_spectra/coeval/brightness_temp_z<z>.npz as it is done (a rerun skips those), and all of them to
power_spectra/coeval_brightness_temp.npz with z (node redshifts), k, delta2 and n_modes as above.
"""
import argparse
import sys
import time
from pathlib import Path

import astropy.units as un
import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
RSD = "brightness_temp_dvdr_with_rsds"
UNIT = {RSD: un.mK, "brightness_temp": un.mK}  # others dimensionless

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--dir", default=None, help="lightcone directory (default: that of the run of $EOS26_TEMPLATE)")
p.add_argument("--quantities", nargs="+", default=[RSD])
p.add_argument("--chunk", type=float, default=382.5, help="chunk length along the line of sight, cMpc")
p.add_argument("--step", type=float, default=191.25, help="distance between chunk starts, cMpc")
p.add_argument("--k-bins", type=int, default=40, help="number of log k bins (default 40)")
p.add_argument("--box", type=float, default=2250.0, help="transverse box size, cMpc (default 2250)")
p.add_argument("--coeval", action="store_true", help="the snapshot boxes of brightness_temp instead of the lightcone")
p.add_argument("--workers", type=int, default=1, help="with --coeval: boxes done at once (default 1)")
args = p.parse_args()

if args.dir:
    lc_dir = Path(args.dir)
else:
    sys.path.insert(1, str(HERE.parent / "run_scripts"))
    sys.path.insert(1, str(HERE / "lightcone"))
    import eos_lightcones as el
    import settings

    lc_dir = el.default_out_dir(settings.inputs_for_run(False, False)[0])

from tuesday.core import calculate_ps  # noqa: E402

t0 = time.time()
out_dir = lc_dir / "power_spectra"
out_dir.mkdir(exist_ok=True)


def snapshot_ps(z):
    """Write the power spectrum of the brightness_temp snapshot at node redshift z (once); return its file."""
    part = out_dir / "coeval" / f"brightness_temp_z{z:07.3f}.npz"
    if not part.exists():
        path = run.path("BrightnessTemp", z)
        if path is None:
            raise FileNotFoundError(f"no BrightnessTemp at z = {z} in the cache")
        with h5py.File(path, "r") as h:
            box = h["BrightnessTemp/OutputFields/brightness_temp"][:] * un.mK
        ps1d, _ = calculate_ps(box, run.n * run.cell * un.Mpc, chunk_redshift=z, calc_2d=False, calc_1d=True,
                               k_bins=args.k_bins)
        np.savez(part, k=ps1d.k.to_value(1 / un.Mpc), delta2=ps1d.ps.value, n_modes=ps1d.n_modes)
        print(f"snapshot z = {z:.2f} ({time.time() - t0:.0f} s)", flush=True)
    return part


if args.coeval:
    import multiprocessing

    from eos_boxes import Run  # postprocess/eos_boxes.py

    run = Run()
    (out_dir / "coeval").mkdir(exist_ok=True)
    with multiprocessing.get_context("fork").Pool(args.workers) as pool:
        parts = [np.load(f) for f in pool.map(snapshot_ps, run.redshifts, chunksize=1)]
    out = out_dir / "coeval_brightness_temp.npz"
    np.savez(out, z=np.array(run.redshifts), k=parts[0]["k"], delta2=np.array([d["delta2"] for d in parts]),
             n_modes=np.array([d["n_modes"] for d in parts]), unit="mK", box_cmpc=run.n * run.cell)
    print(f"wrote {out}: {len(parts)} snapshots, z = {min(run.redshifts):.2f}-{max(run.redshifts):.2f}")
else:
    for q in args.quantities:
        for name in (q, "brightness_temp") if q == RSD else (q,):
            path = lc_dir / "rect" / f"{name}.h5"
            if path.exists():
                break
        else:
            sys.exit(f"no {lc_dir / 'rect' / q}.h5")
        if name != q:
            print(f"{q}: not made yet (finalise job), using {name}")
        with h5py.File(path, "r") as h:
            if not h.attrs.get("complete", False):
                sys.exit(f"{path} is not complete")
            ds = h["lightcone"]
            zs = h["lightcone_redshifts"][:]
            n_side, n_slices = ds.shape[0], ds.shape[-1]
            cell = args.box / n_side
            n_chunk, n_step = int(round(args.chunk / cell)), int(round(args.step / cell))
            starts = range(0, n_slices - n_chunk + 1, n_step)
            rows = []
            for i0 in starts:
                chunk = ds[:, :, i0:i0 + n_chunk] * UNIT.get(name, un.dimensionless_unscaled)
                zc = zs[i0 + n_chunk // 2]
                ps1d, _ = calculate_ps(chunk, args.box * un.Mpc, chunk_redshift=zc, calc_2d=False, calc_1d=True,
                                       k_bins=args.k_bins)
                rows.append((zc, zs[i0], zs[i0 + n_chunk - 1], ps1d.k.to_value(1 / un.Mpc), ps1d.ps.value, ps1d.n_modes))
                print(f"{name}: chunk z = {zs[i0]:.2f}-{zs[i0 + n_chunk - 1]:.2f} ({time.time() - t0:.0f} s)", flush=True)
                del chunk
        z, z_lo, z_hi, k, d2, nm = zip(*rows)
        out = out_dir / f"{name}.npz"
        np.savez(out, z=np.array(z), z_lo=np.array(z_lo), z_hi=np.array(z_hi), k=k[0], delta2=np.array(d2),
                 n_modes=np.array(nm), unit=str(UNIT.get(name, "")), chunk_cmpc=n_chunk * cell)
        print(f"wrote {out}: {len(z)} chunks, z = {min(z):.2f}-{max(z):.2f}")
