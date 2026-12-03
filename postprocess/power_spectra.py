"""Spherically averaged power spectra of an EOS26 run's rectilinear lightcones, in chunks along the line of sight,
and of its snapshot boxes.

    source envs/use.sh v4.3_post
    EOS26_TEMPLATE=EOS26_earlyEoR python postprocess/power_spectra.py         # 21-cm signal with RSDs
    python postprocess/power_spectra.py --depth-mhz 10                        # in 10 MHz bands (released, Fig. 8)
    python postprocess/power_spectra.py --quantities brightness_temp          # 21-cm signal without velocity terms
    python postprocess/power_spectra.py --quantities neutral_fraction density --chunk 300 --step 150
    python postprocess/power_spectra.py --coeval --workers 4                  # snapshot boxes (released, Fig. 4)
    python postprocess/power_spectra.py --raw-lightcone plots/EOS21/Lightcones --box 1500 --depth-mhz 10   # EOS21
(or qsub postprocess/power_spectra_job.sh, which has the resources).

Reads <lightcone dir>/rect/<quantity>.h5 one chunk at a time (the whole 2.25 cGpc face and --chunk cMpc along
the line of sight, 2.3 GB at 382.5 cMpc) and writes <lightcone dir>/power_spectra/<quantity>.npz with
    z         redshift of the middle slice of each chunk
    z_lo, z_hi  redshifts of its first and last slice
    k         bin centres [1/cMpc], per chunk (n_z, n_k)
    delta2    dimensionless power Delta^2 = k^3 P / (2 pi^2) per chunk and k bin [unit^2, e.g. mK^2], (n_z, n_k)
    n_modes   modes per bin
    chunk_cmpc  depth of each chunk [cMpc]
The chunks are --chunk cMpc long and start every --step cMpc (defaults 382.5 and 191.25: EOS21's chunk length,
half overlapping). With --depth-mhz D, each chunk holds instead the slices within D MHz of 21-cm frequency, centred
every D/2 MHz from the low-frequency end (half overlapping, as ps_scatter.py --depth-mhz), and the file is
<quantity>_<D>MHz.npz. The power spectrum is tuesday's calculate_ps (log k bins, modes with any k_i = 0 left out).
brightness_temp_dvdr_with_rsds is replaced by brightness_temp (with a message) if finalise has not made it.

With --raw-lightcone DIR, the same for DIR/lightcone_brightness_temp.bin (float32, (n, n, n_slices), with
DIR/lightcone_redshifts.bin), as EOS21 released its lightcone (T_b with the dv/dr term, no RSDs); the file is
DIR/power_spectra/lightcone_brightness_temp[_<D>MHz].npz and --box is its side (1500 cMpc for EOS21).

With --coeval, the same power spectrum of the whole snapshot box of the 21-cm signal at each node redshift of the
run, read from its cache, with the dv/dr term along z as in EOS16 (21cmFAST's include_dvdr_in_tau21 with the
PerturbedField velocity_z and tau_21; the snapshots themselves have no velocity terms; no RSDs), in --workers
processes (~250 GB each at HII_DIM = 1500, ~20 min per box). Each box is written to
power_spectra/coeval/brightness_temp_dvdr_z<z>.npz as it is done (a rerun skips those), and all of them to
power_spectra/coeval_brightness_temp_dvdr.npz with z (node redshifts), k, delta2 and n_modes as above.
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
NU21 = 1420.405751768  # MHz

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--dir", default=None, help="lightcone directory (default: that of the run of $EOS26_TEMPLATE)")
p.add_argument("--quantities", nargs="+", default=[RSD])
p.add_argument("--chunk", type=float, default=382.5, help="chunk length along the line of sight, cMpc")
p.add_argument("--step", type=float, default=191.25, help="distance between chunk starts, cMpc")
p.add_argument("--depth-mhz", type=float, default=0.0, help="chunks of this bandwidth [MHz] instead of --chunk")
p.add_argument("--k-bins", type=int, default=40, help="number of log k bins (default 40)")
p.add_argument("--box", type=float, default=2250.0, help="transverse box size, cMpc (default 2250)")
p.add_argument("--coeval", action="store_true", help="the snapshot boxes of the 21-cm signal instead of the lightcone")
p.add_argument("--workers", type=int, default=1, help="with --coeval: boxes done at once (default 1)")
p.add_argument("--raw-lightcone", default=None, help="directory of a lightcone released as raw arrays (EOS21)")
args = p.parse_args()

if args.raw_lightcone:
    lc_dir = Path(args.raw_lightcone)
elif args.dir:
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
tag = f"_{args.depth_mhz:g}MHz" if args.depth_mhz else ""


def chunk_spectra(ds, zs, name, unit):
    """Write the power spectra of the chunks of the lightcone ds (n, n, n_slices) at slice redshifts zs."""
    cell = args.box / ds.shape[0]
    if args.depth_mhz:  # the slices within the band, centred every half band from the low-frequency end
        nu = NU21 / (1 + zs)
        centres = np.arange(nu.min() + args.depth_mhz / 2, nu.max() - args.depth_mhz / 2, args.depth_mhz / 2)
        spans = [(b[0], b[-1] + 1) for b in (np.flatnonzero(np.abs(nu - c) <= args.depth_mhz / 2) for c in centres)]
    else:
        n_chunk, n_step = int(round(args.chunk / cell)), int(round(args.step / cell))
        spans = [(i0, i0 + n_chunk) for i0 in range(0, len(zs) - n_chunk + 1, n_step)]
    rows = []
    for i0, i1 in spans:
        chunk = ds[:, :, i0:i1] * unit
        zc = zs[(i0 + i1) // 2]
        ps1d, _ = calculate_ps(chunk, args.box * un.Mpc, chunk_redshift=zc, calc_2d=False, calc_1d=True,
                               k_bins=args.k_bins)
        rows.append((zc, zs[i0], zs[i1 - 1], ps1d.k.to_value(1 / un.Mpc), ps1d.ps.value, ps1d.n_modes, (i1 - i0) * cell))
        print(f"{name}: chunk z = {zs[i0]:.2f}-{zs[i1 - 1]:.2f} ({time.time() - t0:.0f} s)", flush=True)
        del chunk
    z, z_lo, z_hi, k, d2, nm, depth = (np.array(c) for c in zip(*rows))
    out = out_dir / f"{name}{tag}.npz"
    np.savez(out, z=z, z_lo=z_lo, z_hi=z_hi, k=k, delta2=d2, n_modes=nm, chunk_cmpc=depth, unit=str(unit),
             depth_mhz=args.depth_mhz)
    print(f"wrote {out}: {len(z)} chunks, z = {z.min():.2f}-{z.max():.2f}")


def snapshot_ps(z):
    """Write the power spectrum of the snapshot of the 21-cm signal at node redshift z, with the dv/dr term along z
    (once); return its file."""
    part = out_dir / "coeval" / f"brightness_temp_dvdr_z{z:07.3f}.npz"
    if not part.exists():
        from py21cmfast.rsds import include_dvdr_in_tau21

        paths = {kind: run.path(kind, z) for kind in ("BrightnessTemp", "PerturbedField")}
        if None in paths.values():
            raise FileNotFoundError(f"z = {z}: {paths}")
        with h5py.File(paths["BrightnessTemp"], "r") as h:
            tb = h["BrightnessTemp/OutputFields/brightness_temp"][:]
            tau = h["BrightnessTemp/OutputFields/tau_21"][:]
        with h5py.File(paths["PerturbedField"], "r") as h:
            v = h["PerturbedField/OutputFields/velocity_z"][:]
        box = include_dvdr_in_tau21(brightness_temp=tb, los_velocity=v, redshifts=z, inputs=run.inputs, periodic=True,
                                    tau_21=tau)
        del tb, tau, v
        ps1d, _ = calculate_ps(np.asarray(box, dtype=np.float32) * un.mK, run.n * run.cell * un.Mpc, chunk_redshift=z,
                               calc_2d=False, calc_1d=True, k_bins=args.k_bins)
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
    out = out_dir / "coeval_brightness_temp_dvdr.npz"
    np.savez(out, z=np.array(run.redshifts), k=np.array([d["k"] for d in parts]),
             delta2=np.array([d["delta2"] for d in parts]), n_modes=np.array([d["n_modes"] for d in parts]),
             unit="mK", box_cmpc=run.n * run.cell)
    print(f"wrote {out}: {len(parts)} snapshots, z = {min(run.redshifts):.2f}-{max(run.redshifts):.2f}")
elif args.raw_lightcone:
    zs = np.fromfile(lc_dir / "lightcone_redshifts.bin")
    raw = lc_dir / "lightcone_brightness_temp.bin"
    n = int(round(np.sqrt(raw.stat().st_size / 4 / zs.size)))
    chunk_spectra(np.memmap(raw, dtype=np.float32, mode="r", shape=(n, n, zs.size)), zs, raw.stem, un.mK)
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
            chunk_spectra(h["lightcone"], h["lightcone_redshifts"][:], name, UNIT.get(name, un.dimensionless_unscaled))
