"""Compress the coeval files of an EOS26 run in its cache, losslessly (gzip level 1 + shuffle).

    python run_scripts/compress_coevals.py --log-file logs/compress.log --dry-run   # list and sizes only
    python run_scripts/compress_coevals.py --log-file logs/compress.log --workers 24
    python run_scripts/compress_coevals.py --test --log-file ...                    # HII_DIM=200 test

The coeval files (KINDS: BrightnessTemp, IonizedBox, TsBox, EmissivityFields, RadiationFields)
are written by 21cmFAST contiguous and uncompressed. Each one is rewritten with every dataset in
chunks of PLANES planes, gzip level 1 and the shuffle filter, read back and compared with the
original, and only then put in its place. 21cmFAST, tuesday and the postprocess scripts read the
compressed files unchanged (h5py decompresses), about twice as slowly. Tested on 100^3 coevals
(10 Nov 2026): 1.68 times smaller (18.6 to 11.1 TB per run expected at 1500^3), most of it from
the IonizedBox. The upstream files (InitialConditions, PerturbedField, HaloCatalog,
PerturbedHaloCatalog) and symbolic links are left alone.

Resumable: files whose datasets are already compressed are skipped; a file is replaced only
once its compressed copy is complete and equal. Only reads and rewrites files of the run's cache.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import h5py
import numpy as np

KINDS = ("BrightnessTemp", "IonizedBox", "TsBox", "EmissivityFields", "RadiationFields")
#: Planes per chunk (and per block read): 13.5 MB chunks at HII_DIM = 1500.
PLANES = 1
FILTERS = {"compression": "gzip", "compression_opts": 1, "shuffle": True}


def coeval_files(cache_dir: str | Path, kinds=KINDS) -> list[Path]:
    """The coeval files of the cache: regular files named <kind>.h5, not links."""
    return sorted(p for kind in kinds for p in Path(cache_dir).rglob(f"{kind}.h5")
                  if p.is_file() and not p.is_symlink())


def _datasets(f: h5py.File) -> list[h5py.Dataset]:
    out = []
    f.visititems(lambda _, obj: out.append(obj) if isinstance(obj, h5py.Dataset) else None)
    return out


def is_compressed(path: Path) -> bool:
    """Whether every dataset of more than one plane is compressed."""
    with h5py.File(path, "r") as f:
        return all(d.compression is not None for d in _datasets(f) if d.ndim >= 2)


def _copy(src: h5py.Group, dst: h5py.Group) -> None:
    dst.attrs.update(src.attrs)
    for name, obj in src.items():
        if isinstance(obj, h5py.Group):
            _copy(obj, dst.create_group(name))
            continue
        if obj.ndim >= 2 and obj.size:
            chunks = (min(PLANES, obj.shape[0]), *obj.shape[1:])
            new = dst.create_dataset(name, shape=obj.shape, dtype=obj.dtype, chunks=chunks, **FILTERS)
            for i in range(0, obj.shape[0], PLANES):
                new[i:i + PLANES] = obj[i:i + PLANES]
        else:
            new = dst.create_dataset(name, data=obj[()], dtype=obj.dtype)
        new.attrs.update(obj.attrs)


def _same_attrs(a, b) -> bool:
    return a.attrs.keys() == b.attrs.keys() and all(np.array_equal(a.attrs[k], b.attrs[k]) for k in a.attrs)


def _equal(a: h5py.Group, b: h5py.Group) -> bool:
    if set(a.keys()) != set(b.keys()) or not _same_attrs(a, b):
        return False
    for name, obj in a.items():
        other = b[name]
        if isinstance(obj, h5py.Group):
            if not _equal(obj, other):
                return False
        elif obj.shape != other.shape or obj.dtype != other.dtype or not _same_attrs(obj, other):
            return False
        elif obj.ndim >= 2 and obj.size:
            for i in range(0, obj.shape[0], PLANES):
                if not np.array_equal(obj[i:i + PLANES], other[i:i + PLANES], equal_nan=True):
                    return False
        elif not np.array_equal(obj[()], other[()], equal_nan=obj.dtype.kind == "f"):
            return False
    return True


def compress_file(path: Path) -> tuple[Path, int, int, float]:
    """Compress one file in place; returns (path, bytes before, bytes after, seconds)."""
    t0 = time.perf_counter()
    before = path.stat().st_size
    if is_compressed(path):
        return path, before, before, 0.0
    tmp = path.with_name(f".{path.name}.compressing")
    tmp.unlink(missing_ok=True)
    with h5py.File(path, "r") as src, h5py.File(tmp, "w") as dst:
        _copy(src, dst)
    with h5py.File(path, "r") as src, h5py.File(tmp, "r") as dst:
        if not _equal(src, dst):
            tmp.unlink()
            raise RuntimeError(f"{path}: the compressed copy differs; left unchanged")
    os.chmod(tmp, path.stat().st_mode)
    os.replace(tmp, path)
    return path, before, path.stat().st_size, time.perf_counter() - t0


def main() -> None:
    sys.path.insert(1, str(Path(__file__).resolve().parent))
    import settings  # noqa: E402

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    settings.add_common_args(parser)
    parser.add_argument("--workers", type=int, default=int(os.environ.get("PBS_NCPUS", "1")),
                        help="files compressed at once (default: $PBS_NCPUS)")
    parser.add_argument("--dry-run", action="store_true", help="list the files and their sizes only")
    args = parser.parse_args()
    log = settings.setup_logging(args.log_file)

    cache_dir, _ = settings.inputs_for_run(args.test, args.compare)
    files = coeval_files(cache_dir)
    total = sum(p.stat().st_size for p in files)
    log.info(f"{settings.RUN_NAME}: {len(files)} coeval files, {total / 1e12:.2f} TB in {cache_dir}")
    if args.dry_run:
        for kind in KINDS:
            sel = [p for p in files if p.name == f"{kind}.h5"]
            log.info(f"  {kind}: {len(sel)} files, {sum(p.stat().st_size for p in sel) / 1e12:.3f} TB")
        return
    t0 = time.perf_counter()
    done = before = after = 0
    with ProcessPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futures = [ex.submit(compress_file, p) for p in files]
        for fut in as_completed(futures):
            path, b, a, dt = fut.result()
            done += 1
            before += b
            after += a
            if dt:
                log.info(f"[{done}/{len(files)}] {path.relative_to(cache_dir)}: {b / 1e9:.2f} -> {a / 1e9:.2f} GB "
                         f"in {dt:.0f}s")
    log.info(f"{len(files)} files: {before / 1e12:.2f} -> {after / 1e12:.2f} TB "
             f"in {time.perf_counter() - t0:.0f}s")


if __name__ == "__main__":
    main()
