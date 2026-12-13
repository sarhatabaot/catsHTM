"""Time match_objects against a loop of cone searches, and check that they agree.

    uv run scripts/match_benchmark.py                     # 50,000 objects, 10" and 60"
    uv run scripts/match_benchmark.py --objects 1000 --cpus 4

The objects are FIRST sources, moved by about 4", matched against NVSS; both catalogs
are wao-data's, downloaded into ``data/`` (git-ignored) the first time, about 300 MB.
Runs at low priority, limited to ``--cpus`` and 6 GB of memory (with ``systemd-run``;
without it, only the priority is lowered). Writes ``data/match/benchmark.json`` and
exits with an error if any object's matches differ from its cone search.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import time
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "scripts"))

from baseline import machine  # noqa: E402


def catalogs():
    import catsHTM

    folders = {}
    for name in ("NVSS", "FIRST"):
        folder = DATA / name.lower() / "upstream"
        catsHTM.download_catalog(name, catalogs_dir=str(folder))
        folders[name] = folder
    return folders


def objects(folder, n, seed):
    import h5py
    import numpy as np

    rows = []
    for path in sorted(glob.glob(str(folder / "FIRST" / "FIRST_htm_*.hdf5"))):
        with h5py.File(path) as file:
            rows += [file[key][()].T[:, :2] for key in file if key.startswith("htm_")]
    rows = np.vstack(rows)
    rng = np.random.default_rng(seed)
    chosen = rows[rng.choice(len(rows), n, replace=False)]
    return chosen + rng.normal(0, 2e-5, chosen.shape)  # about 4"


def compare(objects_, radius, every, nearest):
    """How many objects' matches differ from their cone search."""
    import numpy as np

    import catsHTM

    fields = list(every.dtype.names[3:])
    differ, matches = 0, 0
    start = time.perf_counter()
    for i, (ra, dec) in enumerate(objects_):
        cat, _, _ = catsHTM.cone_search("NVSS", ra, dec, radius)
        mine = every[every["object"] == i]
        got = np.array([list(r) for r in mine[fields]]).reshape(len(mine), len(fields))
        expected = cat.reshape(len(cat), -1) if len(cat) else np.empty((0, len(fields)))
        got = got[np.lexsort((got[:, 1], got[:, 0]))]
        expected = expected[np.lexsort((expected[:, 1], expected[:, 0]))]
        matches += len(expected)
        if got.shape != expected.shape or not np.array_equal(got, expected, equal_nan=True):
            differ += 1
            continue
        near = nearest[nearest["object"] == i]
        if len(expected):
            dist = catsHTM.celestial.sphere_distance_fast(ra, dec, cat[:, 0], cat[:, 1])
            best = dist.min() * (180.0 / math.pi) * 3600
            if len(near) != 1 or near["dist"][0] != best or near["n_within"][0] != len(cat):
                differ += 1
        elif len(near):
            differ += 1
    return differ, matches, time.perf_counter() - start


def worker(args):
    import catsHTM

    warnings.simplefilter("ignore")
    folders = catalogs()
    catsHTM.set_locations([folders["NVSS"]])
    objects_ = objects(folders["FIRST"], args.objects, args.seed)
    ra, dec = objects_[:, 0], objects_[:, 1]
    catsHTM.match_objects(ra[:1], dec[:1], "NVSS", 1, coord_units="rad")  # load the index
    runs = []
    for radius in args.radius:
        times = []
        for _ in range(args.runs):
            start = time.perf_counter()
            every = catsHTM.match_objects(ra, dec, "NVSS", radius, coord_units="rad", nearest=False)
            times.append(time.perf_counter() - start)
        nearest = catsHTM.match_objects(ra, dec, "NVSS", radius, coord_units="rad")["NVSS"]
        differ, matches, loop = compare(objects_, radius, every["NVSS"], nearest)
        runs.append(
            {
                "radius_arcsec": radius,
                "objects": len(ra),
                "with_a_match": len(nearest),
                "matches": matches,
                "match_objects_s": statistics.median(times),
                "match_objects_runs_s": times,
                "cone_search_loop_s": loop,
                "objects_that_differ": differ,
            }
        )
        print(
            f'{radius}": {len(ra)} objects, {matches} matches, {differ} differ; '
            f"match_objects {statistics.median(times):.2f} s, cone searches {loop:.1f} s"
        )
    return runs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--objects", type=int, default=50_000)
    parser.add_argument("--radius", type=float, nargs="+", default=[10, 60])
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--cpus", type=int, default=2)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        os.nice(10)
        json.dump(worker(args), sys.stdout)
        return 0

    limits = []
    if shutil.which("systemd-run"):
        limits = ["systemd-run", "--user", "--scope", "-q", "-p", f"CPUQuota={args.cpus * 100}%"]
        limits += ["-p", "MemoryMax=6G"]
    command = [*limits, sys.executable, __file__, "--worker", *sys.argv[1:]]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    sys.stderr.write(done.stderr)
    if done.returncode:
        return done.returncode
    lines = done.stdout.strip().splitlines()
    print("\n".join(lines[:-1]))
    result = {"machine": machine(args.cpus), "runs": json.loads(lines[-1])}
    out = DATA / "match" / "benchmark.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Saved {out.relative_to(ROOT)}")
    return 1 if any(run["objects_that_differ"] for run in result["runs"]) else 0


if __name__ == "__main__":
    sys.exit(main())
