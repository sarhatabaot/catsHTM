"""Build a made-up catalog larger than the memory it is allowed, and check it.

    uv run scripts/large_build.py                      # 100 million sources, 4 GB
    uv run scripts/large_build.py --sources 10         # 10 million

Each million sources (20 columns) needs 0.16 GB in ``data/large/`` for the catalog, and
as much again while building. Needs ``systemd-run`` for the memory limit. Writes
``data/large/baseline.json`` and exits with an error if anything is wrong.
"""

from __future__ import annotations

import argparse
import json
import resource
import shutil
import subprocess
import sys
import time
from pathlib import Path

import h5py
import numpy as np
from baseline import DATA, machine

import catsHTM
from catsHTM import htm, reader, registry

CHUNK = 1_000_000
COLUMNS = 20
NAMES = ["ra", "dec", "id", *(f"c{i}" for i in range(COLUMNS - 3))]
OUT = DATA / "large"
NAME = "LARGE"


def chunk(k):
    """Sources spread over the sky, with 40% crowded along the equator and 5% in one
    small patch. Positions are in radians, so the catalog holds them unchanged."""
    rng = np.random.default_rng([0, k])
    data = rng.random((CHUNK, COLUMNS))
    data[:, 0] *= 2 * np.pi
    data[:, 1] = np.arcsin(2 * data[:, 1] - 1)
    plane, patch = slice(0, 2 * CHUNK // 5), slice(2 * CHUNK // 5, 9 * CHUNK // 20)
    data[plane, 1] = rng.normal(0, 0.05, plane.stop)
    data[patch, 0] = rng.normal(3, 0.01, patch.stop - patch.start)
    data[patch, 1] = rng.normal(0.5, 0.01, patch.stop - patch.start)
    data[:, 2] = k * CHUNK + np.arange(CHUNK)
    return data[rng.permutation(CHUNK)]


def checksum(rows) -> int:
    """A sum over rows of a hash of each: the same in any order, but not if a value is
    changed, or a row is lost, repeated or mixed with another."""
    words = np.ascontiguousarray(rows).view(np.uint64)
    total = np.zeros(len(words), dtype=np.uint64)
    for column in range(words.shape[1]):
        total = (total ^ words[:, column]) * np.uint64(0x9E3779B97F4A7C15)
        total ^= total >> np.uint64(29)
    return int(total.sum(dtype=np.uint64))


def cgroup_peak() -> int:
    """Peak memory of all processes together, files in the system's cache included."""
    path = Path("/proc/self/cgroup").read_text().strip().split("::")[-1]
    return int(Path(f"/sys/fs/cgroup{path}/memory.peak").read_text())


def build(n_chunks, workers):
    waiting, expected = 0.0, 0

    def chunks():
        nonlocal waiting, expected
        for k in range(n_chunks):
            start = time.perf_counter()
            data = chunk(k)
            expected = (expected + checksum(data)) % 2**64
            waiting += time.perf_counter() - start
            yield data
            del data

    start = time.perf_counter()
    catsHTM.create_catalog(
        chunks(),
        NAME,
        OUT,
        coord_units="rad",
        column_names=NAMES,
        overwrite=True,
        workers=workers,
    )
    total = time.perf_counter() - start
    used = [resource.getrusage(w) for w in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return {
        "workers": workers,
        "total_s": total,  # includes making_the_data_s, which is not done in parallel
        "making_the_data_s": waiting,
        "cpu_s": sum(u.ru_utime + u.ru_stime for u in used),
        "cgroup_peak_gb": cgroup_peak() / 1e9,
        "size_gb": sum(f.stat().st_size for f in (OUT / NAME).iterdir()) / 1e9,
        "checksum": expected,
    }


def verify(n_chunks, expected):
    results = []

    def check(name, passed, detail=""):
        results.append({"check": name, "passed": bool(passed), "detail": detail})
        print(
            f"  {'ok  ' if passed else 'FAIL'}  {name}{f' ({detail})' if detail else ''}",
            flush=True,
        )

    n = n_chunks * CHUNK
    level = htm.choose_level(n)
    with h5py.File(OUT / NAME / f"{NAME}_htm.hdf5") as file:
        index = file[f"{NAME}_HTM"][()].T
    check("automatic level", len(index) == htm.node_count(level), f"level {level}")
    counts = np.nan_to_num(index[:, 12])
    counts[: htm.first_node(level) - 1] = 0

    assign = htm.Assigner(level)
    found, total, misplaced, unsorted, miscounted = 0, 0, 0, 0, 0
    for path in sorted((OUT / NAME).glob(f"{NAME}_htm_*.hdf5")):
        rows, nodes = [], []
        with h5py.File(path) as file:
            for key in file:
                if not key.endswith("_Ind"):
                    rows.append(file[key][()].T)
                    nodes.append(int(key.split("_")[1]))
        for part, node in zip(rows, nodes, strict=True):
            unsorted += bool((np.diff(part[:, 1]) < 0).any())
            miscounted += len(part) != counts[node - 1]
            counts[node - 1] = 0
        sizes = [len(part) for part in rows]
        rows = np.vstack(rows)
        found += len(rows)
        total = (total + checksum(rows)) % 2**64
        misplaced += (assign(rows[:, 0], rows[:, 1]) != np.repeat(nodes, sizes)).sum()
    check("number of sources", found == n, f"{found:,}")
    check("every value of every source", total == expected, f"{n * COLUMNS:,} values")
    check("every source in the right trixel", misplaced == 0)
    check("every trixel sorted by Dec", unsorted == 0)
    check("index counts", miscounted == 0 and not counts.any())

    reader.clear_index_cache()
    registry.register(registry.Catalog(name=NAME))
    missed, seconds, searches = 0, 0.0, 0
    for k in (0, n_chunks // 2, n_chunks - 1):
        for row in chunk(k)[::2000]:
            start = time.perf_counter()
            cat, *_ = catsHTM.cone_search(NAME, row[0], row[1], 1, catalogs_dir=str(OUT))
            seconds += time.perf_counter() - start
            searches += 1
            missed += not (np.atleast_2d(cat) == row).all(axis=1).any()
    check(
        "cone searches find the source",
        missed == 0,
        f"{searches} searches, {missed} missed, {seconds / searches * 1e3:.1f} ms each",
    )
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sources", type=int, default=100, help="millions")
    parser.add_argument("--cpus", type=int, default=2)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--memory-gb", type=int, default=4)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(build(args.sources, args.workers)))
        return 0

    OUT.mkdir(parents=True, exist_ok=True)
    needed, free = args.sources * 0.16 * 2, shutil.disk_usage(OUT).free / 1e9
    if needed * 1.2 > free:
        print(f"needs about {needed:.0f} GB of disk, but {free:.0f} GB is free")
        return 1
    limits = ["systemd-run", "--user", "--scope", "-q", "-p", f"CPUQuota={args.cpus * 100}%"]
    limits += ["-p", f"MemoryMax={args.memory_gb}G", "-p", "MemorySwapMax=0"]
    command = [*limits, "nice", "-n", "10", sys.executable, __file__, "--worker"]
    command += ["--sources", str(args.sources), "--workers", str(args.workers)]
    done = subprocess.run(command, check=True, stdout=subprocess.PIPE, text=True)
    result = json.loads(done.stdout.splitlines()[-1])
    print(result, flush=True)

    expected = result.pop("checksum")
    environment = machine(args.cpus)
    environment["limit"] = f"{args.cpus} CPUs, {args.memory_gb} GB, nice 10"
    report = {"million_sources": args.sources, "machine": environment, "build": result}
    report["checks"] = verify(args.sources, expected)
    (OUT / "baseline.json").write_text(json.dumps(report, indent=1) + "\n")
    return int(not all(result["passed"] for result in report["checks"]))


if __name__ == "__main__":
    sys.exit(main())
