"""Build the FIRST radio catalog from the survey's own table, time it, and compare
the result with the MATLAB-built copy on wao-data.

    uv run scripts/first_baseline.py                  # 5 builds, then verify
    uv run scripts/first_baseline.py --cpus 4 --runs 3

Needs about 400 MB in ``data/first/`` (git-ignored) and, the first time, the network.
Each build runs in a fresh process, at low priority, limited to ``--cpus`` and 6 GB
of memory (with ``systemd-run``; without it, only the priority is lowered). Writes
``data/first/baseline.json`` and exits with an error if anything differs.
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import platform
import resource
import shutil
import statistics
import subprocess
import sys
import time
import urllib.request
import warnings
from importlib.metadata import version
from pathlib import Path

import h5py
import numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree

import catsHTM
from catsHTM import htm, reader

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "first"
SOURCE_URL = "https://sundog.stsci.edu/first/catalogs/first_14dec17.fits.gz"
SOURCE = DATA / "source" / "first_14dec17.fits.gz"
UPSTREAM = DATA / "upstream"
LEVEL = 7  # wao-data's level
ARCSEC = np.degrees(1) * 3600

# The survey's column -> (wao-data's name, unit)
COLUMNS = {
    "RA": ("RA", "deg"),
    "DEC": ("Dec", "deg"),
    "SIDEPROB": ("SideProb", ""),
    "FPEAK": ("Fpeak", "mJy"),
    "FINT": ("Fint", "mJy"),
    "RMS": ("rms", "mJy"),
    "MAJOR": ("Major", "arcsec"),
    "MINOR": ("Minor", "arcsec"),
    "POSANG": ("PosAng", "deg"),
    "FITTED_MAJOR": ("FitMajor", "arcsec"),
    "FITTED_MINOR": ("FitMinor", "arcsec"),
    "FITTED_POSANG": ("FitPosAng", "deg"),
    "MJDSTART": ("StartMJD", "MJD"),
    "MJDSTOP": ("StopMJD", "MJD"),
}


def download():
    if not SOURCE.exists():
        SOURCE.parent.mkdir(parents=True, exist_ok=True)
        partial = SOURCE.with_suffix(".part")
        with urllib.request.urlopen(SOURCE_URL, timeout=120) as response, partial.open("wb") as out:
            shutil.copyfileobj(response, out)
        partial.rename(SOURCE)
    if not (UPSTREAM / "FIRST").exists():
        catsHTM.download_catalog("FIRST", str(UPSTREAM))


def read_source() -> Table:
    table = Table.read(SOURCE, unit_parse_strict="silent")[list(COLUMNS)]
    table.rename_columns(list(COLUMNS), [name for name, _ in COLUMNS.values()])
    return table


def build(out, level):
    """One timed build, in this process."""
    start = time.perf_counter()
    table = read_source()
    read = time.perf_counter()
    units = [unit for _, unit in COLUMNS.values()]
    catsHTM.create_catalog(table, "FIRST", out, column_units=units, htm_level=level, overwrite=True)
    done = time.perf_counter()
    used = resource.getrusage(resource.RUSAGE_SELF)
    files = list((Path(out) / "FIRST").iterdir())
    return {
        "read_s": read - start,
        "create_catalog_s": done - read,
        "cpu_s": used.ru_utime + used.ru_stime,
        "peak_mb": used.ru_maxrss / 1024,
        "files": len(files),
        "size_mb": sum(f.stat().st_size for f in files) / 1e6,
    }


def limited_build(out, level, cpus):
    limits = []
    if shutil.which("systemd-run"):
        limits = ["systemd-run", "--user", "--scope", "-q", "-p", f"CPUQuota={cpus * 100}%"]
        limits += ["-p", "MemoryMax=6G", "-p", "MemorySwapMax=0"]
    command = [*limits, "nice", "-n", "10", sys.executable, __file__]
    command += ["--worker", str(out), "--level", str(level)]
    threads = dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"), str(cpus))
    done = subprocess.run(
        command, check=True, stdout=subprocess.PIPE, text=True, env={**os.environ, **threads}
    )
    return json.loads(done.stdout.splitlines()[-1])


def machine(cpus) -> dict:
    cpu = platform.processor()
    if Path("/proc/cpuinfo").exists():
        lines = Path("/proc/cpuinfo").read_text().splitlines()
        cpu = next((x.split(":")[1].strip() for x in lines if x.startswith("model name")), cpu)
    commit = ["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"]
    return {
        "date": datetime.date.today().isoformat(),
        "cpu": cpu,
        "threads": os.cpu_count(),
        "memory_gb": round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30),
        "limit": f"{cpus} CPUs, 6 GB, nice 10" if shutil.which("systemd-run") else "nice 10",
        "load_average": os.getloadavg()[0],
        "commit": subprocess.run(commit, capture_output=True, text=True).stdout.strip(),
        "python": platform.python_version(),
        **{package: version(package) for package in ("numpy", "h5py", "astropy")},
    }


# --- verification -------------------------------------------------------------


def unit_vectors(ra, dec):
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def separation(a, b):
    """Arcsec between rows of unit vectors (accurate when tiny)."""
    return 2 * np.arcsin(np.linalg.norm(a - b, axis=1) / 2) * ARCSEC


def read_catalog(directory):
    """Every row of a catalog, and the trixel each is in."""
    rows, nodes = [], []
    for path in sorted(Path(directory).glob("FIRST_htm_*.hdf5")):
        with h5py.File(path) as file:
            for key in file:
                if not key.endswith("_Ind"):
                    rows.append(file[key][()].T)
                    nodes.append(np.full(len(rows[-1]), int(key.split("_")[1])))
    return np.vstack(rows), np.concatenate(nodes)


def pair_up(a, b):
    """For each row of ``a``, the row of ``b`` nearest to it on the sky."""
    xyz_a, xyz_b = unit_vectors(*a[:, :2].T), unit_vectors(*b[:, :2].T)
    _, match = cKDTree(xyz_b).query(xyz_a)
    return match, separation(xyz_a, xyz_b[match])


def same_rows(check, label, rows, other):
    """Check that two sets of rows are the same sources with the same values."""
    check(f"{label}: same number of sources", len(rows) == len(other), f"{len(rows):,}")
    match, distance = pair_up(rows, other)
    check(f"{label}: sources pair up one to one", len(np.unique(match)) == len(rows) == len(other))
    check(
        f"{label}: positions agree", distance.max() < 1e-6, f"at most {distance.max():.1e} arcsec"
    )
    differ = (rows[:, 2:] != other[match, 2:]).sum()
    check(f"{label}: all other values identical", differ == 0, f"{rows[:, 2:].size:,} values")
    return match


def verify(built: Path, upstream: Path) -> list[dict]:
    results = []

    def check(name, passed, detail=""):
        results.append({"check": name, "passed": bool(passed), "detail": detail})
        print(
            f"  {'ok  ' if passed else 'FAIL'}  {name}{f' ({detail})' if detail else ''}",
            flush=True,
        )

    table = read_source()
    source = np.column_stack([np.asarray(table[c], dtype=float) for c in table.colnames])
    source[:, :2] = np.radians(source[:, :2])

    mine, my_nodes = read_catalog(built / "FIRST")
    same_rows(check, "published table", mine, source)

    theirs, their_nodes = read_catalog(upstream / "FIRST")
    match = same_rows(check, "wao-data", mine, theirs)
    moved = (my_nodes != their_nodes[match]).sum()
    check("wao-data: every source in the same trixel", moved == 0, f"{moved} differ")
    compare_files(check, built / "FIRST", upstream / "FIRST")
    cone_searches(check, source, built, upstream)
    return results


def compare_files(check, mine: Path, theirs: Path):
    names = {p.name for p in theirs.iterdir()}
    check("files: same names", {p.name for p in mine.iterdir()} == names, f"{len(names)} files")
    datasets, bad, unsorted = 0, [], 0
    for name in sorted(names):
        if not name.startswith("FIRST_htm_"):
            continue
        with h5py.File(mine / name) as a, h5py.File(theirs / name) as b:
            for key in sorted(set(a) | set(b)):
                datasets += 1
                if key not in a or key not in b:
                    bad.append(key)
                    continue
                x, y = a[key], b[key]
                same = x.shape == y.shape and x.dtype == y.dtype and dict(x.attrs) == dict(y.attrs)
                if same and key.endswith("_Ind"):  # rounding of the last digit of Dec
                    same = np.allclose(x[()], y[()], rtol=0, atol=1e-12)
                elif same:
                    unsorted += bool((np.diff(x[1]) < 0).any())
                if not same:
                    bad.append(key)
    check("files: datasets match", not bad, f"{datasets:,} datasets, {len(bad)} differ {bad[:3]}")
    check("files: every trixel sorted by Dec", unsorted == 0)

    with h5py.File(mine / "FIRST_htm.hdf5") as a, h5py.File(theirs / "FIRST_htm.hdf5") as b:
        x, y = a["FIRST_HTM"][()].T, b["FIRST_HTM"][()].T
    check(
        "index: same tree",
        x.shape == y.shape and np.array_equal(x[:, :6], y[:, :6], equal_nan=True),
    )
    leaf = htm.first_node(LEVEL) - 1
    counts = np.nan_to_num(x[leaf:, 12]), np.nan_to_num(y[leaf:, 12])
    check("index: same source counts", np.array_equal(*counts), f"total {counts[0].sum():,.0f}")
    p, q = (htm.unit_vectors(*(t[:, i:12:2].astype(float) for i in (6, 7))) for t in (x, y))
    d = np.linalg.norm(p[:, :, None] - q[:, None], axis=-1)
    check("index: same triangle sides", max(d.min(2).max(), d.min(1).max()) < 1e-6)

    a, b = (reader.load_colcell(str(d), "FIRST") for d in (mine, theirs))
    words = [[[str(w).strip() for w in part] for part in pair] for pair in (a, b)]
    check("column names and units match", words[0] == words[1])


def cone_searches(check, source, built: Path, upstream: Path):
    """Search both catalogs, and compare with a brute-force search of the table."""
    rng = np.random.default_rng(0)
    xyz = unit_vectors(*source[:, :2].T)
    tree = cKDTree(xyz)
    n = 100
    on = source[rng.choice(len(source), n, replace=False), :2]  # on a source
    near = on + rng.normal(0, np.radians(0.1), on.shape)  # inside the survey
    near[:, 1] = np.clip(near[:, 1], -np.pi / 2, np.pi / 2)
    anywhere = np.c_[rng.uniform(0, 2 * np.pi, n), np.arcsin(rng.uniform(-1, 1, n))]
    edge = source[np.argsort(np.abs(np.sin(source[:, 0] / 2)))[:n], :2]  # at RA = 0
    centers = np.vstack([on, near, anywhere, edge])

    total, wrong = 0, {"built": 0, "wao-data": 0}
    seconds = dict.fromkeys(wrong, 0.0)
    for label, directory in (("built", built), ("wao-data", upstream)):
        reader.clear_index_cache()
        for radius in (2, 60, 1800):  # arcsec
            for ra, dec in centers:
                chord = 2 * np.sin(radius / ARCSEC / 2)
                truth = source[tree.query_ball_point(unit_vectors(ra, dec)[0], chord)]
                start = time.perf_counter()
                found, *_ = catsHTM.cone_search(
                    "FIRST", ra % (2 * np.pi), dec, radius, catalogs_dir=str(directory)
                )
                seconds[label] += time.perf_counter() - start
                found = np.atleast_2d(found) if np.size(found) else np.empty((0, source.shape[1]))
                if len(found) != len(truth):
                    wrong[label] += 1
                elif len(truth):
                    match, distance = pair_up(found, truth)
                    wrong[label] += len(set(match)) != len(truth) or distance.max() > 1e-6
                if label == "built":
                    total += len(truth)
    searches = 3 * len(centers)
    for label in wrong:
        check(
            f"cone search of {label} agrees with brute force",
            wrong[label] == 0,
            f"{searches} searches, {total:,} sources expected, {wrong[label]} wrong, "
            f"{seconds[label] / searches * 1e3:.1f} ms each",
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--cpus", type=int, default=2)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--level", help=argparse.SUPPRESS)
    args = parser.parse_args()
    warnings.filterwarnings("ignore", message=".*TLS certificate verification")
    if args.worker:
        level = args.level if args.level == "auto" else int(args.level)
        print(json.dumps(build(args.worker, level)))
        return 0

    download()
    report = {"machine": machine(args.cpus), "builds": {}}
    for level in (LEVEL, "auto"):
        out = DATA / f"built-{level}"
        runs = []
        for i in range(args.runs):
            runs.append(limited_build(out, level, args.cpus))
            print(f"level {level}, run {i + 1}: {runs[-1]}", flush=True)
        report["builds"][str(level)] = {
            "median": {key: statistics.median(run[key] for run in runs) for key in runs[0]},
            "runs": runs,
        }

    os.nice(10)
    print("verify:")
    report["checks"] = verify(DATA / f"built-{LEVEL}", UPSTREAM)
    (DATA / "baseline.json").write_text(json.dumps(report, indent=1) + "\n")
    return int(not all(result["passed"] for result in report["checks"]))


if __name__ == "__main__":
    sys.exit(main())
