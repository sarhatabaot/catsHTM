"""Build a catalog from a survey's own table, time it, and compare the result with the
MATLAB-built copy on wao-data.

    uv run scripts/baseline.py first                  # 5 builds, then verify
    uv run scripts/baseline.py nvss --cpus 4 --runs 3
    uv run scripts/baseline.py nvss --chunk-rows 100000   # as if larger than memory

Keeps several hundred MB per catalog in ``data/<catalog>/`` (git-ignored) and needs the
network the first time. Each build runs in a fresh process, at low priority, limited to
``--cpus`` and 6 GB of memory (with ``systemd-run``; without it, only the priority is
lowered). Writes ``data/<catalog>/baseline.json`` and exits with an error if anything
differs, other than wao-data's own known errors.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import itertools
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
import pandas as pd
from astropy.table import Table
from scipy.spatial import cKDTree

import catsHTM
from catsHTM import htm, reader

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
LEVEL = 7  # that of both catalogs on wao-data
ARCSEC = np.degrees(1) * 3600


class First:
    """The FIRST radio survey, 14Dec17 release."""

    name = "FIRST"
    url = "https://sundog.stsci.edu/first/catalogs/first_14dec17.fits.gz"
    # Sources that wao-data lists twice: RA, Dec [deg], and the trixel of the extra copy.
    extra = ()
    # The survey's column -> (wao-data's name, unit)
    columns = {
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
    units = [unit for _, unit in columns.values()]

    def read(self, path):
        table = Table.read(path, unit_parse_strict="silent")[list(self.columns)]
        table.rename_columns(list(self.columns), [name for name, _ in self.columns.values()])
        return table

    def check_values(self, check, mine, theirs):
        check("wao-data: all other values identical", same(mine, theirs).all())


class Nvss:
    """The NRAO VLA Sky Survey, from HEASARC's copy of the authors' table."""

    name = "NVSS"
    url = "https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_nvss.tdat.gz"
    extra = ((72.40591667, 0.0, 29425), (270.0, -23.44747222, 38121))
    units = ["deg", "deg", "rad", "rad", "mJy", "mJy", "arcsec", "arcsec", "deg"]
    units += ["arcsec", "arcsec", "deg"]

    def read(self, path):
        with gzip.open(path, "rt") as file:
            header = list(itertools.takewhile(lambda line: not line.startswith("<DATA>"), file))
        (layout,) = (line for line in header if line.startswith("line[1]"))
        names = layout.split("=")[1].split()
        used = {"ra", "dec", "ra_error", "dec_error", "flux_20_cm", "flux_20_cm_error"}
        for axis in ("major_axis", "minor_axis"):
            used |= {f"limit_{axis}", axis, f"{axis}_error"}
        used |= {"position_angle", "position_angle_error"}
        t = pd.read_csv(
            path, sep="|", skiprows=len(header) + 1, names=[*names, ""], usecols=list(used)
        )
        t = t.iloc[:-1]  # the closing <END>
        # HEASARC rounds degrees; the survey gives 0.01 s of RA and 0.1 arcsec of Dec.
        ra = (t["ra"].astype(float) * 240).round(2) / 240
        dec = (t["dec"].astype(float) * 3600).round(1) / 3600
        upper = {a: np.where(t[f"limit_{a}"] == "<", -1, 1) for a in ("major_axis", "minor_axis")}
        return pd.DataFrame(
            {
                "RA": ra,
                "Dec": dec,
                # as wao-data has it: an angle on the sky, not a difference in RA
                "errRA": np.radians(t["ra_error"] * 15 / 3600) * np.cos(np.radians(dec)),
                "errDec": np.radians(t["dec_error"] / 3600),
                "Flux": t["flux_20_cm"],
                "errFlux": t["flux_20_cm_error"],
                "MajorAxis": t["major_axis"] * upper["major_axis"],  # negative: upper limit
                "MinorAxis": t["minor_axis"] * upper["minor_axis"],
                "PA": t["position_angle"],
                "errMajorAxis": t["major_axis_error"],
                "errMinorAxis": t["minor_axis_error"],
                "errPA": t["position_angle_error"],
            }
        )

    def check_values(self, check, mine, theirs):
        """wao-data's values differ, but only by these errors in reading the survey's
        fixed-width text file."""
        names = list("errRA errDec Flux errFlux MajorAxis MinorAxis PA".split())
        names += ["errMajorAxis", "errMinorAxis", "errPA"]
        a, b = (dict(zip(names, x.T, strict=True)) for x in (mine, theirs))
        for column in ("errRA", "errDec", "errMajorAxis", "errMinorAxis"):
            check(f"wao-data: {column} identical", same(a[column], b[column], rtol=1e-9).all())
        for column, digits in (
            ("Flux", (1e4, 1e5)),
            ("errFlux", (1e3, 1e4)),
            ("MajorAxis", (1e2,)),
            ("MinorAxis", (1e2,)),
        ):
            x, y = a[column], b[column]
            differ = ~same(x, y, rtol=1e-9)
            cut = np.zeros(len(x), dtype=bool)
            for digit in digits:
                cut |= same(np.sign(x) * (np.abs(x) % digit), y, rtol=1e-9)
            check(
                f"wao-data: {column} identical, or missing its leading digits",
                (cut | ~differ).all(),
                f"{differ.sum():,} cut short",
            )
        differ = ~same(a["PA"], b["PA"])
        check(
            "wao-data: PA identical, or missing its decimals",
            same(np.trunc(a["PA"]), b["PA"]).all(),
            f"{differ.sum():,} cut short",
        )
        wrong = ~same(a["errPA"], b["errPA"])
        check(
            "wao-data: errPA is a copy of its PA",
            same(b["errPA"], b["PA"]).all(),
            f"{wrong.sum():,} wrong",
        )


CATALOGS = {"first": First(), "nvss": Nvss()}


def same(a, b, rtol=0.0):
    """Elementwise equality; NaN equals NaN."""
    return np.isclose(a, b, rtol=rtol, atol=0, equal_nan=True)


def source_path(catalog):
    return DATA / catalog.name.lower() / "source" / catalog.url.rsplit("/", 1)[1]


def download(catalog):
    path = source_path(catalog)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        partial = path.with_suffix(".part")
        with urllib.request.urlopen(catalog.url, timeout=120) as response:
            with partial.open("wb") as out:
                shutil.copyfileobj(response, out)
        partial.rename(path)
    upstream = DATA / catalog.name.lower() / "upstream"
    if not (upstream / catalog.name).exists():
        catsHTM.download_catalog(catalog.name, str(upstream))
    return upstream


def in_chunks(table, rows):
    for start in range(0, len(table), rows):
        chunk = slice(start, start + rows)
        yield table.iloc[chunk] if isinstance(table, pd.DataFrame) else table[chunk]


def build(catalog, out, level, chunk_rows):
    """One timed build, in this process."""
    start = time.perf_counter()
    table = catalog.read(source_path(catalog))
    read = time.perf_counter()
    catsHTM.create_catalog(
        in_chunks(table, chunk_rows) if chunk_rows else table,
        catalog.name,
        out,
        column_units=catalog.units,
        htm_level=level,
        overwrite=True,
        max_memory_gb=0.1,  # only matters for chunks: several batches
    )
    done = time.perf_counter()
    used = resource.getrusage(resource.RUSAGE_SELF)
    files = list((Path(out) / catalog.name).iterdir())
    return {
        "read_s": read - start,
        "create_catalog_s": done - read,
        "cpu_s": used.ru_utime + used.ru_stime,
        "peak_mb": used.ru_maxrss / 1024,
        "files": len(files),
        "size_mb": sum(f.stat().st_size for f in files) / 1e6,
    }


def limited_build(catalog, out, level, cpus, chunk_rows):
    limits = []
    if shutil.which("systemd-run"):
        limits = ["systemd-run", "--user", "--scope", "-q", "-p", f"CPUQuota={cpus * 100}%"]
        limits += ["-p", "MemoryMax=6G", "-p", "MemorySwapMax=0"]
    command = [*limits, "nice", "-n", "10", sys.executable, __file__, catalog]
    command += ["--worker", str(out), "--level", str(level), "--chunk-rows", str(chunk_rows)]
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
    commit = ["git", "-C", str(ROOT), "describe", "--always", "--dirty", "--exclude=*"]
    return {
        "date": datetime.date.today().isoformat(),
        "cpu": cpu,
        "threads": os.cpu_count(),
        "memory_gb": round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30),
        "limit": f"{cpus} CPUs, 6 GB, nice 10" if shutil.which("systemd-run") else "nice 10",
        "load_average": os.getloadavg()[0],
        "commit": subprocess.run(commit, capture_output=True, text=True).stdout.strip(),
        "python": platform.python_version(),
        **{package: version(package) for package in ("numpy", "h5py", "astropy", "pandas")},
    }


# --- verification -------------------------------------------------------------


def unit_vectors(ra, dec):
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def separation(a, b):
    """Arcsec between rows of unit vectors (accurate when tiny)."""
    return 2 * np.arcsin(np.linalg.norm(a - b, axis=1) / 2) * ARCSEC


def read_catalog(directory, name):
    """Every row of a catalog, and the trixel each is in."""
    rows, nodes = [], []
    for path in sorted(Path(directory).glob(f"{name}_htm_*.hdf5")):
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


def same_sources(check, label, rows, other):
    """Check that two sets of rows are the same sources."""
    check(f"{label}: same number of sources", len(rows) == len(other), f"{len(rows):,}")
    match, distance = pair_up(rows, other)
    check(f"{label}: sources pair up one to one", len(np.unique(match)) == len(rows) == len(other))
    check(
        f"{label}: positions agree", distance.max() < 1e-6, f"at most {distance.max():.1e} arcsec"
    )
    return match


def verify(catalog, built: Path, upstream: Path) -> list[dict]:
    results = []

    def check(name, passed, detail=""):
        results.append({"check": name, "passed": bool(passed), "detail": detail})
        print(
            f"  {'ok  ' if passed else 'FAIL'}  {name}{f' ({detail})' if detail else ''}",
            flush=True,
        )

    table = catalog.read(source_path(catalog))
    source = np.column_stack([np.asarray(table[c], dtype=float) for c in table.columns])
    source[:, :2] = np.radians(source[:, :2])

    mine, my_nodes = read_catalog(built / catalog.name, catalog.name)
    match = same_sources(check, "published table", mine, source)
    values = mine[:, 2:]
    check(
        "published table: all other values identical",
        same(values, source[match, 2:]).all(),
        f"{values.size:,} values",
    )

    theirs, their_nodes = read_catalog(upstream / catalog.name, catalog.name)
    if catalog.extra:
        twice = np.zeros(len(theirs), dtype=bool)
        for ra, dec, node in catalog.extra:
            there = np.abs(theirs[:, :2] - np.radians([ra, dec])).max(axis=1) < 1e-9
            twice |= there & (their_nodes == node)
        check(
            "wao-data: known duplicates are there",
            twice.sum() == len(catalog.extra),
            f"{twice.sum()}",
        )
        theirs, their_nodes = theirs[~twice], their_nodes[~twice]
    match = same_sources(check, "wao-data", mine, theirs)
    moved = (my_nodes != their_nodes[match]).sum()
    check("wao-data: every source in the same trixel", moved == 0, f"{moved} differ")
    catalog.check_values(check, values, theirs[match, 2:])
    compare_files(check, catalog, built / catalog.name, upstream / catalog.name)
    cone_searches(check, catalog, source, built, upstream)
    return results


def compare_files(check, catalog, mine: Path, theirs: Path):
    name = catalog.name
    names = {p.name for p in theirs.iterdir()}
    check("files: same names", {p.name for p in mine.iterdir()} == names, f"{len(names)} files")
    padded = {node for *_, node in catalog.extra}  # trixels with a duplicate
    datasets, bad, unsorted = 0, [], 0
    for filename in sorted(n for n in names if n.startswith(f"{name}_htm_")):
        with h5py.File(mine / filename) as a, h5py.File(theirs / filename) as b:
            for key in sorted(set(a) | set(b)):
                datasets += 1
                if key not in a or key not in b:
                    bad.append(key)
                    continue
                x, y = a[key], b[key]
                if int(key.split("_")[1]) in padded:
                    ok = key.endswith("_Ind") or x.shape == (y.shape[0], y.shape[1] - 1)
                else:
                    ok = x.shape == y.shape and dict(x.attrs) == dict(y.attrs)
                    if ok and key.endswith("_Ind"):  # rounding of the last digit of Dec
                        ok = np.allclose(x[()], y[()], rtol=0, atol=1e-12)
                if not ok or x.dtype != y.dtype:
                    bad.append(key)
                if not key.endswith("_Ind"):
                    unsorted += bool((np.diff(x[1]) < 0).any())
    check("files: datasets match", not bad, f"{datasets:,} datasets, {len(bad)} differ {bad[:3]}")
    check("files: every trixel sorted by Dec", unsorted == 0)

    index = f"{name}_htm.hdf5"
    with h5py.File(mine / index) as a, h5py.File(theirs / index) as b:
        x, y = a[f"{name}_HTM"][()].T, b[f"{name}_HTM"][()].T
    tree = x.shape == y.shape and same(x[:, :6], y[:, :6]).all()
    check("index: same tree", tree)
    leaf = htm.first_node(LEVEL) - 1
    counts, expected = (np.nan_to_num(t[:, 12]) for t in (x, y))
    for node in padded:
        expected[node - 1] -= 1
    total = counts[leaf:].sum()
    check(
        "index: same source counts",
        np.array_equal(counts[leaf:], expected[leaf:]),
        f"total {total:,.0f}",
    )
    p, q = (htm.unit_vectors(*(t[:, i:12:2].astype(float) for i in (6, 7))) for t in (x, y))
    d = np.linalg.norm(p[:, :, None] - q[:, None], axis=-1)
    check("index: same triangle sides", max(d.min(2).max(), d.min(1).max()) < 1e-6)

    a, b = (reader.load_colcell(str(d), name) for d in (mine, theirs))
    words = [[[str(w).strip() for w in part] for part in pair] for pair in (a, b)]
    check("column names and units match", words[0] == words[1])


def cone_searches(check, catalog, source, built: Path, upstream: Path):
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
    poles = np.array([[0.0, np.pi / 2], [1.0, -np.pi / 2]])
    twice = np.radians([where[:2] for where in catalog.extra]).reshape(-1, 2)
    centers = np.vstack([on, near, anywhere, edge, poles])

    wrong, total, searches = ({"built": 0, "wao-data": 0} for _ in range(3))
    seconds = dict.fromkeys(wrong, 0.0)
    for label, directory in (("built", built), ("wao-data", upstream)):
        reader.clear_index_cache()
        for radius in (2, 60, 1800):  # arcsec
            # wao-data would fail at its own duplicates
            for ra, dec in np.vstack([centers, twice]) if label == "built" else centers:
                chord = 2 * np.sin(radius / ARCSEC / 2)
                truth = source[tree.query_ball_point(unit_vectors(ra, dec)[0], chord)]
                start = time.perf_counter()
                found, *_ = catsHTM.cone_search(
                    catalog.name, ra % (2 * np.pi), dec, radius, catalogs_dir=str(directory)
                )
                seconds[label] += time.perf_counter() - start
                found = np.atleast_2d(found) if np.size(found) else np.empty((0, source.shape[1]))
                if len(found) != len(truth):
                    wrong[label] += 1
                elif len(truth):
                    match, distance = pair_up(found, truth)
                    wrong[label] += len(set(match)) != len(truth) or distance.max() > 1e-6
                total[label] += len(truth)
                searches[label] += 1
    for label in wrong:
        check(
            f"cone search of {label} agrees with brute force",
            wrong[label] == 0,
            f"{searches[label]} searches, {total[label]:,} sources expected, {wrong[label]} wrong, "
            f"{seconds[label] / searches[label] * 1e3:.1f} ms each",
        )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("catalog", choices=CATALOGS)
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--cpus", type=int, default=2)
    parser.add_argument("--chunk-rows", type=int, default=0)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--level", help=argparse.SUPPRESS)
    args = parser.parse_args()
    catalog = CATALOGS[args.catalog]
    folder = DATA / args.catalog
    warnings.filterwarnings("ignore", message=".*TLS certificate verification")
    if args.worker:
        level = args.level if args.level == "auto" else int(args.level)
        print(json.dumps(build(catalog, args.worker, level, args.chunk_rows)))
        return 0

    upstream = download(catalog)
    report = {
        "catalog": catalog.name,
        "chunk_rows": args.chunk_rows,
        "machine": machine(args.cpus),
        "builds": {},
    }
    for level in (LEVEL, "auto"):
        out = folder / f"built-{level}"
        runs = []
        for i in range(args.runs):
            runs.append(limited_build(args.catalog, out, level, args.cpus, args.chunk_rows))
            print(f"level {level}, run {i + 1}: {runs[-1]}", flush=True)
        report["builds"][str(level)] = {
            "median": {key: statistics.median(run[key] for run in runs) for key in runs[0]},
            "runs": runs,
        }

    os.nice(10)
    print("verify:")
    report["checks"] = verify(catalog, folder / f"built-{LEVEL}", upstream)
    (folder / "baseline.json").write_text(json.dumps(report, indent=1) + "\n")
    return int(not all(result["passed"] for result in report["checks"]))


if __name__ == "__main__":
    sys.exit(main())
