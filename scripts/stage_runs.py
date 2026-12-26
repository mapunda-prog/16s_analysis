#!/usr/bin/env python3
"""
Stage FASTQs from several sequencing runs into one flat directory for step 01.

Why this exists: step 01 wants a single directory of paired FASTQs, but Phase 2
was sequenced over three runs in separate folders whose names contain spaces
(nf-core/ampliseq rejects paths with spaces). This script searches each run
folder recursively and creates

    fastq_staged/<sampleID>_R1.fastq.gz, _R2.fastq.gz
    fastq_staged/run_map.tsv     sampleID, run, raw_sample, r1_files, r2_files

The raw data is only ever read. Single-lane files become symlinks; multi-lane
samples are concatenated into real files (this needs disk space).

A sample name present in more than one run (typically NTCs, or a re-sequenced
sample) is NOT merged: each copy keeps its own ID, e.g. NTC_RUN01 / NTC_RUN02.
Step 02 copies the run name into the samplesheets so DADA2 fits one error model
per run.

Usage:
    # look first: writes nothing
    python3 scripts/stage_runs.py --root /tank/mltp_share/MLTP-2 --dry-run
    python3 scripts/stage_runs.py --root /tank/mltp_share/MLTP-2

    # if the folders are not auto-detected, name them
    python3 scripts/stage_runs.py --run "RUN01=/path/16S RUN01" --run "RUN02=/path/16S RUN02"

Pure standard library.
"""

import argparse
import fnmatch
import gzip
import os
import re
import shutil
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))
import regions as R  # noqa: E402

# Longest read config/regions.tsv's truncation lengths were sized for.
EXPECTED_READ_LEN = 276


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", help="folder holding the 16S run folders; those named "
                                   "like '16S RUN01' / '16S RU N01' are picked up")
    ap.add_argument("--run", action="append", default=[], metavar="NAME=DIR",
                    help="name a run folder explicitly (repeatable)")
    ap.add_argument("--outdir", default=os.path.join(PROJECT, "fastq_staged"))
    ap.add_argument("--exclude", action="append", default=[], metavar="GLOB",
                    help="skip files whose full path matches (repeatable)")
    ap.add_argument("--include-undetermined", action="store_true",
                    help="also stage Undetermined reads (skipped by default)")
    ap.add_argument("--dry-run", action="store_true", help="report only")
    args = ap.parse_args()

    runs = resolve_runs(args)
    print("runs:")
    for name, path in runs.items():
        print(f"  {name}: {path}")

    groups, problems = discover(runs, args.exclude, args.include_undetermined)
    samples = assign_ids(groups, problems)

    print("\nsamples per run:")
    for name in runs:
        mine = [s for s in samples if s["run"] == name]
        longest = max_read_length(mine[0]["r1"][0]) if mine else 0
        lanes = max((len(s["r1"]) for s in mine), default=0)
        print(f"  {name}: {len(mine)} paired samples, up to {lanes} lane(s), "
              f"longest R1 in first sample: {longest} bp")
        if not mine:
            problems.append(f"{name}: no paired FASTQs found")
        elif longest != EXPECTED_READ_LEN:
            print(f"    NOTE: config/regions.tsv truncation was sized for "
                  f"{EXPECTED_READ_LEN} bp reads -- review trunclenf/trunclenr")

    print(f"\n{'sampleID':24} {'run':8} raw name")
    for s in samples:
        print(f"{s['id']:24} {s['run']:8} {s['raw']}")

    if problems:
        print("\nPROBLEMS -- fix these (or use --exclude) before continuing:")
        for p in problems:
            print(f"  {p}")
        sys.exit(1)
    if args.dry_run:
        print("\ndry run: nothing written")
        return

    stage(samples, os.path.abspath(args.outdir))


def resolve_runs(args):
    if bool(args.root) == bool(args.run):
        sys.exit("ERROR: give either --root or one or more --run NAME=DIR")
    runs = {}
    if args.run:
        for item in args.run:
            name, sep, path = item.partition("=")
            if not sep or not re.fullmatch(r"[A-Za-z0-9]+", name):
                sys.exit(f"ERROR: --run must be NAME=DIR, NAME letters/digits only: {item}")
            if name in runs:
                sys.exit(f"ERROR: run {name} given twice")
            runs[name] = path
    else:
        if not os.path.isdir(args.root):
            sys.exit(f"ERROR: not a directory: {args.root}")
        entries = sorted(e for e in os.listdir(args.root)
                         if os.path.isdir(os.path.join(args.root, e)))
        for entry in entries:
            # ignore case and punctuation: '16S RU N01' -> '16SRUN01'
            flat = re.sub(r"[^A-Z0-9]", "", entry.upper())
            m = re.search(r"16S.*?RUNN?0*(\d+)", flat)
            if not m:
                continue
            name = f"RUN{int(m.group(1)):02d}"
            if name in runs:
                sys.exit(f"ERROR: two folders look like {name}: {runs[name]} and "
                         f"{entry}\nName them explicitly with --run.")
            runs[name] = os.path.join(args.root, entry)
        if not runs:
            sys.exit("ERROR: no 16S run folders recognised in " + args.root +
                     "\nFolders there:\n  " + "\n  ".join(entries) +
                     "\nName them explicitly with --run NAME=DIR.")
    for name, path in runs.items():
        if not os.path.isdir(path):
            sys.exit(f"ERROR: {name}: not a directory: {path}")
        runs[name] = os.path.realpath(path)
    return runs


def discover(runs, excludes, include_undetermined):
    """-> {(run, raw sample, S-index): {read: {lane: path}}}, [problem, ...]"""
    groups = defaultdict(lambda: {"1": {}, "2": {}})
    problems = []

    def unreadable(err):
        problems.append(f"cannot read folder: {err.filename} ({err.strerror})")

    for run, top in runs.items():
        for folder, dirs, files in os.walk(top, onerror=unreadable):
            dirs.sort()
            for fname in sorted(files):
                path = os.path.join(folder, fname)
                if not fname.endswith((".fastq.gz", ".fq.gz")):
                    continue
                if any(fnmatch.fnmatch(path, g) for g in excludes):
                    continue
                if fname.startswith("Undetermined") and not include_undetermined:
                    continue
                m = R.ILLUMINA_RE.match(fname)
                if m:
                    key, lane = (run, m["sample"], m["snum"]), m["lane"]
                else:
                    m = R.SIMPLE_RE.match(fname)
                    if not m:
                        problems.append(f"unrecognised FASTQ name: {path}")
                        continue
                    key, lane = (run, m["sample"], ""), "0"
                if not os.access(path, os.R_OK):
                    problems.append(f"no read permission: {path}")
                    continue
                if os.path.getsize(path) == 0:
                    problems.append(f"empty (0 byte) file: {path}")
                    continue
                lanes = groups[key][m["read"]]
                if lane in lanes:
                    problems.append(f"same file name twice in {run}: {lanes[lane]} AND {path}")
                    continue
                lanes[lane] = path
    return groups, problems


def assign_ids(groups, problems):
    entries = []
    for (run, raw, snum), reads in sorted(groups.items()):
        # R1 and R2 must cover the same lanes or concatenation breaks pairing
        if set(reads["1"]) != set(reads["2"]):
            problems.append(f"{run}: {raw} (S{snum or '-'}): R1 lanes {sorted(reads['1'])} "
                            f"do not match R2 lanes {sorted(reads['2'])}")
            continue
        lanes = sorted(reads["1"])
        entries.append({"run": run, "raw": raw, "snum": snum, "base": R.clean_id(raw),
                        "r1": [reads["1"][x] for x in lanes],
                        "r2": [reads["2"][x] for x in lanes]})

    runs_of, per_run = defaultdict(set), defaultdict(int)
    for e in entries:
        runs_of[e["base"]].add(e["run"])
        per_run[(e["base"], e["run"])] += 1

    seen = {}
    for e in entries:
        sid = e["base"]
        if per_run[(e["base"], e["run"])] > 1 and e["snum"]:
            sid += f"_S{e['snum']}"
        if len(runs_of[e["base"]]) > 1:
            sid += f"_{e['run']}"
        e["id"] = sid
        if sid in seen:
            problems.append(f"sample ID {sid} arises from both '{seen[sid]}' and '{e['raw']}'")
        seen[sid] = e["raw"]
    return sorted(entries, key=lambda e: e["id"])


def max_read_length(path, n_reads=5000):
    longest = 0
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i >= 4 * n_reads:
                break
            if i % 4 == 1:
                longest = max(longest, len(line.rstrip("\n")))
    return longest


def stage(samples, outdir):
    os.makedirs(outdir, exist_ok=True)
    plan = {}
    for s in samples:
        plan[f"{s['id']}_R1.fastq.gz"] = s["r1"]
        plan[f"{s['id']}_R2.fastq.gz"] = s["r2"]

    # leftovers from an earlier staging would silently be demultiplexed too
    stale = sorted(f for f in os.listdir(outdir)
                   if f.endswith(".fastq.gz") and f not in plan)
    if stale:
        sys.exit(f"ERROR: {outdir} holds files that are not part of this staging:\n  " +
                 "\n  ".join(stale) + "\nRemove them or use a new --outdir.")

    needed = sum(os.path.getsize(p) for src in plan.values() if len(src) > 1 for p in src)
    free = shutil.disk_usage(outdir).free
    if needed > free:
        sys.exit(f"ERROR: joining lanes needs {needed / 1e9:.1f} GB, "
                 f"only {free / 1e9:.1f} GB free in {outdir}")

    for fname, sources in plan.items():
        dest = os.path.join(outdir, fname)
        tmp = dest + ".tmp"
        if os.path.lexists(tmp):
            os.remove(tmp)
        if len(sources) == 1:
            os.symlink(sources[0], tmp)
        else:
            size = sum(os.path.getsize(p) for p in sources)
            if os.path.isfile(dest) and not os.path.islink(dest) and os.path.getsize(dest) == size:
                continue
            with open(tmp, "wb") as out:    # gzip members can simply be joined
                for p in sources:
                    with open(p, "rb") as fh:
                        shutil.copyfileobj(fh, out, 1024 * 1024)
        os.replace(tmp, dest)

    run_map = os.path.join(outdir, "run_map.tsv")
    with open(run_map, "w") as fh:
        fh.write("sampleID\trun\traw_sample\tr1_files\tr2_files\n")
        for s in samples:
            fh.write("\t".join([s["id"], s["run"], s["raw"],
                                ";".join(s["r1"]), ";".join(s["r2"])]) + "\n")
    print(f"\nstaged {len(samples)} samples -> {outdir}")
    print(f"run map: {run_map}")
    print(f"Next: scripts/01_demux_regions.sh --indir {outdir} --probe")


if __name__ == "__main__":
    main()
