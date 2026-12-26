#!/usr/bin/env python3
"""
Build config/metadata.tsv for Phase 2 from the single combined clinical file.

Phase 1 had separate AFI and ARI files (see build_metadata.py). Phase 2 has one
file, one row per participant, keyed by subject_id (MLTP2-<region>-<site>-<number>)
with a second key, screening_id. This script matches each sequenced sample in
fastq_staged/run_map.tsv to its participant, by subject_id or by screening_id,
using the original FASTQ name.

Columns the later scripts rely on are filled as follows:
    type_ofsample  from a BL/SW (or B/S) suffix on the FASTQ name, otherwise
                   from --specimen, otherwise blank (shown as "Unknown")
    hf_name        the site code inside subject_id
    panel_source   "Phase2" for every matched sample
    run            sequencing run, from run_map.tsv
Every clinical column is carried over unchanged. Unmatched samples (controls,
or a naming problem) get a blank row and are listed in the report.

Reading .dta/.xlsx needs pandas (plus openpyxl for .xlsx); .csv/.tsv does not.
The output holds participant data: it is gitignored, never commit it.

Usage:
    python3 scripts/build_metadata_phase2.py --clinical "metadata/<file>.dta" --specimen Blood
"""

import argparse
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))
from samplesheets import is_control  # noqa: E402

SUBJECT_RE = re.compile(r"^MLTP\d*-[A-Z]+-([A-Z]+)-(\d+)$")
SPECIMENS = {"BL": "Blood", "B": "Blood", "SW": "Swab", "S": "Swab"}
LEAD_COLUMNS = ["sample-id", "enrolment_id_or", "screening_id", "panel_source",
                "type_ofsample", "hf_name", "run"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clinical", required=True, help=".dta, .xlsx, .csv or .tsv")
    ap.add_argument("--run-map", default=os.path.join(PROJECT, "fastq_staged", "run_map.tsv"))
    ap.add_argument("--specimen", choices=["Blood", "Swab"],
                    help="specimen type for samples whose name does not say")
    ap.add_argument("--out", default=os.path.join(PROJECT, "config", "metadata.tsv"))
    args = ap.parse_args()

    for path in (args.clinical, args.run_map):
        if not os.path.isfile(path):
            sys.exit(f"ERROR: not found: {path}")
    columns, people = read_clinical(args.clinical)
    by_subject, by_screening = index_people(people)
    with open(args.run_map, newline="") as fh:
        samples = list(csv.DictReader(fh, delimiter="\t"))

    rows, unmatched, controls, no_type, used = [], [], [], [], set()
    for s in samples:
        sid = s["sampleID"]
        row = {"sample-id": sid, "run": s["run"]}
        rows.append(row)
        person, specimen = match(s["raw_sample"], by_subject, by_screening)
        if person is None:
            (controls if is_control(sid) else unmatched).append(f"{sid} ({s['raw_sample']})")
            continue
        used.add(person["subject_id"])
        row.update({k: v for k, v in person.items() if k not in LEAD_COLUMNS})
        row["enrolment_id_or"] = person["subject_id"]
        row["screening_id"] = person["screening_id"]
        row["panel_source"] = "Phase2"
        row["hf_name"] = SUBJECT_RE.match(person["subject_id"]).group(1)
        row["type_ofsample"] = specimen or args.specimen or ""
        if not row["type_ofsample"]:
            no_type.append(sid)

    header = LEAD_COLUMNS + [c for c in columns if c not in LEAD_COLUMNS]
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t", restval="",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    absent = sorted(p["subject_id"] for p in people if p["subject_id"] not in used)
    print(f"wrote {len(rows)} rows -> {args.out}")
    report("matched to a participant", len(rows) - len(unmatched) - len(controls))
    report("controls (no metadata expected)", len(controls), controls)
    report("NOT MATCHED -- control, or a naming problem?", len(unmatched), unmatched)
    report("participants with no FASTQ", len(absent), absent)
    report("specimen type unknown (use --specimen)", len(no_type), no_type)
    if not used:
        sys.exit("ERROR: no sample matched any participant; compare raw_sample in "
                 f"{args.run_map} with subject_id / screening_id")


def report(label, n, items=()):
    print(f"  {label}: {n}")
    if items:
        print("    " + ", ".join(items))


def read_clinical(path):
    """-> (column names, [row dict of clean strings])"""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".csv", ".tsv"):
        with open(path, newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh, delimiter="\t" if ext == ".tsv" else ",")
            records = list(reader)
            columns = list(reader.fieldnames or [])
    elif ext in (".dta", ".xlsx"):
        try:
            import pandas as pd
        except ImportError:
            sys.exit("ERROR: pandas is needed for .dta/.xlsx: "
                     "python3 -m pip install --user pandas openpyxl")
        df = pd.read_stata(path) if ext == ".dta" else pd.read_excel(path)
        columns = [str(c) for c in df.columns]
        records = [{c: "" if pd.isna(v) else v for c, v in zip(columns, values)}
                   for values in df.itertuples(index=False, name=None)]
    else:
        sys.exit(f"ERROR: unsupported file type: {path}")

    missing = {"subject_id", "screening_id"} - set(columns)
    if missing:
        sys.exit(f"ERROR: {path} has no column(s): {', '.join(sorted(missing))}")
    # collapse whitespace so a stray tab or newline cannot break the TSV
    return columns, [{c: " ".join(str(r[c] if r[c] is not None else "").split())
                      for c in columns} for r in records]


def index_people(people):
    by_subject, by_screening = {}, {}
    for p in people:
        m = SUBJECT_RE.match(p["subject_id"])
        if not m:
            sys.exit(f"ERROR: unexpected subject_id format: {p['subject_id']!r}")
        for index, key in ((by_subject, (m.group(1), int(m.group(2)))),
                           (by_screening, p["screening_id"])):
            if key in index:
                sys.exit(f"ERROR: duplicate participant key in clinical file: {key}")
            index[key] = p
    return by_subject, by_screening


def match(raw, by_subject, by_screening):
    """Original FASTQ sample name -> (participant or None, specimen or None).

    The whole name must fit, so an odd name is reported rather than guessed."""
    name = re.sub(r"[_\s]+", "-", raw.strip().upper())
    m = re.fullmatch(r"(?:MLTP\d*-)?(?:[A-Z]+-)?([A-Z]+)-?(\d+)(?:-?(BL|SW|B|S))?", name)
    if m and (m.group(1), int(m.group(2))) in by_subject:
        return by_subject[(m.group(1), int(m.group(2)))], SPECIMENS.get(m.group(3))
    m = re.fullmatch(r"(\d+-\d+)(?:-?(BL|SW|B|S))?", name)
    if m and m.group(1) in by_screening:
        return by_screening[m.group(1)], SPECIMENS.get(m.group(2))
    return None, None


if __name__ == "__main__":
    main()
