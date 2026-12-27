#!/usr/bin/env python3
"""
Step 13 -- targeted pathogen screen, scored by cross-region agreement, with
every taxon seen in a negative control flagged.

Why this exists: when reagent contamination dominates a low-biomass run,
community-level measures (diversity, ordination) are not interpretable, but a
targeted search for named pathogens still is -- provided each detection is
judged on evidence rather than read count alone. The QIAseq panel amplifies
7 independent stretches of the same gene, so a real organism present in a
sample should be found by SEVERAL regions, while contamination and
misclassification usually show up in one. That agreement is the evidence this
script scores, and it is how Orientia was distinguished from the background in
the Phase 2 data (4 regions, one sample, absent from every control).

Reads compiled/asv_long.tsv.gz (step 04) and writes to --outdir:

  pathogen_screen.tsv       one row per sample x target genus actually seen:
                            how many regions found it, which, read counts,
                            peak relative abundance, control reads, evidence
  contaminant_report.tsv    every genus found in any negative control, with
                            its control and sample totals -- the contamination
                            audit trail, and the basis for the control flag
  (console)                 detections ranked by evidence

Evidence tiers, from the count of INDEPENDENT region groups and the controls:

  strong      >=3 independent groups, no reads in any control
  moderate     2 groups, no reads in any control
  weak         1 group,  no reads in any control

Regions are not automatically independent. In the Phase 2 data, the per-sample
share of reads in V2V3 and V5V7 correlated at r=+0.96 across 48 samples, and
V3V4 with V7V9 at +0.76: those pairs rise and fall together, so finding a taxon
in both says little more than finding it in one. Pass --region-group to collapse
such regions into a single vote. Check the correlation in your own data before
choosing the groups -- the default is no grouping, every region its own vote.
  in_control   found in a control at >= --control-min-reads reads -- not
               interpretable as a detection, whatever its count in the samples

One control read is enough to flag a taxon by default. That is deliberately
strict, and it is blunt: a genuine organism that bled into a blank is treated
the same as a reagent contaminant. Re-run with --control-min-reads to see which
calls depend on that choice; a detection that survives a higher threshold while
its control count stays near zero is the more robust one.

A tier is a statement about THIS dataset's internal consistency, not about
clinical truth: "strong" means several independent amplicons agree and the
controls are clean, and still needs confirmation by a targeted assay.
Absence is not evidence of absence -- 16S is far less sensitive than a
specific PCR, and a pathogen can be real and still invisible here.

Pure standard library.

Usage:
    python3 scripts/13_pathogen_screen.py
    python3 scripts/13_pathogen_screen.py --min-reads 20
    python3 scripts/13_pathogen_screen.py --control-min-reads 20   # sensitivity check
    python3 scripts/13_pathogen_screen.py --targets Orientia Rickettsia Coxiella
    python3 scripts/13_pathogen_screen.py --targets-file my_targets.txt
"""

import argparse
import csv
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(HERE, "lib"))
from samplesheets import is_control  # noqa: E402

# Genera behind acute febrile illness and acute respiratory infection that 16S
# can plausibly name. Matched case-insensitively against the Genus field, and
# against Family for the few whose genus is often left unresolved.
DEFAULT_TARGETS = [
    # vector-borne / zoonotic febrile illness
    "Orientia", "Rickettsia", "Coxiella", "Bartonella", "Anaplasma", "Ehrlichia",
    "Brucella", "Leptospira", "Borrelia", "Borreliella", "Francisella",
    # bacteraemia / enteric fever
    "Salmonella", "Escherichia-Shigella", "Escherichia", "Shigella", "Yersinia",
    "Campylobacter", "Vibrio", "Listeria",
    # respiratory
    "Streptococcus", "Haemophilus", "Moraxella", "Bordetella", "Legionella",
    "Mycoplasma", "Chlamydia", "Mycobacterium", "Nocardia",
    # other invasive
    "Staphylococcus", "Neisseria", "Klebsiella", "Enterococcus", "Burkholderia",
]

# Families kept when the genus is unresolved -- a Rickettsiaceae read with no
# genus call is still worth seeing, as happened for TBT182 in V4V5.
TARGET_FAMILIES = ["Rickettsiaceae", "Anaplasmataceae", "Coxiellaceae",
                   "Leptospiraceae", "Brucellaceae", "Francisellaceae"]

TIER_ORDER = {"strong": 0, "moderate": 1, "weak": 2, "in_control": 3}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--asv-long", default=os.path.join(PROJECT, "compiled", "asv_long.tsv.gz"))
    ap.add_argument("--outdir", default=os.path.join(PROJECT, "pathogen_screen"))
    ap.add_argument("--run-map", default=os.path.join(PROJECT, "fastq_staged", "run_map.tsv"),
                    help="adds a run column when present [fastq_staged/run_map.tsv]")
    ap.add_argument("--min-reads", type=int, default=10,
                    help="reads needed in a region to count as a detection there [10]")
    ap.add_argument("--region-group", action="append", default=[], metavar="A,B[,C]",
                    help="regions that co-vary and should count as ONE vote, "
                         "e.g. --region-group V2V3,V5V7 --region-group V3V4,V7V9 "
                         "(repeatable; ungrouped regions each count as one)")
    ap.add_argument("--control-min-reads", type=int, default=1,
                    help="reads in a control needed to flag a taxon as "
                         "contamination [1 -- any read at all]")
    ap.add_argument("--targets", nargs="+", default=None,
                    help="genus names to screen for [a built-in AFI/ARI list]")
    ap.add_argument("--targets-file", default=None,
                    help="file of genus names, one per line (# comments allowed)")
    ap.add_argument("--all-taxa", action="store_true",
                    help="screen every genus, not just the target list -- the "
                         "unfiltered view, dominated by contaminants")
    args = ap.parse_args()

    if not os.path.isfile(args.asv_long):
        sys.exit(f"not found: {args.asv_long}\nRun scripts/04_compile_results.py first.")
    targets = resolve_targets(args)
    group_of = resolve_groups(args.region_group)
    run_of = read_run_map(args.run_map)

    counts, region_totals, regions, controls = read_asv_long(args.asv_long)
    if not counts:
        sys.exit(f"no rows in {args.asv_long}")
    if not controls:
        print("WARNING: no negative control found (NTC*/PC1*/PC2*/Undetermined). "
              "Nothing can be flagged as contamination; treat every tier with care.\n")

    control_reads = control_totals(counts, controls)
    rows = build_rows(counts, region_totals, control_reads, run_of,
                      targets, args.min_reads, args.all_taxa, args.control_min_reads,
                      group_of)

    os.makedirs(args.outdir, exist_ok=True)
    screen_path = os.path.join(args.outdir, "pathogen_screen.tsv")
    write_screen(rows, screen_path)
    contam_path = os.path.join(args.outdir, "contaminant_report.tsv")
    n_contam = write_contaminants(counts, control_reads, controls, contam_path)

    report(rows, regions, controls, n_contam, args)
    print("Wrote:")
    print(f"  {screen_path}")
    print(f"  {contam_path}")


# --------------------------------------------------------------------------- #
# inputs
# --------------------------------------------------------------------------- #

def resolve_targets(args):
    if args.targets and args.targets_file:
        sys.exit("ERROR: give --targets or --targets-file, not both")
    if args.targets_file:
        with open(args.targets_file) as fh:
            names = [l.split("#")[0].strip() for l in fh]
        names = [n for n in names if n]
        if not names:
            sys.exit(f"ERROR: no genus names in {args.targets_file}")
        return {n.lower() for n in names}
    return {n.lower() for n in (args.targets or DEFAULT_TARGETS + TARGET_FAMILIES)}


def resolve_groups(specs):
    """['V2V3,V5V7', ...] -> {region: group label}. A region named twice is an error."""
    group_of = {}
    for spec in specs:
        members = [m.strip() for m in spec.split(",") if m.strip()]
        if len(members) < 2:
            sys.exit(f"--region-group needs at least two regions: {spec!r}")
        label = "+".join(members)
        for m in members:
            if m in group_of:
                sys.exit(f"--region-group: {m} appears in more than one group")
            group_of[m] = label
    return group_of


def read_run_map(path):
    if not os.path.isfile(path):
        return {}
    with open(path) as fh:
        header = next(fh).rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh]
    return {r["sampleID"]: r.get("run", "") for r in rows}


def read_asv_long(path):
    """-> (counts[(sample, region, lineage)] = reads,
           region_totals[(sample, region)] = reads,
           sorted regions, sorted control sample IDs)"""
    counts, region_totals = {}, {}
    regions, samples = set(), set()
    with gzip.open(path, "rt", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        idx = {c: i for i, c in enumerate(header)}
        for col in ("region", "sampleID", "count"):
            if col not in idx:
                sys.exit(f"{path}: no '{col}' column")
        ranks = [c for c in ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
                 if c in idx]
        for row in reader:
            region, sample = row[idx["region"]], row[idx["sampleID"]]
            try:
                n = int(float(row[idx["count"]]))
            except (ValueError, IndexError):
                continue
            if n <= 0:
                continue
            parts = []
            for r in ranks:
                v = row[idx[r]] if idx[r] < len(row) else ""
                if not v:
                    break
                parts.append(v)
            lineage = ";".join(parts) if parts else "Unassigned"
            key = (sample, region, lineage)
            counts[key] = counts.get(key, 0) + n
            rt = (sample, region)
            region_totals[rt] = region_totals.get(rt, 0) + n
            regions.add(region)
            samples.add(sample)
    return counts, region_totals, sorted(regions), sorted(s for s in samples if is_control(s))


# --------------------------------------------------------------------------- #
# scoring
# --------------------------------------------------------------------------- #

def control_totals(counts, controls):
    """lineage -> {"reads": total across controls, "controls": set of control IDs}"""
    control_set = set(controls)
    out = {}
    for (sample, _region, lineage), n in counts.items():
        if sample in control_set:
            e = out.setdefault(lineage, {"reads": 0, "controls": set()})
            e["reads"] += n
            e["controls"].add(sample)
    return out


def matches_target(lineage, targets):
    """Genus (last rank) or any named family matches the target list."""
    parts = lineage.split(";")
    if parts and parts[-1].lower() in targets:
        return parts[-1]
    if len(parts) >= 5 and parts[4].lower() in targets:
        return parts[4]
    return None


def build_rows(counts, region_totals, control_reads, run_of, targets, min_reads,
               all_taxa, control_min_reads=1, group_of=None):
    group_of = group_of or {}
    control_set = {s for s in {k[0] for k in counts} if is_control(s)}
    per_sample = {}
    for (sample, region, lineage), n in counts.items():
        if sample in control_set or n < min_reads:
            continue
        name = lineage.split(";")[-1] if all_taxa else matches_target(lineage, targets)
        if not name:
            continue
        total = region_totals.get((sample, region), 0)
        e = per_sample.setdefault((sample, lineage), {
            "name": name, "regions": {}, "reads": 0, "max_pct": 0.0})
        e["regions"][region] = n
        e["reads"] += n
        if total:
            e["max_pct"] = max(e["max_pct"], 100.0 * n / total)

    rows = []
    for (sample, lineage), e in per_sample.items():
        c = control_reads.get(lineage, {"reads": 0, "controls": set()})
        n_regions = len(e["regions"])
        n_groups = len({group_of.get(r, r) for r in e["regions"]})
        if c["reads"] >= control_min_reads:
            tier = "in_control"
        elif n_groups >= 3:
            tier = "strong"
        elif n_groups == 2:
            tier = "moderate"
        else:
            tier = "weak"
        rows.append({
            "sample_id": sample,
            "run": run_of.get(sample, ""),
            "taxon": e["name"],
            "lineage": lineage,
            "n_regions": n_regions,
            "n_independent_groups": n_groups,
            "regions": ",".join(sorted(e["regions"])),
            "reads_per_region": ",".join(f"{r}:{e['regions'][r]}"
                                         for r in sorted(e["regions"])),
            "total_reads": e["reads"],
            "max_rel_abundance_pct": f"{e['max_pct']:.3f}",
            "control_reads": c["reads"],
            "n_controls_with_taxon": len(c["controls"]),
            "evidence": tier,
        })
    rows.sort(key=lambda r: (TIER_ORDER[r["evidence"]], -r["n_independent_groups"],
                             -r["n_regions"],
                             -r["total_reads"], r["sample_id"]))
    return rows


# --------------------------------------------------------------------------- #
# outputs
# --------------------------------------------------------------------------- #

SCREEN_COLUMNS = ["sample_id", "run", "taxon", "lineage", "n_regions",
                  "n_independent_groups", "regions",
                  "reads_per_region", "total_reads", "max_rel_abundance_pct",
                  "control_reads", "n_controls_with_taxon", "evidence"]


def write_screen(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SCREEN_COLUMNS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_contaminants(counts, control_reads, controls, path):
    """Every lineage seen in a control, with how far it reaches into the samples."""
    control_set = set(controls)
    sample_reads, sample_prevalence, n_samples = {}, {}, set()
    for (sample, _region, lineage), n in counts.items():
        if sample in control_set:
            continue
        n_samples.add(sample)
        sample_reads[lineage] = sample_reads.get(lineage, 0) + n
        sample_prevalence.setdefault(lineage, set()).add(sample)

    rows = []
    for lineage, c in control_reads.items():
        rows.append({
            "lineage": lineage,
            "taxon": lineage.split(";")[-1],
            "control_reads": c["reads"],
            "n_controls_with_taxon": len(c["controls"]),
            "controls": ",".join(sorted(c["controls"])),
            "sample_reads": sample_reads.get(lineage, 0),
            "n_samples_with_taxon": len(sample_prevalence.get(lineage, ())),
            "pct_of_samples": (f"{100.0 * len(sample_prevalence.get(lineage, ())) / len(n_samples):.1f}"
                               if n_samples else ""),
        })
    rows.sort(key=lambda r: -r["control_reads"])
    cols = ["lineage", "taxon", "control_reads", "n_controls_with_taxon", "controls",
            "sample_reads", "n_samples_with_taxon", "pct_of_samples"]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def report(rows, regions, controls, n_contam, args):
    print(f"regions:  {len(regions)} ({', '.join(regions)})")
    print(f"controls: {len(controls)}" + (f" ({', '.join(controls)})" if controls else ""))
    print(f"taxa found in a control: {n_contam} -- see contaminant_report.tsv")
    print(f"detection threshold: >={args.min_reads} reads in a region")
    print(f"control flag:       >={args.control_min_reads} read(s) in any control")
    print("region groups:      " + ("; ".join(args.region_group) if args.region_group
                                    else "none -- every region counts as its own vote") + "\n")

    by_tier = {}
    for r in rows:
        by_tier.setdefault(r["evidence"], []).append(r)
    for tier in ("strong", "moderate", "weak", "in_control"):
        hits = by_tier.get(tier, [])
        print(f"=== {tier}: {len(hits)}")
        if tier == "in_control":
            print("    (found in a control -- not interpretable as a detection)")
        for r in hits[:20]:
            print(f"    {r['sample_id']:14} {r['taxon']:22} "
                  f"{r['n_regions']} region(s)/{r['n_independent_groups']} group(s)  "
                  f"{r['total_reads']:>8} reads  "
                  f"max {r['max_rel_abundance_pct']}%  "
                  f"[{r['reads_per_region']}]")
        if len(hits) > 20:
            print(f"    ... {len(hits) - 20} more, see pathogen_screen.tsv")
        print()


if __name__ == "__main__":
    main()
