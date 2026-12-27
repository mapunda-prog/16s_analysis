# Job aid: Phase 2 (three 16S sequencing runs)

What differs from [JOB_AID.md](JOB_AID.md): the reads come from three run folders,
and the clinical data is one combined file. How to read each step's output is
unchanged, so see JOB_AID.md for the checks.

**The flow:** `check env → stage runs → probe → demux → samplesheets → ampliseq → compile`

| | Path |
|---|---|
| Phase 1 analysis (leave untouched) | `/tank/lmapunda/16s_analysis/16s_analysis` |
| Phase 2 raw data (read only) | `/tank/mltp_share/MLTP-2/`, 16S runs 01 to 03 |
| Phase 2 analysis (new) | `/tank/lmapunda/16s_analysis/16s_analysis_V2` |

## 1. Get the scripts and check the tools

```bash
cd /tank/lmapunda/16s_analysis
git clone -b phase2 https://github.com/mapunda-prog/16s_analysis.git 16s_analysis_V2
cd 16s_analysis_V2
export NXF_SINGULARITY_CACHEDIR=/tank/lmapunda/ARI/work/singularity/
scripts/00_check_env.sh
```

Run the long steps inside `tmux` or `screen`.

## 2. Stage the three runs

```bash
python3 scripts/stage_runs.py --root /tank/mltp_share/MLTP-2 --dry-run
```

Check that all three runs are listed, that the sample counts are right, and that
there are no `PROBLEMS`. Then run it for real:

```bash
python3 scripts/stage_runs.py --root /tank/mltp_share/MLTP-2
```

- **Folders not recognised:** name them, keeping the quotes:
  `--run "RUN01=/tank/mltp_share/MLTP-2/<folder>"`, once per run, instead of `--root`.
- **Same sample in several runs:** copies stay separate, e.g. `NTC_RUN01`, `NTC_RUN02`.
- **Read-length note:** if reads are not 276 bp, review `trunclenf`/`trunclenr` in
  `config/regions.tsv` before step 5.

The raw data is never changed. `fastq_staged/` holds links to it, or joined
copies if samples were split across lanes.

## 3. Probe one sample from each run

Pick a real sample (not an NTC) per run from `fastq_staged/run_map.tsv`:

```bash
scripts/01_demux_regions.sh --indir fastq_staged --probe --probe-sample <sampleID>
```

`as_given` should be above 70% and `swapped` near 0%. If the runs disagree on
orientation, stop: `--swap-reads` applies to every sample.

## 4. Demultiplex and build samplesheets

```bash
scripts/01_demux_regions.sh --indir fastq_staged --cores 16
python3 scripts/02_make_samplesheets.py --min-reads 1000
head -3 samplesheets/V3V4.tsv
cat samplesheets/excluded_samples.tsv
```

Each samplesheet must have a fourth column, `run`. It makes DADA2 fit a separate
error model for each sequencing run.

## 5. Run ampliseq

```bash
scripts/03_run_ampliseq.sh --all --dry-run
scripts/03_run_ampliseq.sh V3V4
column -t -s$'\t' results_by_region/V3V4/overall_summary.tsv | less -S
scripts/03_run_ampliseq.sh --all --continue-on-error
```

Check V3V4 before starting the rest.

The script runs Nextflow 24.10.5 whatever version is installed, because ampliseq
2.14.0 fails under Nextflow 26 with `manifest is not defined`. The first run
downloads it.

## 6. Compile

```bash
python3 scripts/04_compile_results.py
```

## 7. Metadata and diversity

The clinical file is not on GitHub, and must never be: the repository is public.
Copy it into `metadata/` on the server yourself, for example with `scp`.

```bash
python3 -m pip install --user pandas openpyxl numpy matplotlib
python3 scripts/build_metadata_phase2.py --clinical "metadata/<file>.dta" --specimen Blood
python3 scripts/check_metadata.py
```

Use `--specimen Swab` if they are swabs. Leave it out if the FASTQ names end in
BL/SW. Read the report: `NOT MATCHED` should list only controls.

```bash
python3 scripts/05_diversity_analysis.py --group-by Pathogen run
```

A clear `run` effect in `alpha_beta_diversity/beta_diversity_group_tests.tsv`
means a batch effect: account for it before interpreting clinical differences.

Watch step 04's output for a line about ASVs "classified only to the order
Rickettsiales". Those are kept, not dropped, and may be host mitochondrial DNA
rather than a pathogen -- BLAST the ASV before believing it.

## 8. Pathogen screen (do this before trusting steps 05-07)

```bash
python3 scripts/13_pathogen_screen.py \
    --region-group V2V3,V5V7 --region-group V3V4,V7V9
column -t -s$'\t' pathogen_screen/pathogen_screen.tsv | less -S
head -20 pathogen_screen/contaminant_report.tsv
```

Detections are scored by how many of the 7 regions agree, and anything also
present in a negative control is flagged rather than reported. Read
`contaminant_report.tsv` first: if one genus dominates both the controls and
the samples, the diversity outputs (steps 05-07) describe the reagents as much
as the specimens, and the screen is the interpretable analysis.

Steps 06 to 12 work as described in the README.
