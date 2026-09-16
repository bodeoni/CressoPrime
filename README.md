# CRESS Primer

![CressoPrime](src/cress_primer/web/static/images/logo.png)

A command-line pipeline for designing PCR primers from a set of related nucleotide sequences,
built for CRESS-DNA virus genomes (which are typically circular, single-stranded DNA) but equally
usable for ordinary linear fragments, genes, or CDS sets.

Given a FASTA file of related sequences, `cress-primer` finds conserved regions, proposes candidate
primers, filters and pairs them, predicts what product each pair would produce on every individual
input sequence, ranks the results, and writes an HTML/CSV/JSON report you can open directly.

## Why this exists

Designing primers that work across a *family* of related genomes, not just one reference sequence,
is harder than single-sequence primer design:

- **Circular genomes have no fixed starting point.** Two genomes assembled independently can be
  "rotated" relative to each other even though they're biologically identical, which breaks naive
  alignment and primer placement unless the rotation is resolved first.
- **A primer that matches the consensus doesn't necessarily match every real sequence.** Individual
  isolates can carry substitutions or indels right where a primer would bind.
- **A primer pair needs to work as a pair.** Two primers can each look fine individually and still
  fail together (wrong orientation, incompatible melting temperatures, primer-dimer risk).

`cress-primer` treats all of this as first-class: sequences that can't be confidently oriented are
excluded and reported rather than guessed at, every primer is evaluated against every individual
input sequence (not just the consensus), and the final report tells you exactly which primers
matched which sequences, including suggested degenerate variants where a primer almost, but
doesn't quite, cover everything.

## Installation

Requires Python 3.11+.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

This installs the `cress-primer` console command. Three external tools are used for parts of the
pipeline and are looked up on `PATH` at runtime:

- [MAFFT](https://mafft.cbrc.jp/alignment/software/): required for the alignment step; without it,
  a run cannot proceed past that point.
- [primer3](https://github.com/primer3-org/primer3) (`primer3_core`): required for primer design;
  without it, a run cannot proceed past that point. Called as a subprocess (not the `primer3-py`
  Python bindings) to avoid linking primer3's GPLv2-licensed code into this project's own process.
  Available via conda-forge (`conda install -c bioconda primer3`), Homebrew (`brew install primer3`),
  or building from source.
- [ImageMagick](https://imagemagick.org/) (`convert`): used to rasterize the final SVG map to PNG;
  optional, the SVG is always produced regardless, and this step is skipped with a warning rather
  than failing the whole run if `convert` isn't found.

## Quick start

Two real multi-FASTA datasets are included at the repo root so you can try the pipeline immediately
without sourcing your own sequences: `ACMVA.fasta` (116 African cassava mosaic virus DNA-A genomes)
and `EACMVA.fasta` (14 East African cassava mosaic virus DNA-A genomes), both circular ssDNA
begomovirus genomes, a realistic case for this tool.

```bash
cress-primer run --input ACMVA.fasta --outdir run1
cress-primer inspect run1
```

`run` prints one line per pipeline step as it goes (e.g. `[05_conservation] done -- found 19
conserved region(s)`) so you can see what's happening rather than staring at a silent terminal
until it's done.

Open `run1/stages/10_visualization_and_report/report.html` in a browser for the primer table, map,
and exclusion summary; `primers.csv` and `primers.fasta` in the same directory are the
machine-readable/importable versions.

If a run needs a human decision partway through (see [Rotation QC](#pipeline-overview) below), it
pauses instead of guessing:

```
Run paused: 02_rotation_qc awaiting review.
Inspect run1/stages/02_rotation_qc/qc_summary.txt, then rerun with --resume --acknowledge-review to continue.
```

```bash
cress-primer run --input genomes.fasta --outdir run1 --resume --acknowledge-review
```

## Pipeline overview

Each step below is a stage in the pipeline; every stage's inputs, outputs, and parameters are
recorded so a run directory is a complete, reproducible record of exactly what happened.

![CressoPrime pipeline: anchor and align, find conserved regions, design with primer3, rank per isolate](src/cress_primer/web/static/images/workflow.png)

1. **Validate**: parses the input FASTA, normalizes/de-duplicates sequence IDs, checks the IUPAC
   alphabet, computes GC%. Problems are reported as warnings, not silent rejections, unless nothing
   usable remains.
2. **Anchor and rotation**: for circular genomes, resolves each sequence's rotational offset by
   locating a conserved motif (the CRESS-DNA nonanucleotide by default, e.g. `TAATATTAC`, with
   IUPAC-degenerate matching) or by trimming an assembler-style overlapping repeat. A sequence that
   can't be confidently rotated is **excluded and reported**, never guessed at: this is a
   deliberate policy, not a limitation.
3. **Rotation QC**: a fast sanity check across all retained sequences' start positions. If most
   sequences agree but a minority don't (beyond a small tolerance for ordinary substitutions), the
   run pauses for a human to look at `qc_summary.txt` before continuing: this is the one place the
   pipeline asks for judgment instead of proceeding automatically.
4. **Alignment**: runs MAFFT on the retained, rotated sequences.
5. **Coordinate mapping**: builds an explicit mapping between original, rotated, and aligned
   coordinates for every sequence, and fails loudly on any internal inconsistency.
6. **Conservation**: scans the alignment column by column for stretches that are conserved enough,
   for long enough, to be worth designing a primer in.
7. **Primer design**: calls [primer3](https://github.com/primer3-org/primer3) once per compatible
   pair of conserved regions, constraining it to place the forward primer in one region and the
   reverse primer in the other, so primer3's own picker (real nearest-neighbor thermodynamics, not
   an approximation) designs and pairs primers together in one step, including an optional GC clamp.
8. **Candidate evaluation**: checks every primer3-designed candidate against each individual input
   sequence's actual content (not just the consensus): does it bind, how many mismatches, is any
   mismatch in the 3' end (which matters much more than an internal one).
9. **Pairing**: finalizes primer3's proposed pairs, dropping any whose forward/reverse primers'
   real per-isolate melting temperatures (not primer3's consensus-only estimate) differ too much.
10. **Product prediction**: for every pair, predicts the actual product independently on every
    individual input sequence (not just the alignment/consensus estimate).
11. **Ranking**: follows primer3's own convention, a sum of penalties where lower is better. primer3's
    own real-thermodynamics pair penalty is combined with this tool's own multi-isolate penalties
    (coverage, conservation, mismatches, with 3' mismatches weighted more heavily, since primer3
    never sees more than one consensus template). Every component is reported alongside the total,
    and the result is truncated to a configurable number of top pairs.
12. **Reporting**: writes the final HTML/JSON/CSV report: the top-ranked pairs, a circular or linear
    map, a per-isolate match table showing exactly how each primer matched each input sequence, and
    a suggested degenerate variant for any primer that almost, but doesn't quite, match everything.

## The `run` command

```
cress-primer run --input <fasta> --outdir <dir> [options]
```

Key options (run `cress-primer run --help` for the full list):

| Flag | Purpose |
|---|---|
| `--topology {circular,linear}` | Default `circular`. Use `linear` for genes/CDSs/fragments. |
| `--rotated` | Assert the input is already correctly rotated; skips rotation but still runs QC. |
| `--rotation-mode {anchor,repeat-trim}` | How circular sequences get rotated. |
| `--nonanucleotide` | Override the anchor motif (IUPAC ambiguity codes allowed). |
| `--primer-length N` | Fix primer length instead of scanning a range. |
| `--min-length` / `--max-length` | Primer length range to scan when not fixed (default 18-22). |
| `--target-tm` / `--min-tm` / `--max-tm` | Optimal and acceptable primer melting temperature in &deg;C (default 60.0 / 55.0 / 65.0). |
| `--product-size-min` / `--product-size-max` | Amplicon size range in bp (default 100-1000). |
| `--max-tm-difference` | Drop a pair if its primers' real per-isolate Tm differ by more than this (default 5.0). |
| `--gc-clamp N` | Require N G/C bases at each primer's 3' end (default 0, off). |
| `--max-degenerate-positions` | Cap on ambiguous positions in a *suggested* degenerate variant (default 3); primer3 itself only designs concrete primers. |
| `--primer3-num-return` | Best pairs primer3 returns per conserved-region-pair call (default 5). |
| `--max-final-pairs` | How many ranked pairs appear in the final report (default 15; `0` = unlimited). |
| `--resume` | Continue an existing run directory instead of refusing to overwrite it. |
| `--acknowledge-review` | Proceed past a stage that paused for human review. |

### Output structure

A run directory is self-contained and reproducible:

```
run1/
├── config.yaml              # the exact configuration used
├── manifest.json            # per-stage status, parameters, and artifact hashes
└── stages/
    ├── 00_validate/
    ├── 01_anchor_and_rotation/
    ├── 02_rotation_qc/
    ├── 03_alignment/
    ├── 04_coordinate_mapping/
    ├── 05_conservation/
    ├── primer3_design/
    ├── 07_candidate_evaluation/
    ├── 08_pairing/
    ├── 09_product_prediction/
    ├── ranking/
    └── 10_visualization_and_report/
        ├── report.html          # open this first
        ├── report.json          # complete machine-readable version
        ├── primers.csv          # one row per reported pair
        ├── primers.fasta        # the primer sequences themselves
        ├── isolate_matches.csv  # one row per (pair, input sequence)
        └── map.svg / map.png    # circular or linear map of the top pairs
```

Re-running `cress-primer run` with the same `--outdir` refuses to proceed unless you pass
`--resume`; a resumed run only re-executes stages whose inputs or configuration actually changed,
so tweaking one late-stage option (e.g. `--max-final-pairs`) doesn't re-run alignment.

## The `inspect` command

```bash
cress-primer inspect run1
```

Prints every stage's status, warnings, and errors from `manifest.json`, useful for checking what
happened in a run without opening the full report, or for diagnosing a failed/paused run.

## The `specificity` command

Checks a primer pair (or a list of pairs) for specificity against a set of sequences, independent
of running the full design pipeline; useful for verifying a pair against sequences it wasn't
originally designed from, or for sanity-checking a pair from another source entirely.

```bash
# a run's own primers.csv can be fed straight back in
cress-primer specificity --pairs run1/stages/10_visualization_and_report/primers.csv \
  --input other_isolates.fasta --outdir check1

# or check a single ad hoc pair
cress-primer specificity --forward ACGTACGTACGTACGT --reverse TGCATGCATGCATGCA \
  --input other_isolates.fasta --outdir check1
```

| Flag | Purpose |
|---|---|
| `--pairs <csv>` | `pair_id,forward_sequence,reverse_sequence` columns; a run's own `primers.csv` works directly. |
| `--forward` / `--reverse` / `--pair-id` | Check a single pair without a CSV. |
| `--input <fasta>` | Sequences to check the pair(s) against. |
| `--topology {circular,linear}` | Default `circular`. |
| `--max-mismatches N` | Report a binding site with up to this many mismatches (default 4). |

For each pair, against each sequence, it scans for every position either primer could bind within
`--max-mismatches`, predicts the product from any valid forward/reverse combination (respecting
circular wraparound), and flags `off_target_risk` when a primer binds more than once or more than
one valid product is possible: a signal the pair may not give a single clean band on that
sequence. Writes `specificity_report.json` (full per-site detail) and `specificity_summary.csv`
(one row per pair/sequence) to `--outdir`, and prints per-pair progress as it runs.

## Web interface

A FastAPI/Uvicorn front end for using the tool through a browser instead of the CLI. It works by
shelling out to the same `cress-primer run` the CLI uses, so nothing about primer design runs
differently here; there is no database, each run lives in its own `web_runs/<run_id>/` directory
on disk.

```bash
pip install -e ".[web]"
uvicorn cress_primer.web.app:app --host 0.0.0.0 --port 8000
```

From the page you can upload a FASTA file, paste sequence text directly, or load one of the two
bundled example datasets (EACMVA, ACMVA); a quick scan (sequence count, average length, average
GC%) appears as soon as something is selected, before a run even starts. The topology, primer
length, target Tm, product size range, GC clamp, and ranking/output-size options are all editable
in the form, with a live preview of the equivalent CLI command underneath. For circular topology,
the rotation anchor motif is also editable (prefilled with the default nonanucleotide,
`TAATATTAC`), alongside a checkbox to assert the input is already consistently rotated -- the same
thing `--rotated` does on the CLI: skip rotation, keep every sequence as uploaded.

Submitting redirects to a bookmarkable run page. It shows the same stage-by-stage progress `run`
prints in a terminal, live. Any sequences Stage 01 excluded (couldn't be confidently anchored or
rotated) are listed with their reason as soon as that stage completes -- including during a
rotation-QC pause, not only once the run finishes. A run that pauses for rotation-QC review shows
the same `qc_summary.txt` a CLI user would inspect, with a "continue" button in place of `--resume
--acknowledge-review`. A finished run shows the ranked pairs natively (including each primer's
real primer3 thermodynamics, not just what's in `primers.csv`), the generated genome map inline,
and a small results download: just Stage 10's output (`report.html`, `report.json`, `primers.csv`,
`primers.fasta`, `isolate_matches.csv`, `map.svg`/`map.png`), not the whole run directory, which
can be large.

Two guardrails, both currently hard-coded (`web/runs.py`): a 5MB upload cap, and at most 2
pipeline runs executing at once (a third upload is told to try again shortly rather than queued).
These will need revisiting before any real multi-user deployment; they exist for now, not as
permanent limits.

## Development

```bash
pytest                                    # full suite
pytest tests/unit/test_pipeline.py        # a single file
pytest tests/unit/test_pipeline.py::test_name  # a single test
```

Tests that require MAFFT, primer3, or ImageMagick are skipped automatically if those tools aren't on `PATH`.
