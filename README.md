# CRESS Primer

A command-line pipeline for designing PCR primers from a set of related nucleotide sequences —
built for CRESS-DNA virus genomes (which are typically circular, single-stranded DNA) but equally
usable for ordinary linear fragments, genes, or CDS sets.

Given a FASTA file of related sequences, `cress-primer` finds conserved regions, proposes candidate
primers, filters and pairs them, predicts what product each pair would produce on every individual
input sequence, ranks the results, and writes an HTML/CSV/JSON report you can open directly.

## Why this exists

Designing primers that work across a *family* of related genomes — not just one reference sequence
— is harder than single-sequence primer design:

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
matched which sequences — including suggested degenerate variants where a primer almost, but
doesn't quite, cover everything.

## Installation

Requires Python 3.11+.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

This installs the `cress-primer` console command. Two external tools are used for parts of the
pipeline and are looked up on `PATH` at runtime — if either is missing, the affected step is skipped
with a warning rather than failing the whole run:

- [MAFFT](https://mafft.cbrc.jp/alignment/software/) — required for the alignment step; without it,
  a run cannot proceed past that point.
- [ImageMagick](https://imagemagick.org/) (`convert`) — used to rasterize the final SVG map to PNG;
  optional, the SVG is always produced regardless.

## Quick start

Two real multi-FASTA datasets are included at the repo root so you can try the pipeline immediately
without sourcing your own sequences: `ACMVA.fasta` (116 African cassava mosaic virus DNA-A genomes)
and `EACMVA.fasta` (14 East African cassava mosaic virus DNA-A genomes) — both circular ssDNA
begomovirus genomes, a realistic case for this tool.

```bash
cress-primer run --input ACMVA.fasta --outdir run1
cress-primer inspect run1
```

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

1. **Validate** — parses the input FASTA, normalizes/de-duplicates sequence IDs, checks the IUPAC
   alphabet, computes GC%. Problems are reported as warnings, not silent rejections, unless nothing
   usable remains.
2. **Anchor and rotation** — for circular genomes, resolves each sequence's rotational offset by
   locating a conserved motif (the CRESS-DNA nonanucleotide by default, e.g. `TAATATTAC`, with
   IUPAC-degenerate matching) or by trimming an assembler-style overlapping repeat. A sequence that
   can't be confidently rotated is **excluded and reported**, never guessed at — this is a
   deliberate policy, not a limitation.
3. **Rotation QC** — a fast sanity check across all retained sequences' start positions. If most
   sequences agree but a minority don't (beyond a small tolerance for ordinary substitutions), the
   run pauses for a human to look at `qc_summary.txt` before continuing — this is the one place the
   pipeline asks for judgment instead of proceeding automatically.
4. **Alignment** — runs MAFFT on the retained, rotated sequences.
5. **Coordinate mapping** — builds an explicit mapping between original, rotated, and aligned
   coordinates for every sequence, and fails loudly on any internal inconsistency.
6. **Conservation** — scans the alignment column by column for stretches that are conserved enough,
   for long enough, to be worth designing a primer in.
7. **Candidate generation** — proposes forward/reverse primer candidates from each conserved
   region's consensus, across a configurable length range.
8. **Candidate selection** — before anything expensive happens, scores every candidate on its own
   merits (melting temperature, GC%, self-structure risk, how conserved its source region is) and
   keeps only the best N per strand. This keeps the rest of the pipeline fast and its final output a
   reviewable size, rather than exhaustively pairing and testing every possible candidate.
9. **Candidate evaluation** — checks every surviving candidate against each individual input
   sequence's actual content (not just the consensus): does it bind, how many mismatches, is any
   mismatch in the 3' end (which matters much more than an internal one).
10. **Pairing** — combines forward/reverse candidates into pairs with a sensible orientation, product
    size, and compatible melting temperatures, screening out pairs at risk of primer-dimer formation.
11. **Product prediction** — for every pair, predicts the actual product independently on every
    individual input sequence (not just the alignment/consensus estimate).
12. **Ranking** — scores each pair on coverage, conservation, thermodynamics, specificity, product
    size, and penalizes degeneracy and mismatches (with 3' mismatches weighted more heavily). Every
    component of the score is reported alongside the final number, not just the total. The result is
    truncated to a configurable number of top pairs.
13. **Reporting** — writes the final HTML/JSON/CSV report: the top-ranked pairs, a circular or linear
    map, a per-isolate match table showing exactly how each primer matched each input sequence, and
    a suggested degenerate variant for any primer that almost — but doesn't quite — match everything.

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
| `--allow-degenerate` / `--max-degeneracy` / `--max-degenerate-positions` | Enable and bound IUPAC-degenerate primer candidates. |
| `--max-forward-candidates` / `--max-reverse-candidates` | How many top candidates per strand survive to pairing (default 50/50). |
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
    ├── 06_candidate_generation/
    ├── candidate_selection/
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

Prints every stage's status, warnings, and errors from `manifest.json` — useful for checking what
happened in a run without opening the full report, or for diagnosing a failed/paused run.

## Development

```bash
pytest                                    # full suite
pytest tests/unit/test_pipeline.py        # a single file
pytest tests/unit/test_pipeline.py::test_name  # a single test
```

Tests that require MAFFT or ImageMagick are skipped automatically if those tools aren't on `PATH`.
