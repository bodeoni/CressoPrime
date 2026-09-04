# CRESS Primer

CLI-first pipeline for designing PCR primers from circular or linear nucleotide
FASTA sequences, built for CRESS-DNA virus genomes but usable for ordinary
linear fragments, genes, and CDSs too.

## Status

The full CLI pipeline (validate through reporting) is implemented and working end to end. Not yet done:
real-data validation against actual CRESS genomes (Milestone 18 — the golden-run harness is ready, see
`tests/golden/README.md` and `scripts/summarize_run.py`, but is waiting on real FASTA datasets) and the
web layer (explicitly out of scope until after CLI validation). Implemented so far:

- **Domain model** (`cress_primer.models`) — `SequenceRecord`/`SequenceCollection`,
  `Coordinate`/`CircularInterval`/`LinearInterval` (explicit origin-wrapping
  coordinate math), `Anchor`/`AnchorStatus`/`RotationDecision`, `ExclusionRecord`,
  `PrimerCandidate`/`PrimerPair`, `Amplicon`.
- **Configuration** (`cress_primer.config`) — `AnalysisConfig` and its nested
  rotation/conservation/primer/pairing settings, with YAML/JSON serialization.
- **Pipeline engine** (`cress_primer.pipeline`, `cress_primer.manifest`,
  `cress_primer.artifacts`) — resumable `Stage`/`PipelineRunner` with
  filesystem-checkpointed, content-hashed caching: a stage reruns only when its
  own relevant config changed or an upstream artifact hash changed, and
  artifact corruption on disk is detected and invalidates dependents.

- **Stage 00 — validate** (`cress_primer.stages.validate`) — tolerant FASTA
  parsing (`cress_primer.io.fasta`), ID normalization/de-duplication, IUPAC
  alphabet validation, GC%, per-sequence warnings (not rejections), and a
  hard failure only when nothing usable remains.
- **Stage 01 — anchor and rotation** (`cress_primer.stages.anchor_rotation`,
  `cress_primer.rotation`) — two rotation strategies behind a shared
  `AnchorStrategy` interface, both following the "exclude, don't guess" policy:
  - `anchor` (default) — nonanucleotide-anchor rotation (forward-strand-only,
    IUPAC-degenerate motif matching, e.g. `TAATAYTAC`); excludes on
    `not_found`/`multiple_candidates`.
  - `repeat-trim` — trims an assembler-style overlapping repeat when the
    first/last `repeat_length` bases meet `min_overlap_identity`; excludes
    with `repeat_overlap_mismatch` otherwise (never a blind/corrupted trim).

  Plus: `--rotated` passthrough (informational anchor search, never excludes),
  linear topology (rotation disabled entirely), and a hard failure only if
  every sequence gets excluded. There is no alignment-based "reference"
  rotation mode — dropped by design (see IMPLEMENTATION_PLAN.md §9) in favor
  of degenerate motif matching, since picking a reference sequence is itself
  an arbitrary guess.
- **Stage 02 — rotation QC** (`cress_primer.stages.rotation_qc`) — prefix-based
  variant grouping/classification on the retained working set (`consistent` /
  `minority_variant` / `multiple_major_variants` / `ambiguous`), a re-surfaced
  Stage 01 exclusion summary with a configurable high-exclusion-fraction
  warning, and nonanucleotide-position corroboration pulled from Stage 01's
  own evidence. Anything other than `consistent` reports `awaiting_review`,
  which the pipeline engine now handles as a first-class status distinct from
  `completed`: it halts the run (no downstream stage executes) without
  raising, persists that status rather than silently coercing it to
  `completed`, and only proceeds past it when the caller explicitly
  acknowledges the stage via `PipelineRunner.run(acknowledge_reviews=...)`.

- **Stage 03 — alignment** (`cress_primer.stages.alignment`, `cress_primer.alignment.mafft`,
  `cress_primer.models.alignment`) — runs MAFFT as a subprocess on Stage 01's
  retained/rotated sequences, records command/tool version/exit code/stderr as
  metadata, and validates the result via the `Alignment` domain model (all
  sequences equal length) before persisting it. MAFFT lowercases its output
  regardless of input case; the stage re-normalizes to uppercase (without
  touching headers) to keep the rest of the pipeline's uppercase convention
  intact. Integration tests are skipped automatically if `mafft` isn't on
  `PATH`.

- **Stage 04 — coordinate mapping** (`cress_primer.stages.coordinate_mapping`,
  `RotationCoordinateMap`/`AlignmentCoordinateMap`/`alignment_to_original` in
  `cress_primer.models.coordinates`) — consolidates Stage 00's original
  lengths, Stage 01's rotation offsets, and Stage 03's alignment into one
  `coordinate_maps.json` entry per retained sequence, and is the pipeline's
  coordinate-consistency checkpoint: it hard-fails (not a Stage 01-style
  exclusion — this is an internal-consistency problem, not a biological
  judgment call) on any cross-stage mismatch, e.g. an alignment whose
  ungapped length doesn't match Stage 01's rotated length, and round-trips a
  few sample positions per sequence as a runtime regression guard on the
  rotation math. `RotationCoordinateMap` unifies two genuinely different
  transforms (length-preserving circular rotation vs. repeat-trim's
  length-shortening truncation) based on whether length changed, rather than
  keeping a separate mode flag that could drift out of sync.

- **Stage 05 — conservation** (`cress_primer.stages.conservation`,
  `cress_primer.models.conservation.ConservedRegion`) — per-column
  conservation/gap-fraction/coverage from Stage 03's alignment; a column must
  individually meet `similarity_threshold` (default 0.95, strict per-column
  gating, not a region-average) to count, and maximal contiguous runs of such
  columns at least `min_region_length` (default 18) long become
  `ConservedRegion`s, each with a majority-base consensus and an IUPAC
  ambiguity consensus (via a reverse lookup on `iupac.py`'s expansion table —
  covers 1-, 2-, 3-, and 4-way ambiguity). A region is a *candidate* region,
  not a primer-binding site — this stage does not generate primers. Finding
  zero regions is a warning, not a failure (the user may want to lower the
  threshold and rerun, not get a hard crash).

- **Stage 06 — candidate generation** (`cress_primer.stages.candidate_generation`)
  — generates forward (consensus substring) and reverse
  (`iupac.reverse_complement`) `PrimerCandidate`s by sliding a window across
  Stage 05's conserved-region consensus, for every length in
  `[primer.min_length, primer.max_length]` (or just `primer.fixed_length` if
  set) — proposed from the consensus only, not yet evaluated against
  individual sequences (Stage 07's job). For circular topology, window
  scanning uses a doubled/wrapped view of region membership and consensus so
  a candidate can start near the end of the alignment and wrap to the start,
  using the existing `CircularInterval` as its `binding_interval` — this
  correctly proposes a primer spanning what Stage 05 saw as two separate
  regions only because it scanned linearly from column 0, while still
  correctly rejecting a window that would wrap into columns that aren't
  actually part of any conserved region. Linear topology never wraps.
  `PrimerCandidate` gained a `source_region_ids` field (usually one entry,
  two for an origin-spanning candidate) to track this provenance. Zero
  candidates is a warning, not a failure.

  **Degenerate primer support** (`--allow-degenerate`/`--max-degeneracy`) is
  additive here, not a separate stage: when enabled, every valid window
  *additionally* gets a degenerate candidate pair built from the IUPAC
  consensus (`iupac.calculate_degeneracy`/`expand_degenerate_sequence`) —
  only when it's genuinely ambiguous (degeneracy > 1) and within
  `max_degeneracy`; the concrete candidate for that same window is always
  still generated too. Concrete variants are only ever expanded for a window
  whose (cheap, integer) degeneracy already passed the bound, so a highly
  degenerate window is rejected (and counted in the report) before any
  string explosion, never after. `PrimerCandidate` gained `concrete_variants`
  to retain both representations, per plan.

- **Candidate selection** (`cress_primer.stages.candidate_selection`, not a numbered
  ARCHITECTURE.md stage — sits between Stage 06 and Stage 07, added after Milestone
  18 real-data validation) — a real 116-genome run produced 2,128 candidates/strand
  from Stage 06 alone, which Stage 08 turned into 204,737 pairs: an unusable volume
  and (via Stage 09) an OOM. This stage scores every candidate on purely intrinsic,
  isolate-independent properties (Tm/GC closeness to the configured optimum,
  hairpin/homodimer risk, source-region conservation — `SelectionConfig`) and keeps
  only the top `max_forward_candidates`/`max_reverse_candidates` per strand (default
  50/50) — mirrors how primer3 avoids the same blowup (score oligos cheaply first,
  only pair/specificity-test the survivors). Its output is registered under the
  artifact name `candidates`, deliberately shadowing Stage 06's own registration —
  every downstream stage already reads a generic `candidates` input and needed zero
  code changes to transparently operate on the filtered set instead.

- **Stage 07 — candidate evaluation** (`cress_primer.stages.candidate_evaluation`,
  `cress_primer.primers.thermodynamics`) — evaluates every Stage 06 candidate
  against every individually retained sequence's *actual* (gap-aware) content
  from Stage 03's alignment, not just the consensus it was proposed from: a
  candidate that only works on the consensus shows up here as low
  `coverage_fraction`/high mismatch counts, not as universally successful.
  Per-sequence: `binds`, `position` (rotated frame), `mismatch_count`,
  `three_prime_mismatch` (last 3 nt, not just the single last base, since
  Milestone 18 real-data validation), `mismatches` (position + both bases
  for every mismatch, added the same time, so Stage 10 can build suggested
  degenerate primer versions without redoing the comparison),
  `tm`/`gc`/`hairpin`/`homodimer`. Tm uses a
  documented GC%-based approximation (not nearest-neighbor thermodynamics);
  hairpin/homodimer use simple deterministic self-complementarity scans (not
  a full ΔG predictor) — both explicitly labeled as heuristics in code.
  Degenerate candidates: thermodynamics for a given (candidate, sequence)
  pair use whichever `concrete_variants` entry has the fewest mismatches
  against that sequence — an explicit, documented assumption, not a claim
  that degenerate-primer thermodynamics equal any one sequence's in general.
- **Stage 08 — pairing** (`cress_primer.stages.pairing`) — pairs forward/reverse
  candidates using orientation, product-size, Tm-difference
  (`pairing.max_tm_difference`, new config), primer-primer heterodimer risk,
  and per-sequence common-binding filters. All product geometry goes through
  `LinearInterval`/`CircularInterval` — a wrapping product is literally
  `CircularInterval(forward_start, reverse_end, alignment_length)`, no
  separate circular arithmetic. Scope note: only candidates whose own binding
  site doesn't itself wrap the origin are paired (the amplicon between two
  ordinarily-positioned primers crossing the origin is the actual
  "circular" requirement and is fully supported).
- **Stage 09 — product prediction** (`cress_primer.stages.product_prediction`)
  — predicts the product independently for every retained sequence using
  that sequence's *own* rotated-frame primer positions and rotated_length
  (from Stage 04), not the alignment-frame estimate from pairing — so a
  pair's product size, or even whether it forms a sensible product at all,
  can genuinely differ per sequence (indels shift things). Status per
  (pair, sequence): `predicted`, `mismatch_warning`, `primer_missing`, or
  `orientation_invalid`. Reports `full_coverage` per pair and, separately,
  `excluded_sequence_count` (Stage 01) so a pair or a whole run can't quietly
  look complete while skipping sequences.
- **Ranking** (`cress_primer.stages.ranking`, not a numbered ARCHITECTURE.md
  stage — a cross-cutting enrichment on Stage 08's pairs, same pattern as
  degenerate support in Stage 06) — a transparent composite score per pair:
  `coverage_score`, `conservation_score`, `thermo_score`, `specificity_score`,
  `product_score` (positive, weighted) minus `degeneracy_penalty`,
  `mismatch_penalty`, and (added after Milestone 18 real-data validation)
  `three_prime_penalty` — uses Stage 07's `three_prime_mismatch_count`
  aggregate, which existed but went unused in ranking until this addition; kept
  separate from the blunter whole-primer `mismatch_penalty` since a 3'
  mismatch disproportionately blocks extension rather than just proportionally
  weakening binding. Every component is persisted, not just the final
  number, and every weight lives in the new `AnalysisConfig.ranking`
  (`RankingConfig`), not hard-coded. The sorted output is truncated to
  `ranking.max_final_pairs` (default 15, `None`/CLI `0` = unlimited) — the
  untruncated count is preserved as `pair_count_before_cap`.

- **Stage 10 — reporting and visualization** (`cress_primer.stages.reporting`,
  `cress_primer.visualization.circular`/`.linear`, `cress_primer.io.tables`)
  — the final deliverable: `report.html`, `report.json`, `primers.csv`,
  `primers.fasta`, `map.svg`, and `map.png` (rasterized from the SVG via
  ImageMagick's `convert` if it's on `PATH`; skipped with a warning,
  not a failure, if it isn't — same graceful-degradation pattern as MAFFT).
  The exclusions section is placed *first* in the HTML report with equal
  visual prominence to the primer results, per the plan's explicit
  requirement. The HTML pairs table shows only the top 10 by rank (with a
  note pointing to `primers.csv` for the full list) — CSV/JSON stay complete.
  This was a real bug caught during testing: an earlier version rendered
  every pair into the HTML table unconditionally, producing a 6.9MB page
  with ~39,000 rows at realistic candidate-pool scale.

  **Added after Milestone 18 real-data validation**, over the (now small,
  ranking-capped) final pair set: `isolate_matches.csv` and `report.json`'s
  `isolate_matches` — one row per final pair per retained isolate, showing
  binding/mismatch/3'-mismatch status. And a suggested IUPAC-degenerate
  alternate primer version for any primer that doesn't perfectly match every
  isolate, generated only when covering the mismatches needs at most
  `primer.max_degenerate_positions` ambiguous positions (omitted, not
  truncated, if it would need more).

  **Performance note from the same testing pass**: Stage 08's naive
  O(forward × reverse) pairing scan was empirically confirmed too slow at
  realistic scale (~1,000 candidates/strand took minutes). It now pre-sorts
  reverse candidates by position and uses `bisect` to narrow the search to a
  provably-safe (never pair-excluding) window per forward candidate, and
  precomputes reverse-complement k-mer sets once per candidate instead of
  once per comparison — down to low single-digit seconds for the same input.

- **CLI** (`cress_primer.cli`, installed as the `cress-primer` console script) —
  `cress-primer run --input in.fasta --outdir run1 [--topology ...]
  [--rotated] [--rotation-mode {anchor,repeat-trim}] [--nonanucleotide ...]
  [--repeat-length N] [--similarity-threshold F] [--primer-length N]
  [--allow-degenerate --max-degeneracy N --max-degenerate-positions N]
  [--max-forward-candidates N] [--max-reverse-candidates N]
  [--max-final-pairs N] [--resume] [--acknowledge-review]`
  runs the full 00-10 + candidate-selection + ranking pipeline; `cress-primer inspect <rundir>`
  prints each stage's status/warnings/errors from `manifest.json`. Refuses to
  run into an existing `manifest.json` without `--resume` (avoids silently
  conflating two runs in one directory). If Stage 02 rotation QC leaves the
  run `awaiting_review`, `run` prints where to look and pauses (exit 0, not
  an error) rather than silently guessing; rerunning with `--resume
  --acknowledge-review` picks it back up. Individual stage subcommands
  (`validate`, `rotate`, `align`, `report`) are deliberately deferred, per
  plan.

All milestones through the CLI are now implemented end to end.

## Setup

```
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

This installs the `cress-primer` console script (`cress-primer run ...` / `cress-primer inspect ...`).

Stage 03 (alignment) requires `mafft` on `PATH` at runtime; its tests are skipped automatically if it
isn't installed. Stage 10 (reporting) rasterizes its SVG map to PNG via ImageMagick's `convert`, also on
`PATH` — if it's missing, PNG generation is skipped with a warning (not a failure).

## Tests

```
pytest
```
