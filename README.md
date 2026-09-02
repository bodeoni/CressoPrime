# CRESS Primer

CLI-first pipeline for designing PCR primers from circular or linear nucleotide
FASTA sequences, built for CRESS-DNA virus genomes but usable for ordinary
linear fragments, genes, and CDSs too.

## Status

Early development. Implemented so far:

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

Not yet implemented: conservation, primer generation/evaluation, pairing,
reporting, the CLI.

## Setup

```
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

Stage 03 (alignment) also requires `mafft` on `PATH` at runtime; its tests are
skipped automatically if it isn't installed.

## Tests

```
pytest
```
