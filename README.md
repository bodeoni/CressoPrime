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

Not yet implemented: the pipeline engine, stages, CLI, alignment, primer
generation/evaluation, or reporting.

## Setup

```
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Tests

```
pytest
```
