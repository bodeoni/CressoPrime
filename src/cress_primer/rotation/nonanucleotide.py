from __future__ import annotations

import re

from cress_primer.iupac import IUPAC_DNA_EXPANSIONS, IUPAC_NUCLEOTIDE_CHARS
from cress_primer.models.anchors import Anchor, AnchorStatus
from cress_primer.rotation.base import AnchorStrategy, RotationOutcome


def _compile_degenerate_pattern(motif: str) -> re.Pattern[str]:
    """Build an overlap-aware regex from an IUPAC-degenerate motif.

    Each ambiguity code expands to a character class (e.g. Y -> [CT]); a
    zero-width lookahead wrapping the whole pattern lets finditer() report
    every overlapping occurrence instead of consuming matched text.
    """
    parts = []
    for base in motif:
        expansion = IUPAC_DNA_EXPANSIONS[base]
        parts.append(expansion if len(expansion) == 1 else f"[{expansion}]")
    return re.compile("(?=" + "".join(parts) + ")")


def _find_all_occurrences(sequence: str, pattern: re.Pattern[str]) -> list[int]:
    """All (possibly overlapping) start positions matching a degenerate motif.

    Overlap is intentionally allowed: missing a genuine second occurrence would
    wrongly call a sequence UNIQUE, and this is a conservative-by-design search
    (ARCHITECTURE.md 2.7) where finding one extra candidate is the safe failure
    mode, not finding one too few.
    """
    return [m.start() for m in pattern.finditer(sequence)]


class NonanucleotideAnchorStrategy(AnchorStrategy):
    """IUPAC-degenerate nonanucleotide search on the forward strand only.

    Design decisions (ARCHITECTURE.md 4, Stage 01):
    - CRESS assemblies are conventionally deposited with the motif on the
      strand as given, so v1 searches only the forward strand — not its
      reverse complement.
    - The motif may contain IUPAC ambiguity codes (e.g. `TAATAYTAC`), each
      expanded to the set of bases it represents (like seqkit's degenerate
      matching) — not free-form regex, and not mismatch-tolerant fuzzy
      matching. A sequence that still doesn't resolve to a single confident
      match is excluded, never guessed at.
    """

    mode = "anchor"

    def __init__(
        self, nonanucleotide: str, search_length: int | None = None, expected_position: int = 0
    ):
        invalid = set(nonanucleotide.upper()) - IUPAC_NUCLEOTIDE_CHARS
        if invalid:
            raise ValueError(
                f"nonanucleotide contains invalid IUPAC nucleotide characters: {sorted(invalid)}"
            )
        self.nonanucleotide = nonanucleotide.upper()
        self.search_length = search_length
        self.expected_position = expected_position
        self._pattern = _compile_degenerate_pattern(self.nonanucleotide)

    def locate(self, sequence_id: str, sequence: str) -> Anchor:
        window = sequence if self.search_length is None else sequence[: self.search_length]
        positions = _find_all_occurrences(window, self._pattern)

        if not positions:
            return Anchor(
                sequence_id=sequence_id, motif=self.nonanucleotide, status=AnchorStatus.NOT_FOUND
            )
        if len(positions) > 1:
            return Anchor(
                sequence_id=sequence_id,
                motif=self.nonanucleotide,
                status=AnchorStatus.MULTIPLE_CANDIDATES,
                strand="forward",
                candidate_positions=tuple(positions),
            )
        return Anchor(
            sequence_id=sequence_id,
            motif=self.nonanucleotide,
            status=AnchorStatus.UNIQUE,
            position=positions[0],
            strand="forward",
        )

    def resolve(self, sequence_id: str, sequence: str) -> RotationOutcome:
        anchor = self.locate(sequence_id, sequence)

        if anchor.status == AnchorStatus.NOT_FOUND:
            return RotationOutcome(
                anchor=anchor,
                retained=False,
                exclusion_reason="anchor_not_found",
                exclusion_detail=f"nonanucleotide {self.nonanucleotide!r} not found",
            )
        if anchor.status == AnchorStatus.MULTIPLE_CANDIDATES:
            return RotationOutcome(
                anchor=anchor,
                retained=False,
                exclusion_reason="anchor_multiple_candidates",
                exclusion_detail=(
                    f"nonanucleotide {self.nonanucleotide!r} found at "
                    f"{len(anchor.candidate_positions)} positions: {list(anchor.candidate_positions)}"
                ),
            )

        length = len(sequence)
        offset = (anchor.position - self.expected_position) % length
        rotated_sequence = sequence[offset:] + sequence[:offset]
        return RotationOutcome(
            anchor=anchor, retained=True, offset=offset, rotated_sequence=rotated_sequence
        )
