from __future__ import annotations

from cress_primer.rotation.base import AnchorStrategy, RotationOutcome

_EXCLUSION_REASON = "repeat_overlap_mismatch"


class RepeatTrimStrategy(AnchorStrategy):
    """Trims an explicit overlapping repeat from assembler-style circular output.

    Compares the first `repeat_length` bases against the last `repeat_length`
    bases; if they agree closely enough, the duplicated tail is trimmed and the
    remainder is treated as already rotated (offset 0 in the trimmed frame,
    ARCHITECTURE.md Stage 01). Otherwise the sequence is excluded — a mismatched
    overlap is never blindly trimmed.
    """

    mode = "repeat-trim"

    def __init__(self, repeat_length: int, min_overlap_identity: float):
        self.repeat_length = repeat_length
        self.min_overlap_identity = min_overlap_identity

    def resolve(self, sequence_id: str, sequence: str) -> RotationOutcome:
        n = self.repeat_length
        length = len(sequence)

        if length < 2 * n:
            return RotationOutcome(
                retained=False,
                exclusion_reason=_EXCLUSION_REASON,
                exclusion_detail=(
                    f"sequence length {length} is too short for repeat_length={n} "
                    "(head and tail windows would overlap)"
                ),
                evidence={"repeat_length": n, "sequence_length": length},
            )

        head = sequence[:n]
        tail = sequence[-n:]
        identity = sum(1 for a, b in zip(head, tail) if a == b) / n

        evidence = {
            "repeat_length": n,
            "overlap_identity": identity,
            "min_overlap_identity": self.min_overlap_identity,
        }

        if identity < self.min_overlap_identity:
            return RotationOutcome(
                retained=False,
                exclusion_reason=_EXCLUSION_REASON,
                exclusion_detail=(
                    f"overlap identity {identity:.3f} below min_overlap_identity "
                    f"{self.min_overlap_identity:.3f}"
                ),
                evidence=evidence,
            )

        return RotationOutcome(
            retained=True,
            offset=0,
            rotated_sequence=sequence[:-n],
            evidence=evidence,
        )
