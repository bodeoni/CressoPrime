from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class PrimerEvaluation:
    """A single (candidate, retained sequence) evaluation record
    (ARCHITECTURE.md Stage 07). A candidate that only works on the consensus
    but not on actual sequences must show that here, per-sequence, not be
    reported as universally successful.
    """

    candidate_id: str
    sequence_id: str
    binds: bool
    coverage: float  # fraction of the binding window with a real (non-gap) base for this sequence
    position: int | None = None  # rotated-frame start position, only when binds
    mismatch_count: int | None = None
    three_prime_mismatch: bool | None = None  # any mismatch in the last 3 nt (3' end)
    tm: float | None = None
    gc: float | None = None
    hairpin: bool | None = None
    homodimer: bool | None = None
    # (primer-relative position, primer base, this sequence's actual base) for
    # every mismatching position -- base identity, not just a count, so a
    # suggested degenerate primer version can be built from it later (Stage 10).
    mismatches: tuple[tuple[int, str, str], ...] = ()

    def __post_init__(self) -> None:
        if not self.candidate_id:
            raise ValueError("PrimerEvaluation.candidate_id must be non-empty")
        if not self.sequence_id:
            raise ValueError("PrimerEvaluation.sequence_id must be non-empty")
        if not (0.0 <= self.coverage <= 1.0):
            raise ValueError(f"coverage must be in [0, 1], got {self.coverage}")
        if self.binds:
            missing = [
                name
                for name, value in (
                    ("position", self.position),
                    ("mismatch_count", self.mismatch_count),
                    ("three_prime_mismatch", self.three_prime_mismatch),
                    ("tm", self.tm),
                    ("gc", self.gc),
                    ("hairpin", self.hairpin),
                    ("homodimer", self.homodimer),
                )
                if value is None
            ]
            if missing:
                raise ValueError(f"a binding PrimerEvaluation must include: {', '.join(missing)}")
        if self.mismatch_count is not None and self.mismatch_count < 0:
            raise ValueError(f"mismatch_count must be >= 0, got {self.mismatch_count}")
        if self.mismatch_count is not None and len(self.mismatches) != self.mismatch_count:
            raise ValueError(
                f"mismatches must have exactly mismatch_count ({self.mismatch_count}) entries, "
                f"got {len(self.mismatches)}"
            )
