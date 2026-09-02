from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Alignment:
    """A multiple sequence alignment: every sequence padded to the same length
    with gap characters ('-'). Sequence order is preserved from construction."""

    aligned_sequences: dict[str, str]

    def __post_init__(self) -> None:
        if not self.aligned_sequences:
            raise ValueError("Alignment must contain at least one sequence")
        lengths = {len(seq) for seq in self.aligned_sequences.values()}
        if len(lengths) > 1:
            raise ValueError(
                f"all aligned sequences must have the same length, got lengths {sorted(lengths)}"
            )

    @property
    def length(self) -> int:
        return len(next(iter(self.aligned_sequences.values())))

    @property
    def sequence_ids(self) -> tuple[str, ...]:
        return tuple(self.aligned_sequences.keys())

    def column(self, index: int) -> str:
        return "".join(seq[index] for seq in self.aligned_sequences.values())
