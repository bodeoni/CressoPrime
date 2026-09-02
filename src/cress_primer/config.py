from __future__ import annotations

import json
from dataclasses import dataclass, field, fields, is_dataclass
from enum import Enum

import yaml

from cress_primer.iupac import IUPAC_NUCLEOTIDE_CHARS
from cress_primer.models.sequence import Topology

DEFAULT_NONANUCLEOTIDE = "TAATATTAC"


class RotationMode(str, Enum):
    ANCHOR = "anchor"
    REPEAT_TRIM = "repeat-trim"


@dataclass(frozen=True)
class AnchorConfig:
    nonanucleotide: str = DEFAULT_NONANUCLEOTIDE
    search_length: int | None = None  # None = search the entire sequence
    expected_position: int = 0  # where a resolved anchor is rotated to

    def __post_init__(self) -> None:
        if not self.nonanucleotide:
            raise ValueError("nonanucleotide must be non-empty")
        normalized = self.nonanucleotide.upper()
        invalid = set(normalized) - IUPAC_NUCLEOTIDE_CHARS
        if invalid:
            raise ValueError(
                f"nonanucleotide contains invalid IUPAC nucleotide characters: {sorted(invalid)}"
            )
        object.__setattr__(self, "nonanucleotide", normalized)
        if self.search_length is not None and self.search_length <= 0:
            raise ValueError(f"search_length must be > 0, got {self.search_length}")
        if self.expected_position < 0:
            raise ValueError(f"expected_position must be >= 0, got {self.expected_position}")


@dataclass(frozen=True)
class RepeatTrimConfig:
    repeat_length: int | None = None  # required by the user when mode = repeat-trim
    min_overlap_identity: float = 0.9  # fraction in [0, 1]

    def __post_init__(self) -> None:
        if self.repeat_length is not None and self.repeat_length <= 0:
            raise ValueError(f"repeat_length must be > 0, got {self.repeat_length}")
        if not (0.0 <= self.min_overlap_identity <= 1.0):
            raise ValueError(
                f"min_overlap_identity must be in [0, 1], got {self.min_overlap_identity}"
            )


@dataclass(frozen=True)
class RotationConfig:
    mode: RotationMode = RotationMode.ANCHOR
    anchor: AnchorConfig = field(default_factory=AnchorConfig)
    repeat_trim: RepeatTrimConfig = field(default_factory=RepeatTrimConfig)

    def __post_init__(self) -> None:
        if self.mode == RotationMode.REPEAT_TRIM and self.repeat_trim.repeat_length is None:
            raise ValueError("rotation.repeat_trim.repeat_length is required when mode=repeat-trim")


@dataclass(frozen=True)
class ConservationConfig:
    similarity_threshold: float = 0.95

    def __post_init__(self) -> None:
        if not (0.0 < self.similarity_threshold <= 1.0):
            raise ValueError(
                f"similarity_threshold must be in (0, 1], got {self.similarity_threshold}"
            )


@dataclass(frozen=True)
class TmConstraints:
    min_tm: float = 55.0
    max_tm: float = 65.0
    optimal_tm: float = 60.0

    def __post_init__(self) -> None:
        if self.min_tm > self.max_tm:
            raise ValueError(f"min_tm ({self.min_tm}) must be <= max_tm ({self.max_tm})")
        if not (self.min_tm <= self.optimal_tm <= self.max_tm):
            raise ValueError(
                f"optimal_tm ({self.optimal_tm}) must be within [min_tm, max_tm]"
            )


@dataclass(frozen=True)
class GcConstraints:
    min_gc_percent: float = 40.0
    max_gc_percent: float = 60.0

    def __post_init__(self) -> None:
        if not (0.0 <= self.min_gc_percent <= self.max_gc_percent <= 100.0):
            raise ValueError(
                f"invalid GC constraints: min_gc_percent={self.min_gc_percent}, "
                f"max_gc_percent={self.max_gc_percent}"
            )


@dataclass(frozen=True)
class PrimerConfig:
    min_length: int = 18
    max_length: int = 22
    fixed_length: int | None = None
    allow_degenerate: bool = False
    max_degeneracy: int = 4
    tm_constraints: TmConstraints = field(default_factory=TmConstraints)
    gc_constraints: GcConstraints = field(default_factory=GcConstraints)

    def __post_init__(self) -> None:
        if self.fixed_length is not None:
            if self.fixed_length <= 0:
                raise ValueError(f"fixed_length must be > 0, got {self.fixed_length}")
        else:
            if self.min_length <= 0 or self.max_length <= 0:
                raise ValueError("min_length and max_length must be > 0")
            if self.min_length > self.max_length:
                raise ValueError(
                    f"min_length ({self.min_length}) must be <= max_length ({self.max_length})"
                )
        if self.max_degeneracy < 1:
            raise ValueError(f"max_degeneracy must be >= 1, got {self.max_degeneracy}")

    @property
    def effective_length_range(self) -> tuple[int, int]:
        if self.fixed_length is not None:
            return (self.fixed_length, self.fixed_length)
        return (self.min_length, self.max_length)


@dataclass(frozen=True)
class PairingConfig:
    product_size_min: int = 100
    product_size_max: int = 1000

    def __post_init__(self) -> None:
        if self.product_size_min <= 0:
            raise ValueError(f"product_size_min must be > 0, got {self.product_size_min}")
        if self.product_size_min > self.product_size_max:
            raise ValueError(
                f"product_size_min ({self.product_size_min}) must be <= "
                f"product_size_max ({self.product_size_max})"
            )


@dataclass(frozen=True)
class RotationQCConfig:
    prefix_length: int = 20
    high_exclusion_fraction_threshold: float = 0.20  # fraction in [0, 1]

    def __post_init__(self) -> None:
        if self.prefix_length <= 0:
            raise ValueError(f"prefix_length must be > 0, got {self.prefix_length}")
        if not (0.0 <= self.high_exclusion_fraction_threshold <= 1.0):
            raise ValueError(
                "high_exclusion_fraction_threshold must be in [0, 1], got "
                f"{self.high_exclusion_fraction_threshold}"
            )


@dataclass(frozen=True)
class AnalysisConfig:
    topology: Topology = Topology.CIRCULAR
    rotated_input: bool = False
    rotation: RotationConfig = field(default_factory=RotationConfig)
    rotation_qc: RotationQCConfig = field(default_factory=RotationQCConfig)
    conservation: ConservationConfig = field(default_factory=ConservationConfig)
    primer: PrimerConfig = field(default_factory=PrimerConfig)
    pairing: PairingConfig = field(default_factory=PairingConfig)

    def __post_init__(self) -> None:
        if self.rotated_input and self.topology == Topology.LINEAR:
            raise ValueError(
                "rotated_input=True is meaningless for topology=linear "
                "(rotation is disabled entirely for linear input)"
            )

    def to_dict(self) -> dict:
        return _to_serializable(self)

    @classmethod
    def from_dict(cls, data: dict) -> "AnalysisConfig":
        data = dict(data)
        if "topology" in data:
            data["topology"] = Topology(data["topology"])
        if "rotation" in data:
            rot = dict(data["rotation"])
            if "mode" in rot:
                rot["mode"] = RotationMode(rot["mode"])
            if "anchor" in rot:
                rot["anchor"] = AnchorConfig(**rot["anchor"])
            if "repeat_trim" in rot:
                rot["repeat_trim"] = RepeatTrimConfig(**rot["repeat_trim"])
            data["rotation"] = RotationConfig(**rot)
        if "rotation_qc" in data:
            data["rotation_qc"] = RotationQCConfig(**data["rotation_qc"])
        if "conservation" in data:
            data["conservation"] = ConservationConfig(**data["conservation"])
        if "primer" in data:
            primer = dict(data["primer"])
            if "tm_constraints" in primer:
                primer["tm_constraints"] = TmConstraints(**primer["tm_constraints"])
            if "gc_constraints" in primer:
                primer["gc_constraints"] = GcConstraints(**primer["gc_constraints"])
            data["primer"] = PrimerConfig(**primer)
        if "pairing" in data:
            data["pairing"] = PairingConfig(**data["pairing"])
        return cls(**data)

    def to_yaml(self) -> str:
        return yaml.safe_dump(self.to_dict(), sort_keys=False)

    @classmethod
    def from_yaml(cls, text: str) -> "AnalysisConfig":
        return cls.from_dict(yaml.safe_load(text))

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), indent=2)

    @classmethod
    def from_json(cls, text: str) -> "AnalysisConfig":
        return cls.from_dict(json.loads(text))


def _to_serializable(obj):
    if is_dataclass(obj):
        return {f.name: _to_serializable(getattr(obj, f.name)) for f in fields(obj)}
    if isinstance(obj, Enum):
        return obj.value
    return obj
