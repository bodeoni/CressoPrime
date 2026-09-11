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
    min_region_length: int = 18  # matches the default minimum primer length

    def __post_init__(self) -> None:
        if not (0.0 < self.similarity_threshold <= 1.0):
            raise ValueError(
                f"similarity_threshold must be in (0, 1], got {self.similarity_threshold}"
            )
        if self.min_region_length <= 0:
            raise ValueError(f"min_region_length must be > 0, got {self.min_region_length}")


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
    # Caps the number of ambiguous IUPAC positions a suggested degenerate
    # primer variant may introduce -- a primer with 4 degenerate positions is
    # hard to synthesize/interpret even if only mildly ambiguous overall.
    # primer3 designs concrete primers only, so this is used solely by
    # reporting's post-hoc suggested-alternate-primer-version feature, not by
    # design itself.
    max_degenerate_positions: int = 3
    # Required count of G/C bases at the primer's 3' end (0 = off, matching
    # primer3's own default) -- maps straight to PRIMER_GC_CLAMP. A stronger
    # 3' anneal reduces mispriming; some labs require it, most don't, hence
    # opt-in rather than a default-on constraint.
    gc_clamp: int = 0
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
        if self.max_degenerate_positions < 1:
            raise ValueError(
                f"max_degenerate_positions must be >= 1, got {self.max_degenerate_positions}"
            )
        if self.gc_clamp < 0:
            raise ValueError(f"gc_clamp must be >= 0, got {self.gc_clamp}")

    @property
    def effective_length_range(self) -> tuple[int, int]:
        if self.fixed_length is not None:
            return (self.fixed_length, self.fixed_length)
        return (self.min_length, self.max_length)


@dataclass(frozen=True)
class PairingConfig:
    product_size_min: int = 100
    product_size_max: int = 1000
    max_tm_difference: float = 5.0  # common PCR design guideline: keep primer Tms within ~5C

    def __post_init__(self) -> None:
        if self.product_size_min <= 0:
            raise ValueError(f"product_size_min must be > 0, got {self.product_size_min}")
        if self.product_size_min > self.product_size_max:
            raise ValueError(
                f"product_size_min ({self.product_size_min}) must be <= "
                f"product_size_max ({self.product_size_max})"
            )
        if self.max_tm_difference < 0:
            raise ValueError(f"max_tm_difference must be >= 0, got {self.max_tm_difference}")


@dataclass(frozen=True)
class Primer3Config:
    """Config for the primer3-backed design stage. primer3 is called once per
    geometrically-compatible pair of conserved regions (not once globally),
    each call capped at `num_return_per_region_pair` -- this keeps every
    conserved region represented in the candidate pool instead of letting one
    region's primer3-penalty-optimal pair crowd out every other region the
    way a single global PRIMER_NUM_RETURN would (primer3 only ever sees one
    consensus template, so it can't know which region will actually perform
    best across isolates -- that judgment stays downstream, in ranking).
    """

    num_return_per_region_pair: int = 5

    def __post_init__(self) -> None:
        if self.num_return_per_region_pair < 1:
            raise ValueError(
                f"num_return_per_region_pair must be >= 1, got {self.num_return_per_region_pair}"
            )


@dataclass(frozen=True)
class RotationQCConfig:
    prefix_length: int = 20
    high_exclusion_fraction_threshold: float = 0.20  # fraction in [0, 1]
    max_variant_hamming_distance: int = 2

    def __post_init__(self) -> None:
        if self.prefix_length <= 0:
            raise ValueError(f"prefix_length must be > 0, got {self.prefix_length}")
        if not (0.0 <= self.high_exclusion_fraction_threshold <= 1.0):
            raise ValueError(
                "high_exclusion_fraction_threshold must be in [0, 1], got "
                f"{self.high_exclusion_fraction_threshold}"
            )
        if self.max_variant_hamming_distance < 0:
            raise ValueError(
                "max_variant_hamming_distance must be >= 0, got "
                f"{self.max_variant_hamming_distance}"
            )


@dataclass(frozen=True)
class RankingConfig:
    """Weights for the transparent pair-ranking penalty, following primer3's
    own convention: a sum of penalties, lower is better -- not a clamped
    weighted average. `primer3_pair_penalty` (captured verbatim from primer3
    at design time, real nearest-neighbor thermodynamics) is used as-is and
    isn't reweighted here. The weights below scale CressoPrime's own
    multi-isolate-specific penalty terms on top of it -- primer3 only ever
    sees one consensus template, so it has no equivalent of "coverage across
    116 isolates" or "conservation of the source region"; that judgment is
    entirely this tool's own addition.
    """

    coverage_penalty_weight: float = 1.0
    conservation_penalty_weight: float = 1.0
    mismatch_penalty_weight: float = 1.0
    # Separate from mismatch_penalty_weight -- a 3' mismatch disproportionately
    # blocks extension, not just a proportional reduction in binding affinity
    # like an internal mismatch, so it gets its own penalty on top.
    three_prime_penalty_weight: float = 1.0
    # Final output cap after ranking -- None means unlimited (report every
    # pair that survived design). Keeps the reported/exported set to a
    # genuinely usable shortlist by default; the raw ranked pool before this
    # cap is still recorded (see `pair_count_before_cap` in rankings.json).
    max_final_pairs: int | None = 15

    def __post_init__(self) -> None:
        for f in fields(self):
            if f.name == "max_final_pairs":
                continue
            value = getattr(self, f.name)
            if value < 0:
                raise ValueError(f"{f.name} must be >= 0, got {value}")
        if self.max_final_pairs is not None and self.max_final_pairs < 1:
            raise ValueError(f"max_final_pairs must be >= 1 or None, got {self.max_final_pairs}")


@dataclass(frozen=True)
class AnalysisConfig:
    topology: Topology = Topology.CIRCULAR
    rotated_input: bool = False
    rotation: RotationConfig = field(default_factory=RotationConfig)
    rotation_qc: RotationQCConfig = field(default_factory=RotationQCConfig)
    conservation: ConservationConfig = field(default_factory=ConservationConfig)
    primer: PrimerConfig = field(default_factory=PrimerConfig)
    primer3: Primer3Config = field(default_factory=Primer3Config)
    pairing: PairingConfig = field(default_factory=PairingConfig)
    ranking: RankingConfig = field(default_factory=RankingConfig)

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
        if "primer3" in data:
            data["primer3"] = Primer3Config(**data["primer3"])
        if "pairing" in data:
            data["pairing"] = PairingConfig(**data["pairing"])
        if "ranking" in data:
            data["ranking"] = RankingConfig(**data["ranking"])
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
