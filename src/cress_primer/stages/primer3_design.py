from __future__ import annotations

import json
from typing import Any

from cress_primer.artifacts import Artifact
from cress_primer.config import AnalysisConfig
from cress_primer.manifest import StageStatus
from cress_primer.models.coordinates import CoordinateSpace, LinearInterval
from cress_primer.models.primers import PrimerCandidate
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import Stage, StageContext, StageResult
from cress_primer.primer3.wrapper import Primer3NotFoundError, primer3_version, run_primer3

_PRIMER3_NUMERIC_FIELDS = (
    "TM",
    "GC_PERCENT",
    "HAIRPIN_TH",
    "SELF_ANY_TH",
    "SELF_END_TH",
    "END_STABILITY",
)


class Primer3DesignStage(Stage):
    """Designs primer candidates and pairs together via primer3_core, one
    subprocess call per geometrically-compatible pair of conserved regions
    (including a region paired with itself, for short products entirely
    inside one region) -- replacing what used to be three separate stages
    (candidate generation, an intrinsic-score candidate filter, and
    exhaustive forward x reverse pairing).

    primer3's SEQUENCE_PRIMER_PAIR_OK_REGION_LIST constrains each call to
    place its left/forward primer only inside region A and its right/reverse
    primer only inside region B, so every returned pair already satisfies
    "each primer's own binding site must be conserved" by construction. Each
    call is capped at `primer3.num_return_per_region_pair` results so every
    conserved region gets a chance to be represented in the candidate pool,
    rather than one call across all regions where primer3's single-template
    penalty could crowd out regions that would actually perform better
    across isolates -- primer3 never sees more than the one consensus
    template; that judgment stays downstream, in ranking.

    Circular-topology origin-spanning pairs (forward primer late in the
    sequence, reverse primer early) are handled per-call: the template for
    that one call is built starting exactly at the forward region and
    wrapping through position 0 to the reverse region's end, rather than one
    globally-extended template -- each call already knows exactly which two
    regions are involved, so there's no need to extend the whole genome.

    Writes `candidates` (deduplicated across all calls, by strand + binding
    interval) and `primer3_pairs` (forward_id/reverse_id associations with
    primer3's own pair penalty). This is deliberately *not* the final `pairs`
    artifact -- the pairing stage still applies a Tm-difference filter using
    real per-isolate Tm from candidate_evaluation, which hasn't run yet at
    this point in the pipeline.
    """

    name = "primer3_design"
    version = "1"
    relevant_config_keys = (
        "topology",
        "primer.min_length",
        "primer.max_length",
        "primer.fixed_length",
        "primer.gc_clamp",
        "primer.tm_constraints",
        "primer.gc_constraints",
        "pairing.product_size_min",
        "pairing.product_size_max",
        "primer3.num_return_per_region_pair",
    )

    def relevant_parameters(self, config: AnalysisConfig) -> dict[str, Any]:
        params = super().relevant_parameters(config)
        try:
            params["primer3_version"] = primer3_version()
        except Primer3NotFoundError:
            params["primer3_version"] = "unavailable"
        return params

    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult:
        conserved_regions_artifact = inputs.get("conserved_regions")
        if conserved_regions_artifact is None:
            return StageResult(
                status=StageStatus.FAILED,
                error="missing required input artifact 'conserved_regions' (from 05_conservation)",
            )

        try:
            primer3_version()  # raise a clear, specific error before we try to run anything
        except Primer3NotFoundError as exc:
            return StageResult(status=StageStatus.FAILED, error=str(exc))

        report = json.loads(conserved_regions_artifact.path.read_text())
        alignment_length = report["alignment_length"]
        full_consensus = report["full_consensus"]
        regions = report["regions"]

        config = context.config
        min_len, max_len = config.primer.effective_length_range
        topology = config.topology
        pmin, pmax = config.pairing.product_size_min, config.pairing.product_size_max
        num_return = config.primer3.num_return_per_region_pair

        global_args = _build_global_args(config.primer, min_len, max_len, pmin, pmax, num_return)
        calls = _find_region_pair_calls(regions, min_len, pmin, pmax, topology, alignment_length)

        raw_pair_records: list[tuple[dict[str, Any], dict[str, Any], dict[str, Any]]] = []
        p3_errors: list[str] = []

        for call in calls:
            template, f_region, r_region, wrap_info = _build_call_template(
                call, full_consensus, alignment_length
            )
            seq_id = f"{call['forward_region']['id']}_{call['reverse_region']['id']}"
            seq_args = {
                "SEQUENCE_ID": seq_id,
                "SEQUENCE_TEMPLATE": template,
                "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": (
                    f"{f_region[0]},{f_region[1]},{r_region[0]},{r_region[1]}"
                ),
            }
            result = run_primer3(seq_args, global_args)
            if "PRIMER_ERROR" in result.fields:
                p3_errors.append(f"{seq_id}: {result.fields['PRIMER_ERROR']}")
                continue

            pair_count = int(result.fields.get("PRIMER_PAIR_NUM_RETURNED", "0"))
            for i in range(pair_count):
                parsed = _parse_pair(result.fields, i, call, wrap_info, alignment_length)
                if parsed is not None:
                    raw_pair_records.append(parsed)

        candidates, pairs = _finalize(raw_pair_records)

        stage_dir = context.stage_dir(self.name)
        candidates_path = stage_dir / "candidates.json"
        candidates_path.write_text(
            json.dumps(
                {
                    "topology": topology.value,
                    "region_pair_call_count": len(calls),
                    "candidate_count": len(candidates),
                    "candidates": candidates,
                },
                indent=2,
            )
        )

        pairs_path = stage_dir / "primer3_pairs.json"
        pairs_path.write_text(json.dumps({"pair_count": len(pairs), "pairs": pairs}, indent=2))

        warnings: list[str] = []
        if not calls:
            warnings.append(
                "no pair of conserved regions is geometrically compatible with "
                f"pairing.product_size_min/max ({pmin}-{pmax}) -- consider widening the product "
                "size window or lowering conservation.similarity_threshold"
            )
        elif not candidates:
            warnings.append(
                "primer3 returned no primers for any conserved region pair -- see "
                "primer3_pairs.json's region_pair_call_count and consider relaxing "
                "primer.tm_constraints/gc_constraints/gc_clamp"
            )
        if p3_errors:
            warnings.append(f"{len(p3_errors)} primer3 call(s) reported an error: {'; '.join(p3_errors[:5])}")

        return StageResult(
            status=StageStatus.COMPLETED,
            outputs={"candidates": candidates_path, "primer3_pairs": pairs_path},
            warnings=warnings,
            summary=(
                f"primer3 designed {len(candidates)} candidate(s) / {len(pairs)} pair(s) "
                f"across {len(calls)} conserved region pair(s)"
            ),
        )


def _build_global_args(
    primer_cfg: Any, min_len: int, max_len: int, pmin: int, pmax: int, num_return: int
) -> dict[str, Any]:
    tm_c = primer_cfg.tm_constraints
    gc_c = primer_cfg.gc_constraints
    opt_size = primer_cfg.fixed_length or (min_len + max_len) // 2
    return {
        "PRIMER_TASK": "generic",
        "PRIMER_PICK_LEFT_PRIMER": 1,
        "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 0,
        "PRIMER_OPT_SIZE": opt_size,
        "PRIMER_MIN_SIZE": min_len,
        "PRIMER_MAX_SIZE": max_len,
        "PRIMER_OPT_TM": tm_c.optimal_tm,
        "PRIMER_MIN_TM": tm_c.min_tm,
        "PRIMER_MAX_TM": tm_c.max_tm,
        "PRIMER_MIN_GC": gc_c.min_gc_percent,
        "PRIMER_MAX_GC": gc_c.max_gc_percent,
        "PRIMER_GC_CLAMP": primer_cfg.gc_clamp,
        "PRIMER_PRODUCT_SIZE_RANGE": f"{pmin}-{pmax}",
        "PRIMER_NUM_RETURN": num_return,
    }


def _find_region_pair_calls(
    regions: list[dict[str, Any]], min_len: int, pmin: int, pmax: int, topology: Topology, alignment_length: int
) -> list[dict[str, Any]]:
    """Region pairs (A, B) worth actually calling primer3 for -- a cheap,
    deliberately loose prefilter (never wrongly excludes a possible
    combination; primer3 itself enforces the exact product-size range
    regardless, so an occasional unnecessary call is harmless).
    """
    calls: list[dict[str, Any]] = []
    for a in regions:
        a_start, a_end = a["alignment_start"], a["alignment_end"]
        if a_end - a_start < min_len:
            continue
        for b in regions:
            b_start, b_end = b["alignment_start"], b["alignment_end"]
            if b_end - b_start < min_len:
                continue

            if b_start >= a_start:
                max_product = b_end - a_start
                min_product = max(0, b_start - a_end)
                if max_product >= pmin and min_product <= pmax:
                    calls.append({"forward_region": a, "reverse_region": b, "wraps": False})

            if topology == Topology.CIRCULAR and a_start >= b_end:
                max_product = (alignment_length - a_start) + b_end
                if max_product >= pmin:
                    calls.append({"forward_region": a, "reverse_region": b, "wraps": True})
    return calls


def _build_call_template(
    call: dict[str, Any], full_consensus: str, alignment_length: int
) -> tuple[str, tuple[int, int], tuple[int, int], tuple[int, int] | None]:
    a, b = call["forward_region"], call["reverse_region"]
    if not call["wraps"]:
        f_region = (a["alignment_start"], a["alignment_end"] - a["alignment_start"])
        r_region = (b["alignment_start"], b["alignment_end"] - b["alignment_start"])
        return full_consensus, f_region, r_region, None

    a_start = a["alignment_start"]
    boundary = len(full_consensus) - a_start  # length of the "tail" segment taken from a_start onward
    template = full_consensus[a_start:] + full_consensus[: b["alignment_end"]]
    f_region = (0, a["alignment_end"] - a_start)
    r_region = (boundary + b["alignment_start"], b["alignment_end"] - b["alignment_start"])
    return template, f_region, r_region, (a_start, boundary)


def _unwrap_position(local_pos: int, wrap_info: tuple[int, int]) -> int:
    a_start, boundary = wrap_info
    return a_start + local_pos if local_pos < boundary else local_pos - boundary


def _parse_pair(
    fields: dict[str, str],
    i: int,
    call: dict[str, Any],
    wrap_info: tuple[int, int] | None,
    alignment_length: int,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]] | None:
    left_raw = fields.get(f"PRIMER_LEFT_{i}")
    right_raw = fields.get(f"PRIMER_RIGHT_{i}")
    if not left_raw or not right_raw:
        return None

    left_pos, left_len = (int(x) for x in left_raw.split(","))
    right_pos, right_len = (int(x) for x in right_raw.split(","))
    right_start_local = right_pos - right_len + 1
    right_end_local = right_pos + 1
    left_end_local = left_pos + left_len

    wraps = call["wraps"]
    if wraps:
        f_start, f_end = _unwrap_position(left_pos, wrap_info), _unwrap_position(left_end_local, wrap_info)
        r_start, r_end = _unwrap_position(right_start_local, wrap_info), _unwrap_position(right_end_local, wrap_info)
    else:
        f_start, f_end = left_pos, left_end_local
        r_start, r_end = right_start_local, right_end_local

    forward = _candidate_dict(
        "forward", f_start, f_end, fields[f"PRIMER_LEFT_{i}_SEQUENCE"], call["forward_region"]["id"], fields, i, "LEFT"
    )
    reverse = _candidate_dict(
        "reverse", r_start, r_end, fields[f"PRIMER_RIGHT_{i}_SEQUENCE"], call["reverse_region"]["id"], fields, i, "RIGHT"
    )

    amplicon_interval = (
        {"type": "circular", "start": f_start, "end": r_end, "sequence_length": alignment_length}
        if wraps
        else {"type": "linear", "start": f_start, "end": r_end}
    )
    pair = {
        "amplicon_interval": amplicon_interval,
        "wraps_origin": wraps,
        "product_length": int(fields[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]),
        "primer3_pair_penalty": float(fields[f"PRIMER_PAIR_{i}_PENALTY"]),
        "primer3_compl_any_th": float(fields.get(f"PRIMER_PAIR_{i}_COMPL_ANY_TH", 0.0)),
        "primer3_compl_end_th": float(fields.get(f"PRIMER_PAIR_{i}_COMPL_END_TH", 0.0)),
    }
    return forward, reverse, pair


def _candidate_dict(
    strand: str, start: int, end: int, sequence: str, region_id: str, fields: dict[str, str], i: int, side: str
) -> dict[str, Any]:
    candidate = {
        "strand": strand,
        "sequence": sequence,
        "binding_interval": {"type": "linear", "start": start, "end": end},
        "source_region_ids": (region_id,),
    }
    for name in _PRIMER3_NUMERIC_FIELDS:
        key = f"PRIMER_{side}_{i}_{name}"
        candidate[f"primer3_{name.lower()}"] = float(fields[key]) if key in fields else None
    return candidate


def _candidate_key(cand: dict[str, Any]) -> tuple[str, int, int]:
    return (cand["strand"], cand["binding_interval"]["start"], cand["binding_interval"]["end"])


def _finalize(
    raw_pair_records: list[tuple[dict[str, Any], dict[str, Any], dict[str, Any]]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    candidates_by_key: dict[tuple[str, int, int], dict[str, Any]] = {}
    for forward, reverse, _pair in raw_pair_records:
        for cand in (forward, reverse):
            key = _candidate_key(cand)
            existing = candidates_by_key.get(key)
            if existing is None:
                merged = dict(cand)
                merged["source_region_ids"] = set(cand["source_region_ids"])
                candidates_by_key[key] = merged
            else:
                existing["source_region_ids"].update(cand["source_region_ids"])

    forward_keys = sorted((k for k in candidates_by_key if k[0] == "forward"), key=lambda k: (k[1], k[2]))
    reverse_keys = sorted((k for k in candidates_by_key if k[0] == "reverse"), key=lambda k: (k[1], k[2]))

    final_id: dict[tuple[str, int, int], str] = {}
    candidates: list[dict[str, Any]] = []
    for idx, key in enumerate(forward_keys, start=1):
        final_id[key] = f"fwd_{idx}"
        candidates.append(_finalize_candidate(final_id[key], candidates_by_key[key]))
    for idx, key in enumerate(reverse_keys, start=1):
        final_id[key] = f"rev_{idx}"
        candidates.append(_finalize_candidate(final_id[key], candidates_by_key[key]))

    pairs_by_id: dict[tuple[str, str], dict[str, Any]] = {}
    for forward, reverse, pair in raw_pair_records:
        fid, rid = final_id[_candidate_key(forward)], final_id[_candidate_key(reverse)]
        key = (fid, rid)
        existing = pairs_by_id.get(key)
        if existing is None or pair["primer3_pair_penalty"] < existing["primer3_pair_penalty"]:
            merged = dict(pair)
            merged["forward_id"] = fid
            merged["reverse_id"] = rid
            pairs_by_id[key] = merged

    pairs: list[dict[str, Any]] = []
    for idx, pair in enumerate(
        sorted(pairs_by_id.values(), key=lambda p: p["primer3_pair_penalty"]), start=1
    ):
        pair["id"] = f"pair_{idx}"
        pairs.append(pair)

    return candidates, pairs


def _finalize_candidate(cid: str, cand: dict[str, Any]) -> dict[str, Any]:
    interval = LinearInterval(cand["binding_interval"]["start"], cand["binding_interval"]["end"])
    # Round-trips through the real PrimerCandidate dataclass so its
    # __post_init__ validation (sequence length matches interval length,
    # etc.) catches any position-arithmetic bug immediately rather than
    # silently writing a corrupt artifact.
    validated = PrimerCandidate(
        id=cid,
        sequence=cand["sequence"],
        strand=cand["strand"],
        binding_interval=interval,
        coordinate_space=CoordinateSpace.ALIGNMENT,
        source_region_ids=tuple(sorted(cand["source_region_ids"])),
    )
    result = {
        "id": validated.id,
        "sequence": validated.sequence,
        "strand": validated.strand,
        "length": validated.length,
        "coordinate_space": validated.coordinate_space.value,
        "binding_interval": {"type": "linear", "start": interval.start, "end": interval.end},
        "degeneracy": 1,
        "source_region_ids": list(validated.source_region_ids),
        "concrete_variants": [],
    }
    for name in _PRIMER3_NUMERIC_FIELDS:
        field_name = f"primer3_{name.lower()}"
        result[field_name] = cand[field_name]
    return result
