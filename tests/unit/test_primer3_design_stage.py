import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PairingConfig, Primer3Config, PrimerConfig
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import StageContext
from cress_primer.stages.primer3_design import (
    Primer3DesignStage,
    _build_call_template,
    _find_region_pair_calls,
    _finalize,
    _unwrap_position,
)

primer3_available = shutil.which("primer3_core") is not None
requires_primer3 = pytest.mark.skipif(not primer3_available, reason="primer3_core is not installed")

# Fixed, balanced-GC, non-repetitive sequence -- a short repeat like "ACGT"*N
# is a near-perfect palindrome and primer3 hard-rejects it as a hairpin risk.
BASE = (
    "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGACCCTTGCGACAGTGACGCTTTCGCC"
    "GTTGCCTAAACCTATTTGAAGGAGTCTAGCAGCCGCAGTAAGGCACAATACCTCGTCCGTGTTACCAGACCAAACAAGACGTCCTC"
    "TTCAATGTTTAAATGACCCTCTCGTCATA"
)


def make_consensus(length):
    return (BASE * ((length // len(BASE)) + 1))[:length]


def write_artifact(tmp_path, name, data):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(data))
    return Artifact(name=name, path=path, content_hash=hash_file(path))


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(Primer3DesignStage.name).mkdir(parents=True, exist_ok=True)
    return context


# ---------- pure helper functions ----------


def test_find_region_pair_calls_includes_self_pair_when_region_is_long_enough():
    regions = [{"id": "region_1", "alignment_start": 0, "alignment_end": 200}]
    calls = _find_region_pair_calls(regions, min_len=18, pmin=100, pmax=200, topology=Topology.LINEAR, alignment_length=200)
    assert len(calls) == 1
    assert calls[0]["forward_region"] is regions[0]
    assert calls[0]["reverse_region"] is regions[0]
    assert calls[0]["wraps"] is False


def test_find_region_pair_calls_excludes_too_short_region():
    regions = [{"id": "region_1", "alignment_start": 0, "alignment_end": 10}]  # shorter than min_len
    calls = _find_region_pair_calls(regions, min_len=18, pmin=100, pmax=200, topology=Topology.LINEAR, alignment_length=10)
    assert calls == []


def test_find_region_pair_calls_excludes_too_far_apart_regions():
    regions = [
        {"id": "a", "alignment_start": 0, "alignment_end": 30},
        {"id": "b", "alignment_start": 5000, "alignment_end": 5030},
    ]
    calls = _find_region_pair_calls(regions, min_len=18, pmin=100, pmax=200, topology=Topology.LINEAR, alignment_length=6000)
    assert calls == []


def test_find_region_pair_calls_adds_wrap_call_only_for_circular_topology():
    # region "late" occurs after region "early" -- a wrap pair candidate.
    regions = [
        {"id": "early", "alignment_start": 0, "alignment_end": 30},
        {"id": "late", "alignment_start": 970, "alignment_end": 1000},
    ]
    linear_calls = _find_region_pair_calls(regions, min_len=18, pmin=50, pmax=100, topology=Topology.LINEAR, alignment_length=1000)
    circular_calls = _find_region_pair_calls(regions, min_len=18, pmin=50, pmax=100, topology=Topology.CIRCULAR, alignment_length=1000)
    assert not any(c["wraps"] for c in linear_calls)
    assert any(c["wraps"] for c in circular_calls)


def test_build_call_template_nonwrap_uses_full_consensus_unchanged():
    consensus = make_consensus(500)
    call = {
        "forward_region": {"id": "a", "alignment_start": 10, "alignment_end": 40},
        "reverse_region": {"id": "b", "alignment_start": 200, "alignment_end": 230},
        "wraps": False,
    }
    template, f_region, r_region, wrap_info = _build_call_template(call, consensus, len(consensus))
    assert template == consensus
    assert f_region == (10, 30)
    assert r_region == (200, 30)
    assert wrap_info is None


def test_build_call_template_wrap_builds_contiguous_local_template():
    consensus = make_consensus(1000)
    call = {
        "forward_region": {"id": "late", "alignment_start": 970, "alignment_end": 990},
        "reverse_region": {"id": "early", "alignment_start": 5, "alignment_end": 25},
        "wraps": True,
    }
    template, f_region, r_region, wrap_info = _build_call_template(call, consensus, len(consensus))
    assert template == consensus[970:] + consensus[:25]
    assert f_region == (0, 20)
    boundary = len(consensus) - 970
    assert r_region == (boundary + 5, 20)
    assert wrap_info == (970, boundary)


def test_unwrap_position_maps_both_sides_of_the_boundary():
    wrap_info = (970, 30)  # a_start=970, boundary=30 (len(consensus)-970, for a 1000nt consensus)
    assert _unwrap_position(5, wrap_info) == 975  # before boundary -> a_start + local_pos
    assert _unwrap_position(35, wrap_info) == 5  # at/after boundary -> local_pos - boundary


def test_finalize_deduplicates_candidates_and_merges_source_regions():
    forward_a = {
        "strand": "forward",
        "sequence": "ACGTACGTACGTACGTAC",  # 18nt
        "binding_interval": {"type": "linear", "start": 10, "end": 28},
        "source_region_ids": ("region_1",),
        "primer3_tm": 60.0, "primer3_gc_percent": 50.0, "primer3_hairpin_th": 0.0,
        "primer3_self_any_th": 0.0, "primer3_self_end_th": 0.0, "primer3_end_stability": 1.0,
    }
    forward_b = dict(forward_a, source_region_ids=("region_2",))  # same window, different call
    reverse = {
        "strand": "reverse",
        "sequence": "GCATGCATGCATGCATGC",  # 18nt
        "binding_interval": {"type": "linear", "start": 100, "end": 118},
        "source_region_ids": ("region_3",),
        "primer3_tm": 60.0, "primer3_gc_percent": 50.0, "primer3_hairpin_th": 0.0,
        "primer3_self_any_th": 0.0, "primer3_self_end_th": 0.0, "primer3_end_stability": 1.0,
    }
    pair_x = {
        "amplicon_interval": {"type": "linear", "start": 10, "end": 119},
        "wraps_origin": False, "product_length": 109,
        "primer3_pair_penalty": 0.2, "primer3_compl_any_th": 0.0, "primer3_compl_end_th": 0.0,
    }
    pair_y = dict(pair_x, primer3_pair_penalty=0.05)  # a better-scoring duplicate of the same pair

    candidates, pairs = _finalize(
        [(forward_a, reverse, pair_x), (forward_b, reverse, pair_y)]
    )

    assert len(candidates) == 2  # one forward, one reverse -- deduplicated
    forward_cand = next(c for c in candidates if c["strand"] == "forward")
    assert sorted(forward_cand["source_region_ids"]) == ["region_1", "region_2"]
    assert len(pairs) == 1  # duplicate pair collapsed
    assert pairs[0]["primer3_pair_penalty"] == pytest.approx(0.05)  # kept the lower (better) penalty


# ---------- stage-level tests ----------


def test_missing_input_artifact_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = Primer3DesignStage().run(context, {})
    assert result.status == StageStatus.FAILED


@requires_primer3
def test_design_produces_candidates_and_pairs_on_a_single_region(tmp_path):
    consensus = make_consensus(200)
    regions = [{"id": "region_1", "alignment_start": 0, "alignment_end": 200, "similarity": 1.0}]
    conserved_regions = write_artifact(
        tmp_path, "conserved_regions", {"alignment_length": 200, "full_consensus": consensus, "regions": regions}
    )
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=100, product_size_max=180))
    context = make_context(tmp_path, config)

    result = Primer3DesignStage().run(context, {"conserved_regions": conserved_regions})

    assert result.status == StageStatus.COMPLETED
    candidates_report = json.loads(result.outputs["candidates"].read_text())
    pairs_report = json.loads(result.outputs["primer3_pairs"].read_text())
    assert candidates_report["candidate_count"] > 0
    assert pairs_report["pair_count"] > 0

    forward_ids = {c["id"] for c in candidates_report["candidates"] if c["strand"] == "forward"}
    reverse_ids = {c["id"] for c in candidates_report["candidates"] if c["strand"] == "reverse"}
    for pair in pairs_report["pairs"]:
        assert pair["forward_id"] in forward_ids
        assert pair["reverse_id"] in reverse_ids
        assert pair["primer3_pair_penalty"] >= 0
        assert 100 <= pair["product_length"] <= 180

    # every candidate's own binding site must fall within the (only) region
    for cand in candidates_report["candidates"]:
        interval = cand["binding_interval"]
        assert 0 <= interval["start"] < interval["end"] <= 200


@requires_primer3
def test_design_finds_wrapping_pairs_on_circular_topology(tmp_path):
    consensus = make_consensus(1000)
    regions = [
        {"id": "late", "alignment_start": 970, "alignment_end": 995, "similarity": 1.0},
        {"id": "early", "alignment_start": 5, "alignment_end": 30, "similarity": 1.0},
    ]
    conserved_regions = write_artifact(
        tmp_path, "conserved_regions", {"alignment_length": 1000, "full_consensus": consensus, "regions": regions}
    )
    config = AnalysisConfig(
        topology=Topology.CIRCULAR,
        pairing=PairingConfig(product_size_min=40, product_size_max=120),
    )
    context = make_context(tmp_path, config)

    result = Primer3DesignStage().run(context, {"conserved_regions": conserved_regions})

    assert result.status == StageStatus.COMPLETED
    pairs_report = json.loads(result.outputs["primer3_pairs"].read_text())
    wrapping = [p for p in pairs_report["pairs"] if p["wraps_origin"]]
    assert wrapping
    for pair in wrapping:
        interval = pair["amplicon_interval"]
        assert interval["type"] == "circular"
        assert interval["start"] >= 900  # inside "late"
        assert interval["end"] <= 100  # inside "early", wrapped


@requires_primer3
def test_gc_clamp_reduces_or_changes_candidate_pool(tmp_path):
    consensus = make_consensus(200)
    regions = [{"id": "region_1", "alignment_start": 0, "alignment_end": 200, "similarity": 1.0}]

    def run_with(gc_clamp):
        subdir = tmp_path / f"clamp{gc_clamp}"
        subdir.mkdir()
        conserved_regions = write_artifact(
            subdir, "conserved_regions", {"alignment_length": 200, "full_consensus": consensus, "regions": regions}
        )
        config = AnalysisConfig(
            primer=PrimerConfig(gc_clamp=gc_clamp),
            pairing=PairingConfig(product_size_min=100, product_size_max=180),
        )
        context = make_context(subdir, config)
        result = Primer3DesignStage().run(context, {"conserved_regions": conserved_regions})
        return json.loads(result.outputs["candidates"].read_text())["candidate_count"]

    unclamped = run_with(0)
    clamped = run_with(3)  # requiring 3 G/C bases at the 3' end is a strong constraint
    assert clamped <= unclamped
