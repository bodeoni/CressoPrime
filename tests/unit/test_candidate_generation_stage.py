import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PrimerConfig
from cress_primer.iupac import reverse_complement
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_generation import CandidateGenerationStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_sequence(motif_position: int, total_length: int = 100, motif: str = MOTIF) -> str:
    filler = "G" * total_length
    return filler[:motif_position] + motif + filler[motif_position + len(motif) :]


def conserved_regions_artifact(
    tmp_path, alignment_length, full_consensus, regions, full_iupac_consensus=None
):
    assert len(full_consensus) == alignment_length
    if full_iupac_consensus is None:
        full_iupac_consensus = full_consensus  # no ambiguity by default
    report = {
        "alignment_length": alignment_length,
        "full_consensus": full_consensus,
        "full_iupac_consensus": full_iupac_consensus,
        "regions": regions,
    }
    path = tmp_path / "conserved_regions.json"
    path.write_text(json.dumps(report))
    return {
        "conserved_regions": Artifact(name="conserved_regions", path=path, content_hash=hash_file(path))
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(CandidateGenerationStage.name).mkdir(parents=True, exist_ok=True)
    return context


def region(rid, start, end):
    return {"id": rid, "alignment_start": start, "alignment_end": end}


def load_candidates(result):
    return json.loads(result.outputs["candidates"].read_text())["candidates"]


def test_linear_generates_forward_and_reverse_within_region(tmp_path):
    consensus = "ACGTACGTACGTACGTACGT"  # length 20
    inputs = conserved_regions_artifact(tmp_path, 20, consensus, [region("region_1", 0, 20)])
    config = AnalysisConfig(
        topology=Topology.LINEAR, primer=PrimerConfig(fixed_length=18)
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    candidates = load_candidates(result)
    # window length 18 over a 20-column region -> 3 valid starts (0,1,2), x2 strands
    assert len(candidates) == 6
    forward = [c for c in candidates if c["strand"] == "forward"]
    reverse = [c for c in candidates if c["strand"] == "reverse"]
    assert len(forward) == 3
    assert len(reverse) == 3
    first_forward = next(c for c in forward if c["binding_interval"]["start"] == 0)
    assert first_forward["sequence"] == consensus[0:18]
    assert first_forward["binding_interval"]["type"] == "linear"
    matching_reverse = next(c for c in reverse if c["binding_interval"]["start"] == 0)
    assert matching_reverse["sequence"] == reverse_complement(consensus[0:18])
    assert all(c["source_region_ids"] == ["region_1"] for c in candidates)


def test_linear_never_wraps_even_near_boundary(tmp_path):
    consensus = "A" * 20
    inputs = conserved_regions_artifact(tmp_path, 20, consensus, [region("region_1", 0, 20)])
    config = AnalysisConfig(topology=Topology.LINEAR, primer=PrimerConfig(fixed_length=18))
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)
    # no candidate's window may extend past column 20
    for c in candidates:
        interval = c["binding_interval"]
        assert interval["type"] == "linear"
        assert interval["end"] <= 20


def test_circular_origin_spanning_candidate_when_regions_touch_both_boundaries(tmp_path):
    # region_1 touches the end (cols 90-99), region_2 touches the start (cols 0-9)
    # -- biologically continuous once you account for circularity.
    alignment_length = 100
    consensus = "C" * 10 + "G" * 80 + "A" * 10  # cols0-9='C'*10, cols90-99='A'*10
    regions = [region("region_start", 0, 10), region("region_end", 90, 100)]
    inputs = conserved_regions_artifact(tmp_path, alignment_length, consensus, regions)
    config = AnalysisConfig(topology=Topology.CIRCULAR, primer=PrimerConfig(fixed_length=15))
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    wrapping = [c for c in candidates if c["binding_interval"]["type"] == "circular"]
    assert wrapping, "expected at least one origin-spanning candidate"

    # a window starting at column 95 (5 bases into region_end) with length 15
    # wraps 5 bases into region_start (cols 0-4)
    spanning = next(
        c
        for c in wrapping
        if c["strand"] == "forward" and c["binding_interval"]["start"] == 95
    )
    assert spanning["binding_interval"]["end"] == 10
    assert spanning["binding_interval"]["sequence_length"] == 100
    assert spanning["sequence"] == "A" * 5 + "C" * 10  # last 5 of region_end + first 10 of region_start
    assert set(spanning["source_region_ids"]) == {"region_start", "region_end"}


def test_circular_does_not_span_origin_when_regions_dont_touch_boundaries(tmp_path):
    # neither region touches column 0 or column (alignment_length-1) -- no
    # legitimate origin-spanning candidate should be produced.
    alignment_length = 100
    consensus = "G" * 100
    consensus = consensus[:20] + "A" * 20 + consensus[40:]  # region in the middle only
    regions = [region("region_mid", 20, 40)]
    inputs = conserved_regions_artifact(tmp_path, alignment_length, consensus, regions)
    config = AnalysisConfig(topology=Topology.CIRCULAR, primer=PrimerConfig(fixed_length=15))
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    assert candidates  # normal non-wrapping candidates still generated
    assert not any(c["binding_interval"]["type"] == "circular" for c in candidates)


def test_region_shorter_than_min_length_yields_no_candidates_from_it(tmp_path):
    consensus = "A" * 10
    inputs = conserved_regions_artifact(tmp_path, 10, consensus, [region("region_1", 0, 10)])
    config = AnalysisConfig(
        topology=Topology.LINEAR, primer=PrimerConfig(min_length=18, max_length=22)
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    candidates = load_candidates(result)
    assert candidates == []
    assert any("no primer candidates generated" in w for w in result.warnings)


def test_default_length_range_scans_18_to_22(tmp_path):
    consensus = "A" * 30
    inputs = conserved_regions_artifact(tmp_path, 30, consensus, [region("region_1", 0, 30)])
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)
    lengths = {c["length"] for c in candidates}
    assert lengths == {18, 19, 20, 21, 22}


def test_missing_input_artifact_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = CandidateGenerationStage().run(context, {})
    assert result.status == StageStatus.FAILED


@requires_mafft
def test_end_to_end_pipeline_through_candidate_generation(tmp_path):
    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    stages = [
        ValidateStage(fasta_path),
        AnchorRotationStage(),
        AlignmentStage(),
        ConservationStage(),
        CandidateGenerationStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, AnalysisConfig()).run()

    record = manifest.stages["06_candidate_generation"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["candidates"]
    report = json.loads(report_path.read_text())
    assert report["candidate_count"] > 0
    assert {c["length"] for c in report["candidates"]} <= {18, 19, 20, 21, 22}


# ---------- degenerate primer support (Milestone 11) ----------


def test_degenerate_disabled_by_default_produces_no_degenerate_candidates(tmp_path):
    consensus = "A" * 20
    iupac = "A" * 5 + "R" + "A" * 14  # ambiguous at column 5
    inputs = conserved_regions_artifact(
        tmp_path, 20, consensus, [region("region_1", 0, 20)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(topology=Topology.LINEAR, primer=PrimerConfig(fixed_length=10))
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    assert all(c["degeneracy"] == 1 for c in candidates)
    assert not any("deg" in c["id"] for c in candidates)


def test_degenerate_candidate_generated_for_ambiguous_window(tmp_path):
    consensus = "A" * 20
    iupac = "A" * 5 + "R" + "A" * 14  # column 5 ambiguous (A/G), degeneracy 2
    inputs = conserved_regions_artifact(
        tmp_path, 20, consensus, [region("region_1", 0, 20)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(
        topology=Topology.LINEAR,
        primer=PrimerConfig(fixed_length=10, allow_degenerate=True, max_degeneracy=4),
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    fwd_deg = next(c for c in candidates if c["id"] == "fwd_deg_10nt_0")
    assert fwd_deg["sequence"] == iupac[0:10]
    assert fwd_deg["degeneracy"] == 2
    assert sorted(fwd_deg["concrete_variants"]) == sorted(["A" * 5 + "A" + "A" * 4, "A" * 5 + "G" + "A" * 4])

    rev_deg = next(c for c in candidates if c["id"] == "rev_deg_10nt_0")
    assert rev_deg["sequence"] == reverse_complement(iupac[0:10])
    assert sorted(rev_deg["concrete_variants"]) == sorted(
        reverse_complement(v) for v in fwd_deg["concrete_variants"]
    )

    # the concrete candidate for the same window must still exist, unaffected
    fwd_concrete = next(c for c in candidates if c["id"] == "fwd_10nt_0")
    assert fwd_concrete["sequence"] == consensus[0:10]
    assert fwd_concrete["degeneracy"] == 1


def test_non_ambiguous_window_produces_no_degenerate_duplicate(tmp_path):
    consensus = "A" * 20
    iupac = "A" * 5 + "R" + "A" * 14
    inputs = conserved_regions_artifact(
        tmp_path, 20, consensus, [region("region_1", 0, 20)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(
        topology=Topology.LINEAR,
        primer=PrimerConfig(fixed_length=10, allow_degenerate=True, max_degeneracy=4),
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    # window starting at 10 (columns 10-19) has no ambiguity at all
    assert not any(c["id"] in ("fwd_deg_10nt_10", "rev_deg_10nt_10") for c in candidates)


def test_degeneracy_above_max_is_rejected_but_concrete_candidate_survives(tmp_path):
    consensus = "A" * 30
    iupac_chars = list("A" * 30)
    iupac_chars[16] = "R"
    iupac_chars[18] = "Y"
    iupac_chars[20] = "S"  # window [15,25) has 3 ambiguous 2-way columns -> degeneracy 8
    iupac = "".join(iupac_chars)
    inputs = conserved_regions_artifact(
        tmp_path, 30, consensus, [region("region_1", 0, 30)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(
        topology=Topology.LINEAR,
        primer=PrimerConfig(fixed_length=10, allow_degenerate=True, max_degeneracy=4),
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)
    report = json.loads(result.outputs["candidates"].read_text())

    assert not any(c["id"] == "fwd_deg_10nt_15" for c in candidates)
    assert any(c["id"] == "fwd_10nt_15" for c in candidates)  # concrete survives
    assert report["degenerate_windows_rejected_max_degeneracy"] >= 1
    assert any("degenerate" in w for w in result.warnings)


def test_degenerate_position_count_above_max_is_rejected_even_with_low_combinatorial_degeneracy(tmp_path):
    # 4 separately 2-fold-ambiguous columns -> degeneracy 16, but max_degeneracy
    # is set high enough (100) that ONLY max_degenerate_positions (default 3)
    # is the limiting factor here -- distinct failure mode from the
    # combinatorial-degeneracy cap tested above.
    consensus = "A" * 30
    iupac_chars = list("A" * 30)
    for col in (15, 17, 19, 21):
        iupac_chars[col] = "R"
    iupac = "".join(iupac_chars)
    inputs = conserved_regions_artifact(
        tmp_path, 30, consensus, [region("region_1", 0, 30)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(
        topology=Topology.LINEAR,
        primer=PrimerConfig(fixed_length=10, allow_degenerate=True, max_degeneracy=100),
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)
    report = json.loads(result.outputs["candidates"].read_text())

    assert not any(c["id"] == "fwd_deg_10nt_15" for c in candidates)
    assert any(c["id"] == "fwd_10nt_15" for c in candidates)  # concrete survives
    assert report["degenerate_windows_rejected_max_positions"] >= 1
    assert any("max_degenerate_positions" in w for w in result.warnings)


def test_custom_max_degenerate_positions_allows_more_ambiguous_positions(tmp_path):
    consensus = "A" * 30
    iupac_chars = list("A" * 30)
    for col in (15, 17, 19, 21):
        iupac_chars[col] = "R"
    iupac = "".join(iupac_chars)
    inputs = conserved_regions_artifact(
        tmp_path, 30, consensus, [region("region_1", 0, 30)], full_iupac_consensus=iupac
    )
    config = AnalysisConfig(
        topology=Topology.LINEAR,
        primer=PrimerConfig(
            fixed_length=10, allow_degenerate=True, max_degeneracy=100, max_degenerate_positions=4
        ),
    )
    context = make_context(tmp_path, config)

    result = CandidateGenerationStage().run(context, inputs)
    candidates = load_candidates(result)

    assert any(c["id"] == "fwd_deg_10nt_15" for c in candidates)
