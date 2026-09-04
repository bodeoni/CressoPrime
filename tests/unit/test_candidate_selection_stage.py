import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PrimerConfig, SelectionConfig
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.candidate_generation import CandidateGenerationStage
from cress_primer.stages.candidate_selection import CandidateSelectionStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"

# Defaults: tm_constraints optimal=60, min=55, max=65; gc_constraints 40-60.
GOOD_TM_SEQ = "ACGTACGTACGTACGTAC"  # 19nt, ~50% GC, Tm-friendly, no self-complementarity
POOR_SEQ = "AAAAAAAAAAAAAAAAAAA"  # 19nt, low GC, poor Tm, homopolymer


def make_candidate(cid, sequence, strand, region_ids=("region_1",)):
    return {
        "id": cid,
        "sequence": sequence,
        "strand": strand,
        "length": len(sequence),
        "coordinate_space": "alignment",
        "binding_interval": {"type": "linear", "start": 0, "end": len(sequence)},
        "degeneracy": 1,
        "source_region_ids": list(region_ids),
        "concrete_variants": [],
    }


def build_inputs(tmp_path, candidates, regions=None):
    regions = regions if regions is not None else [{"id": "region_1", "similarity": 1.0}]

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "candidates": write("candidates", {"candidates": candidates}),
        "conserved_regions": write("conserved_regions", {"regions": regions}),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(CandidateSelectionStage.name).mkdir(parents=True, exist_ok=True)
    return context


def load_selected(result):
    return json.loads(result.outputs["candidates"].read_text())["candidates"]


def test_keeps_top_n_per_strand_and_drops_the_rest(tmp_path):
    candidates = [make_candidate(f"good_fwd{i}", GOOD_TM_SEQ, "forward") for i in range(3)]
    candidates += [make_candidate(f"poor_fwd{i}", POOR_SEQ, "forward") for i in range(3)]
    candidates += [make_candidate(f"good_rev{i}", GOOD_TM_SEQ, "reverse") for i in range(3)]
    inputs = build_inputs(tmp_path, candidates)
    config = AnalysisConfig(selection=SelectionConfig(max_forward_candidates=3, max_reverse_candidates=3))
    context = make_context(tmp_path, config)

    result = CandidateSelectionStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    selected = load_selected(result)
    selected_ids = {c["id"] for c in selected}
    assert selected_ids == {"good_fwd0", "good_fwd1", "good_fwd2", "good_rev0", "good_rev1", "good_rev2"}
    assert not any(cid.startswith("poor_") for cid in selected_ids)


def test_selection_score_persisted_on_each_selected_candidate(tmp_path):
    candidates = [make_candidate("fwd0", GOOD_TM_SEQ, "forward")]
    inputs = build_inputs(tmp_path, candidates)
    context = make_context(tmp_path)

    result = CandidateSelectionStage().run(context, inputs)
    selected = load_selected(result)
    assert "selection_score" in selected[0]
    assert 0.0 <= selected[0]["selection_score"] <= 1.0


def test_conservation_component_prefers_higher_similarity_region(tmp_path):
    candidates = [
        make_candidate("fwd_high", GOOD_TM_SEQ, "forward", region_ids=("region_high",)),
        make_candidate("fwd_low", GOOD_TM_SEQ, "forward", region_ids=("region_low",)),
    ]
    regions = [
        {"id": "region_high", "similarity": 1.0},
        {"id": "region_low", "similarity": 0.5},
    ]
    inputs = build_inputs(tmp_path, candidates, regions=regions)
    config = AnalysisConfig(selection=SelectionConfig(max_forward_candidates=1))
    context = make_context(tmp_path, config)

    result = CandidateSelectionStage().run(context, inputs)
    selected = load_selected(result)
    assert selected[0]["id"] == "fwd_high"


def test_fewer_candidates_than_max_keeps_all_and_warns(tmp_path):
    candidates = [make_candidate("fwd0", GOOD_TM_SEQ, "forward")]
    inputs = build_inputs(tmp_path, candidates)
    config = AnalysisConfig(selection=SelectionConfig(max_forward_candidates=50, max_reverse_candidates=50))
    context = make_context(tmp_path, config)

    result = CandidateSelectionStage().run(context, inputs)
    selected = load_selected(result)
    assert len(selected) == 1
    assert any("max_forward_candidates" in w for w in result.warnings)


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = CandidateSelectionStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_no_candidates_completes_with_warning(tmp_path):
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path)

    result = CandidateSelectionStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no candidates" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_pipeline_shrinks_candidate_pool_before_evaluation(tmp_path):
    def make_sequence(motif_position, total_length=300, motif=MOTIF):
        filler = "G" * total_length
        return filler[:motif_position] + motif + filler[motif_position + len(motif) :]

    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    config = AnalysisConfig(
        selection=SelectionConfig(max_forward_candidates=2, max_reverse_candidates=2),
        primer=PrimerConfig(),
    )
    stages = [
        ValidateStage(fasta_path),
        AnchorRotationStage(),
        AlignmentStage(),
        ConservationStage(),
        CandidateGenerationStage(),
        CandidateSelectionStage(),
        CandidateEvaluationStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, config).run()

    generation_record = manifest.stages["06_candidate_generation"]
    selection_record = manifest.stages["candidate_selection"]
    evaluation_record = manifest.stages["07_candidate_evaluation"]
    assert selection_record.status == StageStatus.COMPLETED
    assert evaluation_record.status == StageStatus.COMPLETED

    generation_report = json.loads(
        (run_dir / generation_record.output_paths["candidates"]).read_text()
    )
    evaluation_report = json.loads(
        (run_dir / evaluation_record.output_paths["candidate_evaluations"]).read_text()
    )
    # Stage 07 ran on the *selected* (shadowed "candidates" artifact) pool,
    # not Stage 06's full one -- at most 2 forward + 2 reverse = 4.
    assert evaluation_report["candidate_count"] <= 4
    assert evaluation_report["candidate_count"] < generation_report["candidate_count"]
