import csv
import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig, PairingConfig
from cress_primer.io.fasta import parse_fasta, write_fasta
from cress_primer.manifest import StageStatus
from cress_primer.models.sequence import Topology
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.primer3_design import Primer3DesignStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.coordinate_mapping import CoordinateMappingStage
from cress_primer.stages.pairing import PairingStage
from cress_primer.stages.product_prediction import ProductPredictionStage
from cress_primer.stages.ranking import RankingStage
from cress_primer.stages.reporting import ReportingStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
convert_available = shutil.which("convert") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_binding(sid, binds=True, mismatch_count=0, three_prime_mismatch=False, mismatches=None):
    return {
        "sequence_id": sid,
        "binds": binds,
        "mismatch_count": mismatch_count if binds else None,
        "three_prime_mismatch": three_prime_mismatch if binds else None,
        "mismatches": mismatches or [],
    }


def build_inputs(tmp_path, exclusions, pair_count=1, forward_pair0_mismatch_positions=()):
    fwd_seq = "ACGTACGTACGTACGTAC"
    rev_seq = "GCATGCATGCATGCATGC"
    pairs = []
    candidates = []
    candidate_evaluations = []
    rankings = []
    predictions = []
    for i in range(pair_count):
        pid = f"pair_{i}"
        pairs.append(
            {
                "id": pid,
                "forward_id": f"fwd{i}",
                "reverse_id": f"rev{i}",
                "product_length": 150,
                "wraps_origin": False,
            }
        )
        candidates.append(
            {
                "id": f"fwd{i}",
                "sequence": fwd_seq,
                "binding_interval": {"type": "linear", "start": 10, "end": 29},
                "concrete_variants": [],
            }
        )
        candidates.append(
            {
                "id": f"rev{i}",
                "sequence": rev_seq,
                "binding_interval": {"type": "linear", "start": 160, "end": 179},
                "concrete_variants": [],
            }
        )
        if i == 0 and forward_pair0_mismatch_positions:
            mismatches = [
                {
                    "position": pos,
                    "primer_base": fwd_seq[pos],
                    "sequence_base": "T" if fwd_seq[pos] != "T" else "G",
                }
                for pos in forward_pair0_mismatch_positions
            ]
            fwd_bindings = [
                make_binding("s1", mismatch_count=len(mismatches), mismatches=mismatches),
                make_binding("s2"),
            ]
        else:
            fwd_bindings = [make_binding("s1"), make_binding("s2")]
        rev_bindings = [make_binding("s1"), make_binding("s2")]
        candidate_evaluations.append(
            {"candidate_id": f"fwd{i}", "strand": "forward", "sequence": fwd_seq, "evaluations": fwd_bindings}
        )
        candidate_evaluations.append(
            {"candidate_id": f"rev{i}", "strand": "reverse", "sequence": rev_seq, "evaluations": rev_bindings}
        )
        rankings.append({"pair_id": pid, "final_penalty": 0.1 + i * 0.1, "components": {}})
        predictions.append(
            {"pair_id": pid, "full_coverage": True, "sequences_predicted": 2, "sequences_total": 2}
        )
    rankings.sort(key=lambda r: r["final_penalty"])

    regions = [{"id": "region_1", "alignment_start": 5, "alignment_end": 35}]
    rotated_fasta_path = tmp_path / "rotated.fasta"
    write_fasta([("s1", "", "A" * 1000), ("s2", "", "A" * 1000)], rotated_fasta_path)

    def write(name, data):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data))
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "exclusions": write("exclusions", exclusions),
        "conserved_regions": write("conserved_regions", {"regions": regions, "alignment_length": 1000}),
        "candidates": write("candidates", {"candidates": candidates, "candidate_count": len(candidates)}),
        "candidate_evaluations": write("candidate_evaluations", {"candidates": candidate_evaluations}),
        "pairs": write("pairs", {"pairs": pairs}),
        "product_predictions_summary": write("product_predictions_summary", {"pairs": predictions}),
        "rankings": write("rankings", {"rankings": rankings}),
        "rotated_fasta": Artifact(
            name="rotated_fasta", path=rotated_fasta_path, content_hash=hash_file(rotated_fasta_path)
        ),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(ReportingStage.name).mkdir(parents=True, exist_ok=True)
    return context


def test_report_generated_with_exclusions_prominent(tmp_path):
    exclusions = [
        {"sequence_id": "x1", "stage": "01_anchor_and_rotation", "reason": "anchor_not_found", "detail": "none found"}
    ]
    inputs = build_inputs(tmp_path, exclusions)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    summary = json.loads(result.outputs["report_json"].read_text())
    assert summary["exclusions"]["total_excluded"] == 1
    assert summary["exclusions"]["by_reason"] == {"anchor_not_found": 1}
    html = result.outputs["report_html"].read_text()
    assert "Exclusions" in html
    assert "x1" in html
    assert any("1 input sequence(s) were excluded" in w for w in result.warnings)


def test_no_exclusions_reported_cleanly(tmp_path):
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    summary = json.loads(result.outputs["report_json"].read_text())
    assert summary["exclusions"]["total_excluded"] == 0
    assert not any("excluded" in w for w in result.warnings)


def test_csv_and_fasta_outputs_correct(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=2)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)

    with result.outputs["primers_csv"].open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2
    assert rows[0]["rank"] == "1"

    fasta_records = parse_fasta(result.outputs["primers_fasta"])
    assert len(fasta_records) == 4  # 2 pairs x (forward + reverse)


def test_html_report_shows_primer_positions(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=1)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)

    html = result.outputs["report_html"].read_text()
    assert "Forward position" in html
    assert "Reverse position" in html
    assert "10–29" in html
    assert "160–179" in html
    assert "alignment-column coordinates" in html

    with result.outputs["primers_csv"].open() as f:
        row = next(csv.DictReader(f))
    assert (row["forward_start"], row["forward_end"]) == ("10", "29")
    assert (row["reverse_start"], row["reverse_end"]) == ("160", "179")


def test_html_report_truncates_pair_table_but_csv_and_json_stay_complete(tmp_path):
    # Regression test: the HTML table must not render every pair at
    # realistic scale (an earlier version rendered a 6.9MB HTML file with
    # ~39,000 rows) -- CSV/JSON remain the complete machine-readable listing.
    pair_count = 25
    inputs = build_inputs(tmp_path, [], pair_count=pair_count)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)

    html = result.outputs["report_html"].read_text()
    assert html.count("<tr><td>") <= 10  # top-N table rows only
    assert "Showing top 10 of 25 pairs" in html

    with result.outputs["primers_csv"].open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == pair_count  # CSV stays complete

    summary = json.loads(result.outputs["report_json"].read_text())
    assert len(summary["pairs"]) == pair_count  # JSON stays complete


def test_isolate_match_csv_has_one_row_per_pair_per_isolate(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=2)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)

    with result.outputs["isolate_matches_csv"].open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 4  # 2 pairs x 2 isolates (s1, s2)
    assert {r["sequence_id"] for r in rows} == {"s1", "s2"}

    summary = json.loads(result.outputs["report_json"].read_text())
    assert len(summary["isolate_matches"]) == 4


def test_suggested_degenerate_variant_generated_for_single_mismatch(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=1, forward_pair0_mismatch_positions=(2,))
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    summary = json.loads(result.outputs["report_json"].read_text())
    suggestion = summary["pairs"][0]["forward_suggested_variant"]
    assert suggestion is not None
    assert suggestion["degenerate_position_count"] == 1
    assert suggestion["additionally_covers_sequence_ids"] == ["s1"]
    # position 2 of "ACGTACGTACGTACGTAC" is "G"; mismatch base is "T" -> IUPAC K (G/T)
    assert suggestion["sequence"][2] == "K"

    with result.outputs["primers_csv"].open() as f:
        rows = list(csv.DictReader(f))
    assert rows[0]["forward_suggested_variant"] == suggestion["sequence"]


def test_no_suggested_variant_when_primer_matches_everyone(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=1)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    summary = json.loads(result.outputs["report_json"].read_text())
    assert summary["pairs"][0]["forward_suggested_variant"] is None
    assert summary["pairs"][0]["reverse_suggested_variant"] is None


def test_no_suggested_variant_when_too_many_degenerate_positions_needed(tmp_path):
    from cress_primer.config import PrimerConfig

    inputs = build_inputs(tmp_path, [], pair_count=1, forward_pair0_mismatch_positions=(2, 5))
    context = make_context(tmp_path, AnalysisConfig(primer=PrimerConfig(max_degenerate_positions=1)))

    result = ReportingStage().run(context, inputs)
    summary = json.loads(result.outputs["report_json"].read_text())
    assert summary["pairs"][0]["forward_suggested_variant"] is None


def test_circular_topology_produces_circular_svg(tmp_path):
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.CIRCULAR))

    result = ReportingStage().run(context, inputs)
    svg = result.outputs["map_svg"].read_text()
    assert "<circle" in svg  # circular backbone


def test_linear_topology_produces_linear_svg(tmp_path):
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path, AnalysisConfig(topology=Topology.LINEAR))

    result = ReportingStage().run(context, inputs)
    svg = result.outputs["map_svg"].read_text()
    assert "<circle" not in svg
    assert "<rect" in svg  # linear region blocks


@pytest.mark.skipif(not convert_available, reason="ImageMagick 'convert' not installed")
def test_png_generated_when_convert_available(tmp_path):
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    assert "map_png" in result.outputs
    assert result.outputs["map_png"].exists()
    assert not any("PNG map not generated" in w for w in result.warnings)


def test_png_generation_gracefully_skipped_when_convert_missing(tmp_path, monkeypatch):
    import cress_primer.stages.reporting as reporting_module

    monkeypatch.setattr(reporting_module.shutil, "which", lambda name: None)
    inputs = build_inputs(tmp_path, [])
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert "map_png" not in result.outputs
    assert any("PNG map not generated" in w for w in result.warnings)


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = ReportingStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_no_pairs_completes_with_warning(tmp_path):
    inputs = build_inputs(tmp_path, [], pair_count=0)
    context = make_context(tmp_path)

    result = ReportingStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no primer pairs" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_full_pipeline_report(tmp_path):
    def make_sequence(motif_position, total_length=300, motif=MOTIF):
        filler = "G" * total_length
        return filler[:motif_position] + motif + filler[motif_position + len(motif) :]

    fasta_path = tmp_path / "input.fasta"
    seqs = [make_sequence(20), make_sequence(20), make_sequence(20)]
    fasta_text = "".join(f">seq{i}\n{seq}\n" for i, seq in enumerate(seqs))
    fasta_path.write_text(fasta_text)

    run_dir = tmp_path / "run1"
    config = AnalysisConfig(pairing=PairingConfig(product_size_min=50, product_size_max=280))
    stages = [
        ValidateStage(fasta_path),
        AnchorRotationStage(),
        AlignmentStage(),
        CoordinateMappingStage(),
        ConservationStage(),
        Primer3DesignStage(),
        CandidateEvaluationStage(),
        PairingStage(),
        ProductPredictionStage(),
        RankingStage(),
        ReportingStage(),
    ]
    manifest = PipelineRunner(stages, run_dir, config).run()

    record = manifest.stages["10_visualization_and_report"]
    assert record.status == StageStatus.COMPLETED
    for key in ("report_json", "report_html", "primers_csv", "primers_fasta", "map_svg"):
        assert key in record.output_paths
        assert (run_dir / record.output_paths[key]).exists()

    summary = json.loads((run_dir / record.output_paths["report_json"]).read_text())
    assert summary["retained_sequence_count"] == 3
    assert summary["exclusions"]["total_excluded"] == 0
