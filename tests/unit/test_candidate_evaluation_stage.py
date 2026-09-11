import json
import shutil

import pytest

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig
from cress_primer.io.fasta import write_fasta
from cress_primer.iupac import reverse_complement
from cress_primer.manifest import StageStatus
from cress_primer.pipeline import PipelineRunner, StageContext
from cress_primer.stages.alignment import AlignmentStage
from cress_primer.stages.anchor_rotation import AnchorRotationStage
from cress_primer.stages.candidate_evaluation import CandidateEvaluationStage
from cress_primer.stages.primer3_design import Primer3DesignStage
from cress_primer.stages.conservation import ConservationStage
from cress_primer.stages.validate import ValidateStage

mafft_available = shutil.which("mafft") is not None
requires_mafft = pytest.mark.skipif(not mafft_available, reason="mafft is not installed")

MOTIF = "TAATATTAC"


def make_candidate(
    cid,
    sequence,
    strand,
    start,
    end,
    interval_type="linear",
    sequence_length=None,
    degeneracy=1,
    concrete_variants=None,
):
    interval = {"type": interval_type, "start": start, "end": end}
    if interval_type == "circular":
        interval["sequence_length"] = sequence_length
    return {
        "id": cid,
        "sequence": sequence,
        "strand": strand,
        "length": len(sequence),
        "coordinate_space": "alignment",
        "binding_interval": interval,
        "degeneracy": degeneracy,
        "source_region_ids": ["region_1"],
        "concrete_variants": list(concrete_variants) if concrete_variants else [],
    }


def build_inputs(tmp_path, candidates, sequences):
    candidates_path = tmp_path / "candidates.json"
    candidates_path.write_text(json.dumps({"candidates": candidates}))
    alignment_path = tmp_path / "alignment.fasta"
    write_fasta([(sid, "", seq) for sid, seq in sequences], alignment_path)

    def art(name, path):
        return Artifact(name=name, path=path, content_hash=hash_file(path))

    return {
        "candidates": art("candidates", candidates_path),
        "alignment_fasta": art("alignment_fasta", alignment_path),
    }


def make_context(tmp_path, config=None):
    config = config or AnalysisConfig()
    context = StageContext(run_dir=tmp_path / "run1", config=config)
    context.stage_dir(CandidateEvaluationStage.name).mkdir(parents=True, exist_ok=True)
    return context


def get_candidate(report, cid):
    return next(c for c in report["candidates"] if c["candidate_id"] == cid)


def get_eval(candidate_report, seq_id):
    return next(e for e in candidate_report["evaluations"] if e["sequence_id"] == seq_id)


def test_perfect_match_binds_with_zero_mismatches(tmp_path):
    window = "ACGTACGTAC"  # 10nt
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    sequences = [("s1", window), ("s2", window)]
    inputs = build_inputs(tmp_path, candidates, sequences)
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)

    assert result.status == StageStatus.COMPLETED
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    c = get_candidate(report, "fwd_10nt_0")
    assert c["aggregate"]["sequences_bound"] == 2
    assert c["aggregate"]["coverage_fraction"] == 1.0
    for e in c["evaluations"]:
        assert e["binds"] is True
        assert e["mismatch_count"] == 0
        assert e["three_prime_mismatch"] is False
        assert e["position"] == 0


def test_internal_mismatch_not_flagged_as_three_prime(tmp_path):
    window = "ACGTACGTAC"
    mutated = "ACGTTCGTAC"  # differs at index 4, not the last position
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", mutated)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_0"), "s1")
    assert e["binds"] is True
    assert e["mismatch_count"] == 1
    assert e["three_prime_mismatch"] is False


def test_three_prime_mismatch_detected(tmp_path):
    window = "ACGTACGTAC"
    mutated = "ACGTACGTAA"  # last base differs
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", mutated)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_0"), "s1")
    assert e["three_prime_mismatch"] is True


def test_three_prime_mismatch_covers_last_three_nt_not_just_last_base(tmp_path):
    # position 7 of a 10nt primer -- the middle of the last-3 zone, not just
    # the single last base. A mismatch here disproportionately blocks
    # extension just like the last base does, so it must also count.
    window = "ACGTACGTAC"
    mutated = "ACGTACGAAC"  # differs at index 7 (0-based), not the last position
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", mutated)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_0"), "s1")
    assert e["mismatch_count"] == 1
    assert e["three_prime_mismatch"] is True


def test_mismatch_detail_captures_position_and_base_identity(tmp_path):
    window = "ACGTACGTAC"
    mutated = "ACGTTCGTAC"  # differs at index 4: primer has 'A', sequence has 'T'
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", mutated)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_0"), "s1")
    assert e["mismatches"] == [{"position": 4, "primer_base": "A", "sequence_base": "T"}]


def test_gap_in_binding_site_means_no_bind(tmp_path):
    window = "ACGTACGTAC"
    gapped = "ACGT-CGTAC"
    candidates = [make_candidate("fwd_10nt_0", window, "forward", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", gapped)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_0"), "s1")
    assert e["binds"] is False
    assert e["coverage"] == 0.9
    assert e["position"] is None
    assert e["mismatch_count"] is None


def test_reverse_strand_compares_against_reverse_complement_of_template(tmp_path):
    forward_window = "ACGTACGTAC"
    reverse_seq = reverse_complement(forward_window)
    candidates = [make_candidate("rev_10nt_0", reverse_seq, "reverse", 0, 10)]
    inputs = build_inputs(tmp_path, candidates, [("s1", forward_window)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "rev_10nt_0"), "s1")
    assert e["binds"] is True
    assert e["mismatch_count"] == 0


def test_degenerate_candidate_selects_best_matching_variant(tmp_path):
    # degenerate primer "ARGTACGTAC" (R = A/G at position 1) with variants
    # AAGTACGTAC and AGGTACGTAC; s1 exactly matches the G variant.
    variants = ["AAGTACGTAC", "AGGTACGTAC"]
    candidates = [
        make_candidate(
            "fwd_deg_10nt_0", "ARGTACGTAC", "forward", 0, 10, degeneracy=2, concrete_variants=variants
        )
    ]
    inputs = build_inputs(tmp_path, candidates, [("s1", "AGGTACGTAC")])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_deg_10nt_0"), "s1")
    assert e["binds"] is True
    assert e["mismatch_count"] == 0  # matched the G variant exactly


def test_circular_wrapping_candidate_window_extracted_correctly(tmp_path):
    # alignment length 20; window wraps from column 15 to column 5
    seq = "CCCCCGGGGGGGGGGAAAAA"  # cols0-4='C', 5-14='G', 15-19='A'
    window_seq = seq[15:20] + seq[0:5]  # "AAAAA"+"CCCCC" = wrapped window content
    candidates = [
        make_candidate(
            "fwd_10nt_15", window_seq, "forward", 15, 5, interval_type="circular", sequence_length=20
        )
    ]
    inputs = build_inputs(tmp_path, candidates, [("s1", seq)])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    report = json.loads(result.outputs["candidate_evaluations"].read_text())
    e = get_eval(get_candidate(report, "fwd_10nt_15"), "s1")
    assert e["binds"] is True
    assert e["mismatch_count"] == 0
    assert e["position"] == 15


def test_missing_input_artifacts_fails_cleanly(tmp_path):
    context = make_context(tmp_path)
    result = CandidateEvaluationStage().run(context, {})
    assert result.status == StageStatus.FAILED


def test_empty_candidates_completes_with_warning(tmp_path):
    inputs = build_inputs(tmp_path, [], [("s1", "ACGTACGTAC")])
    context = make_context(tmp_path)

    result = CandidateEvaluationStage().run(context, inputs)
    assert result.status == StageStatus.COMPLETED
    assert any("no candidates" in w for w in result.warnings)


@requires_mafft
def test_end_to_end_pipeline_through_candidate_evaluation(tmp_path):
    # Balanced-GC, non-repetitive filler (fixed pseudo-random string, not
    # all-G or a short repeat) -- primer3 hard-rejects any window outside
    # primer.gc_constraints or with high self-complementarity, unlike the old
    # candidate generator, which proposed every window regardless and let
    # scoring merely penalize it. A short repeat like "ACGT" * N is a
    # near-perfect palindrome and gets rejected as a hairpin risk.
    base_filler = (
        "AAGCCCAATAAACCACTCTGACTGGCCGAATAGGGATATAGGCAACGACATGTGCGGCGACCCTTGCGACAGTGACGCTTTCGCC"
        "GTTGCCTAAACCTATTTGAAGGAGTCTAGCAGCCGCAGTAAGGCACAATACCTCGTCCGTGTTACCAGACCAAACAAGACGTCCTC"
        "TTCAATGTTTAAATGACCCTCTCGTCATA"
    )

    def make_sequence(motif_position, total_length=100, motif=MOTIF):
        filler = (base_filler * ((total_length // len(base_filler)) + 1))[:total_length]
        return filler[:motif_position] + motif + filler[motif_position + len(motif) :]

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
        Primer3DesignStage(),
        CandidateEvaluationStage(),
    ]
    # Default product_size_min (100) leaves no room on a ~100nt synthetic
    # genome once two ~20nt primers are subtracted -- narrow the window so
    # a pair is actually findable within this fully-conserved region.
    from cress_primer.config import PairingConfig

    config = AnalysisConfig(pairing=PairingConfig(product_size_min=50, product_size_max=90))
    manifest = PipelineRunner(stages, run_dir, config).run()

    record = manifest.stages["07_candidate_evaluation"]
    assert record.status == StageStatus.COMPLETED
    report_path = run_dir / record.output_paths["candidate_evaluations"]
    report = json.loads(report_path.read_text())
    assert report["candidate_count"] > 0
    # identical input sequences -> every candidate should bind all 3 with 0 mismatches
    sample = report["candidates"][0]
    assert sample["aggregate"]["coverage_fraction"] == 1.0
    assert sample["aggregate"]["mean_mismatch_count"] == 0
