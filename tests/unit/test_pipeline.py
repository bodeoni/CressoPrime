import pytest

from cress_primer.config import AnalysisConfig, AnchorConfig, ConservationConfig, PrimerConfig, RotationConfig
from cress_primer.manifest import RunManifest, StageStatus
from cress_primer.pipeline import PipelineRunner, Stage, StageFailedError, StageResult


class CountingStage(Stage):
    """A synthetic stage whose output content is tied to its own call count, so
    every rerun is guaranteed to change its output hash — this makes cascading
    invalidation observable without depending on real stage determinism."""

    name = "counting_stage_base"

    def __init__(self, name: str, relevant_config_keys: tuple[str, ...] = ()):
        self.name = name
        self.version = "1"
        self.relevant_config_keys = relevant_config_keys
        self.dependency_versions: dict[str, str] = {}
        self.calls = 0
        self.output_name = "out"

    def run(self, context, inputs):
        self.calls += 1
        out_path = context.stage_dir(self.name) / f"{self.output_name}.bin"
        out_path.write_bytes(f"call-{self.calls}".encode())
        return StageResult(status=StageStatus.COMPLETED, outputs={self.output_name: out_path})


class FailingStage(Stage):
    name = "failing_stage"

    def run(self, context, inputs):
        raise RuntimeError("boom")


class ReviewStage(Stage):
    """A synthetic stage that always reports awaiting_review, producing real
    output each time it actually executes (tracked via a call counter)."""

    name = "review_stage_base"

    def __init__(self, name: str = "review"):
        self.name = name
        self.version = "1"
        self.relevant_config_keys: tuple[str, ...] = ()
        self.dependency_versions: dict[str, str] = {}
        self.calls = 0
        self.output_name = "out"

    def run(self, context, inputs):
        self.calls += 1
        out_path = context.stage_dir(self.name) / f"{self.output_name}.bin"
        out_path.write_bytes(f"call-{self.calls}".encode())
        return StageResult(
            status=StageStatus.AWAITING_REVIEW, outputs={self.output_name: out_path}
        )


def test_identical_rerun_skips_unchanged_stages(tmp_path):
    config = AnalysisConfig()
    stage_a = CountingStage("a")
    stage_b = CountingStage("b")
    run_dir = tmp_path / "run1"

    PipelineRunner([stage_a, stage_b], run_dir, config).run()
    assert (stage_a.calls, stage_b.calls) == (1, 1)

    PipelineRunner([stage_a, stage_b], run_dir, config).run()
    assert (stage_a.calls, stage_b.calls) == (1, 1)


def test_changing_conservation_threshold_reruns_stage_and_downstream(tmp_path):
    stage_pre = CountingStage("00_validate")
    stage_conservation = CountingStage(
        "05_conservation", relevant_config_keys=("conservation.similarity_threshold",)
    )
    stage_downstream = CountingStage(
        "06_candidate_generation", relevant_config_keys=("primer.min_length",)
    )
    stages = [stage_pre, stage_conservation, stage_downstream]
    run_dir = tmp_path / "run1"

    PipelineRunner(stages, run_dir, AnalysisConfig()).run()
    assert (stage_pre.calls, stage_conservation.calls, stage_downstream.calls) == (1, 1, 1)

    changed_config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.90))
    PipelineRunner(stages, run_dir, changed_config).run()
    assert stage_pre.calls == 1
    assert stage_conservation.calls == 2
    assert stage_downstream.calls == 2


def test_changing_primer_length_reruns_stage_and_downstream(tmp_path):
    stage_conservation = CountingStage(
        "05_conservation", relevant_config_keys=("conservation.similarity_threshold",)
    )
    stage_candidate_gen = CountingStage(
        "06_candidate_generation", relevant_config_keys=("primer.fixed_length",)
    )
    stage_downstream = CountingStage("07_candidate_evaluation")
    stages = [stage_conservation, stage_candidate_gen, stage_downstream]
    run_dir = tmp_path / "run1"

    PipelineRunner(stages, run_dir, AnalysisConfig()).run()
    assert (stage_conservation.calls, stage_candidate_gen.calls, stage_downstream.calls) == (1, 1, 1)

    changed_config = AnalysisConfig(primer=PrimerConfig(fixed_length=20))
    PipelineRunner(stages, run_dir, changed_config).run()
    assert stage_conservation.calls == 1
    assert stage_candidate_gen.calls == 2
    assert stage_downstream.calls == 2


def test_changing_rotation_settings_reruns_stage01_onward(tmp_path):
    stage_01 = CountingStage("01_anchor_and_rotation", relevant_config_keys=("rotation",))
    stage_02 = CountingStage("02_rotation_qc")
    stages = [stage_01, stage_02]
    run_dir = tmp_path / "run1"

    PipelineRunner(stages, run_dir, AnalysisConfig()).run()
    assert (stage_01.calls, stage_02.calls) == (1, 1)

    changed_config = AnalysisConfig(
        rotation=RotationConfig(anchor=AnchorConfig(nonanucleotide="ACTGACTGA"))
    )
    PipelineRunner(stages, run_dir, changed_config).run()
    assert stage_01.calls == 2
    assert stage_02.calls == 2


def test_corrupting_an_artifact_invalidates_its_consumers(tmp_path):
    stage_a = CountingStage("a")
    stage_b = CountingStage("b")
    stages = [stage_a, stage_b]
    run_dir = tmp_path / "run1"

    runner1 = PipelineRunner(stages, run_dir, AnalysisConfig())
    runner1.run()
    assert (stage_a.calls, stage_b.calls) == (1, 1)

    output_rel_path = runner1.manifest.stages["a"].output_paths["out"]
    (run_dir / output_rel_path).write_bytes(b"corrupted")

    PipelineRunner(stages, run_dir, AnalysisConfig()).run()
    assert stage_a.calls == 2  # own corrupted output forces regeneration
    assert stage_b.calls == 2  # regenerated output has a new hash, invalidating b


def test_stage_failure_is_recorded_cleanly(tmp_path):
    run_dir = tmp_path / "run1"
    runner = PipelineRunner([FailingStage()], run_dir, AnalysisConfig())

    with pytest.raises(StageFailedError):
        runner.run()

    record = runner.manifest.stages["failing_stage"]
    assert record.status == StageStatus.FAILED
    assert "boom" in record.error

    reloaded = RunManifest.load(run_dir / "manifest.json")
    assert reloaded.stages["failing_stage"].status == StageStatus.FAILED
    assert "boom" in reloaded.stages["failing_stage"].error


def test_run_writes_config_yaml_into_run_directory(tmp_path):
    config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.90))
    run_dir = tmp_path / "run1"

    PipelineRunner([CountingStage("a")], run_dir, config).run()

    config_path = run_dir / "config.yaml"
    assert config_path.exists()
    assert AnalysisConfig.from_yaml(config_path.read_text()) == config


def test_stage_without_name_is_rejected_at_class_definition():
    with pytest.raises(TypeError):

        class Nameless(Stage):
            def run(self, context, inputs):
                raise NotImplementedError


def test_awaiting_review_halts_pipeline_without_raising(tmp_path):
    review = ReviewStage()
    downstream = CountingStage("downstream")
    run_dir = tmp_path / "run1"

    manifest = PipelineRunner([review, downstream], run_dir, AnalysisConfig()).run()

    assert manifest.stages["review"].status == StageStatus.AWAITING_REVIEW
    assert "downstream" not in manifest.stages  # never ran
    assert downstream.calls == 0
    assert review.calls == 1


def test_awaiting_review_is_not_treated_as_a_cache_hit_and_rehalts_on_rerun(tmp_path):
    review = ReviewStage()
    run_dir = tmp_path / "run1"

    PipelineRunner([review], run_dir, AnalysisConfig()).run()
    assert review.calls == 1

    # Rerunning without acknowledgement re-halts (does not silently proceed),
    # but does not need to redo the stage's work since nothing changed.
    manifest2 = PipelineRunner([review], run_dir, AnalysisConfig()).run()
    assert manifest2.stages["review"].status == StageStatus.AWAITING_REVIEW
    assert review.calls == 1  # not re-executed; cached awaiting_review record reused


def test_acknowledge_reviews_lets_pipeline_proceed_past_the_review_stage(tmp_path):
    review = ReviewStage()
    downstream = CountingStage("downstream")
    run_dir = tmp_path / "run1"

    PipelineRunner([review, downstream], run_dir, AnalysisConfig()).run()
    assert downstream.calls == 0

    manifest = PipelineRunner([review, downstream], run_dir, AnalysisConfig()).run(
        acknowledge_reviews=frozenset({"review"})
    )

    assert manifest.stages["review"].status == StageStatus.COMPLETED
    assert manifest.stages["downstream"].status == StageStatus.COMPLETED
    assert downstream.calls == 1


def test_acknowledging_a_stage_that_changed_since_review_reexecutes_it(tmp_path):
    review = ReviewStage()
    run_dir = tmp_path / "run1"

    PipelineRunner([review], run_dir, AnalysisConfig()).run()
    assert review.calls == 1

    # Config changed since the awaiting_review checkpoint was recorded -> the
    # cached record's cache_key no longer matches, so acknowledgement doesn't
    # blindly trust stale output; the stage re-executes (and may re-flag review).
    review2 = ReviewStage(name="review")
    changed_config = AnalysisConfig(conservation=ConservationConfig(similarity_threshold=0.5))
    manifest = PipelineRunner([review2], run_dir, changed_config).run(
        acknowledge_reviews=frozenset({"review"})
    )

    assert review2.calls == 1
    assert manifest.stages["review"].status == StageStatus.COMPLETED


def test_progress_callback_reports_running_and_done(tmp_path):
    messages: list[str] = []
    stage = CountingStage("a")
    run_dir = tmp_path / "run1"

    PipelineRunner([stage], run_dir, AnalysisConfig(), progress=messages.append).run()

    assert any("[a] running" in m for m in messages)
    assert any("[a] done" in m for m in messages)


def test_progress_callback_reports_cached_skip_on_rerun(tmp_path):
    stage = CountingStage("a")
    run_dir = tmp_path / "run1"
    PipelineRunner([stage], run_dir, AnalysisConfig()).run()

    messages: list[str] = []
    PipelineRunner([stage], run_dir, AnalysisConfig(), progress=messages.append).run()

    assert any("[a] cached" in m for m in messages)


def test_progress_callback_reports_awaiting_review_and_failure(tmp_path):
    review_messages: list[str] = []
    PipelineRunner([ReviewStage()], tmp_path / "run1", AnalysisConfig(), progress=review_messages.append).run()
    assert any("awaiting review" in m for m in review_messages)

    fail_messages: list[str] = []
    with pytest.raises(StageFailedError):
        PipelineRunner(
            [FailingStage()], tmp_path / "run2", AnalysisConfig(), progress=fail_messages.append
        ).run()
    assert any("failed: boom" in m for m in fail_messages)
