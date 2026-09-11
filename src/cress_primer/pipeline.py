from __future__ import annotations

import hashlib
import json
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

from cress_primer.artifacts import Artifact, hash_file
from cress_primer.config import AnalysisConfig
from cress_primer.manifest import RunManifest, StageRecord, StageStatus


@dataclass
class StageContext:
    run_dir: Path
    config: AnalysisConfig

    def stage_dir(self, stage_name: str) -> Path:
        return self.run_dir / "stages" / stage_name


@dataclass
class StageResult:
    status: StageStatus
    outputs: dict[str, Path] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    error: str | None = None
    # One-line human-readable takeaway (e.g. "found 19 conserved regions"),
    # printed by a caller that wants to show progress. Optional -- a stage
    # that has nothing worth summarizing just leaves this unset.
    summary: str | None = None


class Stage(ABC):
    """A single pipeline stage.

    Subclasses declare `name`, `version`, `dependency_versions`, and
    `relevant_config_keys` (dotted paths into AnalysisConfig.to_dict() that this
    stage's own behavior depends on). The cache key is computed from cumulative
    upstream artifact hashes plus these declarations.
    """

    name: str = ""
    version: str = "1"
    dependency_versions: dict[str, str] = {}
    relevant_config_keys: tuple[str, ...] = ()

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        if not getattr(cls, "name", None):
            raise TypeError(f"{cls.__name__} must define a non-empty 'name' class attribute")

    @abstractmethod
    def run(self, context: StageContext, inputs: dict[str, Artifact]) -> StageResult: ...

    def relevant_parameters(self, config: AnalysisConfig) -> dict[str, Any]:
        config_dict = config.to_dict()
        return {key: _extract_dotted(config_dict, key) for key in self.relevant_config_keys}


def _extract_dotted(data: dict, dotted_key: str) -> Any:
    node: Any = data
    for part in dotted_key.split("."):
        node = node[part]
    return node


def compute_cache_key(
    stage_name: str,
    stage_version: str,
    input_hashes: dict[str, str],
    parameters: dict[str, Any],
    dependency_versions: dict[str, str],
) -> str:
    payload = {
        "stage_name": stage_name,
        "stage_version": stage_version,
        "input_hashes": dict(sorted(input_hashes.items())),
        "parameters": _json_safe(parameters),
        "dependency_versions": dict(sorted(dependency_versions.items())),
    }
    blob = json.dumps(payload, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _json_safe(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _json_safe(v) for k, v in sorted(obj.items())}
    if isinstance(obj, (list, tuple)):
        return [_json_safe(v) for v in obj]
    return obj


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


class StageFailedError(RuntimeError):
    def __init__(self, stage_name: str, message: str):
        super().__init__(f"stage {stage_name!r} failed: {message}")
        self.stage_name = stage_name


class PipelineRunner:
    """Runs a linear sequence of stages with filesystem-checkpointed resumability.

    Each stage's cache key covers *all* upstream artifact hashes accumulated so
    far, not just the ones it directly reads — the pipeline is a strict sequence,
    so any upstream change must be able to invalidate any downstream stage.
    """

    def __init__(
        self,
        stages: list[Stage],
        run_dir: Path,
        config: AnalysisConfig,
        progress: Callable[[str], None] | None = None,
    ):
        self.stages = stages
        self.run_dir = Path(run_dir)
        self.run_dir.mkdir(parents=True, exist_ok=True)
        self.config = config
        self.manifest_path = self.run_dir / "manifest.json"
        self.config_path = self.run_dir / "config.yaml"
        self.manifest = self._load_or_create_manifest()
        # No-op by default so callers that don't care about progress (most
        # tests) don't need to pass anything.
        self._progress = progress or (lambda message: None)

    def _load_or_create_manifest(self) -> RunManifest:
        if self.manifest_path.exists():
            return RunManifest.load(self.manifest_path)
        return RunManifest(run_id=self.run_dir.name)

    def run(self, acknowledge_reviews: frozenset[str] = frozenset()) -> RunManifest:
        """Run the pipeline.

        `acknowledge_reviews` names stages whose previously-recorded (or
        about-to-be-recorded) `awaiting_review` outcome the caller has decided
        to proceed past — e.g. a CLI/API layer that a human has confirmed
        should continue. Without it, a stage that reports `awaiting_review`
        halts the pipeline: its record is persisted as `awaiting_review`, not
        silently coerced to `completed`, and no downstream stage runs. This is
        not a failure — no exception is raised, and rerunning without
        acknowledgement re-halts at the same point rather than either looping
        forever or guessing at an answer.
        """
        # Written on every run() call so the run directory always reflects the
        # config that actually produced it.
        self.config_path.write_text(self.config.to_yaml())

        context = StageContext(run_dir=self.run_dir, config=self.config)
        available_artifacts: dict[str, Artifact] = {}

        for stage in self.stages:
            input_hashes = {
                name: artifact.content_hash for name, artifact in available_artifacts.items()
            }
            parameters = stage.relevant_parameters(self.config)
            cache_key = compute_cache_key(
                stage.name, stage.version, input_hashes, parameters, stage.dependency_versions
            )

            cached = self.manifest.stages.get(stage.name)
            cache_valid = (
                cached is not None
                and cached.cache_key == cache_key
                and self._outputs_intact(cached)
            )

            if cache_valid and cached.status == StageStatus.COMPLETED:
                self._register_cached_artifacts(cached, available_artifacts)
                self._progress(f"[{stage.name}] cached, skipping")
                continue

            if (
                cache_valid
                and cached.status == StageStatus.AWAITING_REVIEW
                and stage.name not in acknowledge_reviews
            ):
                self._register_cached_artifacts(cached, available_artifacts)
                self._progress(f"[{stage.name}] still awaiting review, halting")
                break  # still awaiting review; do not run downstream stages

            stage_dir = context.stage_dir(stage.name)
            stage_dir.mkdir(parents=True, exist_ok=True)

            self._progress(f"[{stage.name}] running...")
            try:
                result = stage.run(context, available_artifacts)
            except Exception as exc:
                self._progress(f"[{stage.name}] failed: {exc}")
                self._record_failure(stage, cache_key, input_hashes, parameters, str(exc))
                raise StageFailedError(stage.name, str(exc)) from exc

            if result.status == StageStatus.FAILED:
                error = result.error or "stage reported failure"
                self._progress(f"[{stage.name}] failed: {error}")
                self._record_failure(
                    stage, cache_key, input_hashes, parameters, error, warnings=result.warnings
                )
                raise StageFailedError(stage.name, error)

            output_hashes: dict[str, str] = {}
            output_paths: dict[str, str] = {}
            for out_name, out_path in result.outputs.items():
                out_hash = hash_file(out_path)
                output_hashes[out_name] = out_hash
                output_paths[out_name] = str(Path(out_path).relative_to(self.run_dir))
                available_artifacts[out_name] = Artifact(
                    name=out_name, path=Path(out_path), content_hash=out_hash
                )

            persisted_status = StageStatus.COMPLETED
            if result.status == StageStatus.AWAITING_REVIEW and stage.name not in acknowledge_reviews:
                persisted_status = StageStatus.AWAITING_REVIEW

            record = StageRecord(
                name=stage.name,
                version=stage.version,
                status=persisted_status,
                cache_key=cache_key,
                input_hashes=input_hashes,
                parameters=parameters,
                dependency_versions=stage.dependency_versions,
                output_hashes=output_hashes,
                output_paths=output_paths,
                warnings=result.warnings,
                timestamp=_now(),
            )
            self.manifest.stages[stage.name] = record
            self.manifest.save(self.manifest_path)

            for warning in result.warnings:
                self._progress(f"[{stage.name}] warning: {warning}")

            if persisted_status == StageStatus.AWAITING_REVIEW:
                self._progress(f"[{stage.name}] awaiting review, halting")
                break  # halt: this stage's outcome needs human review before continuing

            done_message = f"[{stage.name}] done"
            if result.summary:
                done_message += f" -- {result.summary}"
            self._progress(done_message)

        return self.manifest

    def _register_cached_artifacts(
        self, record: StageRecord, available_artifacts: dict[str, Artifact]
    ) -> None:
        for out_name, out_hash in record.output_hashes.items():
            path = self.run_dir / record.output_paths[out_name]
            available_artifacts[out_name] = Artifact(name=out_name, path=path, content_hash=out_hash)

    def _record_failure(
        self,
        stage: Stage,
        cache_key: str,
        input_hashes: dict[str, str],
        parameters: dict[str, Any],
        error: str,
        warnings: list[str] | None = None,
    ) -> None:
        record = StageRecord(
            name=stage.name,
            version=stage.version,
            status=StageStatus.FAILED,
            cache_key=cache_key,
            input_hashes=input_hashes,
            parameters=parameters,
            dependency_versions=stage.dependency_versions,
            warnings=warnings or [],
            error=error,
            timestamp=_now(),
        )
        self.manifest.stages[stage.name] = record
        self.manifest.save(self.manifest_path)

    def _outputs_intact(self, record: StageRecord) -> bool:
        for out_name, expected_hash in record.output_hashes.items():
            rel_path = record.output_paths.get(out_name)
            if rel_path is None:
                return False
            path = self.run_dir / rel_path
            if not path.exists() or hash_file(path) != expected_hash:
                return False
        return True
