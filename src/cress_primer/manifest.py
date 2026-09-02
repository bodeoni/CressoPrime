from __future__ import annotations

import json
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any


class StageStatus(str, Enum):
    PENDING = "pending"
    RUNNING = "running"
    COMPLETED = "completed"
    SKIPPED = "skipped"
    FAILED = "failed"
    AWAITING_REVIEW = "awaiting_review"


@dataclass
class StageRecord:
    name: str
    version: str
    status: StageStatus
    cache_key: str
    input_hashes: dict[str, str] = field(default_factory=dict)
    parameters: dict[str, Any] = field(default_factory=dict)
    dependency_versions: dict[str, str] = field(default_factory=dict)
    output_hashes: dict[str, str] = field(default_factory=dict)
    output_paths: dict[str, str] = field(default_factory=dict)  # relative to run_dir
    warnings: list[str] = field(default_factory=list)
    error: str | None = None
    timestamp: str = ""

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "version": self.version,
            "status": self.status.value,
            "cache_key": self.cache_key,
            "input_hashes": self.input_hashes,
            "parameters": self.parameters,
            "dependency_versions": self.dependency_versions,
            "output_hashes": self.output_hashes,
            "output_paths": self.output_paths,
            "warnings": self.warnings,
            "error": self.error,
            "timestamp": self.timestamp,
        }

    @classmethod
    def from_dict(cls, data: dict) -> "StageRecord":
        data = dict(data)
        data["status"] = StageStatus(data["status"])
        return cls(**data)


@dataclass
class RunManifest:
    run_id: str
    stages: dict[str, StageRecord] = field(default_factory=dict)

    def to_dict(self) -> dict:
        return {
            "run_id": self.run_id,
            "stages": {name: record.to_dict() for name, record in self.stages.items()},
        }

    @classmethod
    def from_dict(cls, data: dict) -> "RunManifest":
        stages = {
            name: StageRecord.from_dict(record)
            for name, record in data.get("stages", {}).items()
        }
        return cls(run_id=data["run_id"], stages=stages)

    def save(self, path: Path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2))

    @classmethod
    def load(cls, path: Path) -> "RunManifest":
        return cls.from_dict(json.loads(Path(path).read_text()))
