from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path


def hash_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def hash_file(path: Path) -> str:
    return hash_bytes(Path(path).read_bytes())


@dataclass(frozen=True)
class Artifact:
    name: str
    path: Path
    content_hash: str

    @classmethod
    def from_file(cls, name: str, path: Path) -> "Artifact":
        path = Path(path)
        return cls(name=name, path=path, content_hash=hash_file(path))
