from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path


def hash_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


_HASH_CHUNK_SIZE = 1024 * 1024


def hash_file(path: Path) -> str:
    """Chunked read -- a multi-GB artifact must never be pulled fully into
    memory just to hash it (this is what pipeline.py does on every stage
    completion and on every resume's `_outputs_intact` check).
    """
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(_HASH_CHUNK_SIZE), b""):
            digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class Artifact:
    name: str
    path: Path
    content_hash: str

    @classmethod
    def from_file(cls, name: str, path: Path) -> "Artifact":
        path = Path(path)
        return cls(name=name, path=path, content_hash=hash_file(path))
