from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path


class MafftNotFoundError(RuntimeError):
    pass


@dataclass(frozen=True)
class MafftResult:
    command: tuple[str, ...]
    version: str
    stdout: str
    stderr: str
    exit_code: int

    @property
    def alignment_fasta(self) -> str:
        return self.stdout


def find_mafft(executable: str = "mafft") -> str:
    path = shutil.which(executable)
    if path is None:
        raise MafftNotFoundError(f"{executable!r} not found on PATH")
    return path


def mafft_version(executable: str = "mafft") -> str:
    """Best-effort version string. Some MAFFT builds print --version to stderr
    and/or exit non-zero for it, so both streams and the exit code are
    tolerated here rather than treated as failure."""
    try:
        proc = subprocess.run(
            [executable, "--version"], capture_output=True, text=True, timeout=10
        )
    except (FileNotFoundError, OSError):
        raise MafftNotFoundError(f"{executable!r} not found or not runnable") from None
    text = (proc.stdout + proc.stderr).strip()
    return text.splitlines()[0] if text else "unknown"


def run_mafft(
    input_fasta: Path,
    executable: str = "mafft",
    extra_args: tuple[str, ...] = (),
) -> MafftResult:
    find_mafft(executable)  # raise a clear, specific error before we try to run anything
    version = mafft_version(executable)
    command = (executable, *extra_args, str(input_fasta))
    proc = subprocess.run(command, capture_output=True, text=True)
    return MafftResult(
        command=command,
        version=version,
        stdout=proc.stdout,
        stderr=proc.stderr,
        exit_code=proc.returncode,
    )
