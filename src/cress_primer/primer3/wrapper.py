from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from typing import Any


class Primer3NotFoundError(RuntimeError):
    pass


@dataclass(frozen=True)
class Primer3Result:
    command: tuple[str, ...]
    version: str
    fields: dict[str, str]
    stdout: str
    stderr: str
    exit_code: int


def find_primer3(executable: str = "primer3_core") -> str:
    path = shutil.which(executable)
    if path is None:
        raise Primer3NotFoundError(f"{executable!r} not found on PATH")
    return path


def primer3_version(executable: str = "primer3_core") -> str:
    """Best-effort version string via --about, which (unlike --version) prints
    a single clean line and exits 0."""
    try:
        proc = subprocess.run([executable, "--about"], capture_output=True, text=True, timeout=10)
    except (FileNotFoundError, OSError):
        raise Primer3NotFoundError(f"{executable!r} not found or not runnable") from None
    text = (proc.stdout + proc.stderr).strip()
    return text.splitlines()[0] if text else "unknown"


def _to_boulder_io(seq_args: dict[str, Any], global_args: dict[str, Any]) -> str:
    """Serializes to Boulder-IO: one KEY=VALUE line per record, ended by a
    line containing only '='. Values are written as-is via str() -- callers
    are responsible for pre-formatting primer3's own list/range syntax (e.g.
    "20,40,250,40" for a region-list row, "100-1000" for a size range); this
    function only knows the record format, not primer3's semantics.
    """
    lines = [f"{key}={value}" for key, value in {**seq_args, **global_args}.items()]
    lines.append("=")
    return "\n".join(lines) + "\n"


def _parse_boulder_io(text: str) -> dict[str, str]:
    fields: dict[str, str] = {}
    for line in text.splitlines():
        if not line or line == "=":
            continue
        key, _, value = line.partition("=")
        fields[key] = value
    return fields


def run_primer3(
    seq_args: dict[str, Any],
    global_args: dict[str, Any],
    executable: str = "primer3_core",
    timeout: float = 30.0,
) -> Primer3Result:
    find_primer3(executable)  # raise a clear, specific error before we try to run anything
    version = primer3_version(executable)
    command = (executable,)
    boulder_input = _to_boulder_io(seq_args, global_args)
    proc = subprocess.run(
        command, input=boulder_input, capture_output=True, text=True, timeout=timeout
    )
    # primer3_core still writes Boulder-IO output (often including a
    # PRIMER_ERROR field with a specific message) even when it exits
    # non-zero -- parse regardless of exit code so callers can surface that
    # message instead of just "primer3 failed".
    fields = _parse_boulder_io(proc.stdout)
    return Primer3Result(
        command=command,
        version=version,
        fields=fields,
        stdout=proc.stdout,
        stderr=proc.stderr,
        exit_code=proc.returncode,
    )
