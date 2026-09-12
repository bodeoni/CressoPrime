from __future__ import annotations

import subprocess
import sys
import threading
from pathlib import Path

MAX_CONCURRENT_RUNS = 2
MAX_UPLOAD_BYTES = 5 * 1024 * 1024


class TooManyRunsError(RuntimeError):
    pass


class RunRegistry:
    """Tracks currently-alive pipeline subprocesses so the server never runs
    more than `max_concurrent` at once.

    Deliberately holds no historical state -- whether a given run is done,
    paused, or failed always comes from disk (manifest.json / the log file),
    never from here. This registry only answers "how many are alive right
    now", so a server restart can never corrupt what a run page shows.
    """

    def __init__(self, max_concurrent: int = MAX_CONCURRENT_RUNS) -> None:
        self._max_concurrent = max_concurrent
        self._active: dict[str, subprocess.Popen] = {}
        self._lock = threading.Lock()

    def _prune_locked(self) -> None:
        finished = [run_id for run_id, proc in self._active.items() if proc.poll() is not None]
        for run_id in finished:
            del self._active[run_id]

    def start(
        self, run_id: str, cli_args: list[str], log_path: Path, append_log: bool = False
    ) -> None:
        """Spawns `python -m cress_primer.cli <cli_args>` with stdout/stderr
        redirected to log_path (truncated by default; append_log=True keeps
        a paused run's earlier output when resuming). Raises
        TooManyRunsError without spawning anything if the concurrency cap is
        already reached.
        """
        with self._lock:
            self._prune_locked()
            if len(self._active) >= self._max_concurrent:
                raise TooManyRunsError(
                    f"already running {len(self._active)} pipeline run(s) (max {self._max_concurrent}); "
                    "try again shortly"
                )
            with log_path.open("a" if append_log else "w") as log_file:
                proc = subprocess.Popen(
                    [sys.executable, "-m", "cress_primer.cli", *cli_args],
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                )
            self._active[run_id] = proc

    def is_active(self, run_id: str) -> bool:
        with self._lock:
            self._prune_locked()
            return run_id in self._active
