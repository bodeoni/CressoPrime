import subprocess
import time

import pytest

from cress_primer.web.runs import RunRegistry, TooManyRunsError


def _use_sleep_instead_of_cli(monkeypatch, seconds):
    """RunRegistry.start() always builds a `python -m cress_primer.cli ...`
    command -- swap the actual subprocess for a short `sleep` so these tests
    exercise the real locking/counting logic without running the pipeline.
    """
    real_popen = subprocess.Popen

    def fake_popen(cmd, **kwargs):
        return real_popen(["sleep", str(seconds)], **kwargs)

    monkeypatch.setattr("cress_primer.web.runs.subprocess.Popen", fake_popen)


def test_start_respects_concurrency_cap(tmp_path, monkeypatch):
    _use_sleep_instead_of_cli(monkeypatch, 2)
    registry = RunRegistry(max_concurrent=2)

    registry.start("run1", ["run"], tmp_path / "log1.txt")
    registry.start("run2", ["run"], tmp_path / "log2.txt")

    with pytest.raises(TooManyRunsError):
        registry.start("run3", ["run"], tmp_path / "log3.txt")

    assert registry.is_active("run1")
    assert registry.is_active("run2")
    assert not registry.is_active("run3")


def test_slot_frees_up_after_process_finishes(tmp_path, monkeypatch):
    _use_sleep_instead_of_cli(monkeypatch, 1)
    registry = RunRegistry(max_concurrent=1)

    registry.start("run1", ["run"], tmp_path / "log1.txt")
    with pytest.raises(TooManyRunsError):
        registry.start("run2", ["run"], tmp_path / "log2.txt")

    time.sleep(1.5)

    registry.start("run3", ["run"], tmp_path / "log3.txt")
    assert registry.is_active("run3")


def test_log_file_is_truncated_by_default_and_appended_on_resume(tmp_path, monkeypatch):
    _use_sleep_instead_of_cli(monkeypatch, 1)
    registry = RunRegistry(max_concurrent=2)
    log_path = tmp_path / "log.txt"
    log_path.write_text("previous run's output\n")

    registry.start("run1", ["run"], log_path)
    assert log_path.read_text() == ""

    time.sleep(1.5)
    log_path.write_text("first attempt\n")
    registry.start("run1", ["run"], log_path, append_log=True)
    assert log_path.read_text() == "first attempt\n"
