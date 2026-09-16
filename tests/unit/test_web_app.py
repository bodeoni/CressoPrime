import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from cress_primer.manifest import RunManifest, StageRecord, StageStatus  # noqa: E402
from cress_primer.web import app as app_module  # noqa: E402

client = TestClient(app_module.app)


@pytest.fixture(autouse=True)
def isolated_web_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(app_module, "WEB_RUNS_DIR", tmp_path)
    monkeypatch.setattr(app_module.registry, "start", lambda *a, **k: None)
    yield tmp_path


def upload(content: bytes, filename: str = "in.fasta"):
    return client.post(
        "/runs", files={"fasta": (filename, content, "text/plain")}, follow_redirects=False
    )


def test_index_renders():
    resp = client.get("/")
    assert resp.status_code == 200
    assert "CressoPrime" in resp.text


def test_oversized_upload_is_rejected():
    big = b">seq\n" + b"A" * (6 * 1024 * 1024)
    resp = upload(big, "big.fasta")
    assert resp.status_code == 413


def test_valid_upload_redirects_to_run_page():
    resp = upload(b">seq1\nACGTACGTACGT\n")
    assert resp.status_code == 303
    assert resp.headers["location"].startswith("/runs/")


def test_invalid_fasta_is_rejected_with_message():
    resp = upload(b"not a fasta file at all", "bad.fasta")
    assert resp.status_code == 200
    assert "Couldn" in resp.text
    assert "bad.fasta" in resp.text


def test_unknown_run_id_404s():
    resp = client.get("/runs/doesnotexist")
    assert resp.status_code == 404


def test_status_page_reflects_done_state(isolated_web_runs):
    resp = upload(b">seq1\nACGTACGTACGT\n")
    run_id = resp.headers["location"].rsplit("/", 1)[-1]
    pipeline_dir = isolated_web_runs / run_id / "run"
    (pipeline_dir / "stages" / "10_visualization_and_report").mkdir(parents=True)

    manifest = RunManifest(run_id=run_id)
    manifest.stages["10_visualization_and_report"] = StageRecord(
        name="10_visualization_and_report", version="1", status=StageStatus.COMPLETED, cache_key="x"
    )
    manifest.save(pipeline_dir / "manifest.json")

    status_resp = client.get(f"/runs/{run_id}")
    assert status_resp.status_code == 200
    assert 'class="banner done"' in status_resp.text


def test_status_page_reflects_awaiting_review_state(isolated_web_runs):
    resp = upload(b">seq1\nACGTACGTACGT\n")
    run_id = resp.headers["location"].rsplit("/", 1)[-1]
    pipeline_dir = isolated_web_runs / run_id / "run"
    pipeline_dir.mkdir(parents=True)
    (pipeline_dir / "qc_summary.txt").write_text("2 unique start variants found")

    manifest = RunManifest(run_id=run_id)
    manifest.stages["02_rotation_qc"] = StageRecord(
        name="02_rotation_qc",
        version="1",
        status=StageStatus.AWAITING_REVIEW,
        cache_key="x",
        output_paths={"qc_summary": "qc_summary.txt"},
    )
    manifest.save(pipeline_dir / "manifest.json")

    status_resp = client.get(f"/runs/{run_id}")
    assert status_resp.status_code == 200
    assert 'class="banner awaiting_review"' in status_resp.text
    assert "2 unique start variants found" in status_resp.text


def test_continue_endpoint_redirects(isolated_web_runs):
    resp = upload(b">seq1\nACGTACGTACGT\n")
    run_id = resp.headers["location"].rsplit("/", 1)[-1]

    continue_resp = client.post(f"/runs/{run_id}/continue", follow_redirects=False)
    assert continue_resp.status_code == 303
    assert continue_resp.headers["location"] == f"/runs/{run_id}"


# ---------- new input sources: paste raw, examples, quick scan ----------


def test_paste_raw_creates_a_run():
    resp = client.post(
        "/runs", data={"raw_fasta": ">seq1\nACGTACGTACGT\n"}, follow_redirects=False
    )
    assert resp.status_code == 303
    assert resp.headers["location"].startswith("/runs/")


def test_example_dataset_creates_a_run():
    resp = client.post("/runs", data={"example": "eacmva"}, follow_redirects=False)
    assert resp.status_code == 303


def test_unknown_example_is_rejected():
    resp = client.post("/runs", data={"example": "not-a-real-example"})
    assert resp.status_code == 200
    assert "unknown example dataset" in resp.text


def test_no_input_source_is_rejected():
    resp = client.post("/runs", data={})
    assert resp.status_code == 200
    assert "provide a FASTA file" in resp.text


def test_peek_reports_stats_for_pasted_text():
    resp = client.post("/peek", data={"raw_fasta": ">seq1\nACGTACGTACGT\n"})
    assert resp.status_code == 200
    body = resp.json()
    assert body["ok"] is True
    assert body["record_count"] == 1
    assert body["avg_length"] == 12


def test_peek_reports_failure_reason_for_garbage():
    resp = client.post("/peek", data={"raw_fasta": "not a fasta file"})
    assert resp.status_code == 200
    body = resp.json()
    assert body["ok"] is False
    assert body["reason"]


def test_peek_with_no_input_reports_not_ok():
    resp = client.post("/peek", data={})
    assert resp.status_code == 200
    assert resp.json()["ok"] is False
