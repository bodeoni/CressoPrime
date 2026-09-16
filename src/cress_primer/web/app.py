from __future__ import annotations

import asyncio
import io
import json
import tempfile
import uuid
import zipfile
from pathlib import Path

from fastapi import FastAPI, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, RedirectResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates

from cress_primer.config import DEFAULT_NONANUCLEOTIDE
from cress_primer.fasta_sniff import sniff_fasta
from cress_primer.manifest import RunManifest, StageStatus
from cress_primer.web.results import build_exclusions_view, build_pairs_view
from cress_primer.web.runs import MAX_UPLOAD_BYTES, RunRegistry, TooManyRunsError

WEB_RUNS_DIR = Path("web_runs").resolve()
TEMPLATES_DIR = Path(__file__).parent / "templates"
STATIC_DIR = Path(__file__).parent / "static"
EXAMPLES_DIR = Path(__file__).parent / "examples"
EXAMPLES = {"eacmva": EXAMPLES_DIR / "EACMVA.fasta", "acmva": EXAMPLES_DIR / "ACMVA.fasta"}
REPORT_STAGE = "10_visualization_and_report"
PAIRING_STAGE = "08_pairing"
DESIGN_STAGE = "primer3_design"
ROTATION_QC_STAGE = "02_rotation_qc"
ANCHOR_ROTATION_STAGE = "01_anchor_and_rotation"


def _mtime_version(path: Path) -> str:
    try:
        return str(int(path.stat().st_mtime))
    except FileNotFoundError:
        return "0"


# Cache-busting query param per static asset, so a browser (or an edge cache
# like Cloudflare) that already cached an older style.css/logo/workflow
# image is forced to refetch after a deploy, instead of rendering fresh HTML
# against a stale stylesheet -- computed once at process start (a redeploy
# always restarts the process), not per request.
ASSET_VERSIONS = {
    "style": _mtime_version(STATIC_DIR / "style.css"),
    "logo": _mtime_version(STATIC_DIR / "images" / "logo.png"),
    "workflow": _mtime_version(STATIC_DIR / "images" / "workflow.png"),
}

app = FastAPI(title="CRESS Primer")
app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")
templates = Jinja2Templates(directory=str(TEMPLATES_DIR))
registry = RunRegistry()


def _render(request: Request, template_name: str, **context) -> HTMLResponse:
    return templates.TemplateResponse(
        request, template_name, {"asset_versions": ASSET_VERSIONS, **context}
    )


class InputError(Exception):
    pass


class InputTooLargeError(InputError):
    pass


async def _resolve_input_bytes(
    fasta: UploadFile | None, raw_fasta: str, example: str
) -> tuple[bytes, str]:
    """Exactly one of a file upload, pasted text, or a bundled example name
    resolves the FASTA content -- shared by the quick-scan endpoint and the
    real run-creation endpoint so they can never disagree on what counts as
    valid input.
    """
    if example:
        path = EXAMPLES.get(example)
        if path is None or not path.exists():
            raise InputError(f"unknown example dataset: {example}")
        return path.read_bytes(), path.name

    if raw_fasta.strip():
        data = raw_fasta.encode("utf-8")
        if len(data) > MAX_UPLOAD_BYTES:
            raise InputTooLargeError(f"pasted sequence too large (max {MAX_UPLOAD_BYTES // (1024 * 1024)}MB)")
        return data, "pasted.fasta"

    if fasta is not None and fasta.filename:
        data = bytearray()
        while True:
            chunk = await fasta.read(65536)
            if not chunk:
                break
            data.extend(chunk)
            if len(data) > MAX_UPLOAD_BYTES:
                raise InputTooLargeError(f"file too large (max {MAX_UPLOAD_BYTES // (1024 * 1024)}MB)")
        return bytes(data), fasta.filename

    raise InputError("provide a FASTA file, pasted sequence, or example dataset")


def _run_dir(run_id: str) -> Path:
    # run_id is always a fresh uuid4 hex we generated ourselves, never
    # user-supplied text, so there's no path-traversal surface here -- still
    # validated defensively in case a stale/garbage id is requested directly.
    if not run_id.isalnum():
        raise HTTPException(404, "run not found")
    path = WEB_RUNS_DIR / run_id
    if not path.is_dir():
        raise HTTPException(404, "run not found")
    return path


def _pipeline_dir(run_id: str) -> Path:
    return _run_dir(run_id) / "run"


def _describe_run(run_id: str) -> dict:
    run_dir = _run_dir(run_id)
    pipeline_dir = run_dir / "run"
    log_path = run_dir / "log.txt"
    manifest_path = pipeline_dir / "manifest.json"

    log_text = log_path.read_text() if log_path.exists() else ""
    active = registry.is_active(run_id)

    manifest: RunManifest | None = None
    if manifest_path.exists():
        try:
            manifest = RunManifest.load(manifest_path)
        except (json.JSONDecodeError, KeyError):
            manifest = None  # being written concurrently; try again next poll

    state = "starting"
    qc_summary_text = None
    error_text = None
    pairs_view: list[dict] = []
    map_svg = None
    pair_count_before_cap = None
    # Stage 01 writes exclusions.json as soon as it completes -- long before
    # Stage 10's report exists -- so this is available during an
    # awaiting_review pause too, not just once the run is fully done.
    exclusions_view = build_exclusions_view(pipeline_dir)

    if manifest is not None:
        report_record = manifest.stages.get(REPORT_STAGE)
        awaiting = [name for name, r in manifest.stages.items() if r.status == StageStatus.AWAITING_REVIEW]
        failed = [name for name, r in manifest.stages.items() if r.status == StageStatus.FAILED]

        if report_record is not None and report_record.status == StageStatus.COMPLETED:
            state = "done"
            pairs_view = build_pairs_view(pipeline_dir)
            map_svg_path = pipeline_dir / "stages" / REPORT_STAGE / "map.svg"
            if map_svg_path.exists():
                map_svg = map_svg_path.read_text()
            rankings_path = pipeline_dir / "stages" / "ranking" / "rankings.json"
            if rankings_path.exists():
                pair_count_before_cap = json.loads(rankings_path.read_text()).get("pair_count_before_cap")
        elif active:
            state = "running"
        elif awaiting:
            state = "awaiting_review"
            qc_record = manifest.stages.get(ROTATION_QC_STAGE)
            if qc_record is not None:
                qc_rel_path = qc_record.output_paths.get("qc_summary")
                if qc_rel_path:
                    qc_summary_text = (pipeline_dir / qc_rel_path).read_text()
        elif failed:
            state = "failed"
            error_text = manifest.stages[failed[0]].error
        else:
            state = "failed"
            error_text = "the run stopped before completing, with no recorded error"
    elif active:
        state = "starting"
    else:
        state = "failed"
        error_text = "the run exited before producing a manifest -- see the log below"

    return {
        "run_id": run_id,
        "state": state,
        "log_text": log_text,
        "qc_summary_text": qc_summary_text,
        "error_text": error_text,
        "pairs_view": pairs_view,
        "map_svg": map_svg,
        "pair_count_before_cap": pair_count_before_cap,
        "exclusions_view": exclusions_view,
    }


@app.get("/", response_class=HTMLResponse)
async def index(request: Request):
    return _render(request, "index.html", default_nonanucleotide=DEFAULT_NONANUCLEOTIDE)


@app.post("/peek")
async def peek(
    fasta: UploadFile | None = File(None), raw_fasta: str = Form(""), example: str = Form("")
):
    """Quick, pre-run scan (sequence count / avg length / avg GC%) so the
    upload card can show something real before a run is even started."""
    try:
        data, _name = await _resolve_input_bytes(fasta, raw_fasta, example)
    except InputError as exc:
        return {"ok": False, "reason": str(exc)}

    with tempfile.NamedTemporaryFile(suffix=".fasta") as tmp:
        tmp.write(data)
        tmp.flush()
        result = sniff_fasta(Path(tmp.name))

    return {
        "ok": result.ok,
        "reason": result.reason,
        "record_count": result.record_count,
        "avg_length": round(result.avg_length),
        "avg_gc_percent": round(result.avg_gc_percent, 1),
    }


@app.post("/runs")
async def create_run(
    request: Request,
    fasta: UploadFile | None = File(None),
    raw_fasta: str = Form(""),
    example: str = Form(""),
    topology: str = Form("circular"),
    min_length: int = Form(18),
    max_length: int = Form(22),
    target_tm: float = Form(60.0),
    product_size_min: int = Form(100),
    product_size_max: int = Form(1000),
    gc_clamp: int = Form(0),
    primer3_num_return: int = Form(5),
    max_final_pairs: int = Form(15),
    max_degenerate_positions: int = Form(3),
    max_tm_difference: float = Form(5.0),
    nonanucleotide: str = Form(DEFAULT_NONANUCLEOTIDE),
    rotated_input: bool = Form(False),
):
    content_length = request.headers.get("content-length")
    if content_length and int(content_length) > MAX_UPLOAD_BYTES:
        raise HTTPException(413, f"file too large (max {MAX_UPLOAD_BYTES // (1024 * 1024)}MB)")

    try:
        data, source_name = await _resolve_input_bytes(fasta, raw_fasta, example)
    except InputTooLargeError as exc:
        raise HTTPException(413, str(exc)) from exc
    except InputError as exc:
        return _render(request, "index.html", default_nonanucleotide=DEFAULT_NONANUCLEOTIDE, error=str(exc))

    run_id = uuid.uuid4().hex[:12]
    run_dir = WEB_RUNS_DIR / run_id
    run_dir.mkdir(parents=True)

    fasta_path = run_dir / "input.fasta"
    fasta_path.write_bytes(data)

    sniff = sniff_fasta(fasta_path)
    if not sniff.ok:
        return _render(request, "index.html", default_nonanucleotide=DEFAULT_NONANUCLEOTIDE, error=f"{source_name}: {sniff.reason}")

    pipeline_dir = run_dir / "run"
    cli_args = [
        "run",
        "--input", str(fasta_path),
        "--outdir", str(pipeline_dir),
        "--topology", "linear" if topology == "linear" else "circular",
        "--min-length", str(min_length),
        "--max-length", str(max_length),
        "--target-tm", str(target_tm),
        "--product-size-min", str(product_size_min),
        "--product-size-max", str(product_size_max),
        "--gc-clamp", str(gc_clamp),
        "--primer3-num-return", str(primer3_num_return),
        "--max-final-pairs", str(max_final_pairs),
        "--max-degenerate-positions", str(max_degenerate_positions),
        "--max-tm-difference", str(max_tm_difference),
        "--nonanucleotide", nonanucleotide,
    ]
    if rotated_input:
        cli_args.append("--rotated")
    (run_dir / "cli_args.json").write_text(json.dumps(cli_args))

    try:
        registry.start(run_id, cli_args, run_dir / "log.txt")
    except TooManyRunsError as exc:
        return _render(request, "index.html", default_nonanucleotide=DEFAULT_NONANUCLEOTIDE, error=str(exc))

    return RedirectResponse(f"/runs/{run_id}", status_code=303)


@app.get("/runs/{run_id}", response_class=HTMLResponse)
async def run_status(request: Request, run_id: str):
    _run_dir(run_id)  # 404s early if the id is bogus
    return _render(request, "run.html", **_describe_run(run_id))


@app.post("/runs/{run_id}/continue")
async def continue_run(run_id: str):
    run_dir = _run_dir(run_id)
    base_args = json.loads((run_dir / "cli_args.json").read_text())
    try:
        registry.start(run_id, [*base_args, "--resume", "--acknowledge-review"], run_dir / "log.txt", append_log=True)
    except TooManyRunsError:
        pass  # surfaced on the status page's next poll via the busy state, not fatal here
    return RedirectResponse(f"/runs/{run_id}", status_code=303)


@app.get("/runs/{run_id}/events")
async def run_events(run_id: str):
    run_dir = _run_dir(run_id)
    log_path = run_dir / "log.txt"

    async def stream():
        pos = 0
        while True:
            if log_path.exists():
                text = log_path.read_text()
                if len(text) > pos:
                    for line in text[pos:].splitlines():
                        yield f"data: {line}\n\n"
                    pos = len(text)
            if not registry.is_active(run_id):
                yield "event: done\ndata: finished\n\n"
                return
            await asyncio.sleep(1)

    return StreamingResponse(stream(), media_type="text/event-stream")


@app.get("/runs/{run_id}/report")
async def run_report(run_id: str):
    report_path = _pipeline_dir(run_id) / "stages" / REPORT_STAGE / "report.html"
    if not report_path.exists():
        raise HTTPException(404, "report not ready")
    return FileResponse(report_path)


@app.get("/runs/{run_id}/download")
async def run_download(run_id: str):
    stage_dir = _pipeline_dir(run_id) / "stages" / REPORT_STAGE
    if not stage_dir.is_dir():
        raise HTTPException(404, "report not ready")

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in stage_dir.iterdir():
            if path.is_file():
                zf.write(path, arcname=path.name)
    buffer.seek(0)

    return StreamingResponse(
        iter([buffer.getvalue()]),
        media_type="application/zip",
        headers={"Content-Disposition": f'attachment; filename="cress-primer-{run_id}.zip"'},
    )
