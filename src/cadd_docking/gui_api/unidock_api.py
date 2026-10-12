"""UniDock GUI API routes."""

from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
from typing import Any

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse

from caddforge.core.job_registry import get_job
from caddforge.core.runtime_helpers import normalize_registry_path
from caddforge_gui.plugin_runtime import (
    decode_path_token,
    encode_path_token,
    ensure_job_within_run_dir,
    job_upload_dir,
    list_tool_jobs,
    make_staging_dir,
    move_to_directory,
    submit_gui_workflow,
    store_upload,
)

from cadd_docking.gui_backend_shared import (
    _build_surroundings_pdb,
    _extract_record_for_score_row,
    _find_receptor_artifact,
    _guess_viewer_format,
    _is_within,
    _iter_sdf_records,
    _make_complex_pdb,
    _normalize_pdb_file_inplace,
    _parse_best_scores_csv,
    _parse_bool,
    _parse_cli_args,
    _parse_list,
    _parse_optional_float,
    _parse_optional_int,
    _parse_optional_path,
    _prune_complex_cache,
    _resolve_pose_path,
    _resolve_receptor_from_config,
    _strip_hydrogens_from_sdf_text,
    detect_available_backends,
)
from cadd_docking.unidock.workflow import UniDockConfig, UniDockWorkflow

router = APIRouter()

def _iter_unidock_jobs() -> list[dict[str, Any]]:
    return list_tool_jobs("unidock", section="docking")



@router.get("/unidock/config")
def unidock_config() -> dict[str, Any]:
    """Return example config for UniDock."""
    return {"config": UniDockConfig.example_dict()}


@router.get("/unidock/backends")
def unidock_backends() -> dict[str, Any]:
    """Return available compute backends for UniDock jobs."""
    return detect_available_backends()


@router.get("/unidock/jobs")
def unidock_jobs() -> dict[str, Any]:
    """List UniDock jobs from the registry."""
    return {"items": _iter_unidock_jobs()}


@router.get("/unidock/analysis/{job_id}")
def unidock_analysis(job_id: str) -> dict[str, Any]:
    """Return summary and pose artifacts for a UniDock job."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found or missing run directory.")

    run_dir = Path(job.run_directory).resolve()
    if not run_dir.exists():
        raise HTTPException(status_code=404, detail="Run directory does not exist.")

    results_dir = run_dir / "results"
    results_json_path = results_dir / "results.json"
    if not results_json_path.exists():
        raise HTTPException(status_code=404, detail="results.json not found.")

    try:
        payload = json.loads(results_json_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise HTTPException(status_code=500, detail="results.json is invalid JSON.") from exc

    pose_files = sorted(results_dir.rglob("*_out.sdf"))
    artifacts: list[dict[str, Any]] = []
    for path in pose_files:
        token = encode_path_token(path)
        best_score: float | None = UniDockWorkflow._extract_best_score(path)
        artifacts.append(
            {
                "name": path.name,
                "path": str(path),
                "format": _guess_viewer_format(path),
                "best_score": best_score,
                "token": token,
                "url": f"/api/v1/ext/docking/unidock/analysis/{job_id}/files/{token}",
                "viewer_url": f"/api/v1/ext/docking/unidock/analysis/{job_id}/poses-noh/{token}",
                "complex_url": f"/api/v1/ext/docking/unidock/analysis/{job_id}/complex/{token}",
                "surroundings_url": f"/api/v1/ext/docking/unidock/analysis/{job_id}/surroundings/{token}?radius=5.0",
            }
        )

    csv_path = results_dir / "best_scores.csv"
    csv_url = None
    score_rows: list[dict[str, Any]] = []
    if csv_path.exists():
        csv_url = f"/api/v1/ext/docking/unidock/analysis/{job_id}/files/{encode_path_token(csv_path)}"
        score_rows = _parse_best_scores_csv(csv_path)
        for idx, row in enumerate(score_rows):
            pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
            row["pose_file_exists"] = bool(pose_path)
            row["ligand_pose_url"] = f"/api/v1/ext/docking/unidock/analysis/{job_id}/ligand-pose/{idx}"
            row["ligand_complex_url"] = f"/api/v1/ext/docking/unidock/analysis/{job_id}/ligand-complex/{idx}"
            row["ligand_surroundings_url"] = (
                f"/api/v1/ext/docking/unidock/analysis/{job_id}/ligand-surroundings/{idx}?radius=5.0"
            )

    receptor_file = None
    receptor_path = _resolve_receptor_from_config(run_dir, "receptor_path") or _find_receptor_artifact(run_dir)
    if receptor_path is not None and _is_within(receptor_path, run_dir):
        receptor_file = {
            "name": receptor_path.name,
            "path": str(receptor_path),
            "format": _guess_viewer_format(receptor_path),
            "url": f"/api/v1/ext/docking/unidock/analysis/{job_id}/files/{encode_path_token(receptor_path)}",
        }

    return {
        "job_id": job_id,
        "run_directory": str(run_dir),
        "summary": payload,
        "score_rows": score_rows,
        "receptor_file": receptor_file,
        "pose_files": artifacts,
        "best_scores_csv_url": csv_url,
    }


@router.get("/unidock/analysis/{job_id}/files/{token}")
def unidock_analysis_file(job_id: str, token: str):
    """Serve a UniDock analysis artifact file from the run directory."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")

    try:
        target = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid file path.")
    if not target.exists():
        raise HTTPException(status_code=404, detail="File not found.")

    return FileResponse(target)


@router.get("/unidock/analysis/{job_id}/surroundings/{token}")
def unidock_analysis_surroundings(job_id: str, token: str, radius: float = 5.0):
    """Serve receptor residues around the selected pose as a temporary PDB file."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")

    try:
        pose_path = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid pose path.")
    if not pose_path.exists():
        raise HTTPException(status_code=404, detail="Pose file not found.")

    run_dir = Path(job.run_directory).resolve()
    receptor_path = _resolve_receptor_from_config(run_dir, "receptor_path") or _find_receptor_artifact(run_dir)
    if receptor_path is None or not receptor_path.exists():
        raise HTTPException(status_code=404, detail="No receptor artifact found for this job.")

    radius = max(0.1, min(12.0, radius))
    cache_dir = run_dir / "results" / "viewer_cache"
    radius_tag = str(int(math.floor(radius * 10.0))).zfill(3)
    out_path = cache_dir / f"{pose_path.stem}_surroundings_r{radius_tag}.pdb"
    if not out_path.exists():
        _build_surroundings_pdb(receptor_path, pose_path, out_path, radius_angstrom=radius)
    if out_path.exists():
        _normalize_pdb_file_inplace(out_path)
    return FileResponse(out_path)


@router.get("/unidock/analysis/{job_id}/poses-noh/{token}")
def unidock_analysis_pose_without_hydrogen(job_id: str, token: str):
    """Serve a hydrogen-filtered SDF view for Mol* visualization."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")
    try:
        pose_path = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid pose path.")
    if not pose_path.exists():
        raise HTTPException(status_code=404, detail="Pose file not found.")

    run_dir = Path(job.run_directory).resolve()
    cache_dir = run_dir / "results" / "viewer_cache"
    out_path = cache_dir / f"{pose_path.stem}_noh.sdf"
    if not out_path.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        text = pose_path.read_text(encoding="utf-8", errors="ignore")
        out_path.write_text(_strip_hydrogens_from_sdf_text(text), encoding="utf-8")
    return FileResponse(out_path)


@router.get("/unidock/analysis/{job_id}/complex/{token}")
def unidock_analysis_complex(job_id: str, token: str, hide_ligand_h: bool = True):
    """Serve protein+ligand complex (PDB) for the selected pose token."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")
    try:
        pose_path = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid pose path.")
    if not pose_path.exists():
        raise HTTPException(status_code=404, detail="Pose file not found.")

    run_dir = Path(job.run_directory).resolve()
    receptor_path = _find_receptor_artifact(run_dir)
    if receptor_path is None or not receptor_path.exists():
        raise HTTPException(status_code=404, detail="No receptor artifact found for this job.")

    records = _iter_sdf_records(pose_path)
    if not records:
        raise HTTPException(status_code=404, detail="No ligand records found in pose file.")
    cache_dir = run_dir / "results" / "viewer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    mode_tag = "lig_noh" if hide_ligand_h else "lig_h"
    out_path = cache_dir / f"{pose_path.stem}_complex_{mode_tag}.pdb"
    if not out_path.exists():
        _make_complex_pdb(
            receptor_path,
            records[0],
            out_path,
            include_ligand_hydrogens=not hide_ligand_h,
            include_receptor_hetatm=False,
        )
    else:
        out_path.touch()
    _prune_complex_cache(cache_dir, max_files=10)
    return FileResponse(out_path)


def _get_score_row_for_index(run_dir: Path, row_index: int) -> dict[str, Any]:
    csv_path = run_dir / "results" / "best_scores.csv"
    rows = _parse_best_scores_csv(csv_path)
    if row_index < 0 or row_index >= len(rows):
        raise IndexError("Score row index out of range.")
    return rows[row_index]


@router.get("/unidock/analysis/{job_id}/ligand-pose/{row_index}")
def unidock_analysis_ligand_pose(job_id: str, row_index: int):
    """Serve one ligand pose extracted from best_scores.csv row mapping."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")

    run_dir = Path(job.run_directory).resolve()
    rows = _parse_best_scores_csv(run_dir / "results" / "best_scores.csv")
    try:
        row = _get_score_row_for_index(run_dir, row_index)
    except IndexError:
        raise HTTPException(status_code=404, detail="Score row not found.")

    pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
    if pose_path is None:
        raise HTTPException(status_code=404, detail="Pose file not found for score row.")

    ligand_key = str(row.get("ligand", "")).strip()
    cache_dir = run_dir / "results" / "viewer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_path = cache_dir / f"row_{row_index:08d}_{_normalize_ligand_key(ligand_key) or 'ligand'}_noh.sdf"
    if not out_path.exists():
        record = _extract_record_for_score_row(rows, row_index, pose_path)
        if record is None:
            raise HTTPException(status_code=404, detail="Could not resolve ligand pose in source SDF.")
        out_path.write_text(_strip_hydrogens_from_sdf_text(record + "$$$$\n"), encoding="utf-8")
    return FileResponse(out_path)


@router.get("/unidock/analysis/{job_id}/ligand-complex/{row_index}")
def unidock_analysis_ligand_complex(job_id: str, row_index: int, hide_ligand_h: bool = True):
    """Serve protein+selected-ligand complex (PDB) from one score-row mapping."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")

    run_dir = Path(job.run_directory).resolve()
    receptor_path = _find_receptor_artifact(run_dir)
    if receptor_path is None or not receptor_path.exists():
        raise HTTPException(status_code=404, detail="No receptor artifact found for this job.")
    rows = _parse_best_scores_csv(run_dir / "results" / "best_scores.csv")
    try:
        row = _get_score_row_for_index(run_dir, row_index)
    except IndexError:
        raise HTTPException(status_code=404, detail="Score row not found.")
    pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
    if pose_path is None:
        raise HTTPException(status_code=404, detail="Pose file not found for score row.")
    record = _extract_record_for_score_row(rows, row_index, pose_path)
    if record is None:
        raise HTTPException(status_code=404, detail="Could not resolve ligand pose in source SDF.")

    cache_dir = run_dir / "results" / "viewer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    mode_tag = "lig_noh" if hide_ligand_h else "lig_h"
    out_path = cache_dir / f"row_{row_index:08d}_complex_{mode_tag}.pdb"
    if not out_path.exists():
        _make_complex_pdb(
            receptor_path,
            record,
            out_path,
            include_ligand_hydrogens=not hide_ligand_h,
        )
    else:
        out_path.touch()
    _prune_complex_cache(cache_dir, max_files=10)
    return FileResponse(out_path)


@router.get("/unidock/analysis/{job_id}/ligand-surroundings/{row_index}")
def unidock_analysis_ligand_surroundings(job_id: str, row_index: int, radius: float = 5.0):
    """Serve receptor surroundings around one score-row ligand pose."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")

    run_dir = Path(job.run_directory).resolve()
    rows = _parse_best_scores_csv(run_dir / "results" / "best_scores.csv")
    receptor_path = _find_receptor_artifact(run_dir)
    if receptor_path is None or not receptor_path.exists():
        raise HTTPException(status_code=404, detail="No receptor artifact found for this job.")
    try:
        row = _get_score_row_for_index(run_dir, row_index)
    except IndexError:
        raise HTTPException(status_code=404, detail="Score row not found.")

    pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
    if pose_path is None:
        raise HTTPException(status_code=404, detail="Pose file not found for score row.")

    ligand_key = str(row.get("ligand", "")).strip()
    cache_dir = run_dir / "results" / "viewer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    ligand_pose_path = cache_dir / f"row_{row_index:08d}_{_normalize_ligand_key(ligand_key) or 'ligand'}.sdf"
    if not ligand_pose_path.exists():
        record = _extract_record_for_score_row(rows, row_index, pose_path)
        if record is None:
            raise HTTPException(status_code=404, detail="Could not resolve ligand pose in source SDF.")
        ligand_pose_path.write_text(record.strip() + "\n$$$$\n", encoding="utf-8")

    radius = max(0.1, min(12.0, radius))
    radius_tag = str(int(math.floor(radius * 10.0))).zfill(3)
    out_path = cache_dir / f"row_{row_index:08d}_surroundings_r{radius_tag}.pdb"
    if not out_path.exists():
        _build_surroundings_pdb(receptor_path, ligand_pose_path, out_path, radius_angstrom=radius)
    if out_path.exists():
        _normalize_pdb_file_inplace(out_path)
    return FileResponse(out_path)


@router.post("/unidock/run")
def unidock_run(payload: dict[str, Any]) -> dict[str, Any]:
    """Submit a UniDock job from GUI payload."""
    try:
        config = UniDockConfig.model_validate(payload)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    availability = detect_available_backends()
    backend_name = config.backend or "local"
    if backend_name not in availability["available"]:
        reason = availability["details"].get(backend_name, {}).get("reason")
        if reason:
            raise HTTPException(status_code=400, detail=f"Backend '{backend_name}' unavailable: {reason}")
        raise HTTPException(status_code=400, detail=f"Backend '{backend_name}' unavailable.")

    normalize_registry_path(config)
    workflow = UniDockWorkflow(config)
    job = workflow.prepare_job()
    return submit_gui_workflow(config, workflow, job, backend_name=backend_name, local_async=True)


@router.post("/unidock/run-upload")
async def unidock_run_upload(
    receptor_file: UploadFile | None = File(None),
    flex_file: UploadFile | None = File(None),
    single_ligand_file: UploadFile | None = File(None),
    ligand_index_file: UploadFile | None = File(None),
    ligand_multisdf_file: UploadFile | None = File(None),
    reference_ligand_file: UploadFile | None = File(None),
    slurm_env_pack_file: UploadFile | None = File(None),
    slurm_wheelhouse_file: UploadFile | None = File(None),
    slurm_requirements_file: UploadFile | None = File(None),
    backend: str = Form("local"),
    job_name: str | None = Form(None),
    center_x: str | None = Form(None),
    center_y: str | None = Form(None),
    center_z: str | None = Form(None),
    size_x: str = Form("20"),
    size_y: str = Form("20"),
    size_z: str = Form("20"),
    scoring: str = Form("vina"),
    search_mode: str | None = Form("balance"),
    exhaustiveness: str = Form("384"),
    num_modes: str = Form("9"),
    seed: str = Form("0"),
    max_gpu_memory: str = Form("0"),
    batch_size: str | None = Form(None),
    run_ligandprep: str | bool | None = Form(False),
    ligandprep_batch_size: str = Form("10000"),
    ligandprep_timeout_seconds: str = Form("3600"),
    output_dir_name: str = Form("docked_out"),
    keep_temporary_files: str | bool | None = Form(False),
    max_pending_postprocess_batches: str = Form("2"),
    extra_unidock_args: str | None = Form(None),
    slurm_partition: str | None = Form(None),
    slurm_time: str | None = Form(None),
    slurm_account: str | None = Form(None),
    slurm_nodes: str = Form("1"),
    slurm_ntasks: str = Form("1"),
    slurm_cpus_per_task: str = Form("1"),
    receptor_path: str | None = Form(None),
    flex_path: str | None = Form(None),
    single_ligand_path: str | None = Form(None),
    ligand_index_path: str | None = Form(None),
    ligand_multisdf_path: str | None = Form(None),
    reference_ligand_path: str | None = Form(None),
    slurm_env_pack_path: str | None = Form(None),
    slurm_wheelhouse_path: str | None = Form(None),
    slurm_requirements_path: str | None = Form(None),
    sbatch_options: str | None = Form(None),
    slurm_setup_commands: str | None = Form(None),
) -> dict[str, Any]:
    """Submit a UniDock job from uploaded files via GUI."""
    availability = detect_available_backends()
    if backend not in availability["available"]:
        reason = availability["details"].get(backend, {}).get("reason")
        if reason:
            raise HTTPException(status_code=400, detail=f"Backend '{backend}' unavailable: {reason}")
        raise HTTPException(status_code=400, detail=f"Backend '{backend}' unavailable.")

    receptor_path_value = _parse_optional_path(receptor_path)
    flex_path_value = _parse_optional_path(flex_path)
    single_ligand_path_value = _parse_optional_path(single_ligand_path)
    ligand_index_path_value = _parse_optional_path(ligand_index_path)
    ligand_multisdf_path_value = _parse_optional_path(ligand_multisdf_path)
    reference_ligand_path_value = _parse_optional_path(reference_ligand_path)
    slurm_env_pack_path_value = _parse_optional_path(slurm_env_pack_path)
    slurm_wheelhouse_path_value = _parse_optional_path(slurm_wheelhouse_path)
    slurm_requirements_path_value = _parse_optional_path(slurm_requirements_path)

    if (receptor_file is None) == (receptor_path_value is None):
        raise HTTPException(
            status_code=400,
            detail="Provide exactly one receptor input: receptor_file or receptor_path.",
        )
    if flex_file is not None and flex_path_value is not None:
        raise HTTPException(
            status_code=400,
            detail="Provide only one flexible receptor input: flex_file or flex_path.",
        )
    if reference_ligand_file is not None and reference_ligand_path_value is not None:
        raise HTTPException(
            status_code=400,
            detail="Provide only one reference ligand input: reference_ligand_file or reference_ligand_path.",
        )

    ligand_sources = [
        single_ligand_file is not None or single_ligand_path_value is not None,
        ligand_index_file is not None or ligand_index_path_value is not None,
        ligand_multisdf_file is not None or ligand_multisdf_path_value is not None,
    ]
    if sum(ligand_sources) != 1:
        raise HTTPException(
            status_code=400,
            detail=(
                "Provide exactly one ligand source: single_ligand_file/single_ligand_path, "
                "ligand_index_file/ligand_index_path, or ligand_multisdf_file/ligand_multisdf_path."
            ),
        )
    if single_ligand_file is not None and single_ligand_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one single ligand source.")
    if ligand_index_file is not None and ligand_index_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one ligand index source.")
    if ligand_multisdf_file is not None and ligand_multisdf_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one multi-SDF source.")
    if slurm_env_pack_file is not None and slurm_env_pack_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one env-pack source.")
    if slurm_wheelhouse_file is not None and slurm_wheelhouse_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one wheelhouse source.")
    if slurm_requirements_file is not None and slurm_requirements_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one requirements source.")

    staging_dir = make_staging_dir(runs_root=Path("runs"))

    async def _store(upload: UploadFile | None, default_name: str) -> Path | None:
        return await store_upload(upload, staging_dir, default_name=default_name)

    uploaded_receptor_path = await _store(receptor_file, "receptor.bin")
    uploaded_flex_path = await _store(flex_file, "flex.bin")
    uploaded_single_ligand_path = await _store(single_ligand_file, "single_ligand.bin")
    uploaded_ligand_index_path = await _store(ligand_index_file, "ligands.index")
    uploaded_ligand_multisdf_path = await _store(ligand_multisdf_file, "ligands.sdf")
    uploaded_reference_ligand_path = await _store(reference_ligand_file, "reference_ligand.bin")
    slurm_env_pack_uploaded = await _store(slurm_env_pack_file, "slurm_env_pack.bin")
    slurm_wheelhouse_uploaded = await _store(slurm_wheelhouse_file, "slurm_wheelhouse.bin")
    slurm_requirements_uploaded = await _store(slurm_requirements_file, "slurm_requirements.txt")

    try:
        normalized_search_mode: str | None = None
        if search_mode is not None:
            search_mode_text = search_mode.strip()
            if search_mode_text and search_mode_text.lower() not in {"none", "null"}:
                normalized_search_mode = search_mode_text

        config = UniDockConfig(
            receptor_path=uploaded_receptor_path or receptor_path_value,  # type: ignore[arg-type]
            flex_path=uploaded_flex_path or flex_path_value,
            ligand_path=uploaded_single_ligand_path or single_ligand_path_value,
            ligand_index_path=uploaded_ligand_index_path or ligand_index_path_value,
            ligand_multisdf_path=uploaded_ligand_multisdf_path or ligand_multisdf_path_value,
            reference_ligand_path=uploaded_reference_ligand_path or reference_ligand_path_value,
            backend=backend,
            job_name=(job_name.strip() or None) if job_name is not None else None,
            center_x=_parse_optional_float(center_x),
            center_y=_parse_optional_float(center_y),
            center_z=_parse_optional_float(center_z),
            size_x=float(size_x),
            size_y=float(size_y),
            size_z=float(size_z),
            scoring=scoring,  # type: ignore[arg-type]
            search_mode=normalized_search_mode,  # type: ignore[arg-type]
            exhaustiveness=int(exhaustiveness),
            num_modes=int(num_modes),
            seed=int(seed),
            max_gpu_memory=int(max_gpu_memory),
            batch_size=_parse_optional_int(batch_size),
            run_ligandprep=_parse_bool(run_ligandprep, default=False),
            ligandprep_batch_size=int(ligandprep_batch_size),
            ligandprep_timeout_seconds=int(ligandprep_timeout_seconds),
            output_dir_name=output_dir_name.strip() or "docked_out",
            keep_temporary_files=_parse_bool(keep_temporary_files, default=False),
            max_pending_postprocess_batches=int(max_pending_postprocess_batches),
            extra_unidock_args=_parse_cli_args(extra_unidock_args),
            slurm_partition=(slurm_partition or None),
            slurm_time=(slurm_time or None),
            slurm_account=(slurm_account or None),
            slurm_nodes=int(slurm_nodes),
            slurm_ntasks=int(slurm_ntasks),
            slurm_cpus_per_task=int(slurm_cpus_per_task),
            slurm_env_pack_path=slurm_env_pack_uploaded or slurm_env_pack_path_value,
            slurm_wheelhouse_path=slurm_wheelhouse_uploaded or slurm_wheelhouse_path_value,
            slurm_requirements_path=slurm_requirements_uploaded or slurm_requirements_path_value,
            sbatch_options=_parse_list(sbatch_options),
            slurm_setup_commands=_parse_list(slurm_setup_commands),
        )
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    normalize_registry_path(config)
    workflow = UniDockWorkflow(config)
    job = workflow.prepare_job()
    if job.run_directory is None:
        raise HTTPException(status_code=500, detail="Job run directory was not created.")

    job_dir = Path(job.run_directory)
    job_dir.mkdir(parents=True, exist_ok=True)
    upload_dir = job_upload_dir(job)

    if uploaded_receptor_path is not None:
        config.receptor_path = move_to_directory(uploaded_receptor_path, upload_dir)  # type: ignore[assignment]
    if uploaded_flex_path is not None:
        config.flex_path = move_to_directory(uploaded_flex_path, upload_dir)  # type: ignore[assignment]
    if uploaded_single_ligand_path is not None:
        config.ligand_path = move_to_directory(uploaded_single_ligand_path, upload_dir)  # type: ignore[assignment]
    if uploaded_ligand_index_path is not None:
        config.ligand_index_path = move_to_directory(uploaded_ligand_index_path, upload_dir)  # type: ignore[assignment]
    if uploaded_ligand_multisdf_path is not None:
        config.ligand_multisdf_path = move_to_directory(uploaded_ligand_multisdf_path, upload_dir)  # type: ignore[assignment]
    if uploaded_reference_ligand_path is not None:
        config.reference_ligand_path = move_to_directory(uploaded_reference_ligand_path, upload_dir)  # type: ignore[assignment]
    if slurm_env_pack_uploaded is not None:
        config.slurm_env_pack_path = move_to_directory(slurm_env_pack_uploaded, upload_dir)  # type: ignore[assignment]
    if slurm_wheelhouse_uploaded is not None:
        config.slurm_wheelhouse_path = move_to_directory(slurm_wheelhouse_uploaded, upload_dir)  # type: ignore[assignment]
    if slurm_requirements_uploaded is not None:
        config.slurm_requirements_path = move_to_directory(slurm_requirements_uploaded, upload_dir)  # type: ignore[assignment]
    config.run_directory = job_dir.resolve()
    workflow.config = config

    workflow._write_config(job_dir)  # noqa: SLF001
    job.save_metadata(job_dir / "metadata.json")

    if staging_dir.exists():
        shutil.rmtree(staging_dir, ignore_errors=True)

    return submit_gui_workflow(config, workflow, job, backend_name=backend, local_async=True)
