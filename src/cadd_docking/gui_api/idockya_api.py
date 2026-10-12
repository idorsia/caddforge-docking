"""iDockYa GUI API routes."""

from __future__ import annotations

import json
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
    _find_receptor_artifact,
    _guess_viewer_format,
    _is_within,
    _iter_sdf_records,
    _make_complex_pdb,
    _parse_best_scores_csv,
    _parse_list,
    _parse_optional_float,
    _parse_optional_path,
    _prune_complex_cache,
    _pdb_contains_hetatm,
    _resolve_pose_path,
    detect_available_backends,
)
from cadd_docking.idockya.workflow import IDockYaConfig, IDockYaWorkflow

router = APIRouter()

def _iter_idockya_jobs() -> list[dict[str, Any]]:
    return list_tool_jobs("idockya", section="docking")



def _resolve_idockya_pose_sdf(path: Path) -> Path | None:
    if not path.exists() or not path.is_file():
        return None
    if path.suffix.lower() == ".sdf":
        return path
    candidate = path.with_suffix(".sdf")
    if candidate.exists() and candidate.is_file():
        return candidate
    return None



@router.get("/idockya/config")
def idockya_config() -> dict[str, Any]:
    """Return example config for iDockYa."""
    return {"config": IDockYaConfig.example_dict()}


@router.get("/idockya/backends")
def idockya_backends() -> dict[str, Any]:
    """Return available compute backends for iDockYa jobs."""
    return detect_available_backends()


@router.get("/idockya/jobs")
def idockya_jobs() -> dict[str, Any]:
    """List iDockYa jobs from the registry."""
    return {"items": _iter_idockya_jobs()}


@router.get("/idockya/analysis/{job_id}")
def idockya_analysis(job_id: str) -> dict[str, Any]:
    """Return summary and artifacts for an iDockYa job."""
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
    pose_files.extend(sorted(results_dir.rglob("*_out.pdb")))
    pose_files.extend(sorted(results_dir.rglob("*_out.mol2")))
    artifacts: list[dict[str, Any]] = []
    for path in pose_files:
        token = encode_path_token(path)
        sdf_pose = _resolve_idockya_pose_sdf(path)
        complex_url = (
            f"/api/v1/ext/docking/idockya/analysis/{job_id}/complex/{token}"
            if sdf_pose is not None
            else None
        )
        artifacts.append(
            {
                "name": path.name,
                "path": str(path),
                "format": _guess_viewer_format(path),
                "token": token,
                "url": f"/api/v1/ext/docking/idockya/analysis/{job_id}/files/{token}",
                "complex_url": complex_url,
            }
        )

    csv_path = results_dir / "best_scores.csv"
    csv_url = None
    score_rows: list[dict[str, Any]] = []
    if csv_path.exists():
        csv_url = f"/api/v1/ext/docking/idockya/analysis/{job_id}/files/{encode_path_token(csv_path)}"
        score_rows = _parse_best_scores_csv(csv_path)
        for row in score_rows:
            pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
            row["pose_file_exists"] = bool(pose_path)

    receptor_file = None
    receptor_path = _find_receptor_artifact(run_dir)
    if receptor_path is not None and _is_within(receptor_path, run_dir):
        receptor_file = {
            "name": receptor_path.name,
            "path": str(receptor_path),
            "format": _guess_viewer_format(receptor_path),
            "url": f"/api/v1/ext/docking/idockya/analysis/{job_id}/files/{encode_path_token(receptor_path)}",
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


@router.get("/idockya/analysis/{job_id}/files/{token}")
def idockya_analysis_file(job_id: str, token: str):
    """Serve an iDockYa analysis artifact file from the run directory."""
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


@router.get("/idockya/analysis/{job_id}/complex/{token}")
def idockya_analysis_complex(job_id: str, token: str, hide_ligand_h: bool = True):
    """Serve protein+ligand complex (PDB) for the selected iDockYa pose token."""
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

    sdf_pose_path = _resolve_idockya_pose_sdf(pose_path)
    if sdf_pose_path is None:
        raise HTTPException(status_code=404, detail="No SDF pose available to build complex.")
    records = _iter_sdf_records(sdf_pose_path)
    if not records:
        raise HTTPException(status_code=404, detail="No ligand records found in pose file.")

    cache_dir = run_dir / "results" / "viewer_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    mode_tag = "lig_noh" if hide_ligand_h else "lig_h"
    out_path = cache_dir / f"{sdf_pose_path.stem}_complex_{mode_tag}.pdb"
    needs_refresh = not out_path.exists()
    if not needs_refresh:
        # Refresh stale/legacy cache entries that may miss ligand atoms.
        if not _pdb_contains_hetatm(out_path):
            needs_refresh = True
    if needs_refresh:
        _make_complex_pdb(
            receptor_path,
            records[0],
            out_path,
            include_ligand_hydrogens=not hide_ligand_h,
        )
    else:
        out_path.touch()
    _prune_complex_cache(cache_dir, max_files=10)
    return FileResponse(out_path)


@router.post("/idockya/run")
def idockya_run(payload: dict[str, Any]) -> dict[str, Any]:
    """Submit an iDockYa job from GUI payload."""
    try:
        config = IDockYaConfig.model_validate(payload)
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
    workflow = IDockYaWorkflow(config)
    job = workflow.prepare_job()
    return submit_gui_workflow(config, workflow, job, backend_name=backend_name, local_async=True)


@router.post("/idockya/run-upload")
async def idockya_run_upload(
    receptor_file: UploadFile | None = File(None),
    native_ligand_file: UploadFile | None = File(None),
    single_ligand_file: UploadFile | None = File(None),
    slurm_env_pack_file: UploadFile | None = File(None),
    slurm_wheelhouse_file: UploadFile | None = File(None),
    slurm_requirements_file: UploadFile | None = File(None),
    backend: str = Form("local"),
    job_name: str | None = Form(None),
    output_dir_name: str = Form("docked_out"),
    output_format: str = Form("sdf"),
    num_workers: str = Form("0"),
    max_inflight_tasks: str = Form("0"),
    grid_dimension: str | None = Form(None),
    slurm_partition: str | None = Form(None),
    slurm_time: str | None = Form(None),
    slurm_account: str | None = Form(None),
    slurm_nodes: str = Form("1"),
    slurm_ntasks: str = Form("1"),
    slurm_cpus_per_task: str = Form("1"),
    receptor_path: str | None = Form(None),
    native_ligand_path: str | None = Form(None),
    single_ligand_path: str | None = Form(None),
    ligand_paths: str | None = Form(None),
    slurm_env_pack_path: str | None = Form(None),
    slurm_wheelhouse_path: str | None = Form(None),
    slurm_requirements_path: str | None = Form(None),
    sbatch_options: str | None = Form(None),
    slurm_setup_commands: str | None = Form(None),
) -> dict[str, Any]:
    """Submit an iDockYa job from uploaded files via GUI."""
    availability = detect_available_backends()
    if backend not in availability["available"]:
        reason = availability["details"].get(backend, {}).get("reason")
        if reason:
            raise HTTPException(status_code=400, detail=f"Backend '{backend}' unavailable: {reason}")
        raise HTTPException(status_code=400, detail=f"Backend '{backend}' unavailable.")

    receptor_path_value = _parse_optional_path(receptor_path)
    native_ligand_path_value = _parse_optional_path(native_ligand_path)
    single_ligand_path_value = _parse_optional_path(single_ligand_path)
    ligand_paths_value = [_parse_optional_path(path) for path in _parse_list(ligand_paths)]
    ligand_paths_value = [path for path in ligand_paths_value if path is not None]
    slurm_env_pack_path_value = _parse_optional_path(slurm_env_pack_path)
    slurm_wheelhouse_path_value = _parse_optional_path(slurm_wheelhouse_path)
    slurm_requirements_path_value = _parse_optional_path(slurm_requirements_path)

    if (receptor_file is None) == (receptor_path_value is None):
        raise HTTPException(
            status_code=400,
            detail="Provide exactly one receptor input: receptor_file or receptor_path.",
        )
    if (native_ligand_file is None) == (native_ligand_path_value is None):
        raise HTTPException(
            status_code=400,
            detail="Provide exactly one native ligand input: native_ligand_file or native_ligand_path.",
        )

    has_single_source = single_ligand_file is not None or single_ligand_path_value is not None
    has_list_source = len(ligand_paths_value) > 0
    if has_single_source == has_list_source:
        raise HTTPException(
            status_code=400,
            detail="Provide exactly one ligand source: single_ligand_file/single_ligand_path or ligand_paths.",
        )
    if single_ligand_file is not None and single_ligand_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one single ligand source.")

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
    uploaded_native_ligand_path = await _store(native_ligand_file, "native_ligand.bin")
    uploaded_single_ligand_path = await _store(single_ligand_file, "single_ligand.bin")
    slurm_env_pack_uploaded = await _store(slurm_env_pack_file, "slurm_env_pack.bin")
    slurm_wheelhouse_uploaded = await _store(slurm_wheelhouse_file, "slurm_wheelhouse.bin")
    slurm_requirements_uploaded = await _store(slurm_requirements_file, "slurm_requirements.txt")

    try:
        config = IDockYaConfig(
            receptor_path=uploaded_receptor_path or receptor_path_value,  # type: ignore[arg-type]
            native_ligand_path=uploaded_native_ligand_path or native_ligand_path_value,  # type: ignore[arg-type]
            ligand_path=uploaded_single_ligand_path or single_ligand_path_value,
            ligand_paths=[Path(path) for path in ligand_paths_value],
            backend=backend,
            job_name=(job_name.strip() or None) if job_name is not None else None,
            output_dir_name=output_dir_name.strip() or "docked_out",
            output_format=output_format,  # type: ignore[arg-type]
            num_workers=int(num_workers),
            max_inflight_tasks=int(max_inflight_tasks),
            grid_dimension=_parse_optional_float(grid_dimension),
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
    workflow = IDockYaWorkflow(config)
    job = workflow.prepare_job()
    if job.run_directory is None:
        raise HTTPException(status_code=500, detail="Job run directory was not created.")

    job_dir = Path(job.run_directory)
    job_dir.mkdir(parents=True, exist_ok=True)
    upload_dir = job_upload_dir(job)

    if uploaded_receptor_path is not None:
        config.receptor_path = move_to_directory(uploaded_receptor_path, upload_dir)  # type: ignore[assignment]
    if uploaded_native_ligand_path is not None:
        config.native_ligand_path = move_to_directory(uploaded_native_ligand_path, upload_dir)  # type: ignore[assignment]
    if uploaded_single_ligand_path is not None:
        config.ligand_path = move_to_directory(uploaded_single_ligand_path, upload_dir)  # type: ignore[assignment]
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
