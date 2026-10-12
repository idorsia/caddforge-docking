"""gnina GUI API routes."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
from typing import Any

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse

from caddforge.core.job import Job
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

from cadd_docking.gnina.workflow import GninaConfig, GninaWorkflow
from cadd_docking.gui_backend_shared import (
    _find_receptor_artifact,
    _guess_viewer_format,
    _is_within,
    _iter_sdf_records,
    _make_complex_pdb,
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

router = APIRouter()


def _iter_gnina_jobs() -> list[dict[str, Any]]:
    return list_tool_jobs("gnina", section="docking")


def _optional_text(value: str | None) -> str | None:
    if value is None:
        return None
    stripped = value.strip()
    return stripped or None


def _ensure_backend_available(backend_name: str) -> None:
    availability = detect_available_backends()
    if backend_name not in availability["available"]:
        reason = availability["details"].get(backend_name, {}).get("reason")
        if reason:
            raise HTTPException(status_code=400, detail=f"Backend '{backend_name}' unavailable: {reason}")
        raise HTTPException(status_code=400, detail=f"Backend '{backend_name}' unavailable.")


def _submit_prepared_job(config: GninaConfig, workflow: GninaWorkflow, job: Job) -> dict[str, Any]:
    backend_name = config.backend or "local"
    return submit_gui_workflow(config, workflow, job, backend_name=backend_name, local_async=True)


def _build_pose_artifact(job_id: str, path: Path) -> dict[str, Any]:
    token = encode_path_token(path)
    is_sdf = path.suffix.lower() == ".sdf"
    artifact = {
        "name": path.name,
        "path": str(path),
        "format": _guess_viewer_format(path),
        "token": token,
        "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{token}",
    }
    if is_sdf:
        artifact["viewer_url"] = f"/api/v1/ext/docking/gnina/analysis/{job_id}/poses-noh/{token}"
        artifact["complex_url"] = f"/api/v1/ext/docking/gnina/analysis/{job_id}/complex/{token}"
    else:
        artifact["viewer_url"] = artifact["url"]
        artifact["complex_url"] = None
    return artifact


@router.get("/gnina/config")
def gnina_config() -> dict[str, Any]:
    """Return example config for gnina."""
    return {"config": GninaConfig.example_dict()}


@router.get("/gnina/backends")
def gnina_backends() -> dict[str, Any]:
    """Return available compute backends for gnina jobs."""
    return detect_available_backends()


@router.get("/gnina/jobs")
def gnina_jobs() -> dict[str, Any]:
    """List gnina jobs from the registry."""
    return {"items": _iter_gnina_jobs()}


@router.get("/gnina/analysis/{job_id}")
def gnina_analysis(job_id: str) -> dict[str, Any]:
    """Return summary and artifacts for a gnina job."""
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

    pose_paths: list[Path] = []
    pose_paths.extend(sorted(results_dir.rglob("*_out.sdf")))
    pose_paths.extend(sorted(results_dir.rglob("*_out.pdbqt")))
    pose_artifacts = [_build_pose_artifact(job_id, path) for path in pose_paths]

    flex_paths = sorted(results_dir.rglob("*_flex.pdbqt"))
    flex_artifacts = [
        {
            "name": path.name,
            "path": str(path),
            "format": _guess_viewer_format(path),
            "token": encode_path_token(path),
            "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(path)}",
        }
        for path in flex_paths
    ]
    complex_paths = sorted(
        path for path in results_dir.rglob("*_complex.pdb") if "viewer_cache" not in path.parts
    )
    complex_artifacts = [
        {
            "name": path.name,
            "path": str(path),
            "format": _guess_viewer_format(path),
            "token": encode_path_token(path),
            "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(path)}",
        }
        for path in complex_paths
    ]
    protein_paths = sorted(
        path for path in results_dir.rglob("*_protein.pdb") if "viewer_cache" not in path.parts
    )
    protein_artifacts = [
        {
            "name": path.name,
            "path": str(path),
            "format": _guess_viewer_format(path),
            "token": encode_path_token(path),
            "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(path)}",
        }
        for path in protein_paths
    ]
    ligand_pose_paths = sorted(
        path for path in results_dir.rglob("*_ligand.sdf") if "viewer_cache" not in path.parts
    )
    ligand_pose_artifacts = [
        {
            "name": path.name,
            "path": str(path),
            "format": _guess_viewer_format(path),
            "token": encode_path_token(path),
            "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(path)}",
        }
        for path in ligand_pose_paths
    ]

    csv_path = results_dir / "best_scores.csv"
    csv_url = None
    score_rows: list[dict[str, Any]] = []
    if csv_path.exists():
        csv_url = f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(csv_path)}"
        score_rows = _parse_best_scores_csv(csv_path)
        for row in score_rows:
            pose_path = _resolve_pose_path(run_dir, str(row.get("pose_file", "")))
            row["pose_file_exists"] = bool(pose_path)

    receptor_file = None
    receptor_path = _resolve_receptor_from_config(run_dir, "receptor_path") or _find_receptor_artifact(run_dir)
    if receptor_path is not None and _is_within(receptor_path, run_dir):
        receptor_file = {
            "name": receptor_path.name,
            "path": str(receptor_path),
            "format": _guess_viewer_format(receptor_path),
            "url": f"/api/v1/ext/docking/gnina/analysis/{job_id}/files/{encode_path_token(receptor_path)}",
        }

    return {
        "job_id": job_id,
        "run_directory": str(run_dir),
        "summary": payload,
        "score_rows": score_rows,
        "receptor_file": receptor_file,
        "pose_files": pose_artifacts,
        "flex_pose_files": flex_artifacts,
        "flexible_complex_files": complex_artifacts,
        "flexible_protein_files": protein_artifacts,
        "flexible_ligand_pose_files": ligand_pose_artifacts,
        "best_scores_csv_url": csv_url,
    }


@router.get("/gnina/analysis/{job_id}/files/{token}")
def gnina_analysis_file(job_id: str, token: str):
    """Serve a gnina analysis artifact file from the run directory."""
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


@router.get("/gnina/analysis/{job_id}/poses-noh/{token}")
def gnina_analysis_pose_without_hydrogen(job_id: str, token: str):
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
    if pose_path.suffix.lower() != ".sdf":
        raise HTTPException(status_code=404, detail="Only SDF poses support hydrogen-filtered view.")

    run_dir = Path(job.run_directory).resolve()
    cache_dir = run_dir / "results" / "viewer_cache"
    out_path = cache_dir / f"{pose_path.stem}_noh.sdf"
    if not out_path.exists():
        cache_dir.mkdir(parents=True, exist_ok=True)
        text = pose_path.read_text(encoding="utf-8", errors="ignore")
        out_path.write_text(_strip_hydrogens_from_sdf_text(text), encoding="utf-8")
    return FileResponse(out_path)


@router.get("/gnina/analysis/{job_id}/complex/{token}")
def gnina_analysis_complex(job_id: str, token: str, hide_ligand_h: bool = True):
    """Serve protein+ligand complex (PDB) for the selected gnina pose token."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")
    try:
        pose_path = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid pose path.")
    if not pose_path.exists():
        raise HTTPException(status_code=404, detail="Pose file not found.")
    if pose_path.suffix.lower() != ".sdf":
        raise HTTPException(status_code=404, detail="Only SDF poses support complex generation.")

    run_dir = Path(job.run_directory).resolve()
    receptor_path = _resolve_receptor_from_config(run_dir, "receptor_path") or _find_receptor_artifact(run_dir)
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


@router.post("/gnina/run")
def gnina_run(payload: dict[str, Any]) -> dict[str, Any]:
    """Submit a gnina job from GUI payload."""
    try:
        config = GninaConfig.model_validate(payload)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    backend_name = config.backend or "local"
    _ensure_backend_available(backend_name)

    normalize_registry_path(config)
    workflow = GninaWorkflow(config)
    job = workflow.prepare_job()
    return _submit_prepared_job(config, workflow, job)


@router.post("/gnina/run-upload")
async def gnina_run_upload(
    receptor_file: UploadFile | None = File(None),
    flex_file: UploadFile | None = File(None),
    single_ligand_file: UploadFile | None = File(None),
    autobox_ligand_file: UploadFile | None = File(None),
    flexdist_ligand_file: UploadFile | None = File(None),
    cnn_model_file: UploadFile | None = File(None),
    slurm_env_pack_file: UploadFile | None = File(None),
    slurm_wheelhouse_file: UploadFile | None = File(None),
    slurm_requirements_file: UploadFile | None = File(None),
    backend: str = Form("local"),
    job_name: str | None = Form(None),
    gnina_executable: str = Form("gnina"),
    receptor_path: str | None = Form(None),
    flex_path: str | None = Form(None),
    single_ligand_path: str | None = Form(None),
    ligand_paths: str | None = Form(None),
    search_mode: str = Form("autobox"),
    autobox_ligand_path: str | None = Form(None),
    center_x: str | None = Form(None),
    center_y: str | None = Form(None),
    center_z: str | None = Form(None),
    size_x: str | None = Form(None),
    size_y: str | None = Form(None),
    size_z: str | None = Form(None),
    autobox_add: str | None = Form(None),
    autobox_extend: str | None = Form(None),
    flexres: str | None = Form(None),
    flexdist_ligand_path: str | None = Form(None),
    flexdist: str | None = Form(None),
    flex_limit: str | None = Form(None),
    flex_max: str | None = Form(None),
    scoring: str | None = Form(None),
    cnn_scoring: str | None = Form(None),
    cnn: str | None = Form(None),
    cnn_model_path: str | None = Form(None),
    score_only: str | None = Form(None),
    local_only: str | None = Form(None),
    minimize: str | None = Form(None),
    randomize_only: str | None = Form(None),
    exhaustiveness: str | None = Form(None),
    num_modes: str | None = Form(None),
    min_rmsd_filter: str | None = Form(None),
    cpu: str | None = Form(None),
    seed: str | None = Form(None),
    add_hydrogens: str | None = Form(None),
    device: str | None = Form(None),
    no_gpu: str | None = Form(None),
    pose_sort_order: str | None = Form(None),
    output_dir_name: str = Form("docked_out"),
    flex_output_dir_name: str = Form("flex_receptor_out"),
    flexible_complex_output_dir_name: str = Form("flexible_complexes"),
    flexible_complex_ligand_resname: str = Form("LIG"),
    gnina_log_dir_name: str = Form("gnina_logs"),
    output_format: str = Form("sdf"),
    write_flex_receptor_output: str | None = Form("true"),
    write_flexible_complexes: str | None = Form("true"),
    keep_temporary_files: str | None = Form("false"),
    log_sync_interval_seconds: str = Form("30"),
    result_sync_interval_seconds: str = Form("5"),
    extra_gnina_args: str | None = Form(None),
    slurm_partition: str | None = Form(None),
    slurm_time: str | None = Form(None),
    slurm_account: str | None = Form(None),
    slurm_nodes: str = Form("1"),
    slurm_ntasks: str = Form("1"),
    slurm_cpus_per_task: str = Form("1"),
    slurm_env_pack_path: str | None = Form(None),
    slurm_wheelhouse_path: str | None = Form(None),
    slurm_requirements_path: str | None = Form(None),
    sbatch_options: str | None = Form(None),
    slurm_setup_commands: str | None = Form(None),
) -> dict[str, Any]:
    """Submit a gnina job from uploaded files via GUI."""
    _ensure_backend_available(backend)

    receptor_path_value = _parse_optional_path(receptor_path)
    flex_path_value = _parse_optional_path(flex_path)
    single_ligand_path_value = _parse_optional_path(single_ligand_path)
    ligand_paths_value = [_parse_optional_path(path) for path in _parse_list(ligand_paths)]
    ligand_paths_value = [path for path in ligand_paths_value if path is not None]
    autobox_ligand_path_value = _parse_optional_path(autobox_ligand_path)
    flexdist_ligand_path_value = _parse_optional_path(flexdist_ligand_path)
    cnn_model_path_value = _parse_optional_path(cnn_model_path)
    slurm_env_pack_path_value = _parse_optional_path(slurm_env_pack_path)
    slurm_wheelhouse_path_value = _parse_optional_path(slurm_wheelhouse_path)
    slurm_requirements_path_value = _parse_optional_path(slurm_requirements_path)

    if (receptor_file is None) == (receptor_path_value is None):
        raise HTTPException(status_code=400, detail="Provide exactly one receptor input: receptor_file or receptor_path.")
    if flex_file is not None and flex_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one flexible receptor source.")

    has_single_source = single_ligand_file is not None or single_ligand_path_value is not None
    has_list_source = len(ligand_paths_value) > 0
    if has_single_source == has_list_source:
        raise HTTPException(
            status_code=400,
            detail="Provide exactly one ligand source: single_ligand_file/single_ligand_path or ligand_paths.",
        )
    if single_ligand_file is not None and single_ligand_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one single ligand source.")

    normalized_search_mode = (search_mode or "autobox").strip().lower() or "autobox"
    if normalized_search_mode not in {"autobox", "manual"}:
        raise HTTPException(status_code=400, detail="search_mode must be either 'autobox' or 'manual'.")
    if autobox_ligand_file is not None and autobox_ligand_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one autobox ligand source.")
    if normalized_search_mode == "autobox" and autobox_ligand_file is None and autobox_ligand_path_value is None:
        raise HTTPException(
            status_code=400,
            detail="Autobox mode requires autobox_ligand_file or autobox_ligand_path.",
        )

    if flexdist_ligand_file is not None and flexdist_ligand_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one flexdist ligand source.")
    if cnn_model_file is not None and cnn_model_path_value is not None:
        raise HTTPException(status_code=400, detail="Provide only one CNN model source.")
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
    uploaded_flex_path = await _store(flex_file, "flex.pdbqt")
    uploaded_single_ligand_path = await _store(single_ligand_file, "ligand.sdf")
    uploaded_autobox_ligand_path = await _store(autobox_ligand_file, "autobox_ligand.sdf")
    uploaded_flexdist_ligand_path = await _store(flexdist_ligand_file, "flexdist_ligand.sdf")
    uploaded_cnn_model_path = await _store(cnn_model_file, "cnn_model.pt")
    slurm_env_pack_uploaded = await _store(slurm_env_pack_file, "slurm_env_pack.bin")
    slurm_wheelhouse_uploaded = await _store(slurm_wheelhouse_file, "slurm_wheelhouse.bin")
    slurm_requirements_uploaded = await _store(slurm_requirements_file, "slurm_requirements.txt")

    try:
        config = GninaConfig(
            gnina_executable=(gnina_executable.strip() or "gnina"),
            receptor_path=uploaded_receptor_path or receptor_path_value,  # type: ignore[arg-type]
            ligand_path=uploaded_single_ligand_path or single_ligand_path_value,
            ligand_paths=[Path(path) for path in ligand_paths_value],
            flex_path=uploaded_flex_path or flex_path_value,
            flexres=_parse_list(flexres),
            flexdist_ligand_path=uploaded_flexdist_ligand_path or flexdist_ligand_path_value,
            flexdist=_parse_optional_float(flexdist),
            flex_limit=_parse_optional_int(flex_limit),
            flex_max=_parse_optional_int(flex_max),
            center_x=None if normalized_search_mode == "autobox" else _parse_optional_float(center_x),
            center_y=None if normalized_search_mode == "autobox" else _parse_optional_float(center_y),
            center_z=None if normalized_search_mode == "autobox" else _parse_optional_float(center_z),
            size_x=None if normalized_search_mode == "autobox" else _parse_optional_float(size_x),
            size_y=None if normalized_search_mode == "autobox" else _parse_optional_float(size_y),
            size_z=None if normalized_search_mode == "autobox" else _parse_optional_float(size_z),
            autobox_ligand_path=(uploaded_autobox_ligand_path or autobox_ligand_path_value)
            if normalized_search_mode == "autobox"
            else None,
            autobox_add=_parse_optional_float(autobox_add),
            autobox_extend=_parse_optional_int(autobox_extend),
            scoring=_optional_text(scoring),
            cnn_scoring=_optional_text(cnn_scoring),
            cnn=_optional_text(cnn),
            cnn_model=uploaded_cnn_model_path or cnn_model_path_value,
            score_only=_parse_bool(score_only, default=False),
            local_only=_parse_bool(local_only, default=False),
            minimize=_parse_bool(minimize, default=False),
            randomize_only=_parse_bool(randomize_only, default=False),
            exhaustiveness=_parse_optional_int(exhaustiveness),
            num_modes=_parse_optional_int(num_modes),
            min_rmsd_filter=_parse_optional_float(min_rmsd_filter),
            cpu=_parse_optional_int(cpu),
            seed=_parse_optional_int(seed),
            add_hydrogens=_optional_text(add_hydrogens),
            device=_parse_optional_int(device),
            no_gpu=_parse_bool(no_gpu, default=False),
            pose_sort_order=_optional_text(pose_sort_order),
            output_dir_name=output_dir_name.strip() or "docked_out",
            flex_output_dir_name=flex_output_dir_name.strip() or "flex_receptor_out",
            flexible_complex_output_dir_name=flexible_complex_output_dir_name.strip() or "flexible_complexes",
            flexible_complex_ligand_resname=flexible_complex_ligand_resname.strip() or "LIG",
            gnina_log_dir_name=gnina_log_dir_name.strip() or "gnina_logs",
            output_format=output_format,
            write_flex_receptor_output=_parse_bool(write_flex_receptor_output, default=True),
            write_flexible_complexes=_parse_bool(write_flexible_complexes, default=True),
            keep_temporary_files=_parse_bool(keep_temporary_files, default=False),
            log_sync_interval_seconds=int(log_sync_interval_seconds),
            result_sync_interval_seconds=int(result_sync_interval_seconds),
            extra_gnina_args=_parse_cli_args(extra_gnina_args),
            backend=backend,
            job_name=_optional_text(job_name),
            slurm_partition=_optional_text(slurm_partition),
            slurm_time=_optional_text(slurm_time),
            slurm_account=_optional_text(slurm_account),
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
    workflow = GninaWorkflow(config)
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
    if uploaded_autobox_ligand_path is not None:
        config.autobox_ligand_path = move_to_directory(uploaded_autobox_ligand_path, upload_dir)  # type: ignore[assignment]
    if uploaded_flexdist_ligand_path is not None:
        config.flexdist_ligand_path = move_to_directory(uploaded_flexdist_ligand_path, upload_dir)  # type: ignore[assignment]
    if uploaded_cnn_model_path is not None:
        config.cnn_model = move_to_directory(uploaded_cnn_model_path, upload_dir)  # type: ignore[assignment]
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

    return _submit_prepared_job(config, workflow, job)
