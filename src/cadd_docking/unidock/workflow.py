"""Workflow and config for UniDock GPU docking."""

from __future__ import annotations

import concurrent.futures
import csv
import inspect
import json
import logging
import re
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Literal
from uuid import uuid4

from caddforge.config import BaseConfig
from caddforge.core import materialize_gzip_input
from caddforge.core.compression import is_gzip_path, logical_suffix, smart_open
from caddforge.core.execution import default_run_directory
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job, update_status
from caddforge.core.reporting import (
    current_reporter,
    report_advance,
    report_stage,
    reported_workflow,
)
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext, context_from_job
from caddforge.core.workflow import Workflow
from pydantic import Field, model_validator

logger = logging.getLogger(__name__)

_SDF_COUNTS_LINE_RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+.*(?:V2000|V3000)?\s*$")


class CommandExecutionError(RuntimeError):
    """Error raised when an external command fails."""

    def __init__(self, message: str, *, command: list[str], returncode: int, stdout: str, stderr: str):
        super().__init__(message)
        self.command = command
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


class UniDockConfig(BaseConfig):
    """Validated configuration for UniDock docking runs."""

    receptor_path: Path = Field(
        description="Path to receptor in PDB or PDBQT format."
    )
    flex_path: Path | None = Field(
        default=None,
        description="Optional flexible side-chain file (PDB or PDBQT).",
    )

    ligand_path: Path | None = Field(
        default=None,
        description="Single ligand file (PDBQT or SDF).",
    )
    ligand_index_path: Path | None = Field(
        default=None,
        description="Ligand index file containing one ligand path per line.",
    )
    ligand_multisdf_path: Path | None = Field(
        default=None,
        description="Multi-structure SDF file for docking.",
    )
    batch_size: int | None = Field(
        default=None,
        ge=1,
        description="If set with ligand_multisdf_path, split input into SDF batches of this size.",
    )
    run_ligandprep: bool = Field(
        default=False,
        description="If true, run `unidocktools ligandprep` on ligand inputs before docking.",
    )
    ligandprep_batch_size: int = Field(
        default=10000,
        ge=1,
        description="Batch size passed to `unidocktools ligandprep -bs` when run_ligandprep is enabled.",
    )
    ligandprep_timeout_seconds: int = Field(
        default=3600,
        ge=1,
        description=(
            "Maximum runtime for one `unidocktools ligandprep` call in seconds. "
            "If exceeded, the process is terminated and the job fails."
        ),
    )

    reference_ligand_path: Path | None = Field(
        default=None,
        description="Optional reference ligand (PDB/PDBQT/SDF) used to infer pocket center.",
    )

    center_x: float | None = Field(default=None, description="Docking box center x (Angstrom).")
    center_y: float | None = Field(default=None, description="Docking box center y (Angstrom).")
    center_z: float | None = Field(default=None, description="Docking box center z (Angstrom).")
    size_x: float = Field(default=20.0, gt=0, description="Docking box size x (Angstrom).")
    size_y: float = Field(default=20.0, gt=0, description="Docking box size y (Angstrom).")
    size_z: float = Field(default=20.0, gt=0, description="Docking box size z (Angstrom).")

    proteinprep_center_x: float | None = Field(
        default=None,
        description="Optional UniDockTools proteinprep center x override.",
    )
    proteinprep_center_y: float | None = Field(
        default=None,
        description="Optional UniDockTools proteinprep center y override.",
    )
    proteinprep_center_z: float | None = Field(
        default=None,
        description="Optional UniDockTools proteinprep center z override.",
    )
    proteinprep_size_x: float | None = Field(
        default=None,
        gt=0,
        description="Optional UniDockTools proteinprep size x override.",
    )
    proteinprep_size_y: float | None = Field(
        default=None,
        gt=0,
        description="Optional UniDockTools proteinprep size y override.",
    )
    proteinprep_size_z: float | None = Field(
        default=None,
        gt=0,
        description="Optional UniDockTools proteinprep size z override.",
    )

    scoring: Literal["ad4", "vina", "vinardo"] = Field(
        default="vina",
        description="UniDock scoring function.",
    )
    search_mode: Literal["fast", "balance", "detail"] | None = Field(
        default="balance",
        description="UniDock search mode.",
    )

    cpu: int = Field(default=0, ge=0)
    seed: int = Field(default=0, ge=0)
    exhaustiveness: int = Field(default=384, ge=1)
    max_evals: int = Field(default=0, ge=0)
    num_modes: int = Field(default=9, ge=1)
    min_rmsd: float = Field(default=1.0, ge=0)
    energy_range: float = Field(default=3.0, ge=0)
    spacing: float = Field(default=0.375, gt=0)
    verbosity: int = Field(default=1, ge=0, le=2)
    max_step: int = Field(default=0, ge=0)
    refine_step: int = Field(default=3, ge=0)
    max_gpu_memory: int = Field(default=0, ge=0)

    output_dir_name: str = Field(
        default="docked_out",
        description="Directory (under run_dir/results/) where UniDock poses are written.",
    )
    prepared_receptor_filename: str = Field(
        default="protein_prepared.pdbqt",
        description="Filename for receptor generated from PDB input.",
    )
    keep_temporary_files: bool = Field(
        default=False,
        description="Keep temporary batch split files if true.",
    )
    max_pending_postprocess_batches: int = Field(
        default=2,
        ge=1,
        description=(
            "Maximum number of completed batches waiting for asynchronous post-processing. "
            "Higher values can improve overlap but increase temporary disk usage."
        ),
    )
    extra_unidock_args: list[str] = Field(
        default_factory=list,
        description="Additional arguments appended to the UniDock command.",
    )

    @model_validator(mode="after")
    def _validate_inputs(self) -> "UniDockConfig":
        if not self.receptor_path.exists():
            raise ValueError(f"Receptor file not found: {self.receptor_path}")

        receptor_suffix = logical_suffix(self.receptor_path)
        if receptor_suffix not in {".pdb", ".pdbqt"}:
            raise ValueError("receptor_path must be a .pdb or .pdbqt file.")

        if self.flex_path and not self.flex_path.exists():
            raise ValueError(f"Flex file not found: {self.flex_path}")

        ligand_sources = [
            bool(self.ligand_path),
            bool(self.ligand_index_path),
            bool(self.ligand_multisdf_path),
        ]
        if sum(ligand_sources) != 1:
            raise ValueError(
                "Specify exactly one ligand source: ligand_path, ligand_index_path, or ligand_multisdf_path."
            )

        if self.ligand_path and not self.ligand_path.exists():
            raise ValueError(f"Ligand file not found: {self.ligand_path}")
        if self.ligand_index_path and not self.ligand_index_path.exists():
            raise ValueError(f"Ligand index file not found: {self.ligand_index_path}")
        if self.ligand_multisdf_path and not self.ligand_multisdf_path.exists():
            raise ValueError(f"Ligand SDF file not found: {self.ligand_multisdf_path}")

        if self.batch_size is not None and not self.ligand_multisdf_path:
            raise ValueError("batch_size can only be used together with ligand_multisdf_path.")

        if self.reference_ligand_path:
            if not self.reference_ligand_path.exists():
                raise ValueError(f"Reference ligand file not found: {self.reference_ligand_path}")
            ref_suffix = logical_suffix(self.reference_ligand_path)
            if ref_suffix not in {".pdb", ".pdbqt", ".sdf"}:
                raise ValueError("reference_ligand_path must be a .pdb, .pdbqt, or .sdf file.")

        has_center = (
            self.center_x is not None
            and self.center_y is not None
            and self.center_z is not None
        )
        if any(value is not None for value in (self.center_x, self.center_y, self.center_z)) and not has_center:
            raise ValueError("center_x/center_y/center_z must be provided together.")
        if not has_center and self.reference_ligand_path is None:
            raise ValueError(
                "Provide center_x/center_y/center_z or provide reference_ligand_path for auto center detection."
            )

        prep_center_values = [self.proteinprep_center_x, self.proteinprep_center_y, self.proteinprep_center_z]
        if any(value is not None for value in prep_center_values) and not all(
            value is not None for value in prep_center_values
        ):
            raise ValueError("proteinprep_center_x/y/z must be provided together.")

        prep_size_values = [self.proteinprep_size_x, self.proteinprep_size_y, self.proteinprep_size_z]
        if any(value is not None for value in prep_size_values) and not all(
            value is not None for value in prep_size_values
        ):
            raise ValueError("proteinprep_size_x/y/z must be provided together.")

        reserved_flags = {
            "--receptor",
            "--flex",
            "--ligand",
            "--ligand_index",
            "--batch",
            "--gpu_batch",
            "--center_x",
            "--center_y",
            "--center_z",
            "--size_x",
            "--size_y",
            "--size_z",
            "--dir",
            "--search_mode",
            "--scoring",
            "--cpu",
            "--seed",
            "--exhaustiveness",
            "--max_evals",
            "--num_modes",
            "--min_rmsd",
            "--energy_range",
            "--spacing",
            "--verbosity",
            "--max_step",
            "--refine_step",
            "--max_gpu_memory",
        }
        disallowed = [arg for arg in self.extra_unidock_args if arg in reserved_flags]
        if disallowed:
            uniq = ", ".join(sorted(set(disallowed)))
            raise ValueError(
                "extra_unidock_args must not override core UniDock options. "
                f"Remove duplicated option(s): {uniq}"
            )

        return self

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = super().example_dict()
        example.update(
            {
                "receptor_path": "protein.pdbqt",
                "ligand_index_path": "ligands.index",
                "run_ligandprep": False,
                "ligandprep_timeout_seconds": 3600,
                "center_x": -19.18838,
                "center_y": 1.76425,
                "center_z": 9.23822,
                "size_x": 20.0,
                "size_y": 20.0,
                "size_z": 20.0,
                "search_mode": "balance",
            }
        )
        return example


@dataclass
class _PreparedBatch:
    batch_idx: int
    batch_size_current: int
    processed_total: int
    batch_dir: Path
    batch_output_dir: Path
    single_files: list[Path]
    ligand_args: list[str]
    prepared_tmp_paths: list[Path]


class UniDockWorkflow(Workflow):
    """Workflow that orchestrates UniDock runs and result collection."""

    tool_name = "unidock"
    section = "docking"
    _UNIDOCK_INTERNAL_ERROR_MARKER = "An internal error occurred in"

    def __init__(self, config: UniDockConfig, **_compat):
        self.config = config

    def _default_run_directory(self, job_id: str) -> Path:
        if self.config.run_directory:
            return Path(self.config.run_directory)
        return default_run_directory(Path("runs"), job_id)

    def prepare_job(self) -> Job:
        job_id = uuid4().hex
        run_dir = self._default_run_directory(job_id)
        run_dir.mkdir(parents=True, exist_ok=True)

        job = Job(
            id=job_id,
            tool_name=self.tool_name,
            run_directory=run_dir,
            metadata={
                "section": self.section,
                "search_mode": self.config.search_mode,
                "scoring": self.config.scoring,
            },
        )
        if self.config.job_name:
            job.metadata["job_name"] = self.config.job_name

        self._write_config(run_dir)
        job.save_metadata(run_dir / "metadata.json")
        record_job(job, registry_path=self.config.registry_path)
        return job

    @reported_workflow(__name__.split(".")[0])
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        run_dir = job.run_directory or self._default_run_directory(job.id)
        run_dir = run_dir.resolve()
        context = context or context_from_job(job)
        run_dir.mkdir(parents=True, exist_ok=True)
        results_dir = run_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)
        poses_dir = results_dir / self.config.output_dir_name
        poses_dir.mkdir(parents=True, exist_ok=True)

        reporter = current_reporter()
        stdout_path = reporter.work / "stdout.log"
        stderr_path = reporter.work / "stderr.log"
        reporter.register_log(run_dir / "stdout.log", label="stdout", source=stdout_path)
        reporter.register_log(run_dir / "stderr.log", label="stderr", stream="stderr", source=stderr_path)

        started_at = datetime.now().astimezone()
        job.started_at = started_at
        update_status(job.id, JobStatus.RUNNING, started_at=started_at, registry_path=self.config.registry_path)

        temporary_paths: list[Path] = []
        prepared_receptor_path: Path | None = None
        docking_started_at: float | None = None
        docking_finished_at: float | None = None
        docking_runs = 0
        ligand_scores: list[dict[str, Any]] = []
        preserve_temporary_on_failure = False
        temp_work_root: Path | None = None

        try:
            report_stage("preparation", summary="Preparing receptor and counting inputs")
            center = self._resolve_center()
            receptor_for_docking = self._call_prepare_receptor(
                run_dir,
                stdout_path,
                stderr_path,
                context,
            )
            prepared_receptor_path = (
                receptor_for_docking
                if receptor_for_docking.resolve() != self.config.receptor_path.resolve()
                else None
            )
            temp_work_root = self._resolve_temp_work_root(run_dir, context)
            if temp_work_root != run_dir:
                temp_work_root.mkdir(parents=True, exist_ok=True)
                temporary_paths.append(temp_work_root)
            if self.config.ligand_multisdf_path and self.config.batch_size is not None:
                batch_root = temp_work_root / "tmp_split_ligands"
                batch_root.mkdir(parents=True, exist_ok=True)
                batch_output_root = temp_work_root / "tmp_batch_outputs"
                batch_output_root.mkdir(parents=True, exist_ok=True)
                temporary_paths.extend([batch_root, batch_output_root])

                from caddforge.core.molecule_files import iter_sdf_records
                total_inputs = sum(1 for _ in iter_sdf_records(self.config.ligand_multisdf_path))
                report_stage("docking-and-postprocessing", total_inputs or None, unit="input ligands",
                             summary="Preparing, docking and processing batches")
                record_offset = 0
                batch_count = 0
                pending_postprocess: list[
                    tuple[int, concurrent.futures.Future[tuple[Path, list[dict[str, Any]]]], Path, list[Path]]
                ] = []
                batch_iter = iter(
                    enumerate(
                        self._iter_sdf_batches(
                            self.config.ligand_multisdf_path.resolve(),
                            self.config.batch_size,
                        ),
                        start=1,
                    )
                )

                def _submit_next_prepare(
                    prep_pool: concurrent.futures.ThreadPoolExecutor,
                ) -> concurrent.futures.Future[_PreparedBatch] | None:
                    nonlocal record_offset, batch_count
                    try:
                        batch_idx, batch_records = next(batch_iter)
                    except StopIteration:
                        return None
                    batch_count += 1
                    batch_size_current = len(batch_records)
                    start_index = record_offset
                    record_offset += batch_size_current
                    return prep_pool.submit(
                        self._prepare_batch_inputs,
                        batch_idx=batch_idx,
                        batch_records=batch_records,
                        start_index=start_index,
                        processed_total=record_offset,
                        batch_root=batch_root,
                        batch_output_root=batch_output_root,
                        run_dir=run_dir,
                        temp_work_root=temp_work_root,
                        stdout_path=stdout_path,
                        stderr_path=stderr_path,
                    )

                with (
                    concurrent.futures.ThreadPoolExecutor(max_workers=1) as prep_pool,
                    concurrent.futures.ThreadPoolExecutor(max_workers=1) as postprocess_pool,
                ):
                    prepared_future = _submit_next_prepare(prep_pool)
                    while prepared_future is not None:
                        prepared = prepared_future.result()
                        temporary_paths.extend(prepared.prepared_tmp_paths)
                        self._append_stdout_message(
                            stdout_path,
                            (
                                f"[unidock] Starting batch {prepared.batch_idx} "
                                f"with {prepared.batch_size_current} ligand(s) "
                                f"(processed so far: {prepared.processed_total - prepared.batch_size_current})."
                            ),
                        )

                        next_prepared_future = _submit_next_prepare(prep_pool)

                        if docking_started_at is None:
                            docking_started_at = time.perf_counter()
                        self._run_unidock_command_with_retries(
                            receptor_path=receptor_for_docking,
                            ligand_args=prepared.ligand_args,
                            center=center,
                            poses_dir=prepared.batch_output_dir,
                            run_dir=run_dir,
                            stdout_path=stdout_path,
                            stderr_path=stderr_path,
                            context=f"batch {prepared.batch_idx}",
                        )
                        docking_finished_at = time.perf_counter()
                        docking_runs += 1

                        future = postprocess_pool.submit(
                            self._process_batch_outputs,
                            batch_idx=prepared.batch_idx,
                            poses_dir=poses_dir,
                            single_files=prepared.single_files,
                            batch_output_dir=prepared.batch_output_dir,
                        )
                        pending_postprocess.append(
                            (prepared.processed_total, future, prepared.batch_dir, prepared.prepared_tmp_paths)
                        )

                        while len(pending_postprocess) > self.config.max_pending_postprocess_batches:
                            processed_total, finished_future, finished_batch_dir, finished_prepared_tmp_paths = (
                                pending_postprocess.pop(0)
                            )
                            _batch_aggregate_file, batch_scores = finished_future.result()
                            ligand_scores.extend(batch_scores)
                            report_advance(processed_total, succeeded=len(ligand_scores))
                            self._append_stdout_message(
                                stdout_path,
                                (
                                    "[unidock] Completed batch post-processing; "
                                    f"total processed ligands: {processed_total}."
                                ),
                            )
                            if not self.config.keep_temporary_files:
                                self._cleanup_batch_temporary_paths(
                                    finished_batch_dir,
                                    finished_prepared_tmp_paths,
                                )

                        prepared_future = next_prepared_future

                    while pending_postprocess:
                        processed_total, finished_future, finished_batch_dir, finished_prepared_tmp_paths = (
                            pending_postprocess.pop(0)
                        )
                        _batch_aggregate_file, batch_scores = finished_future.result()
                        ligand_scores.extend(batch_scores)
                        report_advance(processed_total, succeeded=len(ligand_scores))
                        self._append_stdout_message(
                            stdout_path,
                            (
                                "[unidock] Completed batch post-processing; "
                                f"total processed ligands: {processed_total}."
                            ),
                        )
                        if not self.config.keep_temporary_files:
                            self._cleanup_batch_temporary_paths(
                                finished_batch_dir,
                                finished_prepared_tmp_paths,
                            )

                if batch_count == 0:
                    raise ValueError(f"No molecules found in SDF file: {self.config.ligand_multisdf_path}")
            else:
                ligand_args, temp_paths = self._build_ligand_args(run_dir, temp_work_root)
                temporary_paths.extend(temp_paths)
                ligand_args, prepared_tmp_paths = self._prepare_ligands_if_requested(
                    ligand_args=ligand_args,
                    run_dir=run_dir,
                    temp_work_root=temp_work_root,
                    stdout_path=stdout_path,
                    stderr_path=stderr_path,
                    prep_tag="single_run",
                )
                temporary_paths.extend(prepared_tmp_paths)

                report_stage("docking", summary="Running UniDock; engine counters unavailable")
                docking_started_at = time.perf_counter()
                staged_poses_dir: Path | None = None
                if self._should_stage_outputs_for_multi_ligand_run(ligand_args):
                    staged_poses_dir = temp_work_root / "tmp_single_run_outputs"
                    staged_poses_dir.mkdir(parents=True, exist_ok=True)
                self._run_unidock_command_with_retries(
                    receptor_path=receptor_for_docking,
                    ligand_args=ligand_args,
                    center=center,
                    poses_dir=staged_poses_dir or poses_dir,
                    run_dir=run_dir,
                    stdout_path=stdout_path,
                    stderr_path=stderr_path,
                    context="single-run",
                )
                docking_finished_at = time.perf_counter()
                docking_runs = 1
                report_stage("postprocessing", summary="Collecting docking scores and poses")

                if staged_poses_dir is not None:
                    staged_pose_files = sorted(
                        [
                            path
                            for path in staged_poses_dir.rglob("*")
                            if path.is_file() and path.suffix.lower() in {".pdbqt", ".sdf"}
                        ]
                    )
                    ligand_scores = self._collect_scores(staged_pose_files)
                    if staged_pose_files and all(path.suffix.lower() == ".sdf" for path in staged_pose_files):
                        pose_titles = {}
                        for path in staged_pose_files:
                            stem = path.stem
                            if stem.endswith("_out"):
                                stem = stem[: -len("_out")]
                            pose_titles[stem] = stem
                        aggregate_file = self._aggregate_batch_pose_files(
                            batch_idx=1,
                            pose_files=staged_pose_files,
                            poses_dir=poses_dir,
                            pose_titles=pose_titles,
                        )
                        for entry in ligand_scores:
                            entry["pose_file"] = str(aggregate_file)
                    else:
                        for path in staged_pose_files:
                            target = poses_dir / path.name
                            shutil.move(str(path), str(target))
                        ligand_scores = self._collect_scores(
                            sorted(
                                [
                                    path
                                    for path in poses_dir.rglob("*")
                                    if path.is_file() and path.suffix.lower() in {".pdbqt", ".sdf"}
                                ]
                            )
                        )
                    shutil.rmtree(staged_poses_dir, ignore_errors=True)

            if not (self.config.ligand_multisdf_path and self.config.batch_size is not None):
                if not ligand_scores:
                    pose_files = sorted(
                        [
                            path
                            for path in poses_dir.rglob("*")
                            if path.is_file() and path.suffix.lower() in {".pdbqt", ".sdf"}
                        ]
                    )
                    ligand_scores = self._collect_scores(pose_files)

            report_stage("publication", summary="Writing results and pose provenance")
            summary_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.COMPLETED.value,
                "search_mode": self.config.search_mode,
                "scoring": self.config.scoring,
                "center": {
                    "x": center[0],
                    "y": center[1],
                    "z": center[2],
                },
                "size": {
                    "x": self.config.size_x,
                    "y": self.config.size_y,
                    "z": self.config.size_z,
                },
                "ligands": ligand_scores,
            }

            results_json = results_dir / "results.json"
            results_csv = results_dir / "best_scores.csv"
            results_json.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")
            self._write_scores_csv(results_csv, ligand_scores)
            from cadd_docking.pose_manifest import build_pose_manifest

            build_pose_manifest(results_csv, results_dir / "pose_manifest.csv",
                                receptor_path=prepared_receptor_path or self.config.receptor_path,
                                persistent_root=run_dir, receptor_is_flexible=self.config.flex_path is not None)


            metric_best = min(
                (entry["best_score"] for entry in ligand_scores if entry["best_score"] is not None),
                default=None,
            )

            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.COMPLETED,
                metrics={
                    "ligands_total": len(ligand_scores),
                    "ligands_with_score": sum(1 for entry in ligand_scores if entry["best_score"] is not None),
                    "best_score_overall": metric_best if metric_best is not None else "NA",
                },
                paths={
                    "poses_dir": poses_dir,
                    "results_json": results_json,
                    "best_scores_csv": results_csv,
                    "pose_manifest_csv": results_dir / "pose_manifest.csv",
                    "stdout_log": stdout_path,
                    "stderr_log": stderr_path,
                },
                extra={
                    "prepared_receptor": str(prepared_receptor_path) if prepared_receptor_path else None,
                    "ligands_preview": ligand_scores[:50],
                    "ligands_total": len(ligand_scores),
                },
            )
            if "host_review" in job.metadata:
                from cadd_docking.pose_export import publish

                publish(result_obj, self.config, self.config.flex_path is not None)
        except Exception as exc:
            if not self.config.keep_temporary_files:
                preserve_temporary_on_failure = True
            if docking_started_at is not None and docking_finished_at is None:
                docking_finished_at = time.perf_counter()
            logger.exception("UniDock workflow failed for job %s", job.id)
            error_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.FAILED.value,
                "error": str(exc),
            }
            (results_dir / "results.json").write_text(
                json.dumps(error_payload, indent=2),
                encoding="utf-8",
            )
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.FAILED,
                metrics={"error": str(exc)},
                paths={
                    "results_json": results_dir / "results.json",
                    "stdout_log": stdout_path,
                    "stderr_log": stderr_path,
                },
                extra={},
            )
        finally:
            if preserve_temporary_on_failure and temporary_paths:
                kept_paths = ", ".join(str(path) for path in temporary_paths if path.exists())
                if kept_paths:
                    self._append_stdout_message(
                        stdout_path,
                        (
                            "[unidock] Command failed; preserving temporary files for debugging at: "
                            f"{kept_paths}"
                        ),
                    )
            if docking_started_at is not None and docking_finished_at is not None:
                elapsed_seconds = docking_finished_at - docking_started_at
                if docking_runs > 1:
                    self._append_stdout_message(
                        stdout_path,
                        f"[unidock] Docking execution time: {elapsed_seconds:.2f}s across {docking_runs} batch runs.",
                    )
                else:
                    self._append_stdout_message(
                        stdout_path,
                        f"[unidock] Docking execution time: {elapsed_seconds:.2f}s.",
                    )
            for tmp_path in temporary_paths:
                if (
                    tmp_path.exists()
                    and not self.config.keep_temporary_files
                    and not preserve_temporary_on_failure
                ):
                    if tmp_path.is_dir():
                        shutil.rmtree(tmp_path)
                    else:
                        tmp_path.unlink()

        result_obj.save(results_dir / "result_record.json")

        job.status = result_obj.status
        job.finished_at = datetime.now().astimezone()
        job.save_metadata(run_dir / "metadata.json")
        update_status(
            job.id,
            result_obj.status,
            finished_at=job.finished_at,
            registry_path=self.config.registry_path,
        )
        return result_obj

    def _write_config(self, run_dir: Path) -> None:
        config_path = run_dir / "config.json"
        config_path.write_text(
            json.dumps(self.config.model_dump(), indent=2, default=str),
            encoding="utf-8",
        )

    def _resolve_center(self) -> tuple[float, float, float]:
        if (
            self.config.center_x is not None
            and self.config.center_y is not None
            and self.config.center_z is not None
        ):
            return (self.config.center_x, self.config.center_y, self.config.center_z)

        if self.config.reference_ligand_path is None:
            raise ValueError("Could not resolve docking center.")

        return self._compute_center_of_geometry(self.config.reference_ligand_path)

    def _prepare_receptor_if_needed(
        self,
        run_dir: Path,
        stdout_path: Path,
        stderr_path: Path,
        context: RuntimeContext | None = None,
    ) -> Path:
        context = context or context_from_job(
            Job(id="unidock-runtime", tool_name=self.tool_name, run_directory=run_dir)
        )
        receptor = self.config.receptor_path
        if receptor.suffix.lower() == ".pdbqt":
            return receptor.resolve()

        prepared_dir = run_dir / "prepared"
        prepared_dir.mkdir(parents=True, exist_ok=True)
        prepared_receptor = prepared_dir / self.config.prepared_receptor_filename
        scratch_root = context.scratch_dir if context.allocated_runtime else Path(tempfile.gettempdir())
        tmp_dir = scratch_root / f"caddforge_unidock_{uuid4().hex}"
        tmp_dir.mkdir(parents=True, exist_ok=True)
        tmp_prepared_receptor = tmp_dir / self.config.prepared_receptor_filename

        try:
            command = [
                "unidocktools",
                "proteinprep",
                "-r",
                str(receptor.resolve()),
                "-o",
                str(tmp_prepared_receptor.resolve()),
            ]

            self._run_command(command, run_dir, stdout_path, stderr_path)
            if not tmp_prepared_receptor.exists():
                raise RuntimeError(f"UniDockTools did not create prepared receptor: {tmp_prepared_receptor}")
            # Some shared filesystems disallow chmod/chown metadata operations that
            # unidocktools performs when writing directly to final destinations.
            # Copy bytes to the target path without preserving metadata.
            shutil.copyfile(tmp_prepared_receptor, prepared_receptor)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        return prepared_receptor

    def _call_prepare_receptor(
        self,
        run_dir: Path,
        stdout_path: Path,
        stderr_path: Path,
        context: RuntimeContext,
    ) -> Path:
        prepare = self._prepare_receptor_if_needed
        try:
            signature = inspect.signature(prepare)
        except (TypeError, ValueError):
            return prepare(run_dir, stdout_path, stderr_path, context)
        if "context" in signature.parameters or len(signature.parameters) >= 4:
            return prepare(run_dir, stdout_path, stderr_path, context)
        return prepare(run_dir, stdout_path, stderr_path)

    def _build_ligand_args(
        self, run_dir: Path, temp_work_root: Path | None = None
    ) -> tuple[list[str], list[Path]]:
        temporary_paths: list[Path] = []

        if self.config.ligand_index_path:
            index_path = self.config.ligand_index_path.resolve()
            rewritten = self._materialize_compressed_index_entries(
                index_path,
                temp_work_root or run_dir,
            )
            if rewritten != index_path:
                temporary_paths.append(rewritten.parent)
            return ["--ligand_index", str(rewritten)], temporary_paths

        if self.config.ligand_path:
            suffix = self.config.ligand_path.suffix.lower()
            if suffix == ".pdbqt":
                return ["--ligand", str(self.config.ligand_path.resolve())], temporary_paths
            if suffix == ".sdf":
                return ["--gpu_batch", str(self.config.ligand_path.resolve())], temporary_paths
            raise ValueError("ligand_path must be .pdbqt or .sdf")

        if self.config.ligand_multisdf_path is None:
            raise ValueError("No ligand source configured.")

        if self.config.batch_size is None:
            return ["--gpu_batch", str(self.config.ligand_multisdf_path.resolve())], temporary_paths

        raise ValueError("Internal error: batched ligand_multisdf_path should be handled in iterative batch mode.")

    @staticmethod
    def _materialize_compressed_index_entries(index_path: Path, temp_root: Path) -> Path:
        with smart_open(index_path, "r", encoding="utf-8", errors="ignore") as handle:
            lines = handle.read().splitlines()
        resolved_entries: list[Path] = []
        has_compressed = is_gzip_path(index_path)
        for raw_line in lines:
            text = raw_line.strip()
            if not text:
                continue
            source = Path(text).expanduser()
            if not source.is_absolute():
                source = index_path.parent / source
            source = source.resolve()
            if not source.is_file():
                raise ValueError(f"Indexed ligand file not found: {source}")
            if not is_gzip_path(source):
                resolved_entries.append(source)
                continue
            has_compressed = True
            destination = materialize_gzip_input(
                source,
                temp_root / "tmp_ligand_index_inputs",
            )
            resolved_entries.append(destination.resolve())
        if not has_compressed:
            return index_path
        rewritten = temp_root / "tmp_ligand_index_inputs" / "ligands.index"
        rewritten.write_text(
            "\n".join(str(path) for path in resolved_entries) + "\n",
            encoding="utf-8",
        )
        return rewritten.resolve()

    def _prepare_ligands_if_requested(
        self,
        *,
        ligand_args: list[str],
        run_dir: Path,
        temp_work_root: Path,
        stdout_path: Path,
        stderr_path: Path,
        prep_tag: str,
    ) -> tuple[list[str], list[Path]]:
        """Optionally preprocess ligand inputs via `unidocktools ligandprep`."""
        if not self.config.run_ligandprep:
            return ligand_args, []

        if len(ligand_args) < 2:
            raise ValueError("Internal error: ligand arguments are incomplete for ligand preparation.")

        mode = ligand_args[0]
        source_path = Path(ligand_args[1]).resolve()
        prep_root = temp_work_root / "tmp_ligandprep" / prep_tag
        prep_root.mkdir(parents=True, exist_ok=True)
        prep_dir = prep_root / "prepared"
        prep_dir.mkdir(parents=True, exist_ok=True)

        command = [
            "unidocktools",
            "ligandprep",
            "-sd",
            str(prep_dir.resolve()),
            "-bs",
            str(self.config.ligandprep_batch_size),
            "-ufn",
        ]
        if mode == "--ligand_index":
            self._validate_sdf_ligand_index(source_path)
            command.extend(["-i", str(source_path)])
        elif mode in {"--gpu_batch", "--ligand"}:
            if source_path.suffix.lower() != ".sdf":
                raise ValueError(
                    "run_ligandprep is enabled but ligand source is not SDF. "
                    "Provide SDF ligands or disable run_ligandprep."
                )
            command.extend(["-l", str(source_path)])
        else:
            raise ValueError(f"run_ligandprep does not support ligand argument mode: {mode}")

        try:
            self._append_stdout_message(
                stdout_path,
                (
                    f"[unidock] Running ligand preparation via unidocktools "
                    f"(batch_size={self.config.ligandprep_batch_size}, "
                    f"timeout={self.config.ligandprep_timeout_seconds}s, tag={prep_tag})."
                ),
            )
            self._run_command(
                command,
                run_dir,
                stdout_path,
                stderr_path,
                timeout_seconds=self.config.ligandprep_timeout_seconds,
                kill_process_group_on_timeout=True,
            )
        except CommandExecutionError as exc:
            if self._is_ligandprep_unavailable(exc.stdout, exc.stderr):
                raise RuntimeError(
                    "Ligand preparation is enabled, but `unidocktools ligandprep` is not available "
                    "with the currently installed unidocktools version."
                ) from exc
            if "timed out" in str(exc).lower():
                prepared_sdfs = sorted(prep_dir.rglob("*.sdf"))
                if prepared_sdfs:
                    self._append_stdout_message(
                        stdout_path,
                        (
                            "[unidock] Ligand preparation timed out but produced "
                            f"{len(prepared_sdfs)} prepared file(s); continuing with available outputs."
                        ),
                    )
                else:
                    raise RuntimeError(
                        "Ligand preparation timed out and produced no prepared outputs. "
                        "Increase ligandprep_timeout_seconds or disable run_ligandprep."
                    ) from exc
            else:
                raise

        prepared_sdfs = sorted(prep_dir.rglob("*.sdf"))
        if not prepared_sdfs:
            raise RuntimeError(
                "Ligand preparation finished, but no prepared SDF files were generated."
            )

        prepared_index = prep_root / "prepared_ligands.index"
        prepared_index.write_text(
            "\n".join(str(path.resolve()) for path in prepared_sdfs) + "\n",
            encoding="utf-8",
        )
        return ["--ligand_index", str(prepared_index.resolve())], [prep_root]

    @staticmethod
    def _is_ligandprep_unavailable(stdout: str, stderr: str) -> bool:
        text = "\n".join([stdout or "", stderr or ""]).lower()
        if "no such command" in text and "ligandprep" in text:
            return True
        if "invalid choice" in text and "ligandprep" in text:
            return True
        if "unrecognized arguments" in text and "ligandprep" in text:
            return True
        return False

    @staticmethod
    def _validate_sdf_ligand_index(index_path: Path) -> None:
        if not index_path.exists():
            raise ValueError(f"Ligand index file not found: {index_path}")
        for raw_line in index_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            text = raw_line.strip()
            if not text:
                continue
            if not text.lower().endswith(".sdf"):
                raise ValueError(
                    "run_ligandprep with ligand_index_path requires all indexed ligand files to be .sdf."
                )

    @staticmethod
    def _count_ligands_in_index(index_path: Path) -> int:
        count = 0
        with index_path.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.strip():
                    count += 1
                    if count > 1:
                        return count
        return count

    @staticmethod
    def _sdf_has_multiple_records(path: Path) -> bool:
        records = 0
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.strip() == "$$$$":
                    records += 1
                    if records > 1:
                        return True
        return False

    def _should_stage_outputs_for_multi_ligand_run(self, ligand_args: list[str]) -> bool:
        if len(ligand_args) < 2:
            return False
        mode = ligand_args[0]
        source_path = Path(ligand_args[1])
        if mode == "--ligand":
            return False
        if mode == "--ligand_index":
            return self._count_ligands_in_index(source_path) > 1
        if mode == "--gpu_batch":
            if source_path.suffix.lower() == ".sdf":
                return self._sdf_has_multiple_records(source_path)
            return True
        return False

    def _resolve_temp_work_root(self, run_dir: Path, context: RuntimeContext) -> Path:
        if self.config.keep_temporary_files:
            return run_dir
        if not context.allocated_runtime:
            return run_dir
        return context.scratch_subdir(f"caddforge_unidock_{run_dir.name}")

    def _build_unidock_command(
        self,
        receptor_path: Path,
        ligand_args: list[str],
        center: tuple[float, float, float],
        poses_dir: Path,
        *,
        seed_override: int | None = None,
        verbosity_override: int | None = None,
    ) -> list[str]:
        seed_value = self.config.seed if seed_override is None else seed_override
        verbosity_value = self.config.verbosity if verbosity_override is None else verbosity_override
        command = [
            "unidock",
            "--receptor",
            str(receptor_path),
            *ligand_args,
            "--center_x",
            str(center[0]),
            "--center_y",
            str(center[1]),
            "--center_z",
            str(center[2]),
            "--size_x",
            str(self.config.size_x),
            "--size_y",
            str(self.config.size_y),
            "--size_z",
            str(self.config.size_z),
            "--dir",
            str(poses_dir.resolve()),
            "--scoring",
            self.config.scoring,
            "--cpu",
            str(self.config.cpu),
            "--seed",
            str(seed_value),
            "--exhaustiveness",
            str(self.config.exhaustiveness),
            "--max_evals",
            str(self.config.max_evals),
            "--num_modes",
            str(self.config.num_modes),
            "--min_rmsd",
            str(self.config.min_rmsd),
            "--energy_range",
            str(self.config.energy_range),
            "--spacing",
            str(self.config.spacing),
            "--verbosity",
            str(verbosity_value),
            "--max_step",
            str(self.config.max_step),
            "--refine_step",
            str(self.config.refine_step),
            "--max_gpu_memory",
            str(self.config.max_gpu_memory),
        ]

        if self.config.search_mode:
            command.extend(["--search_mode", self.config.search_mode])

        if self.config.flex_path:
            command.extend(["--flex", str(self.config.flex_path.resolve())])

        command.extend(self.config.extra_unidock_args)
        return command

    def _run_unidock_command_with_retries(
        self,
        *,
        receptor_path: Path,
        ligand_args: list[str],
        center: tuple[float, float, float],
        poses_dir: Path,
        run_dir: Path,
        stdout_path: Path,
        stderr_path: Path,
        context: str,
    ) -> None:
        max_attempts = 3
        user_seed = self.config.seed
        last_error: Exception | None = None

        for attempt in range(1, max_attempts + 1):
            if attempt == 1:
                seed_override = user_seed
                verbosity_override = self.config.verbosity
            elif user_seed > 0 and attempt == 2:
                seed_override = user_seed + 1
                verbosity_override = 2
            elif user_seed > 0 and attempt == 3:
                seed_override = user_seed + 10
                verbosity_override = 2
            else:
                seed_override = user_seed
                verbosity_override = 2

            command = self._build_unidock_command(
                receptor_path=receptor_path,
                ligand_args=ligand_args,
                center=center,
                poses_dir=poses_dir,
                seed_override=seed_override,
                verbosity_override=verbosity_override,
            )

            try:
                self._run_command(command, run_dir, stdout_path, stderr_path)
                if attempt > 1:
                    self._append_stdout_message(
                        stdout_path,
                        (
                            f"[unidock] Retry attempt {attempt}/{max_attempts} succeeded for {context}. "
                            f"Used seed={seed_override}, verbosity={verbosity_override}."
                        ),
                    )
                    if user_seed > 0:
                        self._append_stdout_message(
                            stdout_path,
                            (
                                f"[unidock] Restoring configured seed to {user_seed} "
                                "for subsequent UniDock commands."
                            ),
                        )
                return
            except Exception as exc:  # noqa: BLE001
                last_error = exc
                error_text = self._extract_error_text(exc)
                is_internal = self._is_unidock_internal_error(error_text)
                if attempt >= max_attempts or not is_internal:
                    raise
                next_attempt = attempt + 1
                self._append_stdout_message(
                    stdout_path,
                    (
                        f"[unidock] Detected UniDock internal error on {context}. "
                        f"Retrying attempt {next_attempt}/{max_attempts} with seed="
                        f"{(user_seed + 1) if (user_seed > 0 and next_attempt == 2) else ((user_seed + 10) if (user_seed > 0 and next_attempt == 3) else user_seed)} "
                        "and verbosity=2."
                    ),
                )

        if last_error is not None:
            raise last_error

    def _run_command(
        self,
        command: list[str],
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        *,
        timeout_seconds: int | None = None,
        kill_process_group_on_timeout: bool = False,
    ) -> None:
        from caddforge.core.processes import run_streaming
        with stdout_path.open("a", encoding="utf-8") as handle:
            handle.write(f"$ {' '.join(command)}\n")
        try:
            result = run_streaming(command, cwd=cwd, stdout_path=stdout_path, stderr_path=stderr_path,
                                   timeout=timeout_seconds,
                                   kill_process_group_on_timeout=kill_process_group_on_timeout)
        except subprocess.TimeoutExpired as error:
            raise CommandExecutionError(
                f"Command timed out after {timeout_seconds}s: {' '.join(command)}",
                command=command, returncode=-9, stdout=error.output or "", stderr=error.stderr or "")
        if result.returncode != 0:
            # Retry signatures must survive long output without retaining it in memory.
            marker = self._UNIDOCK_INTERNAL_ERROR_MARKER
            matched = False
            for path, offset in ((stdout_path, result.stdout_offset), (stderr_path, result.stderr_offset)):
                with path.open(encoding="utf-8", errors="replace") as handle:
                    handle.seek(offset)
                    matched |= any(marker.lower() in line.lower() for line in handle)
            raise CommandExecutionError(
                f"Command failed ({result.returncode}): {' '.join(command)}",
                command=command, returncode=result.returncode,
                stdout=result.stdout, stderr=result.stderr + ("\n" + marker if matched else ""))

    @classmethod
    def _is_unidock_internal_error(cls, text: str) -> bool:
        return cls._UNIDOCK_INTERNAL_ERROR_MARKER.lower() in (text or "").lower()

    @staticmethod
    def _extract_error_text(exc: Exception) -> str:
        if isinstance(exc, CommandExecutionError):
            return "\n".join([str(exc), exc.stdout or "", exc.stderr or ""])
        return str(exc)

    @staticmethod
    def _append_stdout_message(stdout_path: Path, message: str) -> None:
        with stdout_path.open("a", encoding="utf-8") as stdout_handle:
            stdout_handle.write(message)
            stdout_handle.write("\n")

    @staticmethod
    def _read_sdf_records(sdf_path: Path) -> list[str]:
        records: list[str] = []
        for batch in UniDockWorkflow._iter_sdf_batches(sdf_path, batch_size=10000):
            records.extend(batch)
        return records

    @staticmethod
    def _iter_sdf_batches(sdf_path: Path, batch_size: int) -> Iterable[list[str]]:
        if batch_size < 1:
            raise ValueError("batch_size must be >= 1")

        batch: list[str] = []
        current_lines: list[str] = []

        with sdf_path.open("r", encoding="utf-8", errors="ignore") as handle:
            for raw_line in handle:
                line = raw_line.rstrip("\n")
                if line.strip() == "$$$$":
                    record = "\n".join(current_lines).strip()
                    if record:
                        batch.append(record)
                        if len(batch) >= batch_size:
                            yield batch
                            batch = []
                    current_lines = []
                    continue
                current_lines.append(line)

        trailing_record = "\n".join(current_lines).strip()
        if trailing_record:
            batch.append(trailing_record)

        if batch:
            yield batch

    @staticmethod
    def _write_single_structure_files(
        records: list[str],
        output_dir: Path,
        start_index: int = 0,
        *,
        include_terminator: bool = False,
    ) -> list[Path]:
        output_dir.mkdir(parents=True, exist_ok=True)
        files: list[Path] = []
        used_names: set[str] = set()
        for idx, record in enumerate(records, start=1):
            file_idx = start_index + idx
            title = UniDockWorkflow._extract_sdf_title(record)
            stem = UniDockWorkflow._sanitize_filename(title) if title else ""
            if not stem:
                stem = f"ligand_{file_idx:06d}"
            if stem in used_names:
                stem = f"{stem}_{file_idx:06d}"
            used_names.add(stem)
            path = output_dir / f"{stem}.sdf"
            if "V3000" in record:
                logger.error(
                    "Unsupported V3000 ligand record encountered in batch input: index=%s name=%s",
                    file_idx,
                    stem,
                )
                raise ValueError(
                    f"Unsupported V3000 record in multi-structure SDF at index {file_idx} ({stem}). "
                    "Please provide V2000 SDF records, or use ligand_index_path/ligand_path."
                )
            atom_count = UniDockWorkflow._infer_atom_count(record)
            if atom_count <= 0:
                logger.error(
                    "Invalid ligand record with no atoms encountered in batch input: index=%s name=%s",
                    file_idx,
                    stem,
                )
                raise ValueError(
                    f"Invalid ligand record with no atoms in multi-structure SDF at index {file_idx} ({stem})."
                )
            record_no_term = UniDockWorkflow._strip_sdf_record_terminator(record)
            record_no_term = UniDockWorkflow._normalize_sdf_mol_header(record_no_term)
            suffix = "\n\n$$$$\n" if include_terminator else "\n"
            path.write_text(f"{record_no_term.rstrip()}{suffix}", encoding="utf-8")
            files.append(path)

        return files

    @staticmethod
    def _extract_sdf_title(record: str) -> str | None:
        lines = record.splitlines()
        if not lines:
            return None
        title = lines[0].strip()
        return title if title else None

    @staticmethod
    def _sanitize_filename(name: str) -> str:
        sanitized = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._-")
        return sanitized[:128]

    @staticmethod
    def _collect_batch_pose_files(poses_dir: Path, single_files: list[Path]) -> list[Path]:
        """Collect per-ligand output pose files generated for one batch run."""
        pose_files: list[Path] = []
        for ligand_file in single_files:
            stem = ligand_file.stem
            candidates = sorted(poses_dir.glob(f"{stem}_out.*"))
            if not candidates:
                logger.warning("No output pose file found for ligand %s in %s", stem, poses_dir)
                continue
            sdf_candidate = next((path for path in candidates if path.suffix.lower() == ".sdf"), None)
            pose_files.append(sdf_candidate or candidates[0])
        return pose_files

    @staticmethod
    def _process_batch_outputs(
        *,
        batch_idx: int,
        poses_dir: Path,
        single_files: list[Path],
        batch_output_dir: Path,
    ) -> tuple[Path, list[dict[str, Any]]]:
        """Aggregate one batch's outputs and collect scores in a single pass."""
        batch_file = poses_dir / f"batch_{batch_idx:04d}_out.sdf"
        scores: list[dict[str, Any]] = []
        with batch_file.open("w", encoding="utf-8") as out_handle:
            for ligand_file in single_files:
                stem = ligand_file.stem
                pose_file = batch_output_dir / f"{stem}_out.sdf"
                if not pose_file.exists():
                    logger.warning("No output pose file found for ligand %s in %s", stem, batch_output_dir)
                    continue
                text = pose_file.read_text(encoding="utf-8", errors="ignore").strip()
                if not text:
                    pose_file.unlink(missing_ok=True)
                    continue
                title = UniDockWorkflow._extract_sdf_title(ligand_file.read_text(encoding="utf-8", errors="ignore"))
                text = UniDockWorkflow._replace_sdf_title(text, title or stem)
                from cadd_docking.pose_manifest import tag_pose_records
                text = tag_pose_records(text, stem)

                out_handle.write(text)
                if not text.endswith("$$$$"):
                    out_handle.write("\n$$$$")
                out_handle.write("\n")

                scores.append(
                    {
                        "ligand": stem,
                        "pose_file": str(batch_file),
                        "best_score": UniDockWorkflow._extract_best_score_from_unidock_sdf_text(text),
                    }
                )
                pose_file.unlink(missing_ok=True)

        if batch_output_dir.exists():
            shutil.rmtree(batch_output_dir, ignore_errors=True)
        return batch_file, scores

    def _prepare_batch_inputs(
        self,
        *,
        batch_idx: int,
        batch_records: list[str],
        start_index: int,
        processed_total: int,
        batch_root: Path,
        batch_output_root: Path,
        run_dir: Path,
        temp_work_root: Path,
        stdout_path: Path,
        stderr_path: Path,
    ) -> _PreparedBatch:
        """Prepare one batch: split SDF records, index them, and optional ligandprep."""
        batch_dir = batch_root / f"batch_{batch_idx:04d}"
        batch_dir.mkdir(parents=True, exist_ok=True)
        single_files = self._write_single_structure_files(
            records=batch_records,
            output_dir=batch_dir,
            start_index=start_index,
        )

        index_path = batch_dir / "ligands.index"
        index_path.write_text(
            "\n".join(str(path.resolve()) for path in single_files) + "\n",
            encoding="utf-8",
        )

        ligand_args = ["--ligand_index", str(index_path.resolve())]
        ligand_args, prepared_tmp_paths = self._prepare_ligands_if_requested(
            ligand_args=ligand_args,
            run_dir=run_dir,
            temp_work_root=temp_work_root,
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            prep_tag=f"batch_{batch_idx:04d}",
        )

        batch_output_dir = batch_output_root / f"batch_{batch_idx:04d}"
        batch_output_dir.mkdir(parents=True, exist_ok=True)
        return _PreparedBatch(
            batch_idx=batch_idx,
            batch_size_current=len(batch_records),
            processed_total=processed_total,
            batch_dir=batch_dir,
            batch_output_dir=batch_output_dir,
            single_files=single_files,
            ligand_args=ligand_args,
            prepared_tmp_paths=prepared_tmp_paths,
        )

    @staticmethod
    def _cleanup_batch_temporary_paths(batch_dir: Path, prepared_tmp_paths: list[Path]) -> None:
        if batch_dir.exists():
            shutil.rmtree(batch_dir, ignore_errors=True)
        for tmp_path in prepared_tmp_paths:
            if tmp_path.exists():
                if tmp_path.is_dir():
                    shutil.rmtree(tmp_path, ignore_errors=True)
                else:
                    tmp_path.unlink(missing_ok=True)

    @staticmethod
    def _aggregate_batch_pose_files(
        batch_idx: int,
        pose_files: list[Path],
        poses_dir: Path,
        pose_titles: dict[str, str] | None = None,
    ) -> Path:
        """Aggregate one batch's pose files into a single multi-structure SDF."""
        batch_file = poses_dir / f"batch_{batch_idx:04d}_out.sdf"
        with batch_file.open("w", encoding="utf-8") as handle:
            for pose_file in pose_files:
                if pose_file.suffix.lower() != ".sdf":
                    logger.warning("Skipping non-SDF pose file during aggregation: %s", pose_file)
                    continue
                text = pose_file.read_text(encoding="utf-8", errors="ignore").strip()
                if not text:
                    continue
                pose_stem = pose_file.stem
                if pose_stem.endswith("_out"):
                    pose_stem = pose_stem[: -len("_out")]
                title = (pose_titles or {}).get(pose_stem, pose_stem)
                text = UniDockWorkflow._replace_sdf_title(text, title)
                from cadd_docking.pose_manifest import tag_pose_records
                text = tag_pose_records(text, pose_stem)
                handle.write(text)
                if not text.endswith("$$$$"):
                    handle.write("\n$$$$")
                handle.write("\n")

        for pose_file in pose_files:
            if pose_file.exists():
                pose_file.unlink()

        return batch_file

    @staticmethod
    def _infer_atom_count(record: str) -> int:
        """Infer atom count from V2000/V3000 blocks without full parsing."""
        v3000_match = re.search(r"^M\s+V30\s+COUNTS\s+(\d+)\s+\d+", record, flags=re.MULTILINE)
        if v3000_match:
            try:
                return int(v3000_match.group(1))
            except ValueError:
                return 0

        lines = record.splitlines()
        counts_index, atom_count = UniDockWorkflow._find_sdf_counts_line(lines)
        if counts_index is None or atom_count is None:
            return 0
        return atom_count

    @staticmethod
    def _strip_sdf_record_terminator(record: str) -> str:
        lines = record.splitlines()
        while lines and lines[-1].strip() == "$$$$":
            lines.pop()
        return "\n".join(lines)

    @staticmethod
    def _normalize_sdf_mol_header(record: str) -> str:
        """Ensure the mol block counts line is on the fourth SDF line."""
        lines = UniDockWorkflow._strip_sdf_record_terminator(record).splitlines()
        if not lines:
            return ""

        counts_index, _atom_count = UniDockWorkflow._find_sdf_counts_line(lines)
        if counts_index is not None and counts_index < 3:
            lines[counts_index:counts_index] = [""] * (3 - counts_index)
        return "\n".join(lines)

    @staticmethod
    def _replace_sdf_title(record: str, title: str) -> str:
        lines = record.splitlines()
        if not lines:
            return title
        lines[0] = title
        return UniDockWorkflow._normalize_sdf_mol_header("\n".join(lines))

    @staticmethod
    def _find_sdf_counts_line(lines: list[str]) -> tuple[int | None, int | None]:
        search_limit = min(len(lines), 8)
        for idx in range(search_limit):
            line = lines[idx]
            match = _SDF_COUNTS_LINE_RE.match(line)
            if match is not None:
                try:
                    return idx, int(match.group(1))
                except ValueError:
                    continue
            if len(line) >= 3:
                prefix = (line[:3] or "").strip()
                if prefix.isdigit():
                    try:
                        return idx, int(prefix)
                    except ValueError:
                        continue
        return None, None

    @staticmethod
    def _collect_scores(pose_files: Iterable[Path]) -> list[dict[str, Any]]:
        entries: list[dict[str, Any]] = []
        for pose_file in pose_files:
            best_score = UniDockWorkflow._extract_best_score(pose_file)
            ligand_name = pose_file.stem
            if ligand_name.endswith("_out"):
                ligand_name = ligand_name[: -len("_out")]
            entries.append(
                {
                    "ligand": ligand_name,
                    "pose_file": str(pose_file),
                    "best_score": best_score,
                }
            )
        return entries

    @staticmethod
    def _extract_best_score(path: Path) -> float | None:
        if path.suffix.lower() == ".sdf":
            return UniDockWorkflow._extract_best_score_from_unidock_sdf(path)

        text = path.read_text(encoding="utf-8", errors="ignore")
        scores: list[float] = []

        vina_matches = re.findall(r"VINA\s+RESULT\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", text)
        for match in vina_matches:
            try:
                scores.append(float(match))
            except ValueError:
                continue

        prop_pattern = re.compile(r">\s*<([^>]+)>\s*\n([^\n]*)", flags=re.IGNORECASE)
        for key, value in prop_pattern.findall(text):
            key_norm = key.strip().lower()
            if not any(token in key_norm for token in ("score", "affinity", "vina")):
                continue
            try:
                scores.append(float(value.strip().split()[0]))
            except (IndexError, ValueError):
                continue

        return min(scores) if scores else None

    @staticmethod
    def _extract_best_score_from_unidock_sdf(path: Path) -> float | None:
        text = path.read_text(encoding="utf-8", errors="ignore")
        return UniDockWorkflow._extract_best_score_from_unidock_sdf_text(text)

    @staticmethod
    def _extract_best_score_from_unidock_sdf_text(text: str) -> float | None:
        blocks = [block for block in text.split("$$$$") if block.strip()]
        energies: list[float] = []

        for block in blocks:
            lines = block.splitlines()
            for idx, line in enumerate(lines):
                normalized = line.strip().lower().replace(" ", "")
                if normalized != "><uni-dockresult>":
                    continue

                for payload_line in lines[idx + 1 :]:
                    stripped = payload_line.strip()
                    if not stripped:
                        break
                    match = re.search(r"ENERGY=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", stripped)
                    if match:
                        try:
                            energies.append(float(match.group(1)))
                        except ValueError:
                            pass
                        break
                break

        return min(energies) if energies else None

    @staticmethod
    def _write_scores_csv(path: Path, scores: list[dict[str, Any]]) -> None:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["ligand", "pose_file", "best_score"])
            writer.writeheader()
            writer.writerows(scores)

    @staticmethod
    def _compute_center_of_geometry(path: Path) -> tuple[float, float, float]:
        suffix = path.suffix.lower()
        if suffix in {".pdb", ".pdbqt"}:
            return UniDockWorkflow._compute_center_from_pdb_like(path)
        if suffix == ".sdf":
            return UniDockWorkflow._compute_center_from_sdf(path)
        raise ValueError(f"Unsupported reference ligand format: {path}")

    @staticmethod
    def _compute_center_from_pdb_like(path: Path) -> tuple[float, float, float]:
        coords: list[tuple[float, float, float]] = []
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.startswith(("ATOM", "HETATM")):
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                coords.append((x, y, z))

        if not coords:
            raise ValueError(f"No atom coordinates found in reference ligand: {path}")

        return UniDockWorkflow._mean_coords(coords)

    @staticmethod
    def _compute_center_from_sdf(path: Path) -> tuple[float, float, float]:
        text = path.read_text(encoding="utf-8", errors="ignore")
        blocks = [block for block in text.split("$$$$") if block.strip()]
        if not blocks:
            raise ValueError(f"No molecule records found in SDF: {path}")

        lines = blocks[0].splitlines()
        if len(lines) < 4:
            raise ValueError(f"Invalid SDF mol block in {path}")

        counts_index, n_atoms = UniDockWorkflow._find_sdf_counts_line(lines)
        if counts_index is None or n_atoms is None:
            raise ValueError(f"Could not parse atom count from SDF: {path}")

        atom_lines = lines[counts_index + 1 : counts_index + 1 + n_atoms]
        coords: list[tuple[float, float, float]] = []
        for line in atom_lines:
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
                z = float(parts[2])
            except ValueError:
                continue
            coords.append((x, y, z))

        if not coords:
            raise ValueError(f"No atom coordinates found in first SDF record: {path}")

        return UniDockWorkflow._mean_coords(coords)

    @staticmethod
    def _mean_coords(coords: Iterable[tuple[float, float, float]]) -> tuple[float, float, float]:
        xs: list[float] = []
        ys: list[float] = []
        zs: list[float] = []
        for x, y, z in coords:
            xs.append(x)
            ys.append(y)
            zs.append(z)

        if not xs:
            raise ValueError("Cannot compute center of geometry from empty coordinates.")

        return (
            sum(xs) / len(xs),
            sum(ys) / len(ys),
            sum(zs) / len(zs),
        )
