"""Workflow and config for gnina docking."""

from __future__ import annotations

import csv
import json
import logging
import re
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Iterable, Literal
from uuid import uuid4

from caddforge.config import BaseConfig
from caddforge.core.artifact_sync import ArtifactSyncQueue, ArtifactSyncReport
from caddforge.core.compression import logical_suffix
from caddforge.core.execution import default_run_directory
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job, update_status
from caddforge.core.log_sync import LogSync
from caddforge.core.reporting import (
    report_advance,
    report_stage,
    reported_workflow,
)
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext, context_from_job
from caddforge.core.workflow import Workflow
from pydantic import Field, model_validator

from cadd_docking.gnina.flexible_complex import (
    build_flexible_complexes,
)
from cadd_docking.gnina.flexible_complex import (
    write_manifest as write_flexible_complex_manifest,
)
from cadd_docking.unidock.workflow import UniDockWorkflow

logger = logging.getLogger(__name__)

_SUPPORTED_STRUCTURE_SUFFIXES = {".sdf", ".mol2", ".pdbqt", ".pdb"}
_AFFINITY_KEY_ORDER = (
    "minimizedaffinity",
    "affinity",
    "bindingaffinity",
    "vinaaffinity",
    "cnnaffinity",
)


class CommandExecutionError(RuntimeError):
    """Error raised when an external command fails."""

    def __init__(self, message: str, *, command: list[str], returncode: int, stdout: str, stderr: str):
        super().__init__(message)
        self.command = command
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


class GninaConfig(BaseConfig):
    """Validated configuration for gnina docking runs."""

    gnina_executable: str = Field(
        default="gnina",
        description="gnina executable name or absolute path.",
    )
    receptor_path: Path = Field(
        description="Rigid receptor input path (.pdbqt recommended; .pdb also allowed).",
    )
    ligand_path: Path | None = Field(
        default=None,
        description="Ligand input file path. SDF files may contain multiple records.",
    )
    ligand_paths: list[Path] = Field(
        default_factory=list,
        description="Optional list of ligand input files.",
    )

    flex_path: Path | None = Field(
        default=None,
        description="Optional flexible receptor side-chain PDBQT file for --flex.",
    )
    flexres: list[str] = Field(
        default_factory=list,
        description="Flexible residues for --flexres, e.g. ['A:194', 'A:244'].",
    )
    flexdist_ligand_path: Path | None = Field(
        default=None,
        description="Ligand structure used to define flexdist flexible residues.",
    )
    flexdist: float | None = Field(
        default=None,
        gt=0,
        description="Set residues within this distance of flexdist_ligand_path flexible.",
    )
    flex_limit: int | None = Field(
        default=None,
        ge=1,
        description="Hard limit for flexible residues.",
    )
    flex_max: int | None = Field(
        default=None,
        ge=1,
        description="Retain at most the closest flex_max flexible residues.",
    )

    center_x: float | None = Field(default=None, description="Docking box center x.")
    center_y: float | None = Field(default=None, description="Docking box center y.")
    center_z: float | None = Field(default=None, description="Docking box center z.")
    size_x: float | None = Field(default=None, gt=0, description="Docking box size x.")
    size_y: float | None = Field(default=None, gt=0, description="Docking box size y.")
    size_z: float | None = Field(default=None, gt=0, description="Docking box size z.")
    autobox_ligand_path: Path | None = Field(
        default=None,
        description="Reference ligand used for gnina --autobox_ligand.",
    )
    autobox_add: float | None = Field(
        default=None,
        description="Buffer added around the autobox on each side.",
    )
    autobox_extend: int | None = Field(
        default=None,
        ge=0,
        description="Expand autobox to allow ligand rotation inside the box.",
    )

    scoring: Literal[
        "dkoes_fast",
        "ad4_scoring",
        "dkoes_scoring",
        "dkoes_scoring_old",
        "vina",
        "vinardo",
    ] | None = Field(
        default=None,
        description="Built-in gnina scoring function. If unset, gnina chooses its own default.",
    )
    cnn_scoring: Literal[
        "none",
        "rescore",
        "refinement",
        "metrorescore",
        "metrorefine",
        "all",
    ] | None = Field(
        default=None,
        description="Amount of CNN scoring applied by gnina. If unset, gnina chooses its own default.",
    )
    cnn: str | None = Field(
        default=None,
        description="Built-in gnina CNN model name.",
    )
    cnn_model: Path | None = Field(
        default=None,
        description="Optional torch model file passed via --cnn_model.",
    )
    score_only: bool | None = Field(default=None, description="Only score provided ligand pose(s).")
    local_only: bool | None = Field(default=None, description="Run local search only.")
    minimize: bool | None = Field(default=None, description="Energy-minimize docked pose(s).")
    randomize_only: bool | None = Field(default=None, description="Generate random poses without docking search.")
    exhaustiveness: int | None = Field(default=None, ge=1, description="Global search exhaustiveness.")
    num_modes: int | None = Field(default=None, ge=1, description="Maximum number of output binding modes.")
    min_rmsd_filter: float | None = Field(default=None, ge=0, description="RMSD threshold for pose filtering.")
    cpu: int | None = Field(
        default=None,
        ge=1,
        description="Number of CPUs to pass to gnina. Omit to let gnina auto-detect.",
    )
    seed: int | None = Field(default=None, ge=0, description="Optional random seed.")
    add_hydrogens: Literal["on", "off"] | None = Field(
        default=None,
        description="Value passed to --addH. If unset, gnina chooses its own default.",
    )
    device: int | None = Field(default=None, ge=0, description="GPU device index.")
    no_gpu: bool | None = Field(default=None, description="Disable GPU acceleration.")
    pose_sort_order: Literal["CNNscore", "CNNaffinity", "Energy"] | None = Field(
        default=None,
        description="Optional gnina pose sort order.",
    )

    output_dir_name: str = Field(
        default="docked_out",
        description="Directory under run_dir/results/ where docked poses are written.",
    )
    flex_output_dir_name: str = Field(
        default="flex_receptor_out",
        description="Directory under run_dir/results/ for flexible receptor outputs.",
    )
    gnina_log_dir_name: str = Field(
        default="gnina_logs",
        description="Directory under run_dir/results/ for per-ligand gnina log files.",
    )
    output_format: Literal["sdf", "pdbqt"] = Field(
        default="sdf",
        description="Docked pose output format.",
    )
    write_flex_receptor_output: bool = Field(
        default=True,
        description="Write gnina --out_flex output when flexible docking is enabled.",
    )
    write_flexible_complexes: bool = Field(
        default=True,
        description=(
            "When flexible docking and write_flex_receptor_output are enabled, write one full "
            "protein-ligand complex PDB per generated pose. Receptor and ligand hydrogen presence "
            "is preserved from the input structures."
        ),
    )
    flexible_complex_output_dir_name: str = Field(
        default="flexible_complexes",
        description="Directory under run_dir/results/ for generated flexible protein-ligand complex PDBs.",
    )
    flexible_complex_ligand_resname: str = Field(
        default="LIG",
        min_length=1,
        max_length=3,
        description="Residue name used for ligand HETATM records in generated complex PDBs.",
    )
    keep_temporary_files: bool = Field(
        default=False,
        description="Keep staged single-ligand input files after the run.",
    )
    log_sync_interval_seconds: int = Field(
        default=30,
        ge=1,
        le=3600,
        description="Interval for copying live scratch logs to the persistent job directory.",
    )
    result_sync_interval_seconds: int = Field(
        default=5,
        ge=1,
        le=3600,
        description="Retry interval for completed artifact copy-back from scratch.",
    )
    extra_gnina_args: list[str] = Field(
        default_factory=list,
        description="Extra gnina CLI arguments appended after dedicated config fields.",
    )

    @model_validator(mode="after")
    def _validate_inputs(self) -> "GninaConfig":
        self.receptor_path = self._normalize_path(self.receptor_path)
        if self.ligand_path is not None:
            self.ligand_path = self._normalize_path(self.ligand_path)
        self.ligand_paths = [self._normalize_path(path) for path in self.ligand_paths]
        if self.flex_path is not None:
            self.flex_path = self._normalize_path(self.flex_path)
        if self.flexdist_ligand_path is not None:
            self.flexdist_ligand_path = self._normalize_path(self.flexdist_ligand_path)
        if self.autobox_ligand_path is not None:
            self.autobox_ligand_path = self._normalize_path(self.autobox_ligand_path)
        if self.cnn_model is not None:
            self.cnn_model = self._normalize_path(self.cnn_model)

        if not self.receptor_path.exists():
            raise ValueError(f"receptor_path not found: {self.receptor_path}")
        if logical_suffix(self.receptor_path) not in {".pdbqt", ".pdb"}:
            raise ValueError("receptor_path must be a .pdbqt or .pdb file.")

        has_single = self.ligand_path is not None
        has_list = len(self.ligand_paths) > 0
        if has_single == has_list:
            raise ValueError("Specify exactly one ligand source: ligand_path or ligand_paths.")

        if self.ligand_path is not None:
            self._validate_structure_path(self.ligand_path, "ligand_path")
        for index, ligand_path in enumerate(self.ligand_paths, start=1):
            self._validate_structure_path(ligand_path, f"ligand_paths[{index}]")

        if self.flex_path is not None:
            if not self.flex_path.exists():
                raise ValueError(f"flex_path not found: {self.flex_path}")
            if logical_suffix(self.flex_path) != ".pdbqt":
                raise ValueError("flex_path must be a .pdbqt file.")

        if self.flex_path is not None and self.flexres:
            raise ValueError("flex_path and flexres are mutually exclusive gnina flexibility inputs.")

        if self.flexdist_ligand_path is not None:
            self._validate_structure_path(self.flexdist_ligand_path, "flexdist_ligand_path")
        if self.flexdist is not None and self.flexdist_ligand_path is None:
            raise ValueError("flexdist requires flexdist_ligand_path.")
        if self.flexdist_ligand_path is not None and self.flexdist is None:
            raise ValueError("flexdist_ligand_path requires flexdist.")

        if self.autobox_ligand_path is not None:
            self._validate_structure_path(self.autobox_ligand_path, "autobox_ligand_path")

        center_values = (self.center_x, self.center_y, self.center_z)
        size_values = (self.size_x, self.size_y, self.size_z)
        has_manual_center = all(value is not None for value in center_values)
        has_manual_size = all(value is not None for value in size_values)
        if any(value is not None for value in center_values) and not has_manual_center:
            raise ValueError("center_x/center_y/center_z must be provided together.")
        if any(value is not None for value in size_values) and not has_manual_size:
            raise ValueError("size_x/size_y/size_z must be provided together.")
        has_manual_box = has_manual_center and has_manual_size
        if has_manual_box and self.autobox_ligand_path is not None:
            raise ValueError("Provide either a manual box (center/size) or autobox_ligand_path, not both.")
        if not has_manual_box and self.autobox_ligand_path is None:
            raise ValueError(
                "Provide center_x/center_y/center_z with size_x/size_y/size_z, or provide autobox_ligand_path."
            )

        if self.cnn_model is not None and not self.cnn_model.exists():
            raise ValueError(f"cnn_model not found: {self.cnn_model}")
        if self.device is not None and self.no_gpu:
            raise ValueError("device and no_gpu cannot be set together.")
        if not self.flexible_complex_output_dir_name.strip():
            raise ValueError("flexible_complex_output_dir_name must not be empty.")
        if not self.flexible_complex_ligand_resname.strip():
            raise ValueError("flexible_complex_ligand_resname must not be empty.")
        self.flexible_complex_ligand_resname = self.flexible_complex_ligand_resname.strip().upper()

        mutually_exclusive_modes = [self.score_only, self.local_only, self.randomize_only]
        if sum(1 for enabled in mutually_exclusive_modes if enabled) > 1:
            raise ValueError("score_only, local_only, and randomize_only are mutually exclusive.")

        reserved_flags = {
            "-r",
            "--receptor",
            "--flex",
            "-l",
            "--ligand",
            "--flexres",
            "--flexdist_ligand",
            "--flexdist",
            "--flex_limit",
            "--flex_max",
            "--center_x",
            "--center_y",
            "--center_z",
            "--size_x",
            "--size_y",
            "--size_z",
            "--autobox_ligand",
            "--autobox_add",
            "--autobox_extend",
            "--scoring",
            "--cnn_scoring",
            "--cnn",
            "--cnn_model",
            "--score_only",
            "--local_only",
            "--minimize",
            "--randomize_only",
            "--exhaustiveness",
            "--num_modes",
            "--min_rmsd_filter",
            "--cpu",
            "--seed",
            "--addH",
            "--device",
            "--no_gpu",
            "-o",
            "--out",
            "--out_flex",
            "--log",
            "--pose_sort_order",
        }
        disallowed = sorted({arg for arg in self.extra_gnina_args if arg in reserved_flags})
        if disallowed:
            joined = ", ".join(disallowed)
            raise ValueError(
                "extra_gnina_args must not override core gnina options. "
                f"Remove duplicated option(s): {joined}"
            )

        return self

    @staticmethod
    def _validate_structure_path(path: Path, field_name: str) -> None:
        if not path.exists():
            raise ValueError(f"{field_name} not found: {path}")
        if logical_suffix(path) not in _SUPPORTED_STRUCTURE_SUFFIXES:
            supported = ", ".join(sorted(_SUPPORTED_STRUCTURE_SUFFIXES))
            raise ValueError(f"{field_name} must use one of the supported formats: {supported}.")

    @staticmethod
    def _normalize_path(path: Path) -> Path:
        return path.expanduser().resolve()

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = super().example_dict()
        example.update(
            {
                "receptor_path": "protein.pdb",
                "ligand_path": "ligand.sdf",
                "autobox_ligand_path": "reference_ligand.sdf",
                "flexres": ["A:194", "A:244", "A:252"],
                "scoring": "dkoes_fast",
                "cnn_scoring": "rescore",
                "add_hydrogens": "on",
                "no_gpu": True,
                "write_flexible_complexes": True,
                "log_sync_interval_seconds": 30,
                "result_sync_interval_seconds": 5,
            }
        )
        return example


@dataclass
class _LigandInput:
    ligand_name: str
    input_path: Path
    output_stem: str


@dataclass(frozen=True)
class _RuntimeInputs:
    receptor_path: Path
    flex_path: Path | None
    flexdist_ligand_path: Path | None
    autobox_ligand_path: Path | None
    cnn_model: Path | None


class ArtifactCopyBackError(RuntimeError):
    """Raised when completed scratch artifacts could not be made persistent."""

    def __init__(self, report: ArtifactSyncReport):
        self.report = report
        pending = ", ".join(
            f"{item.group_id or 'ungrouped'}:{item.destination} ({item.error or 'unknown error'})"
            for item in report.pending
        )
        super().__init__(f"Artifact copy-back incomplete for {len(report.pending)} file(s): {pending}")


class GninaWorkflow(Workflow):
    """Workflow that orchestrates gnina runs and result collection."""

    tool_name = "gnina"
    section = "docking"

    def __init__(self, config: GninaConfig, **_compat):
        self.config = config

    def _default_run_directory(self, job_id: str) -> Path:
        if self.config.run_directory:
            return Path(self.config.run_directory)
        return default_run_directory(Path("runs"), job_id)

    def prepare_job(self) -> Job:
        job_id = uuid4().hex
        run_dir = self._default_run_directory(job_id)
        run_dir.mkdir(parents=True, exist_ok=True)

        metadata: dict[str, Any] = {
            "section": self.section,
        }
        if self.config.scoring is not None:
            metadata["scoring"] = self.config.scoring
        if self.config.cnn_scoring is not None:
            metadata["cnn_scoring"] = self.config.cnn_scoring

        job = Job(
            id=job_id,
            tool_name=self.tool_name,
            run_directory=run_dir,
            metadata=metadata,
        )
        if self.config.job_name:
            job.metadata["job_name"] = self.config.job_name

        self._write_config(run_dir)
        job.save_metadata(run_dir / "metadata.json")
        record_job(job, registry_path=self.config.registry_path)
        return job

    @reported_workflow(__name__.split(".")[0])
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        run_dir = (job.run_directory or self._default_run_directory(job.id)).resolve()
        context = context or context_from_job(job)
        run_dir.mkdir(parents=True, exist_ok=True)
        shared_results_dir = run_dir / "results"
        shared_results_dir.mkdir(parents=True, exist_ok=True)
        work_run_dir = self._resolve_temp_work_root(run_dir, job.id, context)
        work_run_dir.mkdir(parents=True, exist_ok=True)
        work_results_dir = work_run_dir / "results"
        work_results_dir.mkdir(parents=True, exist_ok=True)
        poses_dir = work_results_dir / self.config.output_dir_name
        poses_dir.mkdir(parents=True, exist_ok=True)
        uses_flex = self._uses_flexible_docking()
        flex_poses_dir = work_results_dir / self.config.flex_output_dir_name
        if uses_flex and self.config.write_flex_receptor_output:
            flex_poses_dir.mkdir(parents=True, exist_ok=True)
        writes_flexible_complexes = self._writes_flexible_complexes()
        flexible_complexes_dir = work_results_dir / self.config.flexible_complex_output_dir_name
        if writes_flexible_complexes:
            flexible_complexes_dir.mkdir(parents=True, exist_ok=True)
        flexible_complexes_manifest = work_results_dir / "flexible_complexes_manifest.csv"
        gnina_log_dir = work_results_dir / self.config.gnina_log_dir_name
        gnina_log_dir.mkdir(parents=True, exist_ok=True)

        input_stage_dir = work_run_dir / "staged_inputs"
        input_stage_dir.mkdir(parents=True, exist_ok=True)

        stdout_path = work_run_dir / "stdout.log"
        stderr_path = work_run_dir / "stderr.log"
        shared_stdout_path = run_dir / "stdout.log"
        shared_stderr_path = run_dir / "stderr.log"
        stdout_path.touch(exist_ok=True)
        stderr_path.touch(exist_ok=True)
        shared_stdout_path.touch(exist_ok=True)
        shared_stderr_path.touch(exist_ok=True)

        started_at = datetime.now().astimezone()
        job.started_at = started_at
        update_status(job.id, JobStatus.RUNNING, started_at=started_at, registry_path=self.config.registry_path)

        score_rows: list[dict[str, Any]] = []
        flexible_complex_rows: list[dict[str, Any]] = []
        ligands_failed = 0
        artifact_sync = ArtifactSyncQueue(interval_seconds=self.config.result_sync_interval_seconds)
        artifact_report: ArtifactSyncReport | None = None

        def public_path(path: Path) -> Path:
            return self._public_path_for_artifact(path, work_run_dir, run_dir)

        def enqueue_artifacts(paths: Iterable[Path], *, group_id: str) -> None:
            pairs = [(path, public_path(path)) for path in paths if path.is_file()]
            if pairs:
                artifact_sync.enqueue_files(pairs, group_id=group_id)

        try:
            report_stage("preparation", summary="Staging receptor and ligand inputs")
            runtime_inputs = self._stage_runtime_inputs(work_run_dir, run_dir)
            with LogSync(
                sources=[stdout_path, stderr_path],
                destinations=[shared_stdout_path, shared_stderr_path],
                interval_seconds=self.config.log_sync_interval_seconds,
            ):
                if work_run_dir != run_dir:
                    self._append_stdout_message(stdout_path, f"[gnina] Using scratch work root: {work_run_dir}")
                if writes_flexible_complexes:
                    self._validate_flexible_complex_inputs()
                ligand_inputs = self._collect_ligand_inputs(
                    input_stage_dir,
                    stage_all=work_run_dir != run_dir,
                )
                if not ligand_inputs:
                    raise ValueError("No ligands found for docking.")

                report_stage("docking", len(ligand_inputs), unit="ligand attempts", summary="Docking ligands and retaining poses")
                for ligand_index, ligand_input in enumerate(ligand_inputs, start=1):
                    pose_path = poses_dir / f"{ligand_input.output_stem}_out.{self.config.output_format}"
                    flex_pose_path = None
                    if uses_flex and self.config.write_flex_receptor_output:
                        flex_pose_path = flex_poses_dir / f"{ligand_input.output_stem}_flex.pdbqt"
                    gnina_log_path = gnina_log_dir / f"{ligand_input.output_stem}.log"
                    public_gnina_log_path = public_path(gnina_log_path)

                    command = self._build_gnina_command(
                        ligand_path=ligand_input.input_path,
                        pose_path=pose_path,
                        gnina_log_path=gnina_log_path,
                        flex_pose_path=flex_pose_path,
                        runtime_inputs=runtime_inputs,
                    )
                    try:
                        with LogSync(
                            sources=[gnina_log_path],
                            destinations=[public_gnina_log_path],
                            interval_seconds=self.config.log_sync_interval_seconds,
                        ):
                            report = self._run_command(command, work_run_dir, stdout_path, stderr_path)
                        if self.config.score_only and "host_review" in job.metadata:
                            from cadd_docking.pose_export import affinity_report

                            score_rows.append({"ligand": ligand_input.ligand_name, "pose_file": "",
                                               "best_score": affinity_report(report)})
                            enqueue_artifacts([gnina_log_path], group_id=ligand_input.output_stem)
                            report_advance(ligand_index, failed=ligands_failed, succeeded=len(score_rows))
                            continue
                        if not pose_path.exists() or pose_path.stat().st_size == 0:
                            raise RuntimeError(f"gnina did not produce an output pose file: {pose_path}")
                        if "host_review" in job.metadata:
                            from cadd_docking.pose_export import gnina_energy

                            best_score = gnina_energy(pose_path)
                        else:
                            best_score = self._extract_best_score(pose_path)
                    except Exception as exc:
                        ligands_failed += 1
                        self._append_stderr_message(
                            stderr_path,
                            f"[gnina] Docking failed for ligand '{ligand_input.ligand_name}' "
                            f"(#{ligand_index}): {exc}",
                        )
                        pose_path.unlink(missing_ok=True)
                        if flex_pose_path is not None:
                            flex_pose_path.unlink(missing_ok=True)
                        gnina_log_path.unlink(missing_ok=True)
                        try:
                            if public_gnina_log_path != gnina_log_path:
                                public_gnina_log_path.unlink(missing_ok=True)
                        except OSError:
                            logger.warning("Could not remove failed ligand log %s", public_gnina_log_path)
                        report_advance(ligand_index, failed=ligands_failed, succeeded=len(score_rows))
                        continue

                    raw_complex_rows: list[dict[str, Any]] = []
                    if writes_flexible_complexes:
                        try:
                            if flex_pose_path is None:
                                raise RuntimeError("Flexible complex generation requires gnina --out_flex output.")
                            if not flex_pose_path.exists() or flex_pose_path.stat().st_size == 0:
                                raise RuntimeError(
                                    f"gnina did not produce a flexible receptor output file: {flex_pose_path}"
                                )
                            raw_complex_rows = build_flexible_complexes(
                                receptor_path=runtime_inputs.receptor_path,
                                ligand_template_path=ligand_input.input_path,
                                pose_path=pose_path,
                                flex_pose_path=flex_pose_path,
                                output_dir=flexible_complexes_dir,
                                output_stem=ligand_input.output_stem,
                                ligand_name=ligand_input.ligand_name,
                                ligand_resname=self.config.flexible_complex_ligand_resname,
                            )
                        except Exception as exc:  # noqa: BLE001
                            raw_complex_rows = [
                                {
                                    "ligand": ligand_input.ligand_name,
                                    "pose_rank": "",
                                    "pose_file": str(pose_path),
                                    "flex_pose_file": str(flex_pose_path) if flex_pose_path is not None else "",
                                    "complex_file": "",
                                    "protein_file": "",
                                    "ligand_pose_file": "",
                                    "protein_hydrogens_from_reference": "",
                                    "ligand_hydrogens_from_input": "",
                                    "ligand_hydrogens_in_complex": "",
                                    "status": "failed",
                                    "message": str(exc),
                                }
                            ]
                            self._append_stderr_message(
                                stderr_path,
                                "[gnina] Flexible complex generation failed for ligand "
                                f"'{ligand_input.ligand_name}' (#{ligand_index}); "
                                f"docking outputs were kept: {exc}",
                            )

                    ligand_artifacts = [pose_path, gnina_log_path]
                    if flex_pose_path is not None:
                        ligand_artifacts.append(flex_pose_path)
                    for row in raw_complex_rows:
                        for key in ("complex_file", "protein_file", "ligand_pose_file"):
                            if row.get(key):
                                ligand_artifacts.append(Path(str(row[key])))
                    enqueue_artifacts(ligand_artifacts, group_id=ligand_input.output_stem)

                    ligand_complex_rows = [
                        self._relocate_artifact_row(row, work_run_dir, run_dir)
                        for row in raw_complex_rows
                    ]
                    score_row = {
                        "ligand": ligand_input.ligand_name,
                        "pose_file": str(public_path(pose_path)),
                        "best_score": best_score,
                    }
                    if flex_pose_path is not None:
                        score_row["flex_pose_file"] = str(public_path(flex_pose_path))
                    if ligand_complex_rows:
                        flexible_complex_rows.extend(ligand_complex_rows)
                        for row_key, score_key in (
                            ("complex_file", "flexible_complex_files"),
                            ("protein_file", "flexible_protein_files"),
                            ("ligand_pose_file", "flexible_ligand_pose_files"),
                        ):
                            files = [str(row[row_key]) for row in ligand_complex_rows if row.get(row_key)]
                            if files:
                                score_row[score_key] = ";".join(files)
                    score_rows.append(score_row)
                    report_advance(ligand_index, failed=ligands_failed, succeeded=len(score_rows))
                    self._append_stdout_message(
                        stdout_path,
                        f"[gnina] Docked {ligand_index}: {ligand_input.ligand_name} "
                        f"(best_score={best_score})",
                    )

                if not score_rows:
                    if ligands_failed > 0:
                        raise ValueError(
                            "All ligands failed during gnina docking. Check stderr.log for per-ligand errors."
                        )
                    raise ValueError("No ligands found for docking.")

                report_stage("postprocessing", summary="Writing scores and pose provenance")
                results_csv = work_results_dir / "best_scores.csv"
                self._write_scores_csv(results_csv, score_rows)
                aggregate_artifacts = [results_csv]
                if writes_flexible_complexes:
                    write_flexible_complex_manifest(flexible_complexes_manifest, flexible_complex_rows)
                    aggregate_artifacts.append(flexible_complexes_manifest)
                from cadd_docking.pose_manifest import build_pose_manifest

                aggregate_artifacts.extend(build_pose_manifest(
                    results_csv, work_results_dir / "pose_manifest.csv",
                    receptor_path=self.config.receptor_path, persistent_root=run_dir,
                    work_root=work_run_dir,
                    complex_manifest=flexible_complexes_manifest if writes_flexible_complexes else None,
                    receptor_is_flexible=uses_flex,
                ))
                enqueue_artifacts(aggregate_artifacts, group_id="aggregate")

            report_stage("publication", summary="Verifying result copy-back")
            artifact_report = artifact_sync.finalize()
            if not artifact_report.complete:
                raise ArtifactCopyBackError(artifact_report)

            ligands_total = len(score_rows)
            best_score_overall = self._best_score_overall(score_rows)
            summary_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.COMPLETED.value,
                "ligands_total": ligands_total,
                "ligands_failed": ligands_failed,
                "best_score_overall": best_score_overall,
                "ligands_preview": score_rows[:20],
            }
            if writes_flexible_complexes:
                summary_payload["flexible_complexes_preview"] = flexible_complex_rows[:20]
            if self.config.scoring is not None:
                summary_payload["scoring"] = self.config.scoring
            if self.config.cnn_scoring is not None:
                summary_payload["cnn_scoring"] = self.config.cnn_scoring
            if self.config.autobox_ligand_path is not None:
                summary_payload["search_space"] = {
                    "mode": "autobox",
                    "autobox_ligand_path": str(self.config.autobox_ligand_path.resolve()),
                }
            else:
                summary_payload["search_space"] = {
                    "mode": "manual",
                    "center": {
                        "x": self.config.center_x,
                        "y": self.config.center_y,
                        "z": self.config.center_z,
                    },
                    "size": {
                        "x": self.config.size_x,
                        "y": self.config.size_y,
                        "z": self.config.size_z,
                    },
                }

            results_json = shared_results_dir / "results.json"
            self._write_json_atomically(results_json, summary_payload)
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.COMPLETED,
                metrics={
                    "ligands_total": ligands_total,
                    "ligands_failed": ligands_failed,
                    "best_score_overall": best_score_overall if best_score_overall is not None else "NA",
                },
                paths={
                    "poses_dir": public_path(poses_dir),
                    "results_json": results_json,
                    "best_scores_csv": public_path(results_csv),
                    "pose_manifest_csv": public_path(work_results_dir / "pose_manifest.csv"),
                    "stdout_log": shared_stdout_path,
                    "stderr_log": shared_stderr_path,
                    "gnina_logs_dir": public_path(gnina_log_dir),
                },
                extra={"ligands_preview": score_rows[:20]},
            )
            if writes_flexible_complexes:
                result_obj.paths["flexible_complexes_dir"] = public_path(flexible_complexes_dir)
                result_obj.paths["flexible_complexes_manifest_csv"] = public_path(
                    flexible_complexes_manifest
                )
                result_obj.extra["flexible_complexes_preview"] = flexible_complex_rows[:20]
            if "host_review" in job.metadata:
                from cadd_docking.pose_export import publish

                publish(result_obj, self.config, uses_flex)
        except Exception as exc:
            if artifact_report is None:
                report_stage("publication", summary="Verifying result copy-back")
            artifact_report = artifact_sync.finalize()
            logger.exception("gnina workflow failed for job %s", job.id)
            error_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.FAILED.value,
                "error": self._extract_error_text(exc),
            }
            if artifact_report.pending:
                error_payload["pending_copy_back"] = [
                    {
                        "source": str(item.source),
                        "destination": str(item.destination),
                        "group_id": item.group_id,
                        "error": item.error,
                    }
                    for item in artifact_report.pending
                ]
            results_json = shared_results_dir / "results.json"
            try:
                self._write_json_atomically(results_json, error_payload)
            except Exception:
                self._cleanup_work_directory(work_run_dir, run_dir, input_stage_dir)
                raise
            self._append_stderr_message(stderr_path, self._extract_error_text(exc))
            if stderr_path != shared_stderr_path:
                try:
                    self._append_stderr_message(shared_stderr_path, self._extract_error_text(exc))
                except OSError:
                    logger.warning("Could not persist final gnina failure message", exc_info=True)
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.FAILED,
                metrics={"error": str(exc)},
                paths={
                    "results_json": results_json,
                    "stdout_log": shared_stdout_path,
                    "stderr_log": shared_stderr_path,
                },
                extra={"pending_copy_back": error_payload.get("pending_copy_back", [])},
            )
        finally:
            if artifact_report is None:
                report_stage("publication", summary="Verifying result copy-back")
            artifact_report = artifact_sync.finalize()

        try:
            self._write_json_atomically(
                shared_results_dir / "result_record.json",
                result_obj.to_dict(),
            )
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
        finally:
            self._cleanup_work_directory(work_run_dir, run_dir, input_stage_dir)

    def _write_config(self, run_dir: Path) -> None:
        (run_dir / "config.json").write_text(
            json.dumps(self.config.model_dump(), indent=2, default=str),
            encoding="utf-8",
        )

    def _cleanup_work_directory(
        self,
        work_run_dir: Path,
        run_dir: Path,
        input_stage_dir: Path,
    ) -> None:
        if self.config.keep_temporary_files and work_run_dir != run_dir:
            try:
                self._sync_tree_without_metadata(input_stage_dir, run_dir / "staged_inputs")
            except Exception:
                logger.warning("Could not preserve staged gnina inputs", exc_info=True)
        if work_run_dir != run_dir:
            shutil.rmtree(work_run_dir, ignore_errors=True)
        elif not self.config.keep_temporary_files:
            shutil.rmtree(input_stage_dir, ignore_errors=True)

    def _stage_runtime_inputs(self, work_run_dir: Path, run_dir: Path) -> _RuntimeInputs:
        if work_run_dir == run_dir:
            return _RuntimeInputs(
                receptor_path=self.config.receptor_path,
                flex_path=self.config.flex_path,
                flexdist_ligand_path=self.config.flexdist_ligand_path,
                autobox_ligand_path=self.config.autobox_ligand_path,
                cnn_model=self.config.cnn_model,
            )

        input_root = work_run_dir / "runtime_inputs"

        def stage(path: Path | None, label: str) -> Path | None:
            if path is None:
                return None
            destination = input_root / label / path.name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, destination)
            return destination

        receptor = stage(self.config.receptor_path, "receptor")
        assert receptor is not None
        return _RuntimeInputs(
            receptor_path=receptor,
            flex_path=stage(self.config.flex_path, "flex"),
            flexdist_ligand_path=stage(self.config.flexdist_ligand_path, "flexdist_ligand"),
            autobox_ligand_path=stage(self.config.autobox_ligand_path, "autobox_ligand"),
            cnn_model=stage(self.config.cnn_model, "cnn_model"),
        )

    def _resolve_temp_work_root(
        self,
        run_dir: Path,
        job_id: str,
        context: RuntimeContext | None = None,
    ) -> Path:
        context = context or context_from_job(
            Job(id=job_id, tool_name=self.tool_name, run_directory=run_dir)
        )
        if not context.allocated_runtime:
            return run_dir
        return context.scratch_subdir(f"caddforge_gnina_{job_id}")

    @staticmethod
    def _sync_tree_without_metadata(source_dir: Path, target_dir: Path) -> None:
        if not source_dir.exists():
            return
        if target_dir.exists():
            shutil.rmtree(target_dir, ignore_errors=True)
        target_dir.mkdir(parents=True, exist_ok=True)
        for source in source_dir.rglob("*"):
            rel = source.relative_to(source_dir)
            target = target_dir / rel
            if source.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)

    def _collect_ligand_inputs(
        self,
        staging_dir: Path,
        *,
        stage_all: bool = False,
    ) -> list[_LigandInput]:
        ligand_inputs: list[_LigandInput] = []
        used_names: set[str] = set()

        input_paths = (
            [self.config.ligand_path]
            if self.config.ligand_path is not None
            else list(self.config.ligand_paths)
        )

        for source_index, input_path in enumerate(input_paths, start=1):
            assert input_path is not None
            resolved = input_path.resolve()
            if resolved.suffix.lower() == ".sdf":
                records = UniDockWorkflow._read_sdf_records(resolved)
                single_files = UniDockWorkflow._write_single_structure_files(
                    records,
                    staging_dir / f"source_{source_index:06d}_{resolved.stem}",
                    include_terminator=True,
                )
                for file_index, staged_path in enumerate(single_files, start=1):
                    ligand_name = UniDockWorkflow._extract_sdf_title(
                        staged_path.read_text(encoding="utf-8", errors="ignore")
                    ) or f"{resolved.stem}_{file_index:06d}"
                    output_stem = self._unique_output_stem(ligand_name, staged_path.stem, used_names)
                    ligand_inputs.append(
                        _LigandInput(
                            ligand_name=ligand_name,
                            input_path=staged_path,
                            output_stem=output_stem,
                        )
                    )
                continue

            runtime_path = resolved
            if stage_all:
                runtime_path = staging_dir / f"source_{source_index:06d}_{resolved.stem}" / resolved.name
                runtime_path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(resolved, runtime_path)
            ligand_name = resolved.stem
            output_stem = self._unique_output_stem(ligand_name, resolved.stem, used_names)
            ligand_inputs.append(
                _LigandInput(
                    ligand_name=ligand_name,
                    input_path=runtime_path,
                    output_stem=output_stem,
                )
            )

        return ligand_inputs

    @staticmethod
    def _unique_output_stem(ligand_name: str, fallback_name: str, used_names: set[str]) -> str:
        stem = UniDockWorkflow._sanitize_filename(ligand_name) or UniDockWorkflow._sanitize_filename(fallback_name)
        if not stem:
            stem = "ligand"
        base = stem
        counter = 2
        while stem in used_names:
            stem = f"{base}_{counter}"
            counter += 1
        used_names.add(stem)
        return stem

    def _build_gnina_command(
        self,
        *,
        ligand_path: Path,
        pose_path: Path,
        gnina_log_path: Path,
        flex_pose_path: Path | None,
        runtime_inputs: _RuntimeInputs | None = None,
    ) -> list[str]:
        runtime_inputs = runtime_inputs or _RuntimeInputs(
            receptor_path=self.config.receptor_path,
            flex_path=self.config.flex_path,
            flexdist_ligand_path=self.config.flexdist_ligand_path,
            autobox_ligand_path=self.config.autobox_ligand_path,
            cnn_model=self.config.cnn_model,
        )
        command = [
            str(self.config.gnina_executable),
            "-r",
            str(runtime_inputs.receptor_path.resolve()),
            "-l",
            str(ligand_path.resolve()),
        ]

        if runtime_inputs.flex_path is not None:
            command.extend(["--flex", str(runtime_inputs.flex_path.resolve())])
        if self.config.flexres:
            command.extend(["--flexres", ",".join(self.config.flexres)])
        if runtime_inputs.flexdist_ligand_path is not None and self.config.flexdist is not None:
            command.extend(["--flexdist_ligand", str(runtime_inputs.flexdist_ligand_path.resolve())])
            command.extend(["--flexdist", str(self.config.flexdist)])
        if self.config.flex_limit is not None:
            command.extend(["--flex_limit", str(self.config.flex_limit)])
        if self.config.flex_max is not None:
            command.extend(["--flex_max", str(self.config.flex_max)])

        if runtime_inputs.autobox_ligand_path is not None:
            command.extend(["--autobox_ligand", str(runtime_inputs.autobox_ligand_path.resolve())])
            if self.config.autobox_add is not None:
                command.extend(["--autobox_add", str(self.config.autobox_add)])
            if self.config.autobox_extend is not None:
                command.extend(["--autobox_extend", str(self.config.autobox_extend)])
        else:
            command.extend(
                [
                    "--center_x",
                    str(self.config.center_x),
                    "--center_y",
                    str(self.config.center_y),
                    "--center_z",
                    str(self.config.center_z),
                    "--size_x",
                    str(self.config.size_x),
                    "--size_y",
                    str(self.config.size_y),
                    "--size_z",
                    str(self.config.size_z),
                ]
            )

        if self.config.scoring is not None:
            command.extend(["--scoring", self.config.scoring])
        if self.config.cnn_scoring is not None:
            command.extend(["--cnn_scoring", self.config.cnn_scoring])
        if self.config.cnn:
            command.extend(["--cnn", self.config.cnn])
        if runtime_inputs.cnn_model is not None:
            command.extend(["--cnn_model", str(runtime_inputs.cnn_model.resolve())])

        if self.config.score_only is True:
            command.append("--score_only")
        if self.config.local_only is True:
            command.append("--local_only")
        if self.config.minimize is True:
            command.append("--minimize")
        if self.config.randomize_only is True:
            command.append("--randomize_only")

        if self.config.exhaustiveness is not None:
            command.extend(["--exhaustiveness", str(self.config.exhaustiveness)])
        if self.config.num_modes is not None:
            command.extend(["--num_modes", str(self.config.num_modes)])
        if self.config.min_rmsd_filter is not None:
            command.extend(["--min_rmsd_filter", str(self.config.min_rmsd_filter)])
        if self.config.cpu is not None:
            command.extend(["--cpu", str(self.config.cpu)])
        if self.config.seed is not None:
            command.extend(["--seed", str(self.config.seed)])
        if self.config.add_hydrogens is not None:
            command.extend(["--addH", self.config.add_hydrogens])
        if self.config.device is not None:
            command.extend(["--device", str(self.config.device)])
        if self.config.no_gpu is True:
            command.append("--no_gpu")
        if self.config.pose_sort_order is not None:
            command.extend(["--pose_sort_order", self.config.pose_sort_order])

        command.extend(["-o", str(pose_path.resolve())])
        if flex_pose_path is not None:
            command.extend(["--out_flex", str(flex_pose_path.resolve())])
        command.extend(["--log", str(gnina_log_path.resolve())])
        command.extend(self.config.extra_gnina_args)
        return command

    def _run_command(self, command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        stdout_path.parent.mkdir(parents=True, exist_ok=True)
        stderr_path.parent.mkdir(parents=True, exist_ok=True)
        with (
            stdout_path.open("a+", encoding="utf-8") as stdout_handle,
            stderr_path.open("a+", encoding="utf-8") as stderr_handle,
        ):
            stdout_handle.write(f"$ {' '.join(command)}\n")
            stdout_handle.flush()
            stdout_start = stdout_handle.tell()
            stderr_start = stderr_handle.tell()
            result = subprocess.run(
                command,
                cwd=cwd.resolve(),
                stdout=stdout_handle,
                stderr=stderr_handle,
                text=True,
                check=False,
            )
            stdout_handle.flush()
            stderr_handle.flush()
            stdout_handle.seek(stdout_start)
            stderr_handle.seek(stderr_start)
            stdout_text = stdout_handle.read()
            stderr_text = stderr_handle.read()
            stdout_handle.seek(0, 2)
            stdout_handle.write("\n")
            stdout_handle.flush()

        if result.returncode != 0:
            raise CommandExecutionError(
                f"Command failed ({result.returncode}): {' '.join(command)}",
                command=command,
                returncode=result.returncode,
                stdout=stdout_text,
                stderr=stderr_text,
            )
        return stdout_text

    @staticmethod
    def _public_path_for_artifact(path: Path, work_run_dir: Path, run_dir: Path) -> Path:
        if work_run_dir == run_dir:
            return path.resolve()
        relative = path.resolve().relative_to(work_run_dir.resolve())
        return (run_dir / relative).resolve()

    @classmethod
    def _relocate_artifact_row(
        cls,
        row: dict[str, Any],
        work_run_dir: Path,
        run_dir: Path,
    ) -> dict[str, Any]:
        relocated = dict(row)
        for key in ("pose_file", "flex_pose_file", "complex_file", "protein_file", "ligand_pose_file"):
            value = relocated.get(key)
            if not value:
                continue
            relocated[key] = str(cls._public_path_for_artifact(Path(str(value)), work_run_dir, run_dir))
        return relocated

    @staticmethod
    def _write_json_atomically(path: Path, payload: dict[str, Any]) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.parent / f".{path.name}.{uuid4().hex}.tmp"
        try:
            temporary.write_text(json.dumps(payload, indent=2), encoding="utf-8")
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)

    @staticmethod
    def _append_stdout_message(stdout_path: Path, message: str) -> None:
        with stdout_path.open("a", encoding="utf-8") as handle:
            handle.write(message)
            handle.write("\n")

    @staticmethod
    def _append_stderr_message(stderr_path: Path, message: str) -> None:
        with stderr_path.open("a", encoding="utf-8") as handle:
            handle.write(message)
            handle.write("\n")

    @staticmethod
    def _extract_error_text(exc: Exception) -> str:
        if isinstance(exc, CommandExecutionError):
            return "\n".join([str(exc), exc.stdout or "", exc.stderr or ""]).strip()
        return str(exc)

    def _uses_flexible_docking(self) -> bool:
        return bool(self.config.flex_path or self.config.flexres or self.config.flexdist_ligand_path)

    def _writes_flexible_complexes(self) -> bool:
        return (
            self._uses_flexible_docking()
            and self.config.write_flex_receptor_output
            and self.config.write_flexible_complexes
        )

    def _validate_flexible_complex_inputs(self) -> None:
        if self.config.receptor_path.suffix.lower() != ".pdb":
            raise ValueError(
                "write_flexible_complexes requires receptor_path to be a .pdb file so receptor "
                "hydrogen/protonation states can be preserved from the input structure. "
                "Provide a PDB receptor or set write_flexible_complexes=false."
            )
        if self.config.output_format != "sdf":
            raise ValueError("write_flexible_complexes requires output_format='sdf'.")

    @staticmethod
    def _write_scores_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        fieldnames = ["ligand", "pose_file", "best_score"]
        for optional in (
            "flex_pose_file",
            "flexible_complex_files",
            "flexible_protein_files",
            "flexible_ligand_pose_files",
        ):
            if any(optional in row for row in rows):
                fieldnames.append(optional)
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for row in rows:
                writer.writerow({field: row.get(field, "") for field in fieldnames})

    @staticmethod
    def _best_score_overall(rows: Iterable[dict[str, Any]]) -> float | None:
        values = [row["best_score"] for row in rows if isinstance(row.get("best_score"), (int, float))]
        return min(values) if values else None

    @classmethod
    def _extract_best_score(cls, pose_path: Path) -> float | None:
        if pose_path.suffix.lower() == ".pdbqt":
            text = pose_path.read_text(encoding="utf-8", errors="ignore")
            matches = re.findall(r"VINA\s+RESULT\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", text)
            values: list[float] = []
            for match in matches:
                try:
                    values.append(float(match))
                except ValueError:
                    continue
            return min(values) if values else None

        text = pose_path.read_text(encoding="utf-8", errors="ignore")
        return cls._extract_best_score_from_sdf_text(text)

    @classmethod
    def _extract_best_score_from_sdf_text(cls, text: str) -> float | None:
        values: list[float] = []
        for block in text.split("$$$$"):
            if not block.strip():
                continue
            properties = cls._parse_sdf_properties(block)
            preferred = cls._extract_affinity_from_properties(properties)
            if preferred is not None:
                values.append(preferred)
                continue

            for key, value in properties.items():
                key_normalized = key.lower().replace(" ", "")
                if "affinity" not in key_normalized:
                    continue
                try:
                    values.append(float(value.split()[0]))
                except (IndexError, ValueError):
                    continue

        return min(values) if values else None

    @staticmethod
    def _parse_sdf_properties(block: str) -> dict[str, str]:
        properties: dict[str, str] = {}
        lines = block.splitlines()
        index = 0
        while index < len(lines):
            line = lines[index].strip()
            if not line.startswith(">"):
                index += 1
                continue
            match = re.match(r">\s*<([^>]+)>", line)
            if match is None:
                index += 1
                continue
            key = match.group(1).strip()
            index += 1
            value_lines: list[str] = []
            while index < len(lines) and lines[index].strip() != "":
                value_lines.append(lines[index].strip())
                index += 1
            properties[key] = "\n".join(value_lines)
            while index < len(lines) and lines[index].strip() == "":
                index += 1
        return properties

    @staticmethod
    def _extract_affinity_from_properties(properties: dict[str, str]) -> float | None:
        normalized = {key.lower().replace(" ", ""): value for key, value in properties.items()}
        for key in _AFFINITY_KEY_ORDER:
            value = normalized.get(key)
            if value is None:
                continue
            try:
                return float(value.split()[0])
            except (IndexError, ValueError):
                continue
        return None
