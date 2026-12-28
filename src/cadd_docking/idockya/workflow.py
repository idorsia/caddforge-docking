"""Workflow and config for IDockYa docking via pyocl/OpenChemLib."""

from __future__ import annotations

import csv
import errno
import json
import logging
import re
import shutil
import time
from concurrent.futures import (
    FIRST_COMPLETED,
    Future,
    ProcessPoolExecutor,
    as_completed,
    wait,
)
from datetime import datetime
from pathlib import Path
from typing import Any, Iterator, Literal
from uuid import uuid4

from caddforge.config import BaseConfig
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

_WORKER_PYOCL = None
_WORKER_ENGINE = None


def _idockya_worker_init(receptor_moltext: str, native_ligand_moltext: str, grid_dimension: float | None) -> None:
    global _WORKER_PYOCL, _WORKER_ENGINE
    import pyocl  # type: ignore
    from pyocl.chem.docking.docking_engine import DockingEngine  # type: ignore

    receptor = pyocl.convert.mol_to_stereo_molecule(receptor_moltext)
    native_ligand = pyocl.convert.mol_to_stereo_molecule(native_ligand_moltext)
    if grid_dimension is None:
        _WORKER_ENGINE = DockingEngine(receptor=receptor, native_ligand=native_ligand)
    else:
        _WORKER_ENGINE = DockingEngine(
            receptor=receptor,
            native_ligand=native_ligand,
            grid_dimension=grid_dimension,
        )
    _WORKER_PYOCL = pyocl


def _idockya_worker_dock(
    job_idx: int, ligand_name: str, ligand_moltext: str
) -> tuple[int, str, float | None, str | None, str | None]:
    if _WORKER_ENGINE is None or _WORKER_PYOCL is None:
        return (job_idx, ligand_name, None, None, "IDockYa worker was not initialized.")

    try:
        ligand = _WORKER_PYOCL.convert.mol_to_stereo_molecule(ligand_moltext)
        result = _WORKER_ENGINE.dock_molecule(ligand)
        score = float(result.get_score())

        rdkit_mol = _WORKER_PYOCL.convert.stereo_molecule_to_rdkit(result.get_pose())
        from rdkit import Chem  # type: ignore

        molblock = Chem.MolToMolBlock(rdkit_mol)
        return (job_idx, ligand_name, score, molblock, None)
    except Exception as exc:  # noqa: BLE001
        # Never propagate Java-backed exceptions across process boundaries.
        return (job_idx, ligand_name, None, None, f"{type(exc).__name__}: {exc}")


class IDockYaConfig(BaseConfig):
    """Validated configuration for IDockYa docking runs."""

    receptor_path: Path = Field(description="Receptor structure file path.")
    native_ligand_path: Path = Field(
        description="Native/reference ligand structure file path used by IDockYa."
    )

    ligand_path: Path | None = Field(default=None, description="Single ligand file path.")
    ligand_paths: list[Path] = Field(
        default_factory=list,
        description="List of ligand file paths.",
    )

    output_dir_name: str = Field(
        default="docked_out",
        description="Output directory under run_dir/results/ for pose files.",
    )
    output_format: Literal["sdf", "pdb", "mol2"] = Field(
        default="sdf",
        description="Output format for docked poses.",
    )
    num_workers: int = Field(
        default=0,
        ge=0,
        description=(
            "Number of ligand worker processes. 0 means auto-detect "
            "(allocated runtime CPU count or local CPU count)."
        ),
    )
    max_inflight_tasks: int = Field(
        default=0,
        ge=0,
        description="Maximum submitted-but-not-yet-written docking tasks. 0 uses 4x workers.",
    )
    grid_dimension: float | None = Field(
        default=None,
        gt=0,
        description="Optional IDockYa grid dimension override.",
    )

    @model_validator(mode="after")
    def _validate_inputs(self) -> "IDockYaConfig":
        for path_name in ("receptor_path", "native_ligand_path"):
            path_value = getattr(self, path_name)
            if not path_value.exists():
                raise ValueError(f"{path_name} not found: {path_value}")

        has_single = self.ligand_path is not None
        has_list = len(self.ligand_paths) > 0
        if has_single == has_list:
            raise ValueError("Specify exactly one ligand source: ligand_path or ligand_paths.")

        if self.ligand_path and not self.ligand_path.exists():
            raise ValueError(f"ligand_path not found: {self.ligand_path}")
        for ligand_path in self.ligand_paths:
            if not ligand_path.exists():
                raise ValueError(f"ligand path not found: {ligand_path}")

        return self

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = super().example_dict()
        example.update(
            {
                "receptor_path": "receptor.sdf",
                "native_ligand_path": "native_ligand.sdf",
                "ligand_paths": ["lig1.sdf", "lig2.sdf"],
                "output_dir_name": "docked_out",
                "output_format": "sdf",
                "num_workers": 0,
            }
        )
        return example


class IDockYaWorkflow(Workflow):
    """Workflow that orchestrates IDockYa runs and result collection."""

    tool_name = "idockya"
    section = "docking"

    def __init__(self, config: IDockYaConfig, **_compat):
        self.config = config
        self._log_mirrors: dict[Path, Path] = {}
        self._log_last_sync: dict[Path, float] = {}
        self._log_sync_interval_seconds = 5.0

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
        run_dir = (job.run_directory or self._default_run_directory(job.id)).resolve()
        context = context or context_from_job(job)
        run_dir.mkdir(parents=True, exist_ok=True)
        shared_results_dir = run_dir / "results"
        shared_results_dir.mkdir(parents=True, exist_ok=True)
        shared_stdout_path = run_dir / "stdout.log"
        shared_stderr_path = run_dir / "stderr.log"

        work_run_dir = self._resolve_work_run_dir(run_dir, job.id, context)
        work_run_dir.mkdir(parents=True, exist_ok=True)
        work_results_dir = work_run_dir / "results"
        work_results_dir.mkdir(parents=True, exist_ok=True)
        poses_dir = work_results_dir / self.config.output_dir_name
        poses_dir.mkdir(parents=True, exist_ok=True)
        stdout_path = work_run_dir / "stdout.log"
        stderr_path = work_run_dir / "stderr.log"
        self._log_mirrors = {}
        self._log_last_sync = {}
        reporter = current_reporter()
        reporter.register_log(shared_stdout_path, label="stdout", source=stdout_path)
        reporter.register_log(shared_stderr_path, label="stderr", stream="stderr", source=stderr_path)
        started_at = datetime.now().astimezone()
        job.started_at = started_at
        update_status(job.id, JobStatus.RUNNING, started_at=started_at, registry_path=self.config.registry_path)

        try:
            report_stage("preparation", summary="Preparing receptor and counting ligand inputs")
            receptor_moltext = self._single_moltext_from_path(self.config.receptor_path.resolve())
            native_ligand_moltext = self._single_moltext_from_path(self.config.native_ligand_path.resolve())
            ligand_inputs = self._collect_ligand_inputs()
            best_scores_csv = work_results_dir / "best_scores.csv"

            from caddforge.core.molecule_files import iter_sdf_records
            input_paths = self.config.ligand_paths or [self.config.ligand_path]
            total = sum(sum(1 for _ in iter_sdf_records(path)) if Path(path).suffix.lower() == ".sdf" else 1
                        for path in input_paths if path is not None)
            report_stage("docking", total or None, unit="ligand attempts", summary="Docking and retaining ligand poses")
            rows_preview, ligands_total, ligands_failed, best_score_overall = self._dock_ligands(
                receptor_moltext=receptor_moltext,
                native_ligand_moltext=native_ligand_moltext,
                ligand_inputs=ligand_inputs,
                poses_dir=poses_dir,
                best_scores_csv=best_scores_csv,
                stdout_path=stdout_path,
                stderr_path=stderr_path,
                work_run_dir=work_run_dir,
                run_dir=run_dir,
                context=context,
            )

            report_stage("postprocessing", summary="Writing normalized pose provenance")
            from cadd_docking.pose_manifest import build_pose_manifest

            build_pose_manifest(best_scores_csv, work_results_dir / "pose_manifest.csv",
                                receptor_path=self.config.receptor_path, persistent_root=run_dir,
                                work_root=work_run_dir)

            if ligands_total == 0:
                if ligands_failed > 0:
                    raise ValueError(
                        "All ligands failed during IDockYa docking. Check stderr.log for per-ligand errors."
                    )
                raise ValueError("No ligands found for docking.")

            summary_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.COMPLETED.value,
                "ligands_total": ligands_total,
                "ligands_failed": ligands_failed,
                "best_score_overall": best_score_overall,
                "best_scores_csv": str((run_dir / "results" / "best_scores.csv").resolve()),
                "ligands_preview": rows_preview,
            }
            results_json = work_results_dir / "results.json"
            results_json.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")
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
                    "poses_dir": run_dir / "results" / self.config.output_dir_name,
                    "results_json": run_dir / "results" / "results.json",
                    "best_scores_csv": run_dir / "results" / "best_scores.csv",
                    "pose_manifest_csv": run_dir / "results" / "pose_manifest.csv",
                    "stdout_log": shared_stdout_path,
                    "stderr_log": shared_stderr_path,
                },
                extra={"ligands_preview": rows_preview},
            )
            if "host_review" in job.metadata:
                from cadd_docking.pose_export import publish

                publish(result_obj, self.config, False)
        except Exception as exc:
            logger.exception("IDockYa workflow failed for job %s", job.id)
            error_payload = {
                "job_id": job.id,
                "tool_name": self.tool_name,
                "status": JobStatus.FAILED.value,
                "error": str(exc),
            }
            results_json = work_results_dir / "results.json"
            results_json.write_text(json.dumps(error_payload, indent=2), encoding="utf-8")
            self._append_stderr_message(stderr_path, str(exc))
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.FAILED,
                metrics={"error": str(exc)},
                paths={
                    "results_json": run_dir / "results" / "results.json",
                    "stdout_log": shared_stdout_path,
                    "stderr_log": shared_stderr_path,
                },
                extra={},
            )
        finally:
            report_stage("publication", summary="Publishing docking outputs")
            self._sync_work_dir_to_run_dir(work_run_dir=work_run_dir, run_dir=run_dir)
            if work_run_dir != run_dir:
                shutil.rmtree(work_run_dir, ignore_errors=True)

        result_obj.save(shared_results_dir / "result_record.json")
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
        (run_dir / "config.json").write_text(
            json.dumps(self.config.model_dump(), indent=2, default=str),
            encoding="utf-8",
        )

    def _append_stdout_message(self, stdout_path: Path, message: str) -> None:
        self._append_log_message(stdout_path, message)

    def _append_stderr_message(self, stderr_path: Path, message: str) -> None:
        self._append_log_message(stderr_path, message)

    def _append_log_message(self, path: Path, message: str) -> None:
        resolved = path.resolve()
        for _attempt in range(5):
            try:
                resolved.parent.mkdir(parents=True, exist_ok=True)
                with resolved.open("a", encoding="utf-8") as handle:
                    handle.write(message)
                    handle.write("\n")
                self._maybe_sync_log(resolved)
                return
            except OSError as exc:
                if exc.errno in {errno.EAGAIN, errno.EWOULDBLOCK}:
                    time.sleep(0.2)
                    continue
                raise

    def _maybe_sync_log(self, source_log: Path) -> None:
        target_log = self._log_mirrors.get(source_log)
        if target_log is None:
            return
        now = time.monotonic()
        last_sync = self._log_last_sync.get(source_log, 0.0)
        if (now - last_sync) < self._log_sync_interval_seconds:
            return
        try:
            self._sync_file_with_retries(source_log, target_log)
            self._log_last_sync[source_log] = now
        except Exception:
            # Best-effort periodic sync: never break workflow progress.
            logger.debug("Best-effort log sync failed for %s -> %s", source_log, target_log, exc_info=True)

    @staticmethod
    def _load_pyocl():
        try:
            import pyocl  # type: ignore
        except Exception as exc:  # pragma: no cover - import environment dependent
            raise RuntimeError(
                "pyocl is required for idockya. Install pyocl-idor>=0.8.3 and configure a Java 21 or newer runtime."
            ) from exc
        return pyocl

    def _collect_ligand_inputs(self) -> Iterator[tuple[str, str]]:
        if self.config.ligand_path:
            yield from self._iter_input_file_ligands(self.config.ligand_path.resolve())
            return

        if self.config.ligand_paths:
            for path in self.config.ligand_paths:
                yield from self._iter_input_file_ligands(path.resolve())
            return

        raise ValueError("No ligand source configured.")

    def _iter_input_file_ligands(self, path: Path) -> Iterator[tuple[str, str]]:
        if path.suffix.lower() == ".sdf":
            for idx, record in enumerate(self._iter_sdf_records(path), start=1):
                title = self._extract_sdf_title(record) or f"{path.stem}_{idx:06d}"
                yield title, record.strip() + "\n"
            return

        mol = self._load_molecule_with_rdkit(path)
        from rdkit import Chem  # type: ignore

        yield path.stem, Chem.MolToMolBlock(mol)

    @staticmethod
    def _iter_sdf_records(sdf_path: Path) -> Iterator[str]:
        current_lines: list[str] = []
        with sdf_path.open("r", encoding="utf-8", errors="ignore") as handle:
            for raw_line in handle:
                line = raw_line.rstrip("\n")
                if line.strip() == "$$$$":
                    record = "\n".join(current_lines).strip()
                    if record:
                        yield record
                    current_lines = []
                    continue
                current_lines.append(line)
        trailing = "\n".join(current_lines).strip()
        if trailing:
            yield trailing

    @staticmethod
    def _extract_sdf_title(record: str) -> str | None:
        lines = record.splitlines()
        if not lines:
            return None
        title = lines[0].strip()
        return title or None

    @staticmethod
    def _sanitize_filename(name: str) -> str:
        return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._-")[:128]

    def _single_moltext_from_path(self, input_path: Path) -> str:
        path = input_path.resolve()
        suffix = path.suffix.lower()
        if suffix == ".sdf":
            first_record = next(self._iter_sdf_records(path), None)
            if first_record is None:
                raise ValueError(f"No molecule records found in SDF: {path}")
            return first_record.strip() + "\n"

        mol = self._load_molecule_with_rdkit(path)
        from rdkit import Chem  # type: ignore

        return Chem.MolToMolBlock(mol)

    @staticmethod
    def _load_molecule_with_rdkit(path: Path):
        try:
            from rdkit import Chem  # type: ignore
        except Exception as exc:  # pragma: no cover - import environment dependent
            raise RuntimeError(
                f"RDKit is required to convert non-SDF input file '{path.name}' to SDF."
            ) from exc

        suffix = path.suffix.lower()
        mol = None
        if suffix == ".mol":
            mol = Chem.MolFromMolFile(str(path), sanitize=False, removeHs=False)
        elif suffix == ".mol2":
            mol = Chem.MolFromMol2File(str(path), sanitize=False, removeHs=False)
        elif suffix == ".pdb":
            mol = Chem.MolFromPDBFile(str(path), sanitize=False, removeHs=False)
        elif suffix == ".pdbqt":
            block = IDockYaWorkflow._pdbqt_to_pdb_block(path)
            mol = Chem.MolFromPDBBlock(block, sanitize=False, removeHs=False)
        elif suffix in {".smi", ".smiles"}:
            text = path.read_text(encoding="utf-8", errors="ignore").strip()
            if text:
                smiles = text.split()[0]
                mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            raise ValueError(
                f"Unsupported or unreadable input format for conversion to SDF: {path}"
            )
        return mol

    @staticmethod
    def _pdbqt_to_pdb_block(path: Path) -> str:
        lines: list[str] = []
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for raw in handle:
                if raw.startswith(("ATOM", "HETATM")):
                    lines.append(raw[:66].ljust(80))
        lines.append("END")
        return "\n".join(lines) + "\n"

    def _write_pose_outputs(self, pyocl, pose, poses_dir: Path, pose_stem: str) -> dict[str, Path]:
        rdkit_mol = pyocl.convert.stereo_molecule_to_rdkit(pose)
        return self._write_pose_outputs_from_rdkit_mol(rdkit_mol, poses_dir, pose_stem)

    def _write_pose_outputs_from_molblock(self, molblock: str, poses_dir: Path, pose_stem: str) -> dict[str, Path]:
        from rdkit import Chem  # type: ignore

        rdkit_mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
        if rdkit_mol is None:
            raise ValueError("Failed to parse docked pose mol block returned by worker.")
        return self._write_pose_outputs_from_rdkit_mol(rdkit_mol, poses_dir, pose_stem)

    def _write_pose_outputs_from_rdkit_mol(self, rdkit_mol, poses_dir: Path, pose_stem: str) -> dict[str, Path]:
        from rdkit import Chem  # type: ignore

        outputs: dict[str, Path] = {}
        pose_sdf = poses_dir / f"{pose_stem}_out.sdf"
        writer = Chem.SDWriter(str(pose_sdf))
        writer.write(rdkit_mol)
        writer.close()
        outputs["sdf"] = pose_sdf

        if self.config.output_format in {"pdb", "mol2"}:
            if self.config.output_format == "pdb":
                pdb_path = poses_dir / f"{pose_stem}_out.pdb"
                Chem.MolToPDBFile(rdkit_mol, str(pdb_path))
                outputs["pdb"] = pdb_path
            else:
                mol2_path = poses_dir / f"{pose_stem}_out.mol2"
                mol2_writer = getattr(Chem, "MolToMol2File", None)
                if mol2_writer is None:
                    raise RuntimeError("RDKit build does not provide MolToMol2File required for mol2 output.")
                mol2_writer(rdkit_mol, str(mol2_path))
                outputs["mol2"] = mol2_path

        return outputs

    def _dock_ligands(
        self,
        *,
        receptor_moltext: str,
        native_ligand_moltext: str,
        ligand_inputs: Iterator[tuple[str, str]],
        poses_dir: Path,
        best_scores_csv: Path,
        stdout_path: Path,
        stderr_path: Path,
        work_run_dir: Path,
        run_dir: Path,
        context: RuntimeContext,
    ) -> tuple[list[dict[str, Any]], int, int, float | None]:
        num_workers = self._resolve_num_workers(context)
        max_inflight = self.config.max_inflight_tasks if self.config.max_inflight_tasks > 0 else max(1, num_workers * 4)

        rows_preview: list[dict[str, Any]] = []
        ligands_total = 0
        ligands_failed = 0
        best_score_overall: float | None = None

        with best_scores_csv.open("w", encoding="utf-8", newline="") as csv_handle:
            csv_writer = csv.DictWriter(
                csv_handle,
                fieldnames=["ligand", "pose_file", "best_score"],
            )
            csv_writer.writeheader()

            if num_workers <= 1:
                pyocl = self._load_pyocl()
                receptor = pyocl.convert.mol_to_stereo_molecule(receptor_moltext)
                native_ligand = pyocl.convert.mol_to_stereo_molecule(native_ligand_moltext)
                try:
                    engine = self._build_engine_from_stereo(pyocl, receptor, native_ligand)
                except Exception:
                    engine = None
                for idx, (ligand_name, ligand_moltext) in enumerate(ligand_inputs, start=1):
                    try:
                        ligand = pyocl.convert.mol_to_stereo_molecule(ligand_moltext)
                        if engine is not None:
                            result = engine.dock_molecule(ligand)
                            score_value = float(result.get_score())
                            pose = result.get_pose()
                        else:
                            score_value, pose = pyocl.docking.idockya(receptor, native_ligand, ligand)
                            score_value = float(score_value)
                    except Exception as exc:  # noqa: BLE001
                        ligands_failed += 1
                        self._append_stderr_message(
                            stderr_path,
                            f"[idockya] Docking failed for ligand '{ligand_name}' (#{idx}): {type(exc).__name__}: {exc}",
                        )
                        report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                        continue

                    pose_stem = self._unique_pose_stem(ligand_name, idx)
                    try:
                        pose_paths = self._write_pose_outputs(pyocl, pose, poses_dir, pose_stem)
                    except Exception as exc:  # noqa: BLE001
                        ligands_failed += 1
                        self._append_stderr_message(
                            stderr_path,
                            (
                                "[idockya] Pose write failed for ligand "
                                f"'{ligand_name}' (#{idx}): {type(exc).__name__}: {exc}"
                            ),
                        )
                        report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                        continue
                    selected_pose_file = pose_paths[self.config.output_format]
                    self._record_result_row(
                        csv_writer,
                        rows_preview,
                        ligand_name,
                        self._public_path_for_artifact(selected_pose_file, work_run_dir, run_dir),
                        score_value,
                        {
                            key: self._public_path_for_artifact(value, work_run_dir, run_dir)
                            for key, value in pose_paths.items()
                        },
                    )
                    ligands_total += 1
                    report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                    if best_score_overall is None or score_value < best_score_overall:
                        best_score_overall = score_value
                    if idx % 100 == 0:
                        csv_handle.flush()
                    self._append_stdout_message(
                        stdout_path,
                        f"[idockya] Docked {ligands_total}: {ligand_name} (score={score_value:.4f})",
                    )
                return rows_preview, ligands_total, ligands_failed, best_score_overall

            self._append_stdout_message(
                stdout_path,
                f"[idockya] Running in parallel with {num_workers} workers (max_inflight_tasks={max_inflight}).",
            )
            futures: dict[Future[tuple[int, str, float | None, str | None, str | None]], tuple[int, str]] = {}
            with ProcessPoolExecutor(
                max_workers=num_workers,
                initializer=_idockya_worker_init,
                initargs=(receptor_moltext, native_ligand_moltext, self.config.grid_dimension),
            ) as pool:
                submit_idx = 0
                for ligand_name, ligand_moltext in ligand_inputs:
                    submit_idx += 1
                    future = pool.submit(_idockya_worker_dock, submit_idx, ligand_name, ligand_moltext)
                    futures[future] = (submit_idx, ligand_name)
                    if len(futures) >= max_inflight:
                        ligands_total, ligands_failed, best_score_overall = self._drain_completed_futures(
                            futures=futures,
                            csv_writer=csv_writer,
                            rows_preview=rows_preview,
                            poses_dir=poses_dir,
                            ligands_total=ligands_total,
                            ligands_failed=ligands_failed,
                            best_score_overall=best_score_overall,
                            stdout_path=stdout_path,
                            stderr_path=stderr_path,
                            csv_handle=csv_handle,
                            wait_all=False,
                            work_run_dir=work_run_dir,
                            run_dir=run_dir,
                        )

                ligands_total, ligands_failed, best_score_overall = self._drain_completed_futures(
                    futures=futures,
                    csv_writer=csv_writer,
                    rows_preview=rows_preview,
                    poses_dir=poses_dir,
                    ligands_total=ligands_total,
                    ligands_failed=ligands_failed,
                    best_score_overall=best_score_overall,
                    stdout_path=stdout_path,
                    stderr_path=stderr_path,
                    csv_handle=csv_handle,
                    wait_all=True,
                    work_run_dir=work_run_dir,
                    run_dir=run_dir,
                )

        return rows_preview, ligands_total, ligands_failed, best_score_overall

    def _build_engine_from_stereo(self, pyocl, receptor, native_ligand):
        from pyocl.chem.docking.docking_engine import DockingEngine  # type: ignore

        if self.config.grid_dimension is None:
            return DockingEngine(receptor=receptor, native_ligand=native_ligand)
        return DockingEngine(
            receptor=receptor,
            native_ligand=native_ligand,
            grid_dimension=self.config.grid_dimension,
        )

    def _drain_completed_futures(
        self,
        *,
        futures: dict[Future[tuple[int, str, float | None, str | None, str | None]], tuple[int, str]],
        csv_writer: csv.DictWriter,
        rows_preview: list[dict[str, Any]],
        poses_dir: Path,
        ligands_total: int,
        ligands_failed: int,
        best_score_overall: float | None,
        stdout_path: Path,
        stderr_path: Path,
        csv_handle,
        wait_all: bool,
        work_run_dir: Path,
        run_dir: Path,
    ) -> tuple[int, int, float | None]:
        if not futures:
            return ligands_total, ligands_failed, best_score_overall
        if wait_all:
            done = as_completed(tuple(futures))
        else:
            done, _ = wait(set(futures.keys()), return_when=FIRST_COMPLETED)
        for done_future in done:
            job_idx, ligand_name = futures.get(done_future, (-1, "unknown"))
            try:
                res_job_idx, res_ligand_name, score_value, molblock, error_message = done_future.result()
            except Exception as exc:  # noqa: BLE001
                ligands_failed += 1
                self._append_stderr_message(
                    stderr_path,
                    (
                        "[idockya] Worker execution failed for ligand "
                        f"'{ligand_name}' (#{job_idx}): {type(exc).__name__}: {exc}"
                    ),
                )
                futures.pop(done_future, None)
                report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                continue
            job_idx = res_job_idx
            ligand_name = res_ligand_name
            if error_message or score_value is None or molblock is None:
                ligands_failed += 1
                self._append_stderr_message(
                    stderr_path,
                    (
                        "[idockya] Docking failed for ligand "
                        f"'{ligand_name}' (#{job_idx}): {error_message or 'unknown worker error'}"
                    ),
                )
                futures.pop(done_future, None)
                report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                continue
            pose_stem = self._unique_pose_stem(ligand_name, job_idx)
            try:
                pose_paths = self._write_pose_outputs_from_molblock(molblock, poses_dir, pose_stem)
            except Exception as exc:  # noqa: BLE001
                ligands_failed += 1
                self._append_stderr_message(
                    stderr_path,
                    (
                        "[idockya] Pose write failed for ligand "
                        f"'{ligand_name}' (#{job_idx}): {type(exc).__name__}: {exc}"
                    ),
                )
                futures.pop(done_future, None)
                report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
                continue
            selected_pose_file = pose_paths[self.config.output_format]
            self._record_result_row(
                csv_writer,
                rows_preview,
                ligand_name,
                self._public_path_for_artifact(selected_pose_file, work_run_dir, run_dir),
                score_value,
                {
                    key: self._public_path_for_artifact(value, work_run_dir, run_dir)
                    for key, value in pose_paths.items()
                },
            )
            ligands_total += 1
            report_advance(ligands_total + ligands_failed, succeeded=ligands_total, failed=ligands_failed)
            if best_score_overall is None or score_value < best_score_overall:
                best_score_overall = score_value
            self._append_stdout_message(
                stdout_path,
                f"[idockya] Docked {ligands_total}: {ligand_name} (score={score_value:.4f})",
            )
            futures.pop(done_future, None)
        csv_handle.flush()
        return ligands_total, ligands_failed, best_score_overall

    def _resolve_work_run_dir(self, run_dir: Path, job_id: str, context: RuntimeContext) -> Path:
        if not context.allocated_runtime:
            return run_dir
        return context.scratch_subdir(f"caddforge_idockya_{job_id}")

    @staticmethod
    def _public_path_for_artifact(path: Path, work_run_dir: Path, run_dir: Path) -> Path:
        try:
            rel = path.resolve().relative_to(work_run_dir.resolve())
            return (run_dir / rel).resolve()
        except Exception:
            return path.resolve()

    def _sync_work_dir_to_run_dir(self, *, work_run_dir: Path, run_dir: Path) -> None:
        if work_run_dir.resolve() == run_dir.resolve():
            return
        self._sync_tree_without_metadata(work_run_dir / "results", run_dir / "results")
        self._sync_file_with_retries(work_run_dir / "stdout.log", run_dir / "stdout.log")
        self._sync_file_with_retries(work_run_dir / "stderr.log", run_dir / "stderr.log")

    def _sync_tree_without_metadata(self, source_dir: Path, target_dir: Path) -> None:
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
            self._copy_file_with_retries(source, target)

    def _sync_file_with_retries(self, source: Path, target: Path) -> None:
        if not source.exists() or not source.is_file():
            return
        target.parent.mkdir(parents=True, exist_ok=True)
        self._copy_file_with_retries(source, target)

    @staticmethod
    def _copy_file_with_retries(source: Path, target: Path) -> None:
        for attempt in range(5):
            try:
                shutil.copyfile(source, target)
                return
            except OSError as exc:
                if exc.errno in {errno.EAGAIN, errno.EWOULDBLOCK, errno.EPERM} and attempt < 4:
                    time.sleep(0.5 * (attempt + 1))
                    continue
                raise

    @staticmethod
    def _record_result_row(
        csv_writer: csv.DictWriter,
        rows_preview: list[dict[str, Any]],
        ligand_name: str,
        selected_pose_file: Path,
        score_value: float,
        pose_paths: dict[str, Path],
    ) -> None:
        csv_writer.writerow(
            {
                "ligand": ligand_name,
                "pose_file": str(selected_pose_file),
                "best_score": score_value,
            }
        )
        if len(rows_preview) < 1000:
            rows_preview.append(
                {
                    "ligand": ligand_name,
                    "pose_file": str(selected_pose_file),
                    "best_score": score_value,
                    "outputs": {key: str(value) for key, value in pose_paths.items()},
                }
            )

    def _resolve_num_workers(self, context: RuntimeContext | None = None) -> int:
        if self.config.num_workers > 0:
            return self.config.num_workers
        if context is not None:
            return max(1, context.cpus_per_task)
        return 1

    @staticmethod
    def _unique_pose_stem(ligand_name: str, idx: int) -> str:
        stem = IDockYaWorkflow._sanitize_filename(ligand_name) or f"ligand_{idx:06d}"
        return f"{stem}_{idx:06d}"
