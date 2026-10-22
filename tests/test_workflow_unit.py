from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from caddforge.core.execution import prepare_workflow_job
from caddforge.core.job import JobStatus

from cadd_docking.unidock.workflow import CommandExecutionError, UniDockConfig, UniDockWorkflow


def _write(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _minimal_files(tmp_path: Path) -> dict[str, Path]:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(tmp_path / "ligand.sdf", "lig\n  -\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n")
    return {"receptor": receptor, "ligand": ligand}


def test_config_validation_ligand_sources_and_center(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    index_file = _write(tmp_path / "ligands.index", str(files["ligand"]) + "\n")

    with pytest.raises(Exception, match="exactly one ligand source"):
        UniDockConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            ligand_index_path=index_file,
            center_x=0.0,
            center_y=0.0,
            center_z=0.0,
        )

    with pytest.raises(Exception, match="batch_size can only be used"):
        UniDockConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            batch_size=4,
            center_x=0.0,
            center_y=0.0,
            center_z=0.0,
        )

    with pytest.raises(Exception, match="center_x/center_y/center_z must be provided together"):
        UniDockConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            center_x=0.0,
            center_y=0.0,
        )


def test_config_validation_reference_ligand_allows_missing_center(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    ref_lig = _write(
        tmp_path / "ref.sdf",
        "mol\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 2.0 3.0 C 0 0 0 0 0\nM  END\n$$$$\n",
    )

    cfg = UniDockConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        reference_ligand_path=ref_lig,
    )
    assert cfg.reference_ligand_path == ref_lig


def test_ligand_index_materializes_gzip_entries_with_core_helper(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    ligand_dir = tmp_path / "ligands"
    ligand_dir.mkdir()
    compressed = ligand_dir / "ligand.sdf.gz"
    with files["ligand"].open("rb") as src, gzip.open(compressed, "wb") as dst:
        dst.write(src.read())
    index_file = tmp_path / "ligands.index.gz"
    with gzip.open(index_file, "wt", encoding="utf-8") as handle:
        handle.write("ligands/ligand.sdf.gz\n")
    config = UniDockConfig(
        receptor_path=files["receptor"],
        ligand_index_path=index_file,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
    )
    workflow = UniDockWorkflow(config)

    args, temporary_paths = workflow._build_ligand_args(
        tmp_path / "run",
        tmp_path / "scratch",
    )

    rewritten_index = Path(args[1])
    materialized = Path(rewritten_index.read_text(encoding="utf-8").strip())
    assert args[0] == "--ligand_index"
    assert materialized.name == "ligand.sdf"
    assert materialized.read_bytes() == files["ligand"].read_bytes()
    assert temporary_paths == [rewritten_index.parent]


def test_unidock_slurm_submission_resolves_relative_single_ligand_and_reference_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    submission_dir = tmp_path / "submission"
    receptor = _write(submission_dir / "protein.pdbqt")
    ligand = _write(
        submission_dir / "test_ligand.sdf",
        "lig\n  -\n\n  1  0  0  0  0  0            999 V2000\n    4.0 5.0 6.0 C 0 0 0 0 0\nM  END\n$$$$\n",
    )
    reference = _write(
        submission_dir / "reference_ligand.sdf",
        "ref\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 2.0 3.0 C 0 0 0 0 0\nM  END\n$$$$\n",
    )
    monkeypatch.chdir(submission_dir)

    cfg = UniDockConfig(
        receptor_path=Path("protein.pdbqt"),
        ligand_path=Path("test_ligand.sdf"),
        reference_ligand_path=Path("reference_ligand.sdf"),
        backend="slurm",
        run_directory=tmp_path / "runs" / "unidock-job",
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = UniDockWorkflow(cfg, backend_name="slurm")

    job = prepare_workflow_job(
        wf,
        cfg,
        backend_name="slurm",
        runs_root=tmp_path / "runs",
        submission_cwd=submission_dir,
    )
    monkeypatch.chdir(job.run_directory)

    assert cfg.receptor_path == receptor.resolve()
    assert cfg.ligand_path == ligand.resolve()
    assert cfg.reference_ligand_path == reference.resolve()
    assert wf._resolve_center() == (1.0, 2.0, 3.0)
    ligand_args, _ = wf._build_ligand_args(Path(job.run_directory))
    assert ligand_args == ["--gpu_batch", str(ligand.resolve())]


def test_build_unidock_command_contains_expected_flags_once(tmp_path: Path) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    flex = _write(tmp_path / "flex.pdbqt")
    ligand = _write(tmp_path / "ligand.pdbqt")

    cfg = UniDockConfig(
        receptor_path=receptor,
        flex_path=flex,
        ligand_path=ligand,
        center_x=1.0,
        center_y=2.0,
        center_z=3.0,
        extra_unidock_args=["--mock-flag", "value"],
    )
    wf = UniDockWorkflow(cfg)

    cmd = wf._build_unidock_command(
        receptor_path=receptor.resolve(),
        ligand_args=["--ligand", str(ligand.resolve())],
        center=(1.0, 2.0, 3.0),
        poses_dir=(tmp_path / "poses"),
    )

    assert cmd.count("--ligand") == 1
    assert "--flex" in cmd
    assert "--mock-flag" in cmd
    assert cmd[0] == "unidock"


def test_build_unidock_command_omits_search_mode_when_none(tmp_path: Path) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(tmp_path / "ligand.pdbqt")
    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        center_x=1.0,
        center_y=2.0,
        center_z=3.0,
        search_mode=None,
    )
    wf = UniDockWorkflow(cfg)

    cmd = wf._build_unidock_command(
        receptor_path=receptor.resolve(),
        ligand_args=["--ligand", str(ligand.resolve())],
        center=(1.0, 2.0, 3.0),
        poses_dir=(tmp_path / "poses"),
    )
    assert "--search_mode" not in cmd
    assert "--exhaustiveness" in cmd
    assert "--max_step" in cmd


def test_config_rejects_reserved_flags_in_extra_unidock_args(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    with pytest.raises(Exception, match="must not override core UniDock options"):
        UniDockConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            center_x=0.0,
            center_y=0.0,
            center_z=0.0,
            extra_unidock_args=["--max_gpu_memory", "20480"],
        )


def test_prepare_receptor_uses_minimal_unidocktools_interface(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor_pdb = _write(tmp_path / "protein.pdb")
    ligand = _write(tmp_path / "ligand.sdf")

    cfg = UniDockConfig(
        receptor_path=receptor_pdb,
        ligand_path=ligand,
        center_x=1.0,
        center_y=2.0,
        center_z=3.0,
    )
    wf = UniDockWorkflow(cfg)

    captured: list[list[str]] = []

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        captured.append(command)
        out_idx = command.index("-o") + 1
        Path(command[out_idx]).write_text("RECEPTOR", encoding="utf-8")

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    out = wf._prepare_receptor_if_needed(run_dir, run_dir / "stdout.log", run_dir / "stderr.log")

    assert captured
    assert captured[0][:3] == ["unidocktools", "proteinprep", "-r"]
    assert "-o" in captured[0]
    assert out.exists()
    assert out.suffix == ".pdbqt"


def test_prepare_ligands_if_requested_builds_prepared_index(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(
        tmp_path / "ligand.sdf",
        """mol_a
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
    )
    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_ligandprep=True,
    )
    wf = UniDockWorkflow(cfg)

    captured: list[list[str]] = []

    def fake_run_command(
        command: list[str],
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        **_kwargs: object,
    ) -> None:
        captured.append(command)
        save_dir = Path(command[command.index("-sd") + 1])
        save_dir.mkdir(parents=True, exist_ok=True)
        (save_dir / "ligand_000001.sdf").write_text("mol\n  -\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n")

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    stdout = run_dir / "stdout.log"
    stderr = run_dir / "stderr.log"
    prepared_args, temp_paths = wf._prepare_ligands_if_requested(
        ligand_args=["--gpu_batch", str(ligand.resolve())],
        run_dir=run_dir,
        temp_work_root=run_dir,
        stdout_path=stdout,
        stderr_path=stderr,
        prep_tag="single_run",
    )

    assert captured
    assert captured[0][:2] == ["unidocktools", "ligandprep"]
    assert prepared_args[0] == "--ligand_index"
    assert Path(prepared_args[1]).exists()
    assert temp_paths


def test_prepare_ligands_unavailable_ligandprep_raises_clear_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(tmp_path / "ligand.sdf")
    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_ligandprep=True,
    )
    wf = UniDockWorkflow(cfg)

    def raise_unavailable(
        command: list[str],
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        **_kwargs: object,
    ) -> None:
        raise CommandExecutionError(
            "Command failed (2): unidocktools ligandprep",
            command=command,
            returncode=2,
            stdout="usage: unidocktools ...\ninvalid choice: 'ligandprep'",
            stderr="",
        )

    monkeypatch.setattr(wf, "_run_command", raise_unavailable)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    with pytest.raises(RuntimeError, match="not available with the currently installed unidocktools version"):
        wf._prepare_ligands_if_requested(
            ligand_args=["--gpu_batch", str(ligand.resolve())],
            run_dir=run_dir,
            temp_work_root=run_dir,
            stdout_path=run_dir / "stdout.log",
            stderr_path=run_dir / "stderr.log",
            prep_tag="single_run",
        )


def test_prepare_ligands_timeout_with_outputs_continues(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(tmp_path / "ligand.sdf")
    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_ligandprep=True,
        ligandprep_timeout_seconds=1,
    )
    wf = UniDockWorkflow(cfg)

    def timeout_after_writing(
        command: list[str],
        cwd: Path,
        stdout_path: Path,
        stderr_path: Path,
        **_kwargs: object,
    ) -> None:
        save_dir = Path(command[command.index("-sd") + 1])
        save_dir.mkdir(parents=True, exist_ok=True)
        (save_dir / "ligand_000001.sdf").write_text(
            "mol\n  -\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n",
            encoding="utf-8",
        )
        raise CommandExecutionError(
            "Command timed out after 1s: unidocktools ligandprep",
            command=command,
            returncode=-9,
            stdout="",
            stderr="",
        )

    monkeypatch.setattr(wf, "_run_command", timeout_after_writing)

    run_dir = tmp_path / "run"
    run_dir.mkdir()
    prepared_args, temp_paths = wf._prepare_ligands_if_requested(
        ligand_args=["--gpu_batch", str(ligand.resolve())],
        run_dir=run_dir,
        temp_work_root=run_dir,
        stdout_path=run_dir / "stdout.log",
        stderr_path=run_dir / "stderr.log",
        prep_tag="single_run",
    )
    assert prepared_args[0] == "--ligand_index"
    assert Path(prepared_args[1]).exists()
    assert temp_paths
    stdout_text = (run_dir / "stdout.log").read_text(encoding="utf-8")
    assert "timed out but produced" in stdout_text


def test_run_iterative_batch_executes_per_batch_and_cleans(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    multisdf = _write(
        tmp_path / "multi.sdf",
        """mol_a\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_b\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_c\n  -\n\n  1  0  0  0  0  0            999 V2000\n    2.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n""",
    )

    run_dir = tmp_path / "runs" / "job"
    registry = tmp_path / "runs" / "registry.sqlite"

    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_multisdf_path=multisdf,
        batch_size=2,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=False,
    )
    wf = UniDockWorkflow(cfg)

    commands: list[list[str]] = []

    def fake_prepare(_: Path, __: Path, ___: Path) -> Path:
        return receptor.resolve()

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        commands.append(command)

    monkeypatch.setattr(wf, "_prepare_receptor_if_needed", fake_prepare)
    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)
    from caddforge.core.reporting import read_progress
    from caddforge.core.job_logs import iter_job_log_sources
    assert read_progress(job)["schema_version"] == 2
    assert any(source.stream == "activity" for source in iter_job_log_sources(job))
    assert "stage=" in (Path(job.run_directory) / "worker.log").read_text()
    from contextlib import redirect_stdout
    from io import StringIO
    from caddforge.cli import main
    monkeypatch.setattr(main, "get_job", lambda identifier: job)
    output = StringIO()
    with redirect_stdout(output):
        main.logs(job.id, follow=False)
    assert "stage=" in output.getvalue()



    assert result.status == JobStatus.COMPLETED
    assert len(commands) == 2
    assert all("--ligand_index" in cmd for cmd in commands)
    assert not (run_dir / "tmp_split_ligands").exists()
    stdout_text = (run_dir / "stdout.log").read_text(encoding="utf-8")
    assert "Docking execution time" in stdout_text
    assert "batch runs" in stdout_text


def test_run_iterative_batch_failure_preserves_temp_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    multisdf = _write(
        tmp_path / "multi_fail.sdf",
        """mol_a\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_b\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n""",
    )

    run_dir = tmp_path / "runs" / "job_fail_keep_tmp"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_multisdf_path=multisdf,
        batch_size=2,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=False,
    )
    wf = UniDockWorkflow(cfg)

    def fake_prepare(_: Path, __: Path, ___: Path) -> Path:
        return receptor.resolve()

    def failing_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        raise RuntimeError("Simulated UniDock internal failure")

    monkeypatch.setattr(wf, "_prepare_receptor_if_needed", fake_prepare)
    monkeypatch.setattr(wf, "_run_command", failing_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.FAILED
    assert (run_dir / "tmp_split_ligands").exists()
    stdout_text = (run_dir / "stdout.log").read_text(encoding="utf-8")
    assert "preserving temporary files for debugging" in stdout_text


def test_run_single_exec_logs_runtime(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    ligand = _write(
        tmp_path / "single.sdf",
        """mol_a
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
    )

    run_dir = tmp_path / "runs" / "job_single"
    registry = tmp_path / "runs" / "registry.sqlite"

    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = UniDockWorkflow(cfg)

    def fake_prepare(_: Path, __: Path, ___: Path) -> Path:
        return receptor.resolve()

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        # Emulate a successful UniDock run by writing one output pose file.
        out_dir = Path(command[command.index("--dir") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "mol_a_out.sdf").write_text(
            """mol_a
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
> <Uni-Dock RESULT>
ENERGY=   -1.000  LOWER_BOUND=    0.000  UPPER_BOUND=    0.000

$$$$
""",
            encoding="utf-8",
        )

    monkeypatch.setattr(wf, "_prepare_receptor_if_needed", fake_prepare)
    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    stdout_text = (run_dir / "stdout.log").read_text(encoding="utf-8")
    assert "Docking execution time" in stdout_text
    assert "batch runs" not in stdout_text


def test_batch_mode_aggregates_outputs_per_batch(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    multisdf = _write(
        tmp_path / "multi.sdf",
        """mol_a\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_b\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_c\n  -\n\n  1  0  0  0  0  0            999 V2000\n    2.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n""",
    )
    run_dir = tmp_path / "runs" / "job_agg"
    registry = tmp_path / "runs" / "registry.sqlite"

    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_multisdf_path=multisdf,
        batch_size=2,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=False,
    )
    wf = UniDockWorkflow(cfg)

    def fake_prepare(_: Path, __: Path, ___: Path) -> Path:
        return receptor.resolve()

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        index_path = Path(command[command.index("--ligand_index") + 1])
        out_dir = Path(command[command.index("--dir") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        for line in index_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            stem = Path(line.strip()).stem
            (out_dir / f"{stem}_out.sdf").write_text(
                f"""{stem}
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
> <Uni-Dock RESULT>
ENERGY=   -1.000  LOWER_BOUND=    0.000  UPPER_BOUND=    0.000

$$$$
""",
                encoding="utf-8",
            )

    monkeypatch.setattr(wf, "_prepare_receptor_if_needed", fake_prepare)
    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)
    assert result.status == JobStatus.COMPLETED

    poses_dir = run_dir / "results" / "docked_out"
    assert (poses_dir / "batch_0001_out.sdf").exists()
    assert (poses_dir / "batch_0002_out.sdf").exists()
    batch_1_text = (poses_dir / "batch_0001_out.sdf").read_text(encoding="utf-8")
    assert batch_1_text.splitlines()[0] == "mol_a"
    assert "mol_b" in batch_1_text
    assert not any(path.name.startswith("mol_") and path.name.endswith("_out.sdf") for path in poses_dir.glob("*"))


def test_batch_mode_internal_error_retries_failed_batch_with_seed_and_verbosity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "protein.pdbqt")
    multisdf = _write(
        tmp_path / "multi_retry.sdf",
        """mol_a\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_b\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol_c\n  -\n\n  1  0  0  0  0  0            999 V2000\n    2.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n""",
    )
    run_dir = tmp_path / "runs" / "job_retry"
    registry = tmp_path / "runs" / "registry.sqlite"

    cfg = UniDockConfig(
        receptor_path=receptor,
        ligand_multisdf_path=multisdf,
        batch_size=2,
        center_x=0.0,
        center_y=0.0,
        center_z=0.0,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=False,
        seed=123,
        verbosity=1,
    )
    wf = UniDockWorkflow(cfg)

    def fake_prepare(_: Path, __: Path, ___: Path) -> Path:
        return receptor.resolve()

    commands: list[list[str]] = []
    failure_injected = {"done": False}

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> None:
        commands.append(command)
        index_path = Path(command[command.index("--ligand_index") + 1])
        out_dir = Path(command[command.index("--dir") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)

        # Fail once on batch 2 with UniDock's internal error marker.
        if "batch_0002" in str(index_path) and not failure_injected["done"]:
            failure_injected["done"] = True
            raise RuntimeError("An internal error occurred in model.cpp(1101)")

        for line in index_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            stem = Path(line.strip()).stem
            (out_dir / f"{stem}_out.sdf").write_text(
                f"""{stem}
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
> <Uni-Dock RESULT>
ENERGY=   -1.000  LOWER_BOUND=    0.000  UPPER_BOUND=    0.000

$$$$
""",
                encoding="utf-8",
            )

    monkeypatch.setattr(wf, "_prepare_receptor_if_needed", fake_prepare)
    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)
    assert result.status == JobStatus.COMPLETED

    # Batch 1 once + batch 2 first attempt + batch 2 retry.
    assert len(commands) == 3
    seeds = [int(cmd[cmd.index("--seed") + 1]) for cmd in commands]
    verbosities = [int(cmd[cmd.index("--verbosity") + 1]) for cmd in commands]
    assert seeds == [123, 123, 124]
    assert verbosities == [1, 1, 2]

    stdout_text = (run_dir / "stdout.log").read_text(encoding="utf-8")
    assert "Detected UniDock internal error on batch 2" in stdout_text
    assert "Restoring configured seed to 123" in stdout_text


def test_streamed_command_does_not_retry_using_an_earlier_error_marker(tmp_path):
    import sys
    files = _minimal_files(tmp_path)
    workflow = UniDockWorkflow(UniDockConfig(receptor_path=files["receptor"], ligand_path=files["ligand"],
                                           center_x=0, center_y=0, center_z=0))
    out, err = tmp_path / "stdout.log", tmp_path / "stderr.log"
    out.write_text(workflow._UNIDOCK_INTERNAL_ERROR_MARKER + "\n")
    err.write_text("")
    with pytest.raises(CommandExecutionError) as caught:
        workflow._run_command([sys.executable, "-c", "import sys; print('different failure'); sys.exit(1)"], tmp_path, out, err)
    assert workflow._UNIDOCK_INTERNAL_ERROR_MARKER not in workflow._extract_error_text(caught.value)
    assert "different failure" in caught.value.stdout
