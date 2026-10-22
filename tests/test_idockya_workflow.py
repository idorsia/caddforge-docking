from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem

from caddforge.core.execution import prepare_workflow_job
from caddforge.core.job import JobStatus

from cadd_docking.idockya.workflow import IDockYaConfig, IDockYaWorkflow


def _write(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _minimal_sdf(title: str = "mol") -> str:
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  1  0  0  0  0  0            999 V2000\n"
        "    0.0 0.0 0.0 C 0 0 0 0 0\n"
        "M  END\n"
        "$$$$\n"
    )


def _minimal_files(tmp_path: Path) -> dict[str, Path]:
    receptor = _write(tmp_path / "receptor.sdf", _minimal_sdf("receptor"))
    native = _write(tmp_path / "native.sdf", _minimal_sdf("native"))
    ligand = _write(tmp_path / "ligand.sdf", _minimal_sdf("ligand"))
    return {"receptor": receptor, "native": native, "ligand": ligand}


def test_idockya_config_validation(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)

    with pytest.raises(Exception, match="exactly one ligand source"):
        IDockYaConfig(
            receptor_path=files["receptor"],
            native_ligand_path=files["native"],
            ligand_path=files["ligand"],
            ligand_paths=[files["ligand"]],
        )

    with pytest.raises(Exception, match="ligand source"):
        IDockYaConfig(
            receptor_path=files["receptor"],
            native_ligand_path=files["native"],
            ligand_paths=[],
        )


def test_idockya_run_single_ligand_with_mocked_pyocl(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = IDockYaConfig(
        receptor_path=files["receptor"],
        native_ligand_path=files["native"],
        ligand_path=files["ligand"],
        output_format="sdf",
        num_workers=1,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = IDockYaWorkflow(cfg)

    def _to_stereo(mol_text: str) -> str:
        return f"stereo::{len(mol_text)}"

    def _to_sdf_file(pose, out_path: str, overwrite: bool = False) -> None:
        _write(Path(out_path), _minimal_sdf("pose"))

    fake_pyocl = SimpleNamespace(
        convert=SimpleNamespace(
            mol_to_stereo_molecule=_to_stereo,
            stereo_molecule_to_sdf_file=_to_sdf_file,
            stereo_molecule_to_rdkit=lambda pose: Chem.MolFromSmiles("CC"),
        ),
        docking=SimpleNamespace(
            idockya=lambda receptor, native, ligand: (-7.25, {"ligand": ligand}),
        ),
    )
    monkeypatch.setattr(IDockYaWorkflow, "_load_pyocl", staticmethod(lambda: fake_pyocl))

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
    assert (run_dir / "results" / "results.json").exists()
    assert (run_dir / "results" / "best_scores.csv").exists()
    pose_files = list((run_dir / "results" / cfg.output_dir_name).glob("*_out.sdf"))
    assert pose_files
    assert "best_score_overall" in result.metrics


def test_idockya_slurm_submission_resolves_relative_single_ligand_paths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    submission_dir = tmp_path / "submission"
    receptor = _write(submission_dir / "test_protein.sdf", _minimal_sdf("receptor"))
    native = _write(submission_dir / "native_ligand.sdf", _minimal_sdf("native"))
    ligand = _write(submission_dir / "test_ligand.sdf", _minimal_sdf("ligand"))
    monkeypatch.chdir(submission_dir)

    cfg = IDockYaConfig(
        receptor_path=Path("test_protein.sdf"),
        native_ligand_path=Path("native_ligand.sdf"),
        ligand_path=Path("test_ligand.sdf"),
        backend="slurm",
        run_directory=tmp_path / "runs" / "idockya-job",
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = IDockYaWorkflow(cfg, backend_name="slurm")

    job = prepare_workflow_job(
        wf,
        cfg,
        backend_name="slurm",
        runs_root=tmp_path / "runs",
        submission_cwd=submission_dir,
    )
    monkeypatch.chdir(job.run_directory)

    assert cfg.receptor_path == receptor.resolve()
    assert cfg.native_ligand_path == native.resolve()
    assert cfg.ligand_path == ligand.resolve()
    assert wf._single_moltext_from_path(cfg.receptor_path).startswith("receptor")
    assert list(wf._collect_ligand_inputs())[0][0] == "ligand"


def test_idockya_ligand_path_multisdf_streams_all_records(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "receptor.sdf", _minimal_sdf("receptor"))
    native = _write(tmp_path / "native.sdf", _minimal_sdf("native"))
    multi = _write(
        tmp_path / "multi_ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b") + _minimal_sdf("lig_c"),
    )
    run_dir = tmp_path / "runs" / "job_multi"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = IDockYaConfig(
        receptor_path=receptor,
        native_ligand_path=native,
        ligand_path=multi,
        output_format="sdf",
        num_workers=1,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = IDockYaWorkflow(cfg)

    seen_ligands: list[str] = []

    def _to_stereo(mol_text: str) -> str:
        lines = mol_text.splitlines()
        if lines:
            first = lines[0].strip()
            if first.startswith("lig_"):
                seen_ligands.append(first)
        return f"stereo::{len(mol_text)}"

    def _to_sdf_file(pose, out_path: str, overwrite: bool = False) -> None:
        _write(Path(out_path), _minimal_sdf("pose"))

    fake_pyocl = SimpleNamespace(
        convert=SimpleNamespace(
            mol_to_stereo_molecule=_to_stereo,
            stereo_molecule_to_sdf_file=_to_sdf_file,
            stereo_molecule_to_rdkit=lambda pose: Chem.MolFromSmiles("CC"),
        ),
        docking=SimpleNamespace(
            idockya=lambda receptor, native, ligand: (-6.0, {"ligand": ligand}),
        ),
    )
    monkeypatch.setattr(IDockYaWorkflow, "_load_pyocl", staticmethod(lambda: fake_pyocl))

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    assert seen_ligands == ["lig_a", "lig_b", "lig_c"]
    csv_text = (run_dir / "results" / "best_scores.csv").read_text(encoding="utf-8")
    assert csv_text.count("\n") == 4  # header + 3 rows


def test_idockya_skips_failed_ligands_in_serial_mode(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "receptor.sdf", _minimal_sdf("receptor"))
    native = _write(tmp_path / "native.sdf", _minimal_sdf("native"))
    multi = _write(
        tmp_path / "multi_ligands_fail.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_bad") + _minimal_sdf("lig_c"),
    )
    run_dir = tmp_path / "runs" / "job_fail"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = IDockYaConfig(
        receptor_path=receptor,
        native_ligand_path=native,
        ligand_path=multi,
        output_format="sdf",
        num_workers=1,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = IDockYaWorkflow(cfg)

    call_idx = {"n": 0}

    def _to_stereo(mol_text: str) -> str:
        return mol_text

    def _to_sdf_file(pose, out_path: str, overwrite: bool = False) -> None:
        _write(Path(out_path), _minimal_sdf("pose"))

    def _dock(_receptor, _native, ligand):
        call_idx["n"] += 1
        if call_idx["n"] == 2:
            raise RuntimeError("could not assess atom types")
        return (-6.0, {"ligand": ligand})

    fake_pyocl = SimpleNamespace(
        convert=SimpleNamespace(
            mol_to_stereo_molecule=_to_stereo,
            stereo_molecule_to_sdf_file=_to_sdf_file,
            stereo_molecule_to_rdkit=lambda pose: Chem.MolFromSmiles("CC"),
        ),
        docking=SimpleNamespace(
            idockya=_dock,
        ),
    )
    monkeypatch.setattr(IDockYaWorkflow, "_load_pyocl", staticmethod(lambda: fake_pyocl))

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    payload = (run_dir / "results" / "results.json").read_text(encoding="utf-8")
    assert '"ligands_total": 2' in payload
    assert '"ligands_failed": 1' in payload


def test_idockya_skips_pose_write_failures_in_serial_mode(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "receptor.sdf", _minimal_sdf("receptor"))
    native = _write(tmp_path / "native.sdf", _minimal_sdf("native"))
    multi = _write(
        tmp_path / "multi_ligands_write_fail.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b") + _minimal_sdf("lig_c"),
    )
    run_dir = tmp_path / "runs" / "job_write_fail"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = IDockYaConfig(
        receptor_path=receptor,
        native_ligand_path=native,
        ligand_path=multi,
        output_format="sdf",
        num_workers=1,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = IDockYaWorkflow(cfg)

    def _to_stereo(mol_text: str) -> str:
        return mol_text

    def _to_sdf_file(pose, out_path: str, overwrite: bool = False) -> None:
        _write(Path(out_path), _minimal_sdf("pose"))

    fake_pyocl = SimpleNamespace(
        convert=SimpleNamespace(
            mol_to_stereo_molecule=_to_stereo,
            stereo_molecule_to_sdf_file=_to_sdf_file,
            stereo_molecule_to_rdkit=lambda pose: Chem.MolFromSmiles("CC"),
        ),
        docking=SimpleNamespace(
            idockya=lambda receptor, native, ligand: (-6.0, {"ligand": ligand}),
        ),
    )
    monkeypatch.setattr(IDockYaWorkflow, "_load_pyocl", staticmethod(lambda: fake_pyocl))

    original_write_pose_outputs = IDockYaWorkflow._write_pose_outputs
    call_count = {"n": 0}

    def flaky_write(self, pyocl, pose, poses_dir: Path, pose_stem: str):
        call_count["n"] += 1
        if call_count["n"] == 2:
            raise OSError("Bad output file")
        return original_write_pose_outputs(self, pyocl, pose, poses_dir, pose_stem)

    monkeypatch.setattr(IDockYaWorkflow, "_write_pose_outputs", flaky_write)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    payload = (run_dir / "results" / "results.json").read_text(encoding="utf-8")
    assert '"ligands_total": 2' in payload
    assert '"ligands_failed": 1' in payload


def test_idockya_best_effort_log_sync_never_crashes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    files = _minimal_files(tmp_path)
    cfg = IDockYaConfig(
        receptor_path=files["receptor"],
        native_ligand_path=files["native"],
        ligand_path=files["ligand"],
        num_workers=1,
        run_directory=tmp_path / "runs" / "job_log_sync",
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = IDockYaWorkflow(cfg)
    source = tmp_path / "scratch" / "stdout.log"
    target = tmp_path / "shared" / "stdout.log"
    wf._log_mirrors = {source.resolve(): target.resolve()}
    wf._log_sync_interval_seconds = 0.0

    def _boom(_src: Path, _dst: Path) -> None:
        raise OSError("temporary share issue")

    monkeypatch.setattr(wf, "_sync_file_with_retries", _boom)
    wf._append_stdout_message(source, "hello")
    assert source.exists()
    assert "hello" in source.read_text(encoding="utf-8")
