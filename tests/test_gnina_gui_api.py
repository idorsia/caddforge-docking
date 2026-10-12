from __future__ import annotations

import json
from pathlib import Path

import pytest
pytest.importorskip("fastapi")
from fastapi import FastAPI
from fastapi.testclient import TestClient

from caddforge.core.job import Job
from cadd_docking.gui_api import gnina_api


def _app() -> FastAPI:
    app = FastAPI()
    app.include_router(gnina_api.router)
    return app


def _touch(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _minimal_sdf(title: str = "mol") -> str:
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  0  0  0  0  0  0            999 V2000\n"
        "M  END\n"
        "$$$$\n"
    )


def test_gnina_config_endpoint_returns_example() -> None:
    app = TestClient(_app())
    res = app.get("/gnina/config")
    assert res.status_code == 200
    payload = res.json()["config"]
    assert payload["receptor_path"] == "protein.pdb"
    assert payload["autobox_ligand_path"] == "reference_ligand.sdf"


def test_gnina_run_rejects_unavailable_backend(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _touch(tmp_path / "protein.pdbqt")
    ligand = _touch(tmp_path / "ligand.sdf", _minimal_sdf("ligand"))
    autobox = _touch(tmp_path / "autobox.sdf", _minimal_sdf("native"))

    monkeypatch.setattr(
        gnina_api,
        "detect_available_backends",
        lambda: {
            "available": ["local"],
            "default": "local",
            "details": {
                "local": {"available": True, "reason": None},
                "slurm": {"available": False, "reason": "missing"},
            },
        },
    )

    app = TestClient(_app())
    res = app.post(
        "/gnina/run",
        json={
            "receptor_path": str(receptor),
            "ligand_path": str(ligand),
            "autobox_ligand_path": str(autobox),
            "backend": "slurm",
        },
    )
    assert res.status_code == 400
    assert "unavailable" in res.json()["detail"]


def test_gnina_analysis_returns_pose_and_flex_artifacts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    run_dir = tmp_path / "runs" / "job1"
    results_dir = run_dir / "results"
    uploads_dir = run_dir / "uploads"
    results_dir.mkdir(parents=True)
    uploads_dir.mkdir(parents=True)

    receptor = _touch(uploads_dir / "protein.pdbqt", "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n")
    pose = _touch(results_dir / "ligand_a_out.sdf", _minimal_sdf("ligand_a"))
    flex = _touch(results_dir / "flex_receptor_out" / "ligand_a_flex.pdbqt", "MODEL 1\nENDMDL\n")
    protein = _touch(results_dir / "flexible_complexes" / "ligand_a_pose_0001_protein.pdb", "END\n")
    ligand_pose = _touch(results_dir / "flexible_complexes" / "ligand_a_pose_0001_ligand.sdf", _minimal_sdf("ligand_a"))
    (results_dir / "results.json").write_text('{"tool_name":"gnina","ligands_total":1}', encoding="utf-8")
    (results_dir / "best_scores.csv").write_text(
        f"ligand,pose_file,best_score\nligand_a,{pose.resolve()},-7.1\n",
        encoding="utf-8",
    )
    (run_dir / "config.json").write_text(
        json.dumps({"receptor_path": str(receptor.resolve())}),
        encoding="utf-8",
    )

    job = Job(id="job1", tool_name="gnina", backend="local", run_directory=run_dir, metadata={"section": "docking"})
    monkeypatch.setattr(gnina_api, "get_job", lambda _job_id: job)

    app = TestClient(_app())
    res = app.get("/gnina/analysis/job1")
    assert res.status_code == 200
    payload = res.json()
    assert payload["job_id"] == "job1"
    assert payload["pose_files"]
    assert payload["pose_files"][0]["complex_url"]
    assert payload["flex_pose_files"]
    assert payload["flex_pose_files"][0]["name"] == flex.name
    assert payload["flexible_protein_files"][0]["name"] == protein.name
    assert payload["flexible_ligand_pose_files"][0]["name"] == ligand_pose.name
    assert payload["best_scores_csv_url"]
