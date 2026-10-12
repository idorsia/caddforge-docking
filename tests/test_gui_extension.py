from __future__ import annotations

from pathlib import Path

import pytest
pytest.importorskip("fastapi")
from fastapi import FastAPI
from fastapi.testclient import TestClient

from caddforge.core.job import Job
from cadd_docking import gui_backend_shared, gui_extension
from cadd_docking.gui_api import unidock_api


def _app() -> FastAPI:
    app = FastAPI()
    app.include_router(gui_extension.router)
    return app


def _touch(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def test_router_exposes_only_supported_docking_tools() -> None:
    paths = _app().openapi()["paths"]
    assert {path.split("/")[1] for path in paths} == {"unidock", "idockya", "gnina"}


def test_detect_available_backends_local_only(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(gui_backend_shared.shutil, "which", lambda _: None)
    result = gui_backend_shared.detect_available_backends()
    assert result["available"] == ["local"]
    assert result["details"]["slurm"]["available"] is False


def test_detect_available_backends_with_slurm(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(gui_backend_shared.shutil, "which", lambda _: "/usr/bin/tool")
    result = gui_backend_shared.detect_available_backends()
    assert "local" in result["available"]
    assert "slurm" in result["available"]


def test_router_exposes_gnina_config() -> None:
    app = TestClient(_app())
    res = app.get("/gnina/config")
    assert res.status_code == 200
    assert res.json()["config"]["receptor_path"] == "protein.pdb"


def test_run_rejects_unavailable_backend(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _touch(tmp_path / "protein.pdbqt")
    ligand = _touch(tmp_path / "ligand.sdf", "mol\n  -\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n")

    monkeypatch.setattr(
        unidock_api,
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
    payload = {
        "receptor_path": str(receptor),
        "ligand_path": str(ligand),
        "center_x": 0.0,
        "center_y": 0.0,
        "center_z": 0.0,
        "backend": "slurm",
    }
    res = app.post("/unidock/run", json=payload)
    assert res.status_code == 400
    assert "unavailable" in res.json()["detail"]


def test_jobs_endpoint_lists_unidock_only(monkeypatch: pytest.MonkeyPatch) -> None:
    items = [{"job_id": "a", "status": "PENDING"}]
    monkeypatch.setattr(unidock_api, "list_tool_jobs", lambda *_args, **_kwargs: items)

    app = TestClient(_app())
    res = app.get("/unidock/jobs")
    assert res.status_code == 200
    payload = res.json()["items"]
    assert len(payload) == 1
    assert payload[0]["job_id"] == "a"


def test_analysis_endpoint_returns_pose_artifacts(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    run_dir = tmp_path / "runs" / "job1"
    results_dir = run_dir / "results"
    results_dir.mkdir(parents=True)
    (results_dir / "results.json").write_text('{"tool_name":"unidock","ligands":[]}', encoding="utf-8")
    (results_dir / "best_scores.csv").write_text("ligand,pose_file,best_score\nx,, -1.0\n".replace(', ', ','), encoding="utf-8")
    (results_dir / "ligand_a_out.sdf").write_text("pose\n$$$$\n", encoding="utf-8")

    job = Job(id="job1", tool_name="unidock", backend="local", run_directory=run_dir, metadata={"section": "docking"})
    monkeypatch.setattr(unidock_api, "get_job", lambda _job_id: job)

    app = TestClient(_app())
    res = app.get("/unidock/analysis/job1")
    assert res.status_code == 200
    payload = res.json()
    assert payload["job_id"] == "job1"
    assert payload["pose_files"]
    assert payload["best_scores_csv_url"]
