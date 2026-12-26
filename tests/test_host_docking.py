"""Installed host conformance using an isolated GNINA command fixture."""

import base64
import csv
import hashlib
import io
import os
import sys
import time
import zipfile
from types import SimpleNamespace

import pytest

pytest.importorskip("caddforge.host.conformance")
from caddforge.host.conformance import Client, check_descriptor, check_review
from cadd_docking.pose_export import publish, gnina_energy, affinity_report
from cadd_docking.pose_manifest import build_pose_manifest
from test_gnina_workflow import _minimal_sdf


@pytest.fixture
def client(tmp_path):
    binary = tmp_path / "gnina"
    poses = _minimal_sdf("a", -4) + _minimal_sdf("a", -7)
    binary.write_text(f"""#!{sys.executable}
import sys
from pathlib import Path
if '--version' in sys.argv:
    sys.exit(0)
assert '--no_gpu' in sys.argv
Path(sys.argv[sys.argv.index('--log')+1]).write_text('log')
if '--score_only' in sys.argv:
    print('Affinity: -5.7 (kcal/mol)')
else:
    Path(sys.argv[sys.argv.index('-o')+1]).write_text({poses!r})
""")
    binary.chmod(0o700)
    for name, text in (
        ("unidock", "UniDock"),
        ("nvidia-smi", "0"),
        ("java", 'version "21"'),
    ):
        probe = tmp_path / name
        probe.write_text(f"#!{sys.executable}\nprint({text!r})\n")
        probe.chmod(0o700)
    return Client(
        sys.executable,
        dict(
            os.environ,
            CADDFORGE_HOST_ROOT=str(tmp_path / "root"),
            PATH=str(tmp_path) + os.pathsep + os.environ["PATH"],
        ),
    )


def upload(client, text, suffix=".sdf"):
    data = text.encode()
    return [
        client.call(
            "upload",
            suffix=suffix,
            data=base64.b64encode(data).decode(),
            sha256=hashlib.sha256(data).hexdigest(),
        )["handle"]
    ]


@pytest.mark.parametrize("score_only", [True, False])
def test_gnina(client, score_only):
    tool = check_descriptor(client, "docking/gnina")
    inputs = {
        "ligand": upload(client, _minimal_sdf("a")),
        "receptor": upload(client, "ATOM\n", ".pdb"),
        "autobox_ligand": upload(client, _minimal_sdf()),
    }
    settings = {"no_gpu": True, "score_only": score_only}
    review = check_review(client, tool, inputs, settings)
    assert review["snapshot"]["inputs"]["ligand"][0]["item"]["records"] == ["a"]
    ports = {p["result_path_key"]: p["semantics"] for p in tool["outputs"]}
    assert ports["static_poses"]["receptor"] == "static"
    assert ports["flexible_poses"]["receptor"] == "flexible"
    assert {
        c["name"]: c["ranking"]
        for c in ports["pose_records"]["columns"]
        if c["ranking"]
    } == {
        "pose_rank": "ascending",
        "pose_score": "ascending",
        "best_score": "ascending",
        "CNNscore": "descending",
        "CNNaffinity": "descending",
    }
    job = client.call(
        "submit", review=review["review"], fingerprint=review["fingerprint"], key="job"
    )["job"]
    for _ in range(40):
        status = client.call("status", job=job)["status"]
        if status in {"COMPLETED", "FAILED"}:
            break
        time.sleep(0.25)
    assert status == "COMPLETED"
    reply = client.call("results", job=job)
    assert reply["snapshot"] == review["snapshot"]
    files = {}
    for row in reply["rows"]:
        if row["kind"] == "artifact":
            asset = row["asset"]
            data = base64.b64decode(
                client.call("download", handle=asset["handle"])["data"]
            )
            assert hashlib.sha256(data).hexdigest() == asset["sha256"]
            files[row["name"]] = data
    rows = list(csv.DictReader(io.StringIO(files["pose_records"].decode())))
    assert all(r["source_id"] == "a" for r in rows)
    if score_only:
        assert set(files) == {"pose_records"}
        assert rows[0]["best_score"] == "-5.7" and not rows[0]["pose_id"]
    else:
        assert len({r["pose_id"] for r in rows}) == 2
        assert [r["sdf_record"] for r in rows] == ["1", "2"]
        assert [float(r["pose_score"]) for r in rows] == [-4, -7]
        assert files["static_poses"].count(b"$$$$") == 2
        with zipfile.ZipFile(io.BytesIO(files["receptors"])) as bundle:
            assert bundle.read(rows[0]["receptor_member"]) == b"ATOM\n"


@pytest.mark.parametrize("name", ["idockya", "unidock"])
def test_setup(client, name):
    tool = check_descriptor(client, "docking/" + name)
    sdf = upload(client, _minimal_sdf())
    if name == "idockya":
        inputs = dict(ligand=sdf, receptor=sdf, native_ligand=sdf)
        settings = {}
    else:
        inputs = dict(
            ligand_multisdf=sdf,
            receptor=upload(client, "ATOM\n", ".pdbqt"),
            reference_ligand=sdf,
        )
        settings = {"batch_size": 32}
    check_review(client, tool, inputs, settings)
    inputs["ligand" if name == "idockya" else "ligand_multisdf"] = upload(
        client, _minimal_sdf() * 2
    )
    assert (
        client.request(
            "validate",
            tool=tool["id"],
            descriptor=tool["descriptor_fingerprint"],
            inputs=inputs,
            settings=settings,
        )["error"]
        == "validation_failed"
    )


def test_flexible_and_empty(tmp_path):
    ligand = tmp_path / "input.sdf"
    ligand.write_text(_minimal_sdf("a") + _minimal_sdf("b"))
    pose = tmp_path / "poses.sdf"
    pose.write_text(_minimal_sdf("a", -1) + _minimal_sdf("a", -2))
    receptor = tmp_path / "state.pdb"
    receptor.write_text("MATCHED")
    pairs = tmp_path / "pairs.csv"
    pairs.write_text(f"pose_file,pose_rank,protein_file\n{pose},2,{receptor}\n")
    scores = tmp_path / "scores.csv"
    scores.write_text(f"ligand,pose_file,best_score\na,{pose},-2\n")
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(
        scores,
        manifest,
        receptor_path=ligand,
        persistent_root=tmp_path,
        complex_manifest=pairs,
        receptor_is_flexible=True,
    )
    result = SimpleNamespace(
        tool_name="gnina",
        paths={"pose_manifest_csv": manifest, "best_scores_csv": scores},
    )
    publish(result, SimpleNamespace(ligand_path=ligand), True)
    with result.paths["pose_records"].open() as stream:
        a, b, c = csv.DictReader(stream)
    assert not a["receptor_member"] and a["scene_error"]
    assert b["receptor_sha256"] == hashlib.sha256(b"MATCHED").hexdigest()
    assert b["pose_port"] == "flexible_poses" and b["sdf_record"] == "2"
    assert c["source_id"] == "b" and not c["pose_id"]
    assert str(tmp_path) not in result.paths["pose_records"].read_text()


def test_energy(tmp_path):
    poses = tmp_path / "mixed.sdf"
    poses.write_text(
        _minimal_sdf("a", 9).replace("minimizedAffinity", "CNNaffinity")
        + _minimal_sdf("a", 10)
    )
    assert gnina_energy(poses) == 10
    with pytest.raises(ValueError):
        affinity_report("Affinity: nan")


def test_unidock_reports_only_native_energy(tmp_path):
    ligand = tmp_path / "input.sdf"
    ligand.write_text(_minimal_sdf("a"))
    pose = tmp_path / "poses.sdf"
    pose.write_text(
        _minimal_sdf("a", -99).replace("$$$$", "> <Uni-Dock RESULT>\nENERGY=-6\n\n$$$$")
    )
    scores = tmp_path / "scores.csv"
    scores.write_text(f"ligand,pose_file,best_score\na,{pose},-6\n")
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(
        scores,
        manifest,
        receptor_path=None,
        persistent_root=tmp_path,
        receptor_is_flexible=True,
    )
    result = SimpleNamespace(
        tool_name="unidock",
        paths={"pose_manifest_csv": manifest, "best_scores_csv": scores},
    )
    publish(
        result, SimpleNamespace(ligand_path=None, ligand_multisdf_path=ligand), True
    )
    with result.paths["pose_records"].open() as stream:
        (row,) = csv.DictReader(stream)
    assert float(row["pose_score"]) == -6 and "CNNscore" not in row
    assert row["scene_error"] and not row["receptor_member"]


@pytest.mark.parametrize("tag", ["Uni-Dock  RESULT", "Uni-DockRESULT", "CNNscore"])
def test_reject_stale_tags(tmp_path, tag):
    from cadd_docking.portable import inspect

    path = tmp_path / "ligand.sdf"
    path.write_text(_minimal_sdf().replace("$$$$", f"  > <{tag}>\nENERGY=-99\n\n$$$$"))
    with pytest.raises(ValueError, match="engine result"):
        inspect("unidock", "ligand_multisdf", path, 0, {"batch_size": 2})
