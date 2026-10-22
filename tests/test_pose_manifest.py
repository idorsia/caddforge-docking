"""Pose identities and exact receptor pairing are scientific output contracts."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

from cadd_docking.pose_manifest import build_pose_manifest
from caddforge.core.molecule_files import iter_sdf_records


def sdf(title, score=-7, extra=""):
    return f"{title}\n  test\n\n  0  0  0  0  0  0            999 V2000\nM  END\n> <minimizedAffinity>\n{score}\n\n{extra}$$$$\n"


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def test_exact_duplicate_title_records_have_stable_pose_ids_and_per_pose_metrics(
    tmp_path,
):
    poses = tmp_path / "poses.sdf"
    poses.write_text(
        sdf("same", -7) + sdf("same", -9, "> <pose_id>\nmalicious-overwrite\n\n")
    )
    protein = tmp_path / "protein.pdb"
    protein.write_text("ATOM original protein\n")
    scores = tmp_path / "scores.csv"
    write_csv(scores, [{"ligand": "same", "pose_file": str(poses), "best_score": -9}])
    manifest = tmp_path / "results" / "pose_manifest.csv"
    build_pose_manifest(
        scores, manifest, receptor_path=protein, persistent_root=tmp_path
    )
    rows = read(manifest)
    assert len({r["pose_id"] for r in rows}) == 2
    assert rows[1]["pose_id"] != "malicious-overwrite"
    assert [r["source_record_index"] for r in rows] == ["1", "2"]
    assert [float(r["minimizedAffinity"]) for r in rows] == [-7, -9]
    assert all(r["best_score"] == "" for r in rows)
    assert all(
        Path(r["receptor_file"]).read_text() == protein.read_text() for r in rows
    )
    build_pose_manifest(
        scores, manifest, receptor_path=protein, persistent_root=tmp_path
    )
    assert [r["pose_id"] for r in read(manifest)] == [r["pose_id"] for r in rows]


def test_flexible_receptor_never_falls_back_to_static_and_keeps_exact_pairs(tmp_path):
    poses = tmp_path / "poses.sdf"
    poses.write_text(sdf("a") + sdf("a", -8))
    protein = tmp_path / "rigid.pdb"
    protein.write_text("static")
    matching = tmp_path / "flex-2.pdb"
    matching.write_text("flexible second pose")
    ligand = tmp_path / "pose-2.sdf"
    ligand.write_text(sdf("a", -8))
    scores = tmp_path / "scores.csv"
    write_csv(scores, [{"ligand": "a", "pose_file": str(poses), "best_score": -8}])
    pairs = tmp_path / "pairs.csv"
    write_csv(
        pairs,
        [
            {
                "pose_file": str(poses),
                "pose_rank": 2,
                "protein_file": str(matching),
                "ligand_pose_file": str(ligand),
                "status": "ok",
            }
        ],
    )
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(
        scores,
        manifest,
        receptor_path=protein,
        persistent_root=tmp_path,
        complex_manifest=pairs,
        receptor_is_flexible=True,
    )
    rows = read(manifest)
    assert rows[0]["receptor_file"] == "" and "ligand-only" in rows[0]["scene_error"]
    assert rows[1]["receptor_file"] == str(matching) and rows[1]["pose_file"] == str(
        ligand
    )
    assert rows[1]["source_record_index"] == "1"


def test_ambiguous_titles_missing_files_and_non_chemical_formats_are_explicit(tmp_path):
    poses = tmp_path / "poses.sdf"
    poses.write_text(sdf("same"))
    pdbqt = tmp_path / "pose.pdbqt"
    pdbqt.write_text("ATOM")
    scores = tmp_path / "scores.csv"
    write_csv(
        scores,
        [
            {"ligand": "same", "pose_file": str(poses)},
            {"ligand": "same", "pose_file": str(poses)},
            {"ligand": "absent", "pose_file": str(tmp_path / "missing.sdf")},
            {"ligand": "pdbqt", "pose_file": str(pdbqt)},
        ],
    )
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(scores, manifest, receptor_path=None, persistent_root=tmp_path)
    rows = read(manifest)
    assert len(rows) == 3 and all(r["scene_error"] for r in rows)
    assert all(not r["pose_file"] for r in rows)


def test_scratch_paths_map_to_persistent_publication_and_gzip_preserves_records(
    tmp_path,
):
    root = tmp_path / "persistent"
    scratch = tmp_path / "scratch"
    root.mkdir()
    scratch.mkdir()
    poses = scratch / "poses.sdf.gz"
    with gzip.open(poses, "wt") as handle:
        handle.write(sdf("first") + sdf("second"))
    scores = scratch / "scores.csv"
    write_csv(
        scores,
        [
            {"ligand": "first", "pose_file": str(root / "poses.sdf.gz")},
            {"ligand": "second", "pose_file": str(root / "poses.sdf.gz")},
        ],
    )
    manifest = scratch / "manifest.csv"
    build_pose_manifest(
        scores, manifest, receptor_path=None, persistent_root=root, work_root=scratch
    )
    assert [r["pose_file"] for r in read(manifest)] == [str(root / "poses.sdf.gz")] * 2
    assert len(list(iter_sdf_records(poses))) == 2


def test_unidock_records_keep_their_own_energy(tmp_path):
    poses = tmp_path / "poses.sdf"
    poses.write_text(
        "one\nM  END\n> <Uni-Dock RESULT>\nENERGY=-5.0 LOWER_BOUND=0\n\n$$$$\none\nM  END\n> <Uni-Dock RESULT>\nENERGY=-8.0 LOWER_BOUND=0\n\n$$$$\n"
    )
    scores = tmp_path / "scores.csv"
    write_csv(scores, [{"ligand": "one", "pose_file": str(poses), "best_score": -8}])
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(scores, manifest, receptor_path=None, persistent_root=tmp_path)
    assert [float(row["pose_score"]) for row in read(manifest)] == [-5, -8]


def test_batched_duplicate_display_names_use_producer_identity(tmp_path):
    from cadd_docking.pose_manifest import tag_pose_records

    poses = tmp_path / "batch.sdf"
    poses.write_text(
        tag_pose_records(sdf("same"), "same")
        + tag_pose_records(sdf("same", -9), "same__2")
    )
    scores = tmp_path / "scores.csv"
    write_csv(
        scores,
        [
            {"ligand": "same", "pose_file": str(poses)},
            {"ligand": "same__2", "pose_file": str(poses)},
        ],
    )
    manifest = tmp_path / "manifest.csv"
    build_pose_manifest(scores, manifest, receptor_path=None, persistent_root=tmp_path)
    rows = read(manifest)
    assert [row["ligand"] for row in rows] == ["same", "same__2"]
    assert [row["pose_rank"] for row in rows] == ["1", "1"]
    assert all(row["pose_file"] and not row["scene_error"] for row in rows)
    poses.write_text(sdf("same") + sdf("same", -9))
    build_pose_manifest(scores, manifest, receptor_path=None, persistent_root=tmp_path)
    assert all(not row["pose_file"] and row["scene_error"] for row in read(manifest))
