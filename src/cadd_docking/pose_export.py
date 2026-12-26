"""Publish a path-independent join between reviewed ligands, poses and receptors."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path
from typing import Any
from zipfile import ZipFile

from caddforge.core.molecule_files import iter_sdf_records
from caddforge.core.result import Result

from .portable import COLUMNS, CNN_COLUMNS


def affinity_report(text: str) -> float:
    """Require a single energy from the current score-only invocation."""
    hits = re.findall(r"(?m)^\s*Affinity:\s*([^\s]+)", text)
    if len(hits) != 1 or not math.isfinite(value := float(hits[0])):
        raise ValueError("Expected one finite GNINA affinity")
    return value


def gnina_energy(path: Path) -> float | None:
    """Do not combine energies with CNN affinity predictions."""
    from .pose_manifest import _properties

    values = []
    for record in iter_sdf_records(path):
        value = _properties(record).get("minimizedAffinity")
        if value and math.isfinite(number := float(value)):
            values.append(number)
    return min(values, default=None)


def publish(result: Result, config: Any, flexible: bool) -> None:
    """Stream records from the producer's ordered manifest into one indexed SDF."""
    key = "flexible" if flexible else "static"
    port = key + "_poses"
    mode = next(
        (
            m
            for m in ("score_only", "local_only", "randomize_only", "minimize")
            if getattr(config, m, False)
        ),
        "dock",
    )
    manifest = Path(result.paths["pose_manifest_csv"])
    root = manifest.parent.resolve()
    table = root / "pose_records.csv"
    poses = root / (port + ".sdf")
    archive = root / "receptors.zip"
    ligand = config.ligand_path or config.ligand_multisdf_path
    sources = [record.splitlines()[0].strip() for record in iter_sdf_records(ligand)]
    identities = set(sources)
    with Path(result.paths["best_scores_csv"]).open(
        newline="", encoding="utf8"
    ) as stream:
        scores = {}
        for row in csv.DictReader(stream):
            name = row["ligand"]
            if name in scores or name not in identities:
                raise ValueError("Score has no unique reviewed ligand")
            if row["best_score"] and not math.isfinite(float(row["best_score"])):
                raise ValueError("Nonfinite score")
            scores[name] = row["best_score"]

    def owned(value: str) -> Path:
        path = Path(value).resolve(strict=True)
        if not path.is_relative_to(root.parent) or not path.is_file():
            raise ValueError("Pose association outside job")
        return path

    columns = COLUMNS + (CNN_COLUMNS if result.tool_name == "gnina" else ())
    states = {}
    members = set()
    observed = set()
    seen_ids = set()
    count = 0
    current = None
    with (
        manifest.open(newline="", encoding="utf8") as source,
        table.open("w", newline="", encoding="utf8") as target,
        poses.open("w", encoding="utf8") as sdf,
        ZipFile(archive, "w") as bundle,
    ):
        writer = csv.DictWriter(
            target, fieldnames=[c.name for c in columns] + ["pose_score", "best_score"]
        )
        writer.writeheader()
        common = {"mode": mode, "receptor_policy": key}
        for row in csv.DictReader(source):
            if mode == "score_only":
                break
            if not row["pose_file"] or not row["ligand_id"]:
                writer.writerow(
                    dict(common, scene_error=row["scene_error"] or "Unmapped pose")
                )
                continue
            name = row["ligand"]
            if name not in scores or not row["pose_id"] or row["pose_id"] in seen_ids:
                raise ValueError("Ambiguous pose identity")
            seen_ids.add(row["pose_id"])
            observed.add(name)
            path = owned(row["pose_file"])
            if path != current:
                current = path
                sequence = enumerate(iter_sdf_records(path), 1)
            index = int(row["source_record_index"])
            record = next(
                (record for position, record in sequence if position == index), None
            )
            if not record or "M  END" not in record:
                raise ValueError("Declared SDF record unavailable")
            sdf.write(record)
            count += 1
            mapped = {
                field: row[field]
                for field in (
                    "ligand_id",
                    "pose_id",
                    "pose_rank",
                    "coordinate_frame",
                    "scene_error",
                )
            }
            if result.tool_name == "gnina":
                mapped.update(CNNscore=row["CNNscore"], CNNaffinity=row["CNNaffinity"])
                energy = row["minimizedAffinity"]
            elif result.tool_name == "unidock":
                from .unidock.workflow import UniDockWorkflow

                energy = UniDockWorkflow._extract_best_score_from_unidock_sdf_text(
                    record
                )
            else:
                energy = scores[name]
            mapped.update(
                common,
                source_id=name,
                pose_port=port,
                sdf_record=count,
                best_score=scores[name],
                pose_score=energy,
            )
            if row["receptor_file"] and not row["scene_error"]:
                receptor = owned(row["receptor_file"])
                if receptor not in states:
                    data = receptor.read_bytes()
                    if not data or receptor.suffix.lower() not in {
                        ".pdb",
                        ".pdbqt",
                        ".sdf",
                    }:
                        raise ValueError("Invalid receptor state")
                    digest = hashlib.sha256(data).hexdigest()
                    member = digest + receptor.suffix.lower()
                    if member not in members:
                        bundle.writestr(member, data)
                        members.add(member)
                    states[receptor] = (member, digest)
                mapped["receptor_member"], mapped["receptor_sha256"] = states[receptor]
            elif not mapped["scene_error"]:
                mapped["scene_error"] = "Missing matched receptor state"
            writer.writerow(mapped)
        for name in sources:
            if name not in observed:
                reason = (
                    "Score only"
                    if mode == "score_only" and name in scores
                    else "No mapped pose"
                )
                writer.writerow(
                    dict(
                        common,
                        source_id=name,
                        best_score=scores.get(name, ""),
                        scene_error=reason,
                    )
                )
    result.paths["pose_records"] = table
    if count:
        result.paths[port] = poses
    if members:
        result.paths["receptors"] = archive
