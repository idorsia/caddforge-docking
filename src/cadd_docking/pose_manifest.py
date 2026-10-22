"""Explicit pose identities and receptor pairing for docking outputs."""

from __future__ import annotations

import csv
import hashlib
import math
import re
from itertools import chain
from pathlib import Path
from typing import Any
from uuid import uuid4

from caddforge.core.filesystem import copy_verified
from caddforge.core.job import Job
from caddforge.core.molecule_files import iter_sdf_records, iter_sdf_records_from_lines
from caddforge.core.result import Result

POSE_COLUMNS = (
    "pose_id",
    "ligand_id",
    "ligand",
    "pose_rank",
    "pose_file",
    "source_record_index",
    "receptor_file",
    "complex_file",
    "coordinate_frame",
    "pose_score",
    "best_score",
    "minimizedAffinity",
    "CNNscore",
    "CNNaffinity",
    "scene_error",
)


def _properties(record: str) -> dict[str, str]:
    values: dict[str, str] = {}
    lines = record.splitlines()
    for index, line in enumerate(lines):
        match = re.match(r"^>\s*<([^>]+)>", line)
        if match and index + 1 < len(lines):
            values[match.group(1)] = lines[index + 1].strip()
    return values


def tag_pose_records(text: str, ligand_id: str) -> str:
    """Record the producer-known ligand identity before combining SDF outputs.

    Display titles may collide or differ from sanitized filenames. This tag is
    provenance, and does not change coordinates, atom types, bonds, or charges.
    """
    output = []
    for record in iter_sdf_records_from_lines(text.splitlines(keepends=True)):
        lines = record.rsplit("$$$$", 1)[0].splitlines(keepends=True)
        retained = []
        skipping = False
        for line in lines:
            match = re.match(r"^>\s*<([^>]+)>", line)
            if match:
                skipping = match.group(1) == "CADDForge_ligand_id"
            if skipping:
                if not line.strip():
                    skipping = False
                continue
            retained.append(line)
        output.append(
            "".join(retained).rstrip("\r\n")
            + f"\n\n> <CADDForge_ligand_id>\n{ligand_id}\n\n$$$$\n"
        )
    return "".join(output)


def build_pose_manifest(
    scores_path: Path,
    output_path: Path,
    *,
    receptor_path: Path | None,
    persistent_root: Path,
    work_root: Path | None = None,
    complex_manifest: Path | None = None,
    receptor_is_flexible: bool = False,
) -> list[Path]:
    """Write exact record mappings without guessing ligand or receptor identity.

    Score rows declare their source file. Multi-ligand files additionally require
    unique exact ligand titles. A flexible receptor must come from the matching
    complex manifest; a static receptor is never substituted for it.
    """
    persistent_root = persistent_root.resolve()
    work_root = (work_root or persistent_root).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    def local(path: str | Path) -> Path:
        value = Path(path)
        if not value.is_absolute():
            value = persistent_root / value
        try:
            return work_root / value.resolve().relative_to(persistent_root)
        except ValueError:
            return value.resolve()

    def public(path: Path) -> str:
        try:
            return str(persistent_root / path.resolve().relative_to(work_root))
        except ValueError:
            return str(path.resolve())

    groups: dict[str, list[tuple[int, dict[str, str]]]] = {}
    with scores_path.open(newline="", encoding="utf-8") as handle:
        for ordinal, row in enumerate(csv.DictReader(handle)):
            if row.get("pose_file"):
                groups.setdefault(row["pose_file"], []).append((ordinal, row))
    pairs: dict[tuple[str, int], dict[str, str]] = {}
    if complex_manifest and complex_manifest.is_file():
        with complex_manifest.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                if (
                    row.get("pose_file")
                    and row.get("pose_rank")
                    and row.get("status", "ok") not in {"failed", "error"}
                ):
                    key = (
                        str(local(row["pose_file"]).resolve()),
                        int(row["pose_rank"]),
                    )
                    if key in pairs:
                        raise ValueError(
                            f"Duplicate receptor pairing in pose manifest: {key}"
                        )
                    pairs[key] = row
    artifacts: list[Path] = []
    receptor = ""
    if receptor_path and not receptor_is_flexible:
        source = local(receptor_path)
        if source.is_file():
            target = output_path.parent / ("pose_receptor" + "".join(source.suffixes))
            copy_verified(source, target)
            artifacts.append(target)
            receptor = public(target)
    temporary = output_path.with_name(f".{output_path.name}.{uuid4().hex}.pending")
    try:
        with temporary.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=POSE_COLUMNS)
            writer.writeheader()
            for source_value, score_rows in groups.items():
                source = local(source_value)
                if not source.is_file():
                    for ordinal, score in score_rows:
                        writer.writerow(
                            {
                                "pose_id": f"missing-{ordinal}",
                                "ligand_id": f"ligand-{ordinal}",
                                "ligand": score.get("ligand", ""),
                                "pose_rank": 1,
                                "best_score": score.get("best_score", ""),
                                "pose_score": score.get("best_score", ""),
                                "scene_error": "The declared pose artifact is missing.",
                            }
                        )
                    continue
                if (
                    not source.name.lower()
                    .removesuffix(".gz")
                    .endswith((".sdf", ".sdfgz"))
                ):
                    for ordinal, score in score_rows:
                        writer.writerow(
                            {
                                "pose_id": f"unavailable-{ordinal}",
                                "ligand": score.get("ligand", ""),
                                "ligand_id": f"ligand-{ordinal}",
                                "pose_rank": 1,
                                "best_score": score.get("best_score", ""),
                                "pose_score": score.get("best_score", ""),
                                "scene_error": "A chemistry-preserving SDF pose is required for visualization. Select SDF output.",
                            }
                        )
                    continue
                records = iter_sdf_records(source)
                first, second = next(records, None), next(records, None)
                if first is None:
                    continue
                expected_ids = {
                    row.get("ligand_id") or row.get("ligand", "")
                    for _, row in score_rows
                }
                explicit_identity = bool(
                    _properties(first).get("CADDForge_ligand_id") in expected_ids
                )
                legacy_titles_valid = True
                if len(score_rows) > 1 and not explicit_identity:
                    titles = {
                        record.splitlines()[0].strip()
                        for record in iter_sdf_records(source)
                    }
                    legacy_titles_valid = (
                        len(expected_ids) == len(score_rows) and titles == expected_ids
                    )
                ranks: dict[str, int] = {}
                sequence = chain(
                    [first], [second] if second is not None else [], records
                )
                for record_index, record in enumerate(sequence, start=1):
                    title = record.splitlines()[0].strip()
                    if len(score_rows) == 1:
                        matches = score_rows
                    elif explicit_identity:
                        identity = _properties(record).get("CADDForge_ligand_id")
                        matches = [
                            row
                            for row in score_rows
                            if (row[1].get("ligand_id") or row[1].get("ligand"))
                            == identity
                        ]
                    else:
                        matches = (
                            [
                                row
                                for row in score_rows
                                if row[1].get("ligand", "").strip() == title
                            ]
                            if legacy_titles_valid
                            else []
                        )
                    if len(matches) != 1:
                        writer.writerow(
                            {
                                "pose_id": hashlib.sha256(
                                    f"{source_value}:{record_index}".encode()
                                ).hexdigest()[:24],
                                "ligand": title,
                                "pose_rank": record_index,
                                "scene_error": "Source record cannot be matched to a unique ligand identity.",
                            }
                        )
                        continue
                    ordinal, score = matches[0]
                    stable = hashlib.sha256(
                        f"{source_value}:{ordinal}".encode()
                    ).hexdigest()[:12]
                    ligand = score.get("ligand") or title
                    ligand_id = score.get("ligand_id") or f"{ligand}__{stable}"
                    ranks[ligand_id] = ranks.get(ligand_id, 0) + 1
                    pair = pairs.get((str(source.resolve()), record_index), {})
                    pose_file = (
                        public(local(pair["ligand_pose_file"]))
                        if pair.get("ligand_pose_file")
                        else public(source)
                    )
                    pose_row: dict[str, Any] = {
                        "pose_id": f"{stable}__pose_{ranks[ligand_id]:04d}",
                        "ligand_id": ligand_id,
                        "ligand": ligand,
                        "pose_rank": ranks[ligand_id],
                        "pose_file": pose_file,
                        "source_record_index": 1
                        if pair.get("ligand_pose_file")
                        else record_index,
                        "receptor_file": public(local(pair["protein_file"]))
                        if pair.get("protein_file")
                        else receptor,
                        "complex_file": public(local(pair["complex_file"]))
                        if pair.get("complex_file")
                        else "",
                        "coordinate_frame": "docking_coordinates",
                        "scene_error": "",
                        **{
                            key: value
                            for key, value in _properties(record).items()
                            if key in {"minimizedAffinity", "CNNscore", "CNNaffinity"}
                        },
                    }
                    for metric in ("minimizedAffinity", "CNNscore", "CNNaffinity"):
                        value = pair.get(metric) or pose_row.get(metric)
                        if value not in (None, ""):
                            try:
                                parsed = float(value)
                                pose_row[metric] = (
                                    parsed if math.isfinite(parsed) else ""
                                )
                            except (ValueError, TypeError):
                                pose_row[metric] = ""
                    affinity = pose_row.get("minimizedAffinity")
                    if affinity not in (None, ""):
                        pose_row["pose_score"] = affinity
                    elif "Uni-Dock RESULT" in _properties(record):
                        from cadd_docking.unidock.workflow import UniDockWorkflow

                        energy = (
                            UniDockWorkflow._extract_best_score_from_unidock_sdf_text(
                                record
                            )
                        )
                        pose_row["pose_score"] = (
                            energy
                            if energy is not None and math.isfinite(energy)
                            else ""
                        )
                    # A ligand-level best score is not a score for every pose.
                    if second is None:
                        pose_row["best_score"] = score.get("best_score", "")
                        if pose_row.get("pose_score") in (None, ""):
                            pose_row["pose_score"] = score.get("best_score", "")
                    if receptor_is_flexible and not pair.get("protein_file"):
                        pose_row["scene_error"] = (
                            "The matching flexible receptor is not recorded; ligand-only view is available."
                        )
                    writer.writerow(pose_row)
        temporary.replace(output_path)
    finally:
        temporary.unlink(missing_ok=True)
    artifacts.append(output_path)
    return artifacts


def docking_analysis(job: Job, result: Result | None) -> dict[str, Any]:
    """Adapt canonical results and unambiguous older jobs to the common viewer."""
    import json

    root = Path(job.run_directory).resolve()
    paths = result.paths if result else {}
    declared = paths.get("pose_manifest_csv")
    table = Path(declared) if declared else root / "results" / "pose_manifest.csv"
    warnings: list[str] = []
    if not table.is_file():
        scores = Path(
            paths.get("best_scores_csv", root / "results" / "best_scores.csv")
        )
        if not scores.is_file():
            return {
                "kind": "metrics",
                "warnings": ["No declared pose manifest or score table is available."],
            }
        config_path = root / "config.json"
        cfg = json.loads(config_path.read_text()) if config_path.is_file() else {}
        complex_path = paths.get("flexible_complexes_manifest_csv")
        complex_manifest = (
            Path(complex_path)
            if complex_path
            else root / "results" / "flexible_complexes_manifest.csv"
        )
        revisions = []
        dependencies = [scores, complex_manifest]
        receptor_raw = (
            paths.get("receptor_file")
            or (result.extra.get("prepared_receptor") if result else None)
            or cfg.get("receptor_path")
        )
        if receptor_raw:
            dependencies.append(Path(receptor_raw))
        for manifest in (scores, complex_manifest):
            if manifest.is_file():
                with manifest.open(newline="", encoding="utf-8") as handle:
                    for row in csv.DictReader(handle):
                        for column in (
                            "pose_file",
                            "ligand_pose_file",
                            "protein_file",
                            "complex_file",
                        ):
                            if row.get(column):
                                candidate = Path(row[column])
                                dependencies.append(
                                    candidate
                                    if candidate.is_absolute()
                                    else root / candidate
                                )
        for dependency in dict.fromkeys(dependencies):
            stat = dependency.stat() if dependency.exists() else None
            revisions.append(
                (
                    str(dependency),
                    stat.st_mtime_ns if stat else None,
                    stat.st_size if stat else None,
                )
            )
        key = hashlib.sha256(
            json.dumps({"mapping_version": 3, "revisions": revisions}).encode()
        ).hexdigest()[:16]
        cache = root / "results" / "viewer_cache" / key
        table = cache / "pose_manifest.csv"
        if not table.exists():
            from caddforge.core.execution_state import submission_lock

            with submission_lock(cache):
                if not table.exists():
                    receptor = (
                        paths.get("receptor_file")
                        or (result.extra.get("prepared_receptor") if result else None)
                        or cfg.get("receptor_path")
                    )
                    build_pose_manifest(
                        scores,
                        table,
                        receptor_path=Path(receptor) if receptor else None,
                        persistent_root=root,
                        complex_manifest=complex_manifest,
                        receptor_is_flexible=bool(
                            cfg.get("flex_path")
                            or cfg.get("flexres")
                            or cfg.get("flexdist")
                        ),
                    )
        warnings.append(
            "Legacy result mapping: only unambiguous source records are shown."
        )
    return {
        "kind": "poses",
        "table_path": table,
        "warnings": warnings,
        "columns": [
            {"key": "ligand", "label": "Ligand", "type": "string"},
            {"key": "pose_rank", "label": "Pose", "type": "number"},
            {
                "key": "pose_score",
                "label": "Pose score",
                "type": "number",
                "ascending": True,
            },
            *(
                [
                    {
                        "key": "CNNscore",
                        "label": "CNN score",
                        "type": "number",
                        "ascending": False,
                    },
                    {
                        "key": "CNNaffinity",
                        "label": "CNN affinity",
                        "type": "number",
                        "ascending": False,
                    },
                ]
                if job.tool_name == "gnina"
                else []
            ),
        ],
    }
