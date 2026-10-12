"""Shared helpers for docking GUI API modules."""

from __future__ import annotations

import csv
import json
import logging
from pathlib import Path
import shlex
import shutil
import re
from typing import Any


from caddforge.core.backends.slurm import SlurmBackend
from caddforge.core.runtime_helpers import (
    build_slurm_backend_from_config,
    detect_available_backends as shared_detect_available_backends,
)

logger = logging.getLogger(__name__)

_SDF_COUNTS_LINE_RE = re.compile(r"^\s*(\d+)\s+(\d+)\s+.*(?:V2000|V3000)?\s*$")

def detect_available_backends() -> dict[str, Any]:
    """Detect compute backends available on this machine."""
    return shared_detect_available_backends(which=shutil.which)


def _build_slurm_backend(config: Any) -> SlurmBackend:
    return build_slurm_backend_from_config(config, runs_root=Path("runs"))


def _parse_optional_float(value: str | None) -> float | None:
    if value is None:
        return None
    stripped = value.strip()
    if not stripped:
        return None
    return float(stripped)


def _parse_optional_int(value: str | None) -> int | None:
    if value is None:
        return None
    stripped = value.strip()
    if not stripped:
        return None
    return int(stripped)


def _parse_bool(value: str | bool | None, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return value.strip().lower() in {"1", "true", "yes", "on"}


def _parse_list(value: str | None) -> list[str]:
    if not value:
        return []
    parts: list[str] = []
    for piece in value.replace(",", "\n").splitlines():
        text = piece.strip()
        if text:
            parts.append(text)
    return parts


def _parse_cli_args(value: str | None) -> list[str]:
    if not value:
        return []
    args: list[str] = []
    for line in value.splitlines():
        text = line.strip()
        if not text:
            continue
        args.extend(shlex.split(text))
    return args


def _parse_optional_path(value: str | None) -> Path | None:
    if value is None:
        return None
    stripped = value.strip()
    if not stripped:
        return None
    return Path(stripped)


def _guess_viewer_format(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        return "mmcif"
    if suffix == ".sdf":
        return "sdf"
    if suffix == ".mol2":
        return "mol2"
    # Mol* can often parse PDBQT as PDB when records use ATOM/HETATM lines.
    return "pdb"


def _find_receptor_artifact(run_dir: Path) -> Path | None:
    preferred = run_dir / "prepared" / "protein_prepared.pdbqt"
    if preferred.exists() and preferred.is_file():
        return preferred

    uploads_dir = run_dir / "uploads"
    if uploads_dir.exists():
        candidates: list[Path] = []
        for pattern in ("receptor*", "*protein*", "*.pdb", "*.pdbqt", "*.cif", "*.mmcif"):
            candidates.extend(sorted(uploads_dir.glob(pattern)))
        candidates = [
            p
            for p in candidates
            if p.is_file() and p.suffix.lower() in {".pdb", ".pdbqt", ".cif", ".mmcif", ".sdf", ".mol2"}
        ]
        if candidates:
            return candidates[0]

    config_path = run_dir / "config.json"
    if config_path.exists():
        try:
            config_payload = json.loads(config_path.read_text(encoding="utf-8"))
            receptor_raw = str(config_payload.get("receptor_path", "")).strip()
            if receptor_raw:
                receptor_path = Path(receptor_raw)
                if not receptor_path.is_absolute():
                    receptor_path = (run_dir / receptor_path).resolve()
                else:
                    receptor_path = receptor_path.resolve()
                if receptor_path.exists() and receptor_path.is_file():
                    return receptor_path
        except Exception:
            pass

    return None


def _resolve_receptor_from_config(run_dir: Path, key: str = "receptor_path") -> Path | None:
    config_path = run_dir / "config.json"
    if not config_path.exists():
        return None
    try:
        config_payload = json.loads(config_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    receptor_raw = str(config_payload.get(key, "")).strip()
    if not receptor_raw:
        return None
    receptor_path = Path(receptor_raw)
    if not receptor_path.is_absolute():
        receptor_path = (run_dir / receptor_path).resolve()
    else:
        receptor_path = receptor_path.resolve()
    if receptor_path.exists() and receptor_path.is_file():
        return receptor_path
    return None


def _resolve_path_from_config(run_dir: Path, key: str) -> Path | None:
    config_path = run_dir / "config.json"
    if not config_path.exists():
        return None
    try:
        config_payload = json.loads(config_path.read_text(encoding="utf-8"))
    except Exception:
        return None
    raw = str(config_payload.get(key, "")).strip()
    if not raw:
        return None
    path = Path(raw)
    if not path.is_absolute():
        path = (run_dir / path).resolve()
    else:
        path = path.resolve()
    return path


def _parse_float_token(text: str) -> float:
    return float(text.strip())


def _is_within(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except Exception:
        return False


def _safe_atom_coord_from_pdb_line(line: str) -> tuple[float, float, float] | None:
    try:
        return (
            _parse_float_token(line[30:38]),
            _parse_float_token(line[38:46]),
            _parse_float_token(line[46:54]),
        )
    except Exception:
        parts = line.split()
        if len(parts) < 8:
            return None
        try:
            return (float(parts[5]), float(parts[6]), float(parts[7]))
        except Exception:
            return None


def _is_hydrogen_pdb_line(line: str) -> bool:
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    atom_name = line[12:16].strip().upper() if len(line) >= 16 else ""
    if element == "H":
        return True
    return atom_name.startswith("H")


def _read_receptor_residues(receptor_path: Path) -> dict[tuple[str, str, str, str], list[tuple[str, tuple[float, float, float]]]]:
    residues: dict[tuple[str, str, str, str], list[tuple[str, tuple[float, float, float]]]] = {}
    with receptor_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            coord = _safe_atom_coord_from_pdb_line(line)
            if coord is None:
                continue
            chain_id = line[21:22] if len(line) > 21 else ""
            resseq = line[22:26].strip() if len(line) > 26 else ""
            icode = line[26:27].strip() if len(line) > 27 else ""
            resname = line[17:20].strip() if len(line) > 20 else ""
            key = (chain_id, resseq, icode, resname)
            residues.setdefault(key, []).append((line.rstrip("\n"), coord))
    return residues


def _read_first_sdf_pose_coords(pose_path: Path) -> list[tuple[float, float, float]]:
    lines: list[str] = []
    with pose_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.strip() == "$$$$":
                break
            lines.append(line)
    if len(lines) < 4:
        return []
    counts = lines[3]
    try:
        atom_count = int(counts[:3].strip())
    except Exception:
        parts = counts.split()
        atom_count = int(parts[0]) if parts else 0
    coords: list[tuple[float, float, float]] = []
    for atom_line in lines[4 : 4 + max(atom_count, 0)]:
        if len(atom_line) < 34:
            continue
        try:
            x = float(atom_line[0:10].strip())
            y = float(atom_line[10:20].strip())
            z = float(atom_line[20:30].strip())
            coords.append((x, y, z))
        except Exception:
            continue
    return coords


def _squared_distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def _build_surroundings_pdb(
    receptor_path: Path,
    pose_path: Path,
    output_path: Path,
    radius_angstrom: float = 5.0,
) -> Path:
    residues = _read_receptor_residues(receptor_path)
    ligand_coords = _read_first_sdf_pose_coords(pose_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if not residues or not ligand_coords:
        output_path.write_text("END\n", encoding="utf-8")
        return output_path

    radius_sq = radius_angstrom * radius_angstrom
    selected_lines: list[str] = []
    for atoms in residues.values():
        include = False
        for _, atom_coord in atoms:
            if any(_squared_distance(atom_coord, lig) <= radius_sq for lig in ligand_coords):
                include = True
                break
        if include:
            for line, _ in atoms:
                if _is_hydrogen_pdb_line(line):
                    continue
                selected_lines.append(line)
    if not selected_lines:
        output_path.write_text("END\n", encoding="utf-8")
        return output_path
    output_path.write_text("\n".join(selected_lines) + "\nEND\n", encoding="utf-8")
    return output_path


def _normalize_element_symbol(raw_element: str, atom_name: str, line_text: str = "") -> str:
    element = (raw_element or "").strip().upper()
    valid = {
        "H", "C", "N", "O", "S", "P", "F", "CL", "BR", "I",
        "NA", "K", "MG", "CA", "ZN", "FE", "MN", "CU", "CO",
    }
    if element in valid:
        return element
    tail_tokens = line_text.strip().split()
    if tail_tokens:
        token = tail_tokens[-1].upper()
        if token == "A":
            return "C"
        if token in valid:
            return token
    atom = "".join(ch for ch in atom_name.strip() if ch.isalpha()).upper()
    if not atom:
        return "C"
    if atom.startswith("CL"):
        return "CL"
    if atom.startswith("BR"):
        return "BR"
    first = atom[0]
    if first in {"H", "C", "N", "O", "S", "P", "F", "I"}:
        return first
    return "C"


def _normalize_pdb_atom_line(line: str) -> str:
    text = line.rstrip("\n")
    padded = text.ljust(80)
    atom_name = padded[12:16]
    elem = _normalize_element_symbol(padded[76:78], atom_name, text)
    core = padded[:76]
    charge = padded[78:80]
    return f"{core}{elem:>2}{charge}"


def _normalize_pdb_file_inplace(path: Path) -> None:
    try:
        normalized: list[str] = []
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for raw in handle:
                if raw.startswith("ATOM") or raw.startswith("HETATM"):
                    normalized.append(_normalize_pdb_atom_line(raw))
                else:
                    normalized.append(raw.rstrip("\n"))
        path.write_text("\n".join(normalized).rstrip() + "\n", encoding="utf-8")
    except Exception:
        return


def _strip_hydrogens_from_sdf_text(sdf_text: str) -> str:
    records = sdf_text.split("$$$$")
    out_records: list[str] = []
    for raw_record in records:
        record = raw_record.strip("\n")
        if not record.strip():
            continue
        lines = record.splitlines()
        if len(lines) < 4:
            out_records.append(record)
            continue
        counts = lines[3]
        try:
            atom_count = int(counts[:3].strip())
            bond_count = int(counts[3:6].strip())
        except Exception:
            out_records.append(record)
            continue
        atom_start = 4
        atom_end = atom_start + max(atom_count, 0)
        bond_end = atom_end + max(bond_count, 0)
        if len(lines) < bond_end:
            out_records.append(record)
            continue

        atom_lines = lines[atom_start:atom_end]
        bond_lines = lines[atom_end:bond_end]
        tail_lines = lines[bond_end:]

        keep_map: dict[int, int] = {}
        kept_atoms: list[str] = []
        for idx, atom_line in enumerate(atom_lines, start=1):
            symbol = atom_line[31:34].strip().upper() if len(atom_line) >= 34 else ""
            if symbol == "H":
                continue
            keep_map[idx] = len(kept_atoms) + 1
            kept_atoms.append(atom_line)

        kept_bonds: list[str] = []
        for bond_line in bond_lines:
            if len(bond_line) < 6:
                continue
            try:
                a = int(bond_line[:3].strip())
                b = int(bond_line[3:6].strip())
            except Exception:
                continue
            if a not in keep_map or b not in keep_map:
                continue
            rest = bond_line[6:] if len(bond_line) > 6 else ""
            kept_bonds.append(f"{keep_map[a]:>3}{keep_map[b]:>3}{rest}")

        rest_counts = counts[6:] if len(counts) > 6 else ""
        new_counts = f"{len(kept_atoms):>3}{len(kept_bonds):>3}{rest_counts}"
        rebuilt = lines[:3] + [new_counts] + kept_atoms + kept_bonds + tail_lines
        out_records.append("\n".join(rebuilt).rstrip())

    if not out_records:
        return ""
    return "\n$$$$\n".join(out_records) + "\n$$$$\n"


def _parse_best_scores_csv(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    if not path.exists():
        return rows
    try:
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                if not row:
                    continue
                rows.append(
                    {
                        "ligand": row.get("ligand", "") or "",
                        "pose_file": row.get("pose_file", "") or "",
                        "best_score": row.get("best_score", "") or "",
                    }
                )
    except Exception:
        return []
    return rows


def _normalize_ligand_key(text: str) -> str:
    value = (text or "").strip().lower()
    value = value.replace("\\", "/")
    if "/" in value:
        value = value.split("/")[-1]
    for suffix in (".sdf", ".pdbqt", ".pdb"):
        if value.endswith(suffix):
            value = value[: -len(suffix)]
            break
    if value.endswith("_out"):
        value = value[: -4]
    value = re.sub(r"[^a-z0-9._-]+", "_", value).strip("._-")
    return value.strip()


def _resolve_pose_path(run_dir: Path, value: str) -> Path | None:
    raw = (value or "").strip()
    if not raw:
        return None
    candidate = Path(raw)
    if not candidate.is_absolute():
        candidate = (run_dir / raw).resolve()
    else:
        candidate = candidate.resolve()
    try:
        candidate.relative_to(run_dir)
    except Exception:
        return None
    return candidate if candidate.exists() else None


def _iter_sdf_records(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8", errors="ignore")
    return [block for block in text.split("$$$$") if block.strip()]


def _extract_ligand_record_from_sdf(path: Path, ligand_key: str) -> str | None:
    target = _normalize_ligand_key(ligand_key)
    blocks = _iter_sdf_records(path)
    if not blocks:
        return None
    if len(blocks) == 1:
        return blocks[0].strip() + "\n"

    for block in blocks:
        lines = block.splitlines()
        if not lines:
            continue
        candidate_keys: list[str] = []
        candidate_keys.append(_normalize_ligand_key(lines[0]))
        for idx, line in enumerate(lines):
            if not line.strip().startswith(">"):
                continue
            for value_line in lines[idx + 1 :]:
                text = value_line.strip()
                if not text:
                    continue
                candidate_keys.append(_normalize_ligand_key(text))
                break
        if target and target in {key for key in candidate_keys if key}:
            return block.strip() + "\n"
    return None


def _extract_record_for_score_row(rows: list[dict[str, Any]], row_index: int, pose_path: Path) -> str | None:
    if row_index < 0 or row_index >= len(rows):
        return None
    if not pose_path.exists():
        return None
    blocks = _iter_sdf_records(pose_path)
    if not blocks:
        return None
    if len(blocks) == 1:
        return blocks[0].strip() + "\n"

    row = rows[row_index]
    ligand_key = str(row.get("ligand", "")).strip()

    # 1) Try direct ligand-name matching first.
    named = _extract_ligand_record_from_sdf(pose_path, ligand_key)
    if named is not None:
        return named

    # 2) Deterministic fallback for aggregated batch files:
    # best_scores.csv preserves row order per batch and aggregated SDF preserves pose order.
    pose_file_raw = str(row.get("pose_file", "")).strip()
    if pose_file_raw:
        same_pose_rows = [
            idx
            for idx, item in enumerate(rows)
            if str(item.get("pose_file", "")).strip() == pose_file_raw
        ]
        if row_index in same_pose_rows:
            ordinal = same_pose_rows.index(row_index)
            if 0 <= ordinal < len(blocks):
                return blocks[ordinal].strip() + "\n"

    # 3) Last-resort fallback to first record to avoid hard 404 when source is ambiguous.
    return blocks[0].strip() + "\n"


def _parse_sdf_atoms(
    record_text: str,
    *,
    include_hydrogens: bool = True,
) -> list[tuple[float, float, float, str]]:
    atoms, _ = _collect_sdf_parse_diagnostics(
        record_text,
        include_hydrogens=include_hydrogens,
    )
    return atoms


def _collect_sdf_parse_diagnostics(
    record_text: str,
    *,
    include_hydrogens: bool = True,
) -> tuple[list[tuple[float, float, float, str]], dict[str, Any]]:
    lines = record_text.splitlines()
    diagnostics: dict[str, Any] = {
        "record_line_count": len(lines),
        "counts_line": lines[3] if len(lines) > 3 else "",
        "counts_line_index": None,
        "declared_atom_count": None,
        "considered_atom_lines": 0,
        "parsed_fixed_width_atoms": 0,
        "parsed_whitespace_atoms": 0,
        "skipped_short_atom_lines": 0,
        "skipped_coordinate_parse": 0,
        "skipped_hydrogens": 0,
        "rdkit_fallback_used": False,
        "rdkit_fallback_atom_count": 0,
        "rdkit_error": None,
        "returned_atom_count": 0,
    }
    if len(lines) < 4:
        diagnostics["error"] = "record_too_short"
        return [], diagnostics
    counts_index, atom_count = _find_sdf_counts_line(lines)
    if counts_index is None or atom_count is None:
        diagnostics["error"] = "counts_line_not_found"
        atom_lines: list[str] = []
    else:
        diagnostics["counts_line_index"] = counts_index
        diagnostics["counts_line"] = lines[counts_index]
        diagnostics["declared_atom_count"] = atom_count
        atom_lines = lines[counts_index + 1 : counts_index + 1 + max(atom_count, 0)]
    diagnostics["considered_atom_lines"] = len(atom_lines)
    atoms: list[tuple[float, float, float, str]] = []
    for atom_line in atom_lines:
        x: float
        y: float
        z: float
        element: str
        parts = atom_line.split()
        if len(atom_line) >= 34:
            try:
                x = float((atom_line[0:10] or "").strip())
                y = float((atom_line[10:20] or "").strip())
                z = float((atom_line[20:30] or "").strip())
                element = (atom_line[31:34] if len(atom_line) >= 34 else "").strip().upper()
                parsed_by = "fixed_width"
            except Exception:
                if len(parts) < 4:
                    diagnostics["skipped_coordinate_parse"] += 1
                    continue
                try:
                    x = float(parts[0])
                    y = float(parts[1])
                    z = float(parts[2])
                except Exception:
                    diagnostics["skipped_coordinate_parse"] += 1
                    continue
                element = parts[3].strip().upper()
                parsed_by = "whitespace"
        else:
            if len(parts) < 4:
                diagnostics["skipped_short_atom_lines"] += 1
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
                z = float(parts[2])
            except Exception:
                diagnostics["skipped_coordinate_parse"] += 1
                continue
            element = parts[3].strip().upper()
            parsed_by = "whitespace"
        if not element:
            element = "C"
        if not include_hydrogens and element == "H":
            diagnostics["skipped_hydrogens"] += 1
            continue
        if parsed_by == "fixed_width":
            diagnostics["parsed_fixed_width_atoms"] += 1
        else:
            diagnostics["parsed_whitespace_atoms"] += 1
        atoms.append((x, y, z, element))
    if atoms:
        diagnostics["returned_atom_count"] = len(atoms)
        return atoms, diagnostics

    # Fallback for V3000 (or other non-V2000 blocks): parse through RDKit.
    diagnostics["rdkit_fallback_used"] = True
    try:
        from rdkit import Chem  # type: ignore

        mol = Chem.MolFromMolBlock(record_text, sanitize=False, removeHs=False)
        if mol is None:
            return [], diagnostics
        conf = mol.GetConformer()
        fallback_atoms: list[tuple[float, float, float, str]] = []
        for atom in mol.GetAtoms():
            symbol = (atom.GetSymbol() or "").upper()
            if not symbol:
                symbol = "C"
            if not include_hydrogens and symbol == "H":
                continue
            pos = conf.GetAtomPosition(atom.GetIdx())
            fallback_atoms.append((float(pos.x), float(pos.y), float(pos.z), symbol))
        diagnostics["rdkit_fallback_atom_count"] = len(fallback_atoms)
        diagnostics["returned_atom_count"] = len(fallback_atoms)
        return fallback_atoms, diagnostics
    except Exception as exc:
        diagnostics["rdkit_error"] = f"{type(exc).__name__}: {exc}"
        return [], diagnostics


def _find_sdf_counts_line(lines: list[str]) -> tuple[int | None, int | None]:
    search_limit = min(len(lines), 8)
    for idx in range(search_limit):
        line = lines[idx]
        match = _SDF_COUNTS_LINE_RE.match(line)
        if match is not None:
            try:
                return idx, int(match.group(1))
            except ValueError:
                continue
        if len(line) >= 3:
            prefix = (line[:3] or "").strip()
            if prefix.isdigit():
                try:
                    return idx, int(prefix)
                except ValueError:
                    continue
    return None, None


def _make_complex_pdb(
    receptor_path: Path,
    ligand_record_text: str,
    output_path: Path,
    ligand_resname: str = "LIG",
    *,
    include_ligand_hydrogens: bool = True,
    include_receptor_hetatm: bool = True,
) -> Path:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out_lines: list[str] = []
    atom_serial = 1
    receptor_atom_count = 0
    with receptor_path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            is_atom = raw.startswith("ATOM")
            is_hetatm = raw.startswith("HETATM")
            if not (is_atom or is_hetatm):
                continue
            if is_hetatm and not include_receptor_hetatm:
                continue
            if _is_hydrogen_pdb_line(raw):
                continue
            line = _normalize_pdb_atom_line(raw)
            padded = line.ljust(80)
            rec = padded[:6]
            atom_name = padded[12:16]
            alt_loc = padded[16:17]
            resname = padded[17:20]
            chain = padded[21:22]
            resseq = padded[22:26]
            icode = padded[26:27]
            x = padded[30:38]
            y = padded[38:46]
            z = padded[46:54]
            occ = padded[54:60] if len(padded) >= 60 else "  1.00"
            bfac = padded[60:66] if len(padded) >= 66 else " 20.00"
            elem = padded[76:78]
            charge = padded[78:80]
            out_lines.append(
                f"{rec}{atom_serial:>5} {atom_name}{alt_loc}{resname} {chain}{resseq}{icode}   "
                f"{x}{y}{z}{occ}{bfac}          {elem}{charge}"
            )
            receptor_atom_count += 1
            atom_serial += 1

    ligand_atoms, ligand_diagnostics = _collect_sdf_parse_diagnostics(
        ligand_record_text,
        include_hydrogens=include_ligand_hydrogens,
    )
    for idx, (x, y, z, element) in enumerate(ligand_atoms, start=1):
        sym = element.upper()
        if len(sym) > 2:
            sym = sym[:2]
        atom_name = f"{sym}{idx}"
        if len(atom_name) > 4:
            atom_name = atom_name[:4]
        out_lines.append(
            f"HETATM{atom_serial:>5} {atom_name:<4} {ligand_resname:>3} L{1:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{20.00:>6.2f}          {sym:>2}"
        )
        atom_serial += 1

    out_lines.append("END")
    output_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    if not ligand_atoms:
        logger.warning(
            "Complex builder produced no ligand atoms for %s (receptor=%s, declared_atom_count=%s, considered_atom_lines=%s, parsed_fixed_width_atoms=%s, parsed_whitespace_atoms=%s, rdkit_fallback_used=%s, rdkit_fallback_atom_count=%s, rdkit_error=%s)",
            output_path,
            receptor_path,
            ligand_diagnostics.get("declared_atom_count"),
            ligand_diagnostics.get("considered_atom_lines"),
            ligand_diagnostics.get("parsed_fixed_width_atoms"),
            ligand_diagnostics.get("parsed_whitespace_atoms"),
            ligand_diagnostics.get("rdkit_fallback_used"),
            ligand_diagnostics.get("rdkit_fallback_atom_count"),
            ligand_diagnostics.get("rdkit_error"),
        )
    return output_path


def _prune_complex_cache(cache_dir: Path, max_files: int = 10) -> None:
    if max_files < 1 or not cache_dir.exists():
        return
    try:
        candidates = [
            p
            for p in cache_dir.glob("*_complex_lig_*.pdb")
            if p.is_file()
        ]
        if len(candidates) <= max_files:
            return
        candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        for stale in candidates[max_files:]:
            try:
                stale.unlink()
            except Exception:
                continue
    except Exception:
        return


def _pdb_contains_hetatm(path: Path) -> bool:
    try:
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith("HETATM"):
                    return True
    except Exception:
        return False
    return False
