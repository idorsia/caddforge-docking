"""Build protein-ligand complexes from gnina flexible docking outputs."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class PDBAtom:
    """Minimal PDB atom record used for coordinate replacement."""

    record: str
    name: str
    altloc: str
    resname: str
    chain: str
    resseq: str
    icode: str
    x: float
    y: float
    z: float
    occupancy: str
    bfactor: str
    element: str
    charge: str

    @property
    def residue_locator(self) -> tuple[str, str, str]:
        return (self.chain, self.resseq, self.icode)

    @property
    def atom_key(self) -> str:
        return self.name.strip()

    @property
    def is_hydrogen(self) -> bool:
        element = self.element.strip().upper()
        name = self.name.strip().upper()
        return (
            element == "H"
            or name.startswith("H")
            or (len(name) > 1 and name[0].isdigit() and name[1] == "H")
        )

    def with_coords(self, x: float, y: float, z: float) -> "PDBAtom":
        """Return this atom with updated coordinates."""
        return replace(self, x=x, y=y, z=z)

    def to_pdb_line(self, serial: int, *, record: str | None = None) -> str:
        """Format as a PDB ATOM/HETATM line with a fresh serial."""
        atom_record = (record or self.record or "ATOM").ljust(6)[:6]
        atom_name = self.name[:4].rjust(4)
        altloc = (self.altloc or " ")[:1]
        resname = self.resname[:3].rjust(3)
        chain = (self.chain or " ")[:1]
        resseq = self.resseq[:4].rjust(4)
        icode = (self.icode or " ")[:1]
        occupancy = (self.occupancy or "  1.00")[:6].rjust(6)
        bfactor = (self.bfactor or " 20.00")[:6].rjust(6)
        element = (self.element or _infer_element(self.name))[:2].rjust(2)
        charge = (self.charge or "")[:2].rjust(2)
        return (
            f"{atom_record}{serial:>5} {atom_name}{altloc}{resname} {chain}{resseq}{icode}   "
            f"{self.x:>8.3f}{self.y:>8.3f}{self.z:>8.3f}{occupancy}{bfactor}          {element}{charge}"
        )


@dataclass(frozen=True)
class PDBBond:
    """Ligand bond record used for PDB CONECT output."""

    atom_index_a: int
    atom_index_b: int
    order: int


@dataclass(frozen=True)
class LigandPose:
    """Repaired ligand pose used for all flexible-complex ligand artifacts."""

    atoms: list[PDBAtom]
    bonds: list[PDBBond]
    mol: Any
    hydrogens_from_input: int
    hydrogens_in_output: int


@dataclass(frozen=True)
class _Point:
    x: float
    y: float
    z: float


def build_flexible_complexes(
    *,
    receptor_path: Path,
    ligand_template_path: Path,
    pose_path: Path,
    flex_pose_path: Path,
    output_dir: Path,
    output_stem: str,
    ligand_name: str,
    ligand_resname: str,
) -> list[dict[str, Any]]:
    """Build one full receptor-ligand PDB complex for each gnina pose.

    The reference receptor and input ligand are authoritative for hydrogen
    presence and protonation. No protein hydrogenation tool is invoked.
    """
    _validate_complex_inputs(receptor_path, pose_path)

    receptor_atoms = parse_pdb_atoms(receptor_path)
    flex_models = parse_flex_models(flex_pose_path)
    pose_records = read_sdf_records(pose_path)
    if not flex_models:
        raise ValueError(f"No MODEL/ATOM records found in flexible receptor output: {flex_pose_path}")
    if len(flex_models) != len(pose_records):
        raise ValueError(
            "Cannot build flexible complexes because gnina pose and flex model counts differ "
            f"({len(pose_records)} pose record(s), {len(flex_models)} flex model(s))."
        )

    heavy_sets = {
        frozenset((atom.residue_locator, atom.resname, atom.atom_key)
                  for atom in model if not atom.is_hydrogen)
        for model in flex_models
    }
    if len(heavy_sets) != 1:
        raise ValueError("Flexible heavy atom identities differ across poses")
    protein_models = [apply_flex_model(receptor_atoms, flex_model) for flex_model in flex_models]
    return _build_complex_rows(
        ligand_template_path=ligand_template_path,
        pose_path=pose_path,
        pose_records=pose_records,
        protein_models=protein_models,
        flex_pose_path=flex_pose_path,
        output_dir=output_dir,
        output_stem=output_stem,
        ligand_name=ligand_name,
        ligand_resname=ligand_resname,
    )


def build_rigid_complexes(
    *,
    receptor_path: Path,
    ligand_template_path: Path,
    pose_path: Path,
    output_dir: Path,
    output_stem: str,
    ligand_name: str,
    ligand_resname: str,
) -> list[dict[str, Any]]:
    """Build full receptor-ligand complexes when gnina emitted no flexible receptor models.

    The returned rows intentionally use the same schema as :func:`build_flexible_complexes`.
    ``flex_pose_file`` is empty, while receptor coordinates and hydrogenation are copied directly
    from ``receptor_path``. Ligand chemistry and hydrogenation remain template-authoritative.
    """
    _validate_complex_inputs(receptor_path, pose_path)
    receptor_atoms = parse_pdb_atoms(receptor_path)
    pose_records = read_sdf_records(pose_path)
    if not pose_records:
        raise ValueError(f"No ligand pose records found in gnina output: {pose_path}")
    return _build_complex_rows(
        ligand_template_path=ligand_template_path,
        pose_path=pose_path,
        pose_records=pose_records,
        protein_models=[receptor_atoms for _record in pose_records],
        flex_pose_path=None,
        output_dir=output_dir,
        output_stem=output_stem,
        ligand_name=ligand_name,
        ligand_resname=ligand_resname,
    )


def _build_complex_rows(
    *,
    ligand_template_path: Path,
    pose_path: Path,
    pose_records: list[str],
    protein_models: list[list[PDBAtom]],
    flex_pose_path: Path | None,
    output_dir: Path,
    output_stem: str,
    ligand_name: str,
    ligand_resname: str,
) -> list[dict[str, Any]]:
    if len(protein_models) != len(pose_records):
        raise ValueError(
            "Cannot build gnina complexes because protein and ligand pose counts differ "
            f"({len(protein_models)} protein model(s), {len(pose_records)} pose record(s))."
        )
    ligand_template = read_first_ligand_template(ligand_template_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    for pose_index, (pose_record, protein_atoms) in enumerate(
        zip(pose_records, protein_models),
        start=1,
    ):
        pose_properties = _extract_sdf_properties(pose_record)
        complex_path = output_dir / f"{output_stem}_pose_{pose_index:04d}_complex.pdb"
        protein_path = output_dir / f"{output_stem}_pose_{pose_index:04d}_protein.pdb"
        ligand_pose_path = output_dir / f"{output_stem}_pose_{pose_index:04d}_ligand.sdf"
        ligand_pose = ligand_record_to_pose(
            pose_record=pose_record,
            template_record=ligand_template,
            ligand_resname=ligand_resname,
        )
        write_complex_pdb(protein_atoms, ligand_pose.atoms, ligand_pose.bonds, complex_path)
        write_protein_pdb(protein_atoms, protein_path)
        write_ligand_sdf(ligand_pose.mol, ligand_pose.atoms, ligand_pose_path)
        rows.append(
            {
                "ligand": ligand_name,
                "pose_rank": pose_index,
                "pose_file": str(pose_path),
                "flex_pose_file": str(flex_pose_path) if flex_pose_path is not None else "",
                "complex_file": str(complex_path),
                "protein_file": str(protein_path),
                "ligand_pose_file": str(ligand_pose_path),
                "minimizedAffinity": pose_properties.get("minimizedAffinity", ""),
                "CNNscore": pose_properties.get("CNNscore", ""),
                "CNNaffinity": pose_properties.get("CNNaffinity", ""),
                "CNN_VS": pose_properties.get("CNN_VS", ""),
                "CNNaffinity_variance": pose_properties.get("CNNaffinity_variance", ""),
                "protein_hydrogens_from_reference": count_hydrogens(protein_atoms),
                "ligand_hydrogens_from_input": ligand_pose.hydrogens_from_input,
                "ligand_hydrogens_in_complex": ligand_pose.hydrogens_in_output,
                "status": "completed",
                "message": "",
            }
        )
    return rows


def _validate_complex_inputs(receptor_path: Path, pose_path: Path) -> None:
    if receptor_path.suffix.lower() != ".pdb":
        raise ValueError(
            "Complex building requires receptor_path to be a .pdb file so receptor "
            "hydrogen/protonation states can be preserved from the input structure."
        )
    if pose_path.suffix.lower() != ".sdf":
        raise ValueError("Complex building requires gnina output_format='sdf'.")


def parse_pdb_atoms(path: Path) -> list[PDBAtom]:
    """Parse ATOM/HETATM records from a PDB file."""
    atoms: list[PDBAtom] = []
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for raw in handle:
            atom = _parse_pdb_atom_line(raw)
            if atom is not None:
                atoms.append(atom)
    if not atoms:
        raise ValueError(f"No ATOM/HETATM records found in PDB file: {path}")
    return atoms


def parse_flex_models(path: Path) -> list[list[PDBAtom]]:
    """Parse flex output grouping repeated MODEL numbers into one pose model."""
    models: list[list[PDBAtom]] = []
    current: list[PDBAtom] = []
    model_number = 0
    block_atoms = 0
    closed = False
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            if raw.startswith("MODEL"):
                parts = raw.strip().split()
                if len(parts) != 2 or not parts[1].isdigit():
                    raise ValueError("Missing flexible MODEL identity")
                if not model_number and current:
                    raise ValueError("Mixed numbered and unnumbered flexible atoms")
                if model_number and not block_atoms:
                    raise ValueError("Empty flexible MODEL")
                number = int(parts[1])
                if not number or number not in (model_number, model_number + 1):
                    raise ValueError("Flexible MODEL numbers must follow one-based pose order")
                if model_number and number != model_number:
                    models.append(current)
                    current = []
                model_number = number
                block_atoms = 0
                closed = False
                continue
            if raw.startswith("ENDMDL"):
                closed = True
                continue
            atom = _parse_pdb_atom_line(raw)
            if atom is not None:
                if closed:
                    raise ValueError("Flexible atom outside MODEL")
                current.append(atom)
                block_atoms += 1
    if model_number and not block_atoms:
        raise ValueError("Empty flexible MODEL")
    if current:
        models.append(current)
    return models


def apply_flex_model(reference_atoms: list[PDBAtom], flex_atoms: list[PDBAtom]) -> list[PDBAtom]:
    """Apply one gnina flex model to reference receptor atoms."""
    reference_by_residue: dict[tuple[str, str, str], list[PDBAtom]] = {}
    for atom in reference_atoms:
        reference_by_residue.setdefault(atom.residue_locator, []).append(atom)

    flex_by_residue: dict[tuple[str, str, str], dict[str, PDBAtom]] = {}
    for atom in flex_atoms:
        residue = flex_by_residue.setdefault(atom.residue_locator, {})
        if atom.atom_key in residue:
            raise ValueError(f"Duplicate flexible atom {atom.atom_key}")
        residue[atom.atom_key] = atom

    missing = sorted(locator for locator in flex_by_residue if locator not in reference_by_residue)
    if missing:
        formatted = ", ".join(_format_locator(locator) for locator in missing)
        raise ValueError(f"Flexible residue(s) not found in receptor reference PDB: {formatted}")

    for locator, residue in flex_by_residue.items():
        heavy = [atom for atom in residue.values() if not atom.is_hydrogen]
        if not heavy:
            raise ValueError("Missing heavy atoms in flexible residue")
        for atom in heavy:
            matches = [ref for ref in reference_by_residue[locator] if ref.atom_key == atom.atom_key]
            if len(matches) != 1 or matches[0].resname != atom.resname:
                raise ValueError(f"Unmatched or ambiguous flexible heavy atom {atom.atom_key}")

    output: list[PDBAtom] = []
    for atom in reference_atoms:
        flex_residue = flex_by_residue.get(atom.residue_locator)
        if flex_residue is None:
            output.append(atom)
            continue
        flex_atom = flex_residue.get(atom.atom_key)
        if flex_atom is not None:
            output.append(atom.with_coords(flex_atom.x, flex_atom.y, flex_atom.z))
            continue
        if atom.is_hydrogen:
            parent = _nearest_heavy_atom(atom, reference_by_residue[atom.residue_locator])
            if parent is not None and parent.atom_key in flex_residue:
                flex_parent = flex_residue[parent.atom_key]
                anchors = _protein_pose_anchor_pairs(
                    parent=parent,
                    hydrogen=atom,
                    residue_atoms=reference_by_residue[atom.residue_locator],
                    flex_residue=flex_residue,
                )
                x, y, z = _place_hydrogen_from_reference(atom, parent, flex_parent, anchors)
                output.append(atom.with_coords(x, y, z))
                continue
        output.append(atom)
    return output


def read_sdf_records(path: Path) -> list[str]:
    """Read SDF records, tolerating stray separators inside property blocks."""
    text = path.read_text(encoding="utf-8", errors="ignore")
    records: list[str] = []
    current: str | None = None
    for chunk in text.split("$$$$"):
        stripped = chunk.strip()
        if not stripped:
            continue
        if _has_sdf_molblock(stripped):
            if current is not None:
                records.append(current.rstrip() + "\n$$$$\n")
            current = stripped
            continue
        if current is None:
            current = stripped
        else:
            current = f"{current.rstrip()}\n{stripped}"
    if current is not None:
        records.append(current.rstrip() + "\n$$$$\n")
    return records


def read_first_ligand_template(path: Path) -> str:
    """Read the first ligand input record used as hydrogen/protonation template."""
    if path.suffix.lower() in {".sdf", ".sd"}:
        records = read_sdf_records(path)
        if not records:
            raise ValueError(f"No SDF records found in ligand template: {path}")
        return records[0]
    return path.read_text(encoding="utf-8", errors="ignore")


def ligand_record_to_pdb_atoms(
    *,
    pose_record: str,
    template_record: str,
    ligand_resname: str,
) -> tuple[list[PDBAtom], list[PDBBond], int, int]:
    """Convert a gnina SDF pose into PDB atoms and bonds using the input ligand as template."""
    ligand_pose = ligand_record_to_pose(
        pose_record=pose_record,
        template_record=template_record,
        ligand_resname=ligand_resname,
    )
    return (
        ligand_pose.atoms,
        ligand_pose.bonds,
        ligand_pose.hydrogens_from_input,
        ligand_pose.hydrogens_in_output,
    )


def ligand_record_to_pose(
    *,
    pose_record: str,
    template_record: str,
    ligand_resname: str,
) -> LigandPose:
    """Build the repaired ligand pose shared by PDB and SDF flexible artifacts."""
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Chem import AllChem  # type: ignore
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError("RDKit is required to build gnina flexible complex PDBs.") from exc

    pose_mol = _mol_from_record(pose_record, Chem)
    template_mol = _mol_from_record(template_record, Chem)
    ligand_h_before = _rdkit_hydrogen_count(template_mol)

    ligand_mol = _repair_pose_from_template(
        pose_mol=pose_mol,
        template_mol=template_mol,
        Chem=Chem,
        AllChem=AllChem,
    )

    if ligand_mol.GetNumConformers() == 0:
        raise ValueError("Ligand pose has no 3D conformer coordinates.")
    conformer = ligand_mol.GetConformer()
    atoms: list[PDBAtom] = []
    for index, atom in enumerate(ligand_mol.GetAtoms()):
        pos = conformer.GetAtomPosition(index)
        symbol = atom.GetSymbol().upper()
        atom_name = f"{symbol}{index + 1}"
        atoms.append(
            PDBAtom(
                record="HETATM",
                name=atom_name[:4],
                altloc=" ",
                resname=ligand_resname[:3],
                chain="L",
                resseq="1",
                icode=" ",
                x=float(pos.x),
                y=float(pos.y),
                z=float(pos.z),
                occupancy="  1.00",
                bfactor=" 20.00",
                element=symbol,
                charge=_pdb_formal_charge(atom.GetFormalCharge()),
            )
        )
    return LigandPose(
        atoms=atoms,
        bonds=_pdb_bonds_from_mol(ligand_mol, Chem),
        mol=ligand_mol,
        hydrogens_from_input=ligand_h_before,
        hydrogens_in_output=_rdkit_hydrogen_count(ligand_mol),
    )


def write_complex_pdb(
    protein_atoms: list[PDBAtom],
    ligand_atoms: list[PDBAtom],
    ligand_bonds: list[PDBBond],
    path: Path,
) -> None:
    """Write a combined protein-ligand complex PDB."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    serial = 1
    for atom in protein_atoms:
        lines.append(atom.to_pdb_line(serial))
        serial += 1
    if ligand_atoms:
        lines.append("TER")
    ligand_serial_by_index: dict[int, int] = {}
    for index, atom in enumerate(ligand_atoms):
        ligand_serial_by_index[index] = serial
        lines.append(atom.to_pdb_line(serial, record="HETATM"))
        serial += 1
    lines.extend(_format_ligand_conect_lines(ligand_bonds, ligand_serial_by_index))
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_protein_pdb(protein_atoms: list[PDBAtom], path: Path) -> None:
    """Write the protein/receptor section used in a flexible complex PDB."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [atom.to_pdb_line(serial) for serial, atom in enumerate(protein_atoms, start=1)]
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_ligand_sdf(ligand_mol: Any, ligand_atoms: list[PDBAtom], path: Path) -> None:
    """Write the ligand section used in a flexible complex PDB as a single-record SDF."""
    try:
        from rdkit import Chem  # type: ignore
    except Exception as exc:  # noqa: BLE001
        raise RuntimeError("RDKit is required to write gnina flexible ligand SDFs.") from exc

    path.parent.mkdir(parents=True, exist_ok=True)
    output_mol = Chem.Mol(ligand_mol)
    try:
        Chem.Kekulize(output_mol, clearAromaticFlags=True)
    except Exception:
        output_mol = Chem.Mol(ligand_mol)

    if output_mol.GetNumConformers() == 0:
        raise ValueError("Cannot write ligand SDF because the ligand pose has no 3D conformer.")
    if output_mol.GetNumAtoms() != len(ligand_atoms):
        raise ValueError("Cannot write ligand SDF because ligand atom counts are inconsistent.")

    conformer = output_mol.GetConformer()
    for index, atom in enumerate(ligand_atoms):
        conformer.SetAtomPosition(
            index,
            (
                _pdb_output_coord(atom.x),
                _pdb_output_coord(atom.y),
                _pdb_output_coord(atom.z),
            ),
        )

    writer = Chem.SDWriter(str(path))
    try:
        writer.write(output_mol)
    finally:
        writer.close()


def _format_ligand_conect_lines(
    ligand_bonds: list[PDBBond],
    ligand_serial_by_index: dict[int, int],
) -> list[str]:
    targets_by_source: dict[int, list[int]] = {}
    for bond in ligand_bonds:
        source = ligand_serial_by_index.get(bond.atom_index_a)
        target = ligand_serial_by_index.get(bond.atom_index_b)
        if source is None or target is None:
            continue
        repetitions = max(1, min(3, int(bond.order)))
        targets_by_source.setdefault(source, []).extend([target] * repetitions)

    lines: list[str] = []
    for source in sorted(targets_by_source):
        targets = targets_by_source[source]
        for start in range(0, len(targets), 4):
            chunk = targets[start:start + 4]
            lines.append(f"CONECT{source:>5}" + "".join(f"{target:>5}" for target in chunk))
    return lines


def write_manifest(path: Path, rows: list[dict[str, Any]]) -> None:
    """Write the flexible complex manifest."""
    fieldnames = [
        "ligand",
        "pose_rank",
        "pose_file",
        "flex_pose_file",
        "complex_file",
        "protein_file",
        "ligand_pose_file",
        "minimizedAffinity",
        "CNNscore",
        "CNNaffinity",
        "CNN_VS",
        "CNNaffinity_variance",
        "protein_hydrogens_from_reference",
        "ligand_hydrogens_from_input",
        "ligand_hydrogens_in_complex",
        "status",
        "message",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def count_hydrogens(atoms: list[PDBAtom]) -> int:
    """Count PDB hydrogens in atom records."""
    return sum(1 for atom in atoms if atom.is_hydrogen)


def _parse_pdb_atom_line(raw: str) -> PDBAtom | None:
    if not (raw.startswith("ATOM") or raw.startswith("HETATM")):
        return None
    line = raw.rstrip("\n").ljust(80)
    try:
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except ValueError as exc:
        raise ValueError(f"Invalid PDB coordinates in line: {raw.rstrip()}") from exc
    return PDBAtom(
        record=line[:6].strip() or "ATOM",
        name=line[12:16],
        altloc=line[16:17],
        resname=line[17:20].strip(),
        chain=line[21:22],
        resseq=line[22:26],
        icode=line[26:27],
        x=x,
        y=y,
        z=z,
        occupancy=line[54:60],
        bfactor=line[60:66],
        element=(line[76:78].strip() or _infer_element(line[12:16])),
        charge=line[78:80].strip(),
    )


def _nearest_heavy_atom(hydrogen: PDBAtom, residue_atoms: list[PDBAtom]) -> PDBAtom | None:
    heavy_atoms = [atom for atom in residue_atoms if not atom.is_hydrogen]
    if not heavy_atoms:
        return None
    return min(
        heavy_atoms,
        key=lambda atom: (atom.x - hydrogen.x) ** 2 + (atom.y - hydrogen.y) ** 2 + (atom.z - hydrogen.z) ** 2,
    )


def _place_hydrogen_from_reference(
    hydrogen: Any,
    reference_parent: Any,
    pose_parent: Any,
    anchors: list[tuple[Any, Any]],
) -> tuple[float, float, float]:
    reference_origin = _xyz(reference_parent)
    pose_origin = _xyz(pose_parent)
    hydrogen_offset = _vec_sub(_xyz(hydrogen), reference_origin)

    if len(anchors) >= 2:
        reference_frame = _frame(reference_parent, anchors[0][0], anchors[1][0])
        pose_frame = _frame(pose_parent, anchors[0][1], anchors[1][1])
        if reference_frame is not None and pose_frame is not None:
            local = (
                _dot(hydrogen_offset, reference_frame[0]),
                _dot(hydrogen_offset, reference_frame[1]),
                _dot(hydrogen_offset, reference_frame[2]),
            )
            transformed = _vec_add(
                _vec_add(_vec_scale(pose_frame[0], local[0]), _vec_scale(pose_frame[1], local[1])),
                _vec_scale(pose_frame[2], local[2]),
            )
            return _vec_add(pose_origin, transformed)

    if anchors:
        reference_axis = _vec_sub(_xyz(anchors[0][0]), reference_origin)
        pose_axis = _vec_sub(_xyz(anchors[0][1]), pose_origin)
        return _vec_add(pose_origin, _rotate_between(reference_axis, pose_axis, hydrogen_offset))

    return _vec_add(pose_origin, hydrogen_offset)


def _protein_pose_anchor_pairs(
    *,
    parent: PDBAtom,
    hydrogen: PDBAtom,
    residue_atoms: list[PDBAtom],
    flex_residue: dict[str, PDBAtom],
) -> list[tuple[PDBAtom, PDBAtom]]:
    anchors: list[tuple[PDBAtom, PDBAtom]] = []
    for anchor in _nearby_heavy_atoms(parent, residue_atoms):
        if anchor.atom_key == parent.atom_key or anchor.atom_key == hydrogen.atom_key:
            continue
        pose_anchor = flex_residue.get(anchor.atom_key, anchor)
        anchors.append((anchor, pose_anchor))
    return anchors


def _nearby_heavy_atoms(parent: PDBAtom, atoms: list[PDBAtom]) -> list[PDBAtom]:
    heavy_atoms = [
        atom
        for atom in atoms
        if not atom.is_hydrogen
        and atom.atom_key != parent.atom_key
        and 0.1 < _distance(_atom_xyz(parent), _atom_xyz(atom)) <= 2.15
    ]
    return sorted(heavy_atoms, key=lambda atom: _distance(_atom_xyz(parent), _atom_xyz(atom)))


def _frame(origin_atom: Any, anchor1_atom: Any, anchor2_atom: Any) -> tuple[
    tuple[float, float, float],
    tuple[float, float, float],
    tuple[float, float, float],
] | None:
    origin = _xyz(origin_atom)
    x_axis = _normalize(_vec_sub(_xyz(anchor1_atom), origin))
    if x_axis is None:
        return None
    second = _vec_sub(_xyz(anchor2_atom), origin)
    z_axis = _normalize(_cross(x_axis, second))
    if z_axis is None:
        return None
    y_axis = _normalize(_cross(z_axis, x_axis))
    if y_axis is None:
        return None
    return x_axis, y_axis, z_axis


def _rotate_between(
    from_vector: tuple[float, float, float],
    to_vector: tuple[float, float, float],
    vector: tuple[float, float, float],
) -> tuple[float, float, float]:
    start = _normalize(from_vector)
    end = _normalize(to_vector)
    if start is None or end is None:
        return vector
    cosine = max(-1.0, min(1.0, _dot(start, end)))
    if cosine > 0.999999:
        return vector
    if cosine < -0.999999:
        axis = _normalize(_cross(start, (1.0, 0.0, 0.0))) or _normalize(_cross(start, (0.0, 1.0, 0.0)))
        if axis is None:
            return vector
        return _rotate_around_axis(vector, axis, math.pi)
    axis_raw = _cross(start, end)
    sine = _norm(axis_raw)
    axis = _vec_scale(axis_raw, 1.0 / sine)
    return _rotate_around_axis(vector, axis, math.atan2(sine, cosine))


def _rotate_around_axis(
    vector: tuple[float, float, float],
    axis: tuple[float, float, float],
    angle: float,
) -> tuple[float, float, float]:
    cosine = math.cos(angle)
    sine = math.sin(angle)
    return _vec_add(
        _vec_add(_vec_scale(vector, cosine), _vec_scale(_cross(axis, vector), sine)),
        _vec_scale(axis, _dot(axis, vector) * (1.0 - cosine)),
    )


def _conformer_point(mol, atom_index: int) -> _Point:
    position = mol.GetConformer().GetAtomPosition(int(atom_index))
    return _Point(float(position.x), float(position.y), float(position.z))


def _atom_xyz(atom: PDBAtom) -> tuple[float, float, float]:
    return (atom.x, atom.y, atom.z)


def _point_xyz(point: Any) -> tuple[float, float, float]:
    return (float(point.x), float(point.y), float(point.z))


def _xyz(point: Any) -> tuple[float, float, float]:
    return (float(point.x), float(point.y), float(point.z))


def _distance(first: tuple[float, float, float], second: tuple[float, float, float]) -> float:
    return _norm(_vec_sub(first, second))


def _vec_add(first: tuple[float, float, float], second: tuple[float, float, float]) -> tuple[float, float, float]:
    return (first[0] + second[0], first[1] + second[1], first[2] + second[2])


def _vec_sub(first: tuple[float, float, float], second: tuple[float, float, float]) -> tuple[float, float, float]:
    return (first[0] - second[0], first[1] - second[1], first[2] - second[2])


def _vec_scale(vector: tuple[float, float, float], scalar: float) -> tuple[float, float, float]:
    return (vector[0] * scalar, vector[1] * scalar, vector[2] * scalar)


def _dot(first: tuple[float, float, float], second: tuple[float, float, float]) -> float:
    return first[0] * second[0] + first[1] * second[1] + first[2] * second[2]


def _cross(first: tuple[float, float, float], second: tuple[float, float, float]) -> tuple[float, float, float]:
    return (
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    )


def _norm(vector: tuple[float, float, float]) -> float:
    return math.sqrt(_dot(vector, vector))


def _normalize(vector: tuple[float, float, float]) -> tuple[float, float, float] | None:
    norm = _norm(vector)
    if norm < 1.0e-8:
        return None
    return _vec_scale(vector, 1.0 / norm)


def _infer_element(atom_name: str) -> str:
    stripped = atom_name.strip()
    if not stripped:
        return ""
    if stripped[0].isdigit() and len(stripped) > 1:
        stripped = stripped[1:]
    return stripped[0].upper()


def _format_locator(locator: tuple[str, str, str]) -> str:
    chain, resseq, icode = locator
    return f"{chain.strip() or '_'}:{resseq.strip()}{icode.strip()}"


def _pdb_output_coord(value: float) -> float:
    return float(f"{value:.3f}")


def _mol_from_record(record: str, Chem):
    if "$$$$" in record or "M  END" in record:
        molblock = _sdf_molblock(record)
        mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
    else:
        mol = Chem.MolFromPDBBlock(record, sanitize=False, removeHs=False)
    if mol is None:
        raise ValueError("Failed to parse ligand record with RDKit.")
    _sanitize_mol(mol, Chem)
    return mol


def _has_sdf_molblock(record: str) -> bool:
    lines = record.splitlines()
    return any(line.strip() == "M  END" for line in lines)


def _sdf_molblock(record: str) -> str:
    lines: list[str] = []
    for line in record.splitlines():
        if line.strip() == "$$$$" or line.lstrip().startswith(">"):
            break
        lines.append(line)
    return "\n".join(lines)


def _extract_sdf_properties(record: str) -> dict[str, str]:
    properties: dict[str, str] = {}
    current_key: str | None = None
    value_lines: list[str] = []
    for line in record.splitlines():
        stripped = line.strip()
        if stripped == "$$$$":
            continue
        if stripped.startswith(">"):
            if current_key is not None:
                properties[current_key] = "\n".join(value_lines).strip()
            current_key = _sdf_property_name(stripped)
            value_lines = []
            continue
        if current_key is not None:
            value_lines.append(line)
    if current_key is not None:
        properties[current_key] = "\n".join(value_lines).strip()
    return properties


def _sdf_property_name(header: str) -> str:
    if "<" in header and ">" in header:
        return header.split("<", 1)[1].split(">", 1)[0].strip()
    return header.lstrip(">").strip()


def _sanitize_mol(mol, Chem) -> None:
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        mol.UpdatePropertyCache(strict=False)


def _repair_pose_from_template(*, pose_mol, template_mol, Chem, AllChem):
    pose_heavy = Chem.RemoveHs(pose_mol, sanitize=False)
    template_heavy = Chem.RemoveHs(template_mol, sanitize=False)
    heavy_map = _match_heavy_atoms_by_graph(template_heavy, pose_heavy, Chem)
    return _copy_template_with_pose_coordinates(
        template_mol=template_mol,
        pose_mol=pose_mol,
        template_to_pose_heavy=heavy_map,
        Chem=Chem,
        AllChem=AllChem,
    )


def _match_heavy_atoms_by_graph(template_heavy, pose_heavy, Chem) -> dict[int, int]:
    if template_heavy.GetNumAtoms() != pose_heavy.GetNumAtoms():
        raise ValueError(
            "Cannot transfer ligand hydrogens because template and pose heavy atom counts differ "
            f"({template_heavy.GetNumAtoms()} template atom(s), {pose_heavy.GetNumAtoms()} pose atom(s))."
        )
    template_elements = sorted(atom.GetAtomicNum() for atom in template_heavy.GetAtoms())
    pose_elements = sorted(atom.GetAtomicNum() for atom in pose_heavy.GetAtoms())
    if template_elements != pose_elements:
        raise ValueError("Cannot transfer ligand hydrogens because template and pose elements differ.")

    direct_match = template_heavy.GetSubstructMatch(pose_heavy)
    if len(direct_match) == pose_heavy.GetNumAtoms():
        return {template_idx: pose_idx for pose_idx, template_idx in enumerate(direct_match)}

    from rdkit.Chem import rdFMCS  # type: ignore

    mcs = rdFMCS.FindMCS(
        [template_heavy, pose_heavy],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=5,
    )
    if mcs.canceled or mcs.numAtoms != template_heavy.GetNumAtoms():
        raise ValueError("Cannot transfer ligand hydrogens because no full heavy-atom graph match was found.")
    pattern = Chem.MolFromSmarts(mcs.smartsString)
    if pattern is None:
        raise ValueError("Cannot transfer ligand hydrogens because the heavy-atom match pattern is invalid.")
    Chem.FastFindRings(template_heavy)
    Chem.FastFindRings(pose_heavy)
    template_match = template_heavy.GetSubstructMatch(pattern)
    pose_match = pose_heavy.GetSubstructMatch(pattern)
    if len(template_match) == template_heavy.GetNumAtoms() and len(pose_match) == pose_heavy.GetNumAtoms():
        return dict(zip(template_match, pose_match))
    topology_match = _match_heavy_atoms_by_topology(template_heavy, pose_heavy)
    if topology_match is not None:
        return topology_match
    raise ValueError("Cannot transfer ligand hydrogens because no full heavy-atom graph match was found.")


def _match_heavy_atoms_by_topology(template_heavy, pose_heavy) -> dict[int, int] | None:
    atom_count = template_heavy.GetNumAtoms()
    template_adj = _rdkit_adjacency(template_heavy)
    pose_adj = _rdkit_adjacency(pose_heavy)
    candidates_by_template = {
        atom.GetIdx(): [
            pose_atom.GetIdx()
            for pose_atom in pose_heavy.GetAtoms()
            if pose_atom.GetAtomicNum() == atom.GetAtomicNum()
            and len(pose_adj[pose_atom.GetIdx()]) == len(template_adj[atom.GetIdx()])
        ]
        for atom in template_heavy.GetAtoms()
    }
    if any(not candidates for candidates in candidates_by_template.values()):
        return None

    template_order = sorted(
        range(atom_count),
        key=lambda atom_idx: (len(candidates_by_template[atom_idx]), -len(template_adj[atom_idx])),
    )
    mapping: dict[int, int] = {}
    used_pose_atoms: set[int] = set()

    def search(position: int) -> bool:
        if position == atom_count:
            return _is_full_topology_match(mapping, template_adj, pose_adj)
        template_idx = template_order[position]
        for pose_idx in candidates_by_template[template_idx]:
            if pose_idx in used_pose_atoms:
                continue
            if any(
                (neighbor in mapping) and (mapping[neighbor] not in pose_adj[pose_idx])
                for neighbor in template_adj[template_idx]
            ):
                continue
            mapping[template_idx] = pose_idx
            used_pose_atoms.add(pose_idx)
            if search(position + 1):
                return True
            used_pose_atoms.remove(pose_idx)
            del mapping[template_idx]
        return False

    return dict(mapping) if search(0) else None


def _rdkit_adjacency(mol) -> dict[int, set[int]]:
    adjacency = {atom.GetIdx(): set() for atom in mol.GetAtoms()}
    for bond in mol.GetBonds():
        begin = int(bond.GetBeginAtomIdx())
        end = int(bond.GetEndAtomIdx())
        adjacency[begin].add(end)
        adjacency[end].add(begin)
    return adjacency


def _is_full_topology_match(
    mapping: dict[int, int],
    template_adj: dict[int, set[int]],
    pose_adj: dict[int, set[int]],
) -> bool:
    for template_idx, template_neighbors in template_adj.items():
        pose_idx = mapping[template_idx]
        mapped_neighbors = {mapping[neighbor] for neighbor in template_neighbors}
        if mapped_neighbors != pose_adj[pose_idx]:
            return False
    return True


def _copy_template_with_pose_coordinates(
    *,
    template_mol,
    pose_mol,
    template_to_pose_heavy: dict[int, int],
    Chem,
    AllChem,
):
    if template_mol.GetNumConformers() == 0 or pose_mol.GetNumConformers() == 0:
        raise ValueError("Cannot transfer ligand hydrogens because ligand template or pose has no 3D conformer.")

    ligand_mol = Chem.Mol(template_mol)
    pose_conf = pose_mol.GetConformer()
    output_conf = ligand_mol.GetConformer()
    template_atom_for_heavy_index = [
        atom.GetIdx()
        for atom in template_mol.GetAtoms()
        if atom.GetAtomicNum() != 1
    ]
    pose_atom_for_heavy_index = [
        atom.GetIdx()
        for atom in pose_mol.GetAtoms()
        if atom.GetAtomicNum() != 1
    ]
    if len(pose_atom_for_heavy_index) != len(template_to_pose_heavy):
        raise ValueError("Cannot transfer ligand hydrogens because pose heavy-atom indexing is inconsistent.")

    template_to_pose_atom: dict[int, int] = {}
    pose_coords_by_template_atom: dict[int, tuple[float, float, float]] = {}
    for template_heavy_idx, pose_heavy_idx in template_to_pose_heavy.items():
        template_idx = template_atom_for_heavy_index[template_heavy_idx]
        pose_idx = pose_atom_for_heavy_index[pose_heavy_idx]
        pose_pos = pose_conf.GetAtomPosition(pose_idx)
        output_conf.SetAtomPosition(template_idx, pose_pos)
        template_to_pose_atom[template_idx] = pose_idx
        pose_coords_by_template_atom[template_idx] = _point_xyz(pose_pos)

    _place_ligand_hydrogens_by_local_frames(
        ligand_mol=ligand_mol,
        template_mol=template_mol,
        pose_mol=pose_mol,
        template_to_pose_atom=template_to_pose_atom,
    )
    _minimize_ligand_hydrogens(
        ligand_mol=ligand_mol,
        pose_coords_by_template_atom=pose_coords_by_template_atom,
        AllChem=AllChem,
    )

    _sanitize_mol(ligand_mol, Chem)
    return ligand_mol


def _place_ligand_hydrogens_by_local_frames(
    *,
    ligand_mol,
    template_mol,
    pose_mol,
    template_to_pose_atom: dict[int, int],
):
    for atom in ligand_mol.GetAtoms():
        if atom.GetAtomicNum() != 1:
            continue
        parent = _bonded_heavy_neighbor(atom)
        if parent is None or parent.GetIdx() not in template_to_pose_atom:
            continue
        anchors: list[tuple[Any, Any]] = []
        for neighbor in parent.GetNeighbors():
            if neighbor.GetAtomicNum() == 1 or neighbor.GetIdx() not in template_to_pose_atom:
                continue
            anchors.append(
                (
                    _conformer_point(template_mol, neighbor.GetIdx()),
                    _conformer_point(pose_mol, template_to_pose_atom[neighbor.GetIdx()]),
                )
            )
        template_parent = _conformer_point(template_mol, parent.GetIdx())
        pose_parent = _conformer_point(pose_mol, template_to_pose_atom[parent.GetIdx()])
        template_hydrogen = _conformer_point(template_mol, atom.GetIdx())
        x, y, z = _place_hydrogen_from_reference(template_hydrogen, template_parent, pose_parent, anchors)
        ligand_mol.GetConformer().SetAtomPosition(atom.GetIdx(), (x, y, z))


def _minimize_ligand_hydrogens(
    *,
    ligand_mol,
    pose_coords_by_template_atom: dict[int, tuple[float, float, float]],
    AllChem,
):
    if not pose_coords_by_template_atom:
        return
    fixed_atom_indices = set(pose_coords_by_template_atom)
    force_field = None
    try:
        props = AllChem.MMFFGetMoleculeProperties(ligand_mol, mmffVariant="MMFF94s")
        if props is not None:
            force_field = AllChem.MMFFGetMoleculeForceField(ligand_mol, props, confId=0)
    except Exception:
        force_field = None
    if force_field is None:
        try:
            force_field = AllChem.UFFGetMoleculeForceField(ligand_mol, confId=0)
        except Exception:
            force_field = None
    if force_field is None:
        return

    for atom_idx in fixed_atom_indices:
        force_field.AddFixedPoint(int(atom_idx))
    try:
        force_field.Initialize()
        force_field.Minimize(maxIts=200)
    except Exception:
        return
    conformer = ligand_mol.GetConformer()
    for atom_idx, coords in pose_coords_by_template_atom.items():
        conformer.SetAtomPosition(atom_idx, coords)


def _bonded_heavy_neighbor(atom):
    for neighbor in atom.GetNeighbors():
        if neighbor.GetAtomicNum() != 1:
            return neighbor
    return None


def _pdb_bonds_from_mol(mol, Chem) -> list[PDBBond]:
    bond_mol = Chem.Mol(mol)
    try:
        Chem.Kekulize(bond_mol, clearAromaticFlags=True)
    except Exception:
        bond_mol = mol
    bonds: list[PDBBond] = []
    for bond in bond_mol.GetBonds():
        bonds.append(
            PDBBond(
                atom_index_a=int(bond.GetBeginAtomIdx()),
                atom_index_b=int(bond.GetEndAtomIdx()),
                order=_pdb_bond_order_repetitions(float(bond.GetBondTypeAsDouble())),
            )
        )
    return bonds


def _pdb_bond_order_repetitions(order: float) -> int:
    if order >= 2.5:
        return 3
    if order >= 1.4:
        return 2
    return 1


def _pdb_formal_charge(formal_charge: int) -> str:
    if formal_charge == 0:
        return ""
    if abs(formal_charge) > 9:
        raise ValueError(f"Cannot represent formal charge {formal_charge} in a PDB atom charge field.")
    sign = "+" if formal_charge > 0 else "-"
    return f"{abs(formal_charge)}{sign}"


def _rdkit_hydrogen_count(mol) -> int:
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 1)
