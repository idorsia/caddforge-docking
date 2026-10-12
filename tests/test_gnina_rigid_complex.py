"""Tests for the public gnina rigid-complex builder."""

from __future__ import annotations

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

from cadd_docking.gnina import build_rigid_complexes


def _pdb_atom(
    serial: int,
    name: str,
    resname: str,
    chain: str,
    residue_number: int,
    x: float,
    element: str,
) -> str:
    return (
        f"ATOM  {serial:5d} {name:>4} {resname:>3} {chain}{residue_number:4d}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{20.0:6.2f}          {element:>2}\n"
    )


def _write_receptor(path: Path) -> Path:
    path.write_text(
        _pdb_atom(1, "N", "ALA", "A", 1, 0.0, "N")
        + _pdb_atom(2, "CA", "ALA", "A", 1, 1.5, "C")
        + "END\n",
        encoding="utf-8",
    )
    return path


def _molecule(*, offset: float, name: str) -> Chem.Mol:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CO"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    conformer = molecule.GetConformer()
    for atom_index in range(molecule.GetNumAtoms()):
        point = conformer.GetAtomPosition(atom_index)
        point.x += offset
        conformer.SetAtomPosition(atom_index, point)
    molecule.SetProp("_Name", name)
    molecule.SetDoubleProp("CNNscore", 0.75 + offset / 100)
    molecule.SetDoubleProp("minimizedAffinity", -7.0 - offset / 100)
    return molecule


def _write_sdf(path: Path, molecules: list[Chem.Mol]) -> Path:
    writer = Chem.SDWriter(str(path))
    try:
        for molecule in molecules:
            writer.write(molecule)
    finally:
        writer.close()
    return path


def test_rigid_builder_matches_flexible_manifest_contract(tmp_path: Path) -> None:
    receptor = _write_receptor(tmp_path / "receptor.pdb")
    template = _write_sdf(tmp_path / "template.sdf", [_molecule(offset=0.0, name="template")])
    poses = _write_sdf(
        tmp_path / "poses.sdf",
        [_molecule(offset=4.0, name="pose_1"), _molecule(offset=8.0, name="pose_2")],
    )

    rows = build_rigid_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=poses,
        output_dir=tmp_path / "complexes",
        output_stem="query",
        ligand_name="query",
        ligand_resname="LIG",
    )

    assert len(rows) == 2
    expected_keys = {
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
    }
    for pose_rank, row in enumerate(rows, start=1):
        assert set(row) == expected_keys
        assert row["pose_rank"] == pose_rank
        assert row["flex_pose_file"] == ""
        assert Path(row["complex_file"]).is_file()
        assert Path(row["protein_file"]).is_file()
        assert Path(row["ligand_pose_file"]).is_file()
        assert row["status"] == "completed"


def test_rigid_builder_is_exported_from_public_gnina_package() -> None:
    from cadd_docking import gnina

    assert gnina.build_rigid_complexes is build_rigid_complexes
