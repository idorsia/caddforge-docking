from __future__ import annotations

import csv
import json
from pathlib import Path
import time
from types import SimpleNamespace

import pytest

from caddforge.core import execution
from caddforge.core.artifact_sync import ArtifactSyncQueue
from caddforge.core.job import JobStatus

from cadd_docking.gnina.flexible_complex import (
    build_flexible_complexes,
    ligand_record_to_pdb_atoms,
    parse_flex_models,
    read_sdf_records,
)
from cadd_docking.gnina.workflow import GninaConfig, GninaWorkflow


def _write(path: Path, text: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _minimal_sdf(title: str = "mol", affinity: float | None = None) -> str:
    property_block = ""
    if affinity is not None:
        property_block = f"> <minimizedAffinity>\n{affinity:.3f}\n\n"
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  1  0  0  0  0  0            999 V2000\n"
        "    0.0 0.0 0.0 C 0 0 0 0 0\n"
        "M  END\n"
        f"{property_block}"
        "$$$$\n"
    )


def _methane_sdf(title: str = "methane", *, include_hydrogens: bool = True) -> str:
    if not include_hydrogens:
        return (
            f"{title}\n"
            "  -\n"
            "\n"
            "  1  0  0  0  0  0            999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "M  END\n"
            "$$$$\n"
        )
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  5  4  0  0  0  0            999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.6300    0.6300    0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300   -0.6300    0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300    0.6300   -0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.6300   -0.6300   -0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0\n"
        "  1  3  1  0\n"
        "  1  4  1  0\n"
        "  1  5  1  0\n"
        "M  END\n"
        "$$$$\n"
    )


def _ethane_sdf(title: str = "ethane", *, include_hydrogens: bool = True, rotated_pose: bool = False) -> str:
    if rotated_pose:
        return (
            f"{title}\n"
            "  -\n"
            "\n"
            "  2  1  0  0  0  0            999 V2000\n"
            "    5.0000    5.0000    5.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    5.0000    6.5400    5.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "  1  2  1  0\n"
            "M  END\n"
            "$$$$\n"
        )
    if not include_hydrogens:
        return (
            f"{title}\n"
            "  -\n"
            "\n"
            "  2  1  0  0  0  0            999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    1.5400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "  1  2  1  0\n"
            "M  END\n"
            "$$$$\n"
        )
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  8  7  0  0  0  0            999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.5400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300    0.0000    0.9000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1700    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1700   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1700    0.0000   -0.9000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0\n"
        "  1  3  1  0\n"
        "  1  4  1  0\n"
        "  1  5  1  0\n"
        "  2  6  1  0\n"
        "  2  7  1  0\n"
        "  2  8  1  0\n"
        "M  END\n"
        "$$$$\n"
    )


def _ethene_sdf(title: str = "ethene", *, template_bond_order: int = 2, include_hydrogens: bool = True) -> str:
    if not include_hydrogens:
        return (
            f"{title}\n"
            "  -\n"
            "\n"
            "  2  1  0  0  0  0            999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    1.3400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            f"  1  2  {template_bond_order}  0\n"
            "M  END\n"
            "$$$$\n"
        )
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  6  5  0  0  0  0            999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.3400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6000    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6000   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.9400    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.9400   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        f"  1  2  {template_bond_order}  0\n"
        "  1  3  1  0\n"
        "  1  4  1  0\n"
        "  2  5  1  0\n"
        "  2  6  1  0\n"
        "M  END\n"
        "$$$$\n"
    )


def _nitrile_sdf(title: str = "nitrile", *, template_bond_order: int = 3) -> str:
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  2  1  0  0  0  0            999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.1600    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
        f"  1  2  {template_bond_order}  0\n"
        "M  END\n"
        "$$$$\n"
    )


def _benzene_sdf(title: str = "benzene", *, aromatic: bool = True) -> str:
    bond_order = 4 if aromatic else 1
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  6  6  0  0  0  0            999 V2000\n"
        "    1.3960    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.6980    1.2090    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6980    1.2090    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -1.3960    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6980   -1.2090    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    0.6980   -1.2090    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        f"  1  2  {bond_order}  0\n"
        f"  2  3  {bond_order}  0\n"
        f"  3  4  {bond_order}  0\n"
        f"  4  5  {bond_order}  0\n"
        f"  5  6  {bond_order}  0\n"
        f"  6  1  {bond_order}  0\n"
        "M  END\n"
        "$$$$\n"
    )


def _methylammonium_sdf(title: str = "methylammonium", *, charged: bool = True, include_hydrogens: bool = True) -> str:
    charge_block = "M  CHG  1   2   1\n" if charged else ""
    if not include_hydrogens:
        return (
            f"{title}\n"
            "  -\n"
            "\n"
            "  2  1  0  0  0  0            999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "    1.4700    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
            "  1  2  1  0\n"
            f"{charge_block}"
            "M  END\n"
            "$$$$\n"
        )
    return (
        f"{title}\n"
        "  -\n"
        "\n"
        "  8  7  0  0  0  0            999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.4700    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "   -0.6300    0.0000    0.9000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1000    0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1000   -0.9000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    2.1000    0.0000   -0.9000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0\n"
        "  1  3  1  0\n"
        "  1  4  1  0\n"
        "  1  5  1  0\n"
        "  2  6  1  0\n"
        "  2  7  1  0\n"
        "  2  8  1  0\n"
        f"{charge_block}"
        "M  END\n"
        "$$$$\n"
    )


def _pdb_atom(
    serial: int,
    name: str,
    resname: str,
    chain: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    element: str,
) -> str:
    return (
        f"ATOM  {serial:5d} {name:>4} {resname:>3} {chain}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{20.00:6.2f}          {element:>2}\n"
    )


def _minimal_files(tmp_path: Path) -> dict[str, Path]:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    ligand = _write(tmp_path / "ligand.sdf", _minimal_sdf("ligand"))
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    return {"receptor": receptor, "ligand": ligand, "autobox": autobox}


def _pdb_coords(line: str) -> tuple[float, float, float]:
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def test_flexible_complex_builder_preserves_input_hydrogenation(tmp_path: Path) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
                _pdb_atom(2, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(3, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                _pdb_atom(4, "HB1", "ALA", "A", 1, 2.6, 0.0, 0.0, "H"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "".join(
            [
                "MODEL        1\n",
                _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 4.0, 0.0, 0.0, "C"),
                "ENDMDL\n",
            ]
        ),
    )
    pose = _write(tmp_path / "pose.sdf", _methane_sdf("pose", include_hydrogens=False))
    template = _write(tmp_path / "template.sdf", _methane_sdf("template", include_hydrogens=True))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    assert len(rows) == 1
    complex_text = Path(rows[0]["complex_file"]).read_text(encoding="utf-8")
    assert "   4.000   0.000   0.000" in complex_text
    assert "   4.600   0.000   0.000" in complex_text
    assert rows[0]["protein_hydrogens_from_reference"] == 1
    assert rows[0]["ligand_hydrogens_from_input"] == 4
    assert rows[0]["ligand_hydrogens_in_complex"] == 4


def test_flexible_complex_builder_rotates_protein_hydrogens_with_flexible_residue(tmp_path: Path) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(3, "HB1", "ALA", "A", 1, 1.0, 1.0, 0.0, "H"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
        + _pdb_atom(2, "CB", "ALA", "A", 1, 0.0, 1.0, 0.0, "C")
        + "ENDMDL\n",
    )
    pose = _write(tmp_path / "pose.sdf", _methane_sdf("pose", include_hydrogens=False))
    template = _write(tmp_path / "template.sdf", _methane_sdf("template", include_hydrogens=False))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    complex_lines = Path(rows[0]["complex_file"]).read_text(encoding="utf-8").splitlines()
    hb1_line = next(line for line in complex_lines if line.startswith("ATOM") and line[12:16].strip() == "HB1")
    assert _pdb_coords(hb1_line) == pytest.approx((-1.0, 1.0, 0.0), abs=0.001)


def test_ligand_hydrogen_repair_keeps_pose_heavy_atoms_and_reasonable_hydrogen_distances() -> None:
    ligand_atoms, ligand_bonds, ligand_h_before, ligand_h_after = ligand_record_to_pdb_atoms(
        pose_record=_ethane_sdf("pose", include_hydrogens=False, rotated_pose=True),
        template_record=_ethane_sdf("template", include_hydrogens=True),
        ligand_resname="LIG",
    )

    carbon_coords = [(atom.x, atom.y, atom.z) for atom in ligand_atoms if atom.element == "C"]
    hydrogen_coords = [(atom.x, atom.y, atom.z) for atom in ligand_atoms if atom.element == "H"]
    for actual, expected in zip(carbon_coords, [(5.0, 5.0, 5.0), (5.0, 6.54, 5.0)], strict=True):
        assert actual == pytest.approx(expected, abs=0.001)
    assert ligand_h_before == 6
    assert ligand_h_after == 6
    assert next(bond.order for bond in ligand_bonds if {bond.atom_index_a, bond.atom_index_b} == {0, 1}) == 1
    for hydrogen in hydrogen_coords:
        nearest_carbon_distance = min(
            sum((hydrogen[axis] - carbon[axis]) ** 2 for axis in range(3)) ** 0.5
            for carbon in carbon_coords
        )
        assert 0.85 <= nearest_carbon_distance <= 1.25


def test_ligand_bond_orders_are_copied_from_input_template() -> None:
    _single_atoms, single_bonds, _single_h_before, _single_h_after = ligand_record_to_pdb_atoms(
        pose_record=_ethane_sdf("pose", include_hydrogens=False),
        template_record=_ethane_sdf("template", include_hydrogens=True),
        ligand_resname="LIG",
    )
    _double_atoms, double_bonds, _double_h_before, _double_h_after = ligand_record_to_pdb_atoms(
        pose_record=_ethene_sdf("pose", template_bond_order=1, include_hydrogens=False),
        template_record=_ethene_sdf("template", template_bond_order=2, include_hydrogens=True),
        ligand_resname="LIG",
    )
    _triple_atoms, triple_bonds, _triple_h_before, _triple_h_after = ligand_record_to_pdb_atoms(
        pose_record=_nitrile_sdf("pose", template_bond_order=1),
        template_record=_nitrile_sdf("template", template_bond_order=3),
        ligand_resname="LIG",
    )

    assert next(bond.order for bond in single_bonds if {bond.atom_index_a, bond.atom_index_b} == {0, 1}) == 1
    assert next(bond.order for bond in double_bonds if {bond.atom_index_a, bond.atom_index_b} == {0, 1}) == 2
    assert next(bond.order for bond in triple_bonds if {bond.atom_index_a, bond.atom_index_b} == {0, 1}) == 3


def test_aromatic_ligand_bonds_are_kekulized_for_pdb_conect() -> None:
    _atoms, bonds, _h_before, _h_after = ligand_record_to_pdb_atoms(
        pose_record=_benzene_sdf("pose", aromatic=False),
        template_record=_benzene_sdf("template", aromatic=True),
        ligand_resname="LIG",
    )

    ring_bond_orders = sorted(
        bond.order
        for bond in bonds
        if bond.atom_index_a < 6 and bond.atom_index_b < 6
    )
    assert ring_bond_orders == [1, 1, 1, 2, 2, 2]


def test_ligand_formal_charges_are_copied_from_input_template() -> None:
    ligand_atoms, _bonds, _h_before, _h_after = ligand_record_to_pdb_atoms(
        pose_record=_methylammonium_sdf("pose", charged=False, include_hydrogens=False),
        template_record=_methylammonium_sdf("template", charged=True, include_hydrogens=True),
        ligand_resname="LIG",
    )

    nitrogen = next(atom for atom in ligand_atoms if atom.element == "N")
    assert nitrogen.charge == "1+"
    assert all(atom.charge == "" for atom in ligand_atoms if atom.element != "N")


def test_flexible_complex_pdb_writes_ligand_conect_bond_order_from_template(tmp_path: Path) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )
    pose = _write(tmp_path / "pose.sdf", _ethene_sdf("pose", template_bond_order=1, include_hydrogens=False))
    template = _write(tmp_path / "template.sdf", _ethene_sdf("template", template_bond_order=2, include_hydrogens=True))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    complex_lines = Path(rows[0]["complex_file"]).read_text(encoding="utf-8").splitlines()
    assert any(line.startswith("CONECT    2    3    3") for line in complex_lines)


def test_flexible_complex_pdb_writes_ligand_formal_charge_from_template(tmp_path: Path) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )
    pose = _write(
        tmp_path / "pose.sdf",
        _methylammonium_sdf("pose", charged=False, include_hydrogens=False).replace(
            "$$$$\n",
            "> <minimizedAffinity>\n-12.5\n\n"
            "> <CNNscore>\n0.91\n\n"
            "> <CNNaffinity>\n8.2\n\n$$$$\n",
        ),
    )
    template = _write(tmp_path / "template.sdf", _methylammonium_sdf("template", charged=True, include_hydrogens=True))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    complex_lines = Path(rows[0]["complex_file"]).read_text(encoding="utf-8").splitlines()
    nitrogen_line = next(line for line in complex_lines if line.startswith("HETATM") and line[76:78].strip() == "N")
    assert nitrogen_line[78:80] == "1+"


def test_flexible_complex_builder_writes_matching_split_artifacts(tmp_path: Path) -> None:
    Chem = pytest.importorskip("rdkit.Chem")
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(3, "HB1", "ALA", "A", 1, 1.5, 0.0, 0.0, "H"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C")
        + _pdb_atom(2, "CB", "ALA", "A", 1, 3.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )
    pose = _write(
        tmp_path / "pose.sdf",
        _methylammonium_sdf("pose", charged=False, include_hydrogens=False).replace(
            "$$$$\n",
            "> <minimizedAffinity>\n-12.5\n\n"
            "> <CNNscore>\n0.91\n\n"
            "> <CNNaffinity>\n8.2\n\n$$$$\n",
        ),
    )
    template = _write(tmp_path / "template.sdf", _methylammonium_sdf("template", charged=True, include_hydrogens=True))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    row = rows[0]
    assert row["minimizedAffinity"] == "-12.5"
    assert row["CNNscore"] == "0.91"
    assert row["CNNaffinity"] == "8.2"
    complex_lines = Path(row["complex_file"]).read_text(encoding="utf-8").splitlines()
    protein_lines = Path(row["protein_file"]).read_text(encoding="utf-8").splitlines()
    complex_protein_lines = [line for line in complex_lines if line.startswith("ATOM")]
    assert protein_lines[:-1] == complex_protein_lines
    assert protein_lines[-1] == "END"

    ligand_lines = [line for line in complex_lines if line.startswith("HETATM")]
    supplier = Chem.SDMolSupplier(str(row["ligand_pose_file"]), sanitize=False, removeHs=False)
    ligand_mol = supplier[0]
    assert ligand_mol is not None
    assert ligand_mol.GetNumAtoms() == len(ligand_lines)
    assert sum(1 for atom in ligand_mol.GetAtoms() if atom.GetAtomicNum() == 1) == 6
    assert [atom.GetFormalCharge() for atom in ligand_mol.GetAtoms() if atom.GetSymbol() == "N"] == [1]
    ligand_conf = ligand_mol.GetConformer()
    sdf_coords = [
        (
            ligand_conf.GetAtomPosition(index).x,
            ligand_conf.GetAtomPosition(index).y,
            ligand_conf.GetAtomPosition(index).z,
        )
        for index in range(ligand_mol.GetNumAtoms())
    ]
    for sdf_coord, pdb_line in zip(sdf_coords, ligand_lines, strict=True):
        assert sdf_coord == pytest.approx(_pdb_coords(pdb_line), abs=0.0001)


def test_flexible_complex_builder_keeps_unhydrogenated_input_ligand_unhydrogenated(tmp_path: Path) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CB", "ALA", "A", 1, 3.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )
    pose = _write(tmp_path / "pose.sdf", _methane_sdf("pose", include_hydrogens=False))
    template = _write(tmp_path / "template.sdf", _methane_sdf("template", include_hydrogens=False))

    rows = build_flexible_complexes(
        receptor_path=receptor,
        ligand_template_path=template,
        pose_path=pose,
        flex_pose_path=flex,
        output_dir=tmp_path / "complexes",
        output_stem="ligand",
        ligand_name="ligand",
        ligand_resname="LIG",
    )

    assert rows[0]["ligand_hydrogens_from_input"] == 0
    assert rows[0]["ligand_hydrogens_in_complex"] == 0


def test_flex_model_parser_groups_repeated_model_numbers(tmp_path: Path) -> None:
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CB", "ALA", "A", 1, 3.0, 0.0, 0.0, "C")
        + "ENDMDL\n"
        + "MODEL        1\n"
        + _pdb_atom(1, "CB", "VAL", "A", 2, 4.0, 0.0, 0.0, "C")
        + "ENDMDL\n"
        + "MODEL        2\n"
        + _pdb_atom(1, "CB", "ALA", "A", 1, 5.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )

    models = parse_flex_models(flex)

    assert len(models) == 2
    assert [atom.resseq.strip() for atom in models[0]] == ["1", "2"]
    assert [atom.resseq.strip() for atom in models[1]] == ["1"]


def test_flexible_complex_sdf_reader_ignores_property_block_separators(tmp_path: Path) -> None:
    pose = _write(
        tmp_path / "pose.sdf",
        _minimal_sdf("pose_a", affinity=None).replace(
            "$$$$\n",
            "> <s_pdb_PDB_format_version>\n3.0\n$$$$\n\n"
            "> <minimizedAffinity>\n-8.13421\n\n"
            "> <CNNscore>\n0.6669270396\n\n$$$$\n",
        )
        + _minimal_sdf("pose_b", affinity=-7.0),
    )

    records = read_sdf_records(pose)

    assert len(records) == 2
    assert "pose_a" in records[0]
    assert "<minimizedAffinity>" in records[0]
    assert "pose_b" in records[1]


def test_flexible_complex_builder_handles_clean_and_embedded_separators_after_template_match_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from rdkit.Chem import AllChem  # type: ignore

    def fail_template_match(*_args, **_kwargs):
        raise ValueError("No matching found")

    monkeypatch.setattr(AllChem, "AssignBondOrdersFromTemplate", fail_template_match)
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    flex = _write(
        tmp_path / "flex.pdb",
        "MODEL        1\n"
        + _pdb_atom(1, "CB", "ALA", "A", 1, 4.0, 0.0, 0.0, "C")
        + "ENDMDL\n",
    )
    template = _write(tmp_path / "template.sdf", _methane_sdf("template", include_hydrogens=True))
    pose_texts = {
        "clean": _methane_sdf("pose", include_hydrogens=False).replace(
            "$$$$\n",
            "> <minimizedAffinity>\n-8.0\n\n$$$$\n",
        ),
        "embedded": _methane_sdf("pose", include_hydrogens=False).replace(
            "$$$$\n",
            "> <s_pdb_PDB_format_version>\n3.0\n$$$$\n\n"
            "> <minimizedAffinity>\n-8.0\n\n$$$$\n",
        ),
    }

    for label, pose_text in pose_texts.items():
        pose = _write(tmp_path / f"{label}_pose.sdf", pose_text)
        rows = build_flexible_complexes(
            receptor_path=receptor,
            ligand_template_path=template,
            pose_path=pose,
            flex_pose_path=flex,
            output_dir=tmp_path / f"{label}_complexes",
            output_stem=label,
            ligand_name=label,
            ligand_resname="LIG",
        )

        assert rows[0]["ligand_hydrogens_in_complex"] == 4
        assert Path(rows[0]["complex_file"]).exists()


def test_gnina_config_requires_box_or_autobox(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)

    with pytest.raises(Exception, match="manual box"):
        GninaConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            center_x=0.0,
            center_y=0.0,
            center_z=0.0,
            size_x=20.0,
            size_y=20.0,
            size_z=20.0,
            autobox_ligand_path=files["autobox"],
        )

    with pytest.raises(Exception, match="Provide center_x/center_y/center_z"):
        GninaConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
        )


def test_gnina_config_validates_ligand_sources_and_flex_inputs(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    flex = _write(tmp_path / "flex.pdbqt", "FLEX\n")

    with pytest.raises(Exception, match="exactly one ligand source"):
        GninaConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            ligand_paths=[files["ligand"]],
            autobox_ligand_path=files["autobox"],
        )

    with pytest.raises(Exception, match="greater than or equal to 1"):
        GninaConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            autobox_ligand_path=files["autobox"],
            result_sync_interval_seconds=0,
        )

    with pytest.raises(Exception, match="mutually exclusive"):
        GninaConfig(
            receptor_path=files["receptor"],
            ligand_path=files["ligand"],
            flex_path=flex,
            flexres=["A:194"],
            autobox_ligand_path=files["autobox"],
        )


def test_gnina_config_normalizes_input_paths_to_absolute(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job_absolute"
    registry = tmp_path / "runs" / "registry.sqlite"
    monkeypatch.chdir(tmp_path)

    cfg = GninaConfig(
        receptor_path=Path("protein.pdbqt"),
        ligand_path=Path("ligand.sdf"),
        autobox_ligand_path=Path("autobox.sdf"),
        run_directory=run_dir,
        registry_path=registry,
    )

    assert cfg.receptor_path == files["receptor"].resolve()
    assert cfg.ligand_path == files["ligand"].resolve()
    assert cfg.autobox_ligand_path == files["autobox"].resolve()

    cfg_multi = GninaConfig(
        receptor_path=Path("protein.pdbqt"),
        ligand_paths=[Path("ligand.sdf")],
        autobox_ligand_path=Path("autobox.sdf"),
    )
    assert cfg_multi.ligand_paths == [files["ligand"].resolve()]

    job = GninaWorkflow(cfg).prepare_job()
    config_payload = json.loads((job.run_directory / "config.json").read_text(encoding="utf-8"))
    assert config_payload["receptor_path"] == str(files["receptor"].resolve())
    assert config_payload["ligand_path"] == str(files["ligand"].resolve())
    assert config_payload["autobox_ligand_path"] == str(files["autobox"].resolve())


def test_build_gnina_command_contains_expected_flags(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        flexres=["A:194", "A:244"],
        scoring="vinardo",
        cnn_scoring="none",
        exhaustiveness=16,
        num_modes=5,
        min_rmsd_filter=1.5,
        add_hydrogens="on",
        no_gpu=True,
        extra_gnina_args=["--quiet"],
    )
    wf = GninaWorkflow(cfg)

    command = wf._build_gnina_command(
        ligand_path=files["ligand"],
        pose_path=tmp_path / "pose_out.sdf",
        gnina_log_path=tmp_path / "gnina.log",
        flex_pose_path=tmp_path / "flex_out.pdbqt",
    )

    assert command[0] == "gnina"
    assert "--autobox_ligand" in command
    assert "--flexres" in command
    assert "A:194,A:244" in command
    assert "--scoring" in command
    assert "--cnn_scoring" in command
    assert "--exhaustiveness" in command
    assert "--num_modes" in command
    assert "--min_rmsd_filter" in command
    assert "--addH" in command
    assert "--out_flex" in command
    assert "--no_gpu" in command
    assert "--quiet" in command


def test_build_gnina_command_omits_unset_gnina_options(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
    )
    wf = GninaWorkflow(cfg)

    command = wf._build_gnina_command(
        ligand_path=files["ligand"],
        pose_path=tmp_path / "pose_out.sdf",
        gnina_log_path=tmp_path / "gnina.log",
        flex_pose_path=None,
    )

    assert "--scoring" not in command
    assert "--cnn_scoring" not in command
    assert "--exhaustiveness" not in command
    assert "--num_modes" not in command
    assert "--min_rmsd_filter" not in command
    assert "--addH" not in command
    assert "--cpu" not in command
    assert "--seed" not in command
    assert "--no_gpu" not in command


def test_build_gnina_command_uses_custom_executable(tmp_path: Path) -> None:
    files = _minimal_files(tmp_path)
    cfg = GninaConfig(
        gnina_executable="/opt/gnina/bin/gnina",
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
    )
    wf = GninaWorkflow(cfg)

    command = wf._build_gnina_command(
        ligand_path=files["ligand"],
        pose_path=tmp_path / "pose_out.sdf",
        gnina_log_path=tmp_path / "gnina.log",
        flex_pose_path=None,
    )

    assert command[0] == "/opt/gnina/bin/gnina"


def test_gnina_run_single_ligand_with_mocked_command(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        flexres=["A:194"],
        no_gpu=True,
        run_directory=run_dir,
        registry_path=registry,
        write_flexible_complexes=False,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf("ligand_pose", affinity=-7.5))
        if "--out_flex" in command:
            flex_path = Path(command[command.index("--out_flex") + 1])
            _write(flex_path, "FLEX OUT\n")
        log_path = Path(command[command.index("--log") + 1])
        _write(log_path, "gnina log\n")
        stdout_path.write_text("$ gnina ...\n", encoding="utf-8")
        stderr_path.write_text("", encoding="utf-8")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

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
    assert list((run_dir / "results" / cfg.output_dir_name).glob("*_out.sdf"))
    assert list((run_dir / "results" / cfg.flex_output_dir_name).glob("*_flex.pdbqt"))
    assert list((run_dir / "results" / cfg.gnina_log_dir_name).glob("*.log"))

    payload = json.loads((run_dir / "results" / "results.json").read_text(encoding="utf-8"))
    assert payload["ligands_total"] == 1
    assert payload["best_score_overall"] == -7.5


def test_gnina_run_writes_flexible_complexes_with_input_hydrogenation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0, "N"),
                _pdb_atom(2, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(3, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                _pdb_atom(4, "HB1", "ALA", "A", 1, 2.5, 0.0, 0.0, "H"),
                "END\n",
            ]
        ),
    )
    ligand = _write(tmp_path / "ligand.sdf", _methane_sdf("ligand", include_hydrogens=True))
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_complex"
    registry = tmp_path / "runs" / "registry.sqlite"
    scratch = tmp_path / "slurm_tmp_complex"
    scratch.mkdir()
    monkeypatch.setenv("SLURM_JOB_ID", "flex-123")
    monkeypatch.setenv("SLURM_TMPDIR", str(scratch))
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        autobox_ligand_path=autobox,
        flexres=["A:1"],
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _methane_sdf("ligand_pose", include_hydrogens=False))
        flex_path = Path(command[command.index("--out_flex") + 1])
        _write(
            flex_path,
            "MODEL        1\n"
            + _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C")
            + _pdb_atom(2, "CB", "ALA", "A", 1, 4.0, 0.0, 0.0, "C")
            + "ENDMDL\n",
        )
        log_path = Path(command[command.index("--log") + 1])
        _write(log_path, "gnina log\n")
        stdout_path.write_text("$ gnina ...\n", encoding="utf-8")
        stderr_path.write_text("", encoding="utf-8")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    manifest = run_dir / "results" / "flexible_complexes_manifest.csv"
    assert result.paths["flexible_complexes_manifest_csv"] == manifest
    assert manifest.exists()
    complex_files = list((run_dir / "results" / cfg.flexible_complex_output_dir_name).glob("*_complex.pdb"))
    assert len(complex_files) == 1
    protein_files = list((run_dir / "results" / cfg.flexible_complex_output_dir_name).glob("*_protein.pdb"))
    ligand_pose_files = list((run_dir / "results" / cfg.flexible_complex_output_dir_name).glob("*_ligand.sdf"))
    assert len(protein_files) == 1
    assert len(ligand_pose_files) == 1
    complex_text = complex_files[0].read_text(encoding="utf-8")
    assert "   4.000   0.000   0.000" in complex_text
    assert "   4.500   0.000   0.000" in complex_text
    assert "HETATM" in complex_text
    ligand_hydrogens = [
        line for line in complex_text.splitlines()
        if line.startswith("HETATM") and line[76:78].strip() == "H"
    ]
    assert len(ligand_hydrogens) == 4
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        manifest_row = next(csv.DictReader(handle))
    assert manifest_row["protein_file"] == str(protein_files[0])
    assert str(scratch) not in manifest.read_text(encoding="utf-8")
    assert manifest_row["ligand_pose_file"] == str(ligand_pose_files[0])
    with (run_dir / "results" / "best_scores.csv").open("r", encoding="utf-8", newline="") as handle:
        score_row = next(csv.DictReader(handle))
    assert score_row["flexible_complex_files"] == str(complex_files[0])
    assert score_row["flexible_protein_files"] == str(protein_files[0])
    assert score_row["flexible_ligand_pose_files"] == str(ligand_pose_files[0])


def test_gnina_run_fails_flexible_complexes_for_pdbqt_receptor(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job_pdbqt_complex"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        flexres=["A:194"],
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        raise AssertionError("gnina should not run when flexible complex inputs are invalid")

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.FAILED
    payload = json.loads((run_dir / "results" / "results.json").read_text(encoding="utf-8"))
    assert "requires receptor_path to be a .pdb file" in payload["error"]


def test_gnina_keeps_docking_outputs_when_flexible_complex_generation_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    ligand = _write(tmp_path / "ligand.sdf", _minimal_sdf("ligand"))
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_complex_failure"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        autobox_ligand_path=autobox,
        flexres=["A:1"],
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf("ligand_pose", affinity=-7.5))
        flex_path = Path(command[command.index("--out_flex") + 1])
        _write(
            flex_path,
            "MODEL        1\n"
            + _pdb_atom(1, "CB", "ALA", "A", 1, 4.0, 0.0, 0.0, "C")
            + "ENDMDL\n"
            + "MODEL        2\n"
            + _pdb_atom(1, "CB", "ALA", "A", 1, 5.0, 0.0, 0.0, "C")
            + "ENDMDL\n",
        )
        log_path = Path(command[command.index("--log") + 1])
        _write(log_path, "gnina log\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    assert list((run_dir / "results" / cfg.output_dir_name).glob("*_out.sdf"))
    assert list((run_dir / "results" / cfg.flex_output_dir_name).glob("*_flex.pdbqt"))
    manifest = run_dir / "results" / "flexible_complexes_manifest.csv"
    manifest_text = manifest.read_text(encoding="utf-8")
    assert "failed" in manifest_text
    assert "pose and flex model counts differ" in manifest_text
    stderr_text = (run_dir / "stderr.log").read_text(encoding="utf-8")
    assert "Flexible complex generation failed" in stderr_text


def test_gnina_flexible_complex_generation_handles_gnina_embedded_sdf_separator(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(
        tmp_path / "protein.pdb",
        "".join(
            [
                _pdb_atom(1, "CA", "ALA", "A", 1, 1.0, 0.0, 0.0, "C"),
                _pdb_atom(2, "CB", "ALA", "A", 1, 2.0, 0.0, 0.0, "C"),
                "END\n",
            ]
        ),
    )
    ligand = _write(tmp_path / "ligand.sdf", _methane_sdf("ligand", include_hydrogens=False))
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_embedded_separator"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=ligand,
        autobox_ligand_path=autobox,
        flexres=["A:1"],
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        pose_text = _methane_sdf("ligand_pose", include_hydrogens=False).replace(
            "$$$$\n",
            "> <s_pdb_PDB_format_version>\n3.0\n$$$$\n\n"
            "> <minimizedAffinity>\n-8.13421\n\n"
            "> <CNNscore>\n0.6669270396\n\n$$$$\n",
        )
        _write(pose_path, pose_text)
        flex_path = Path(command[command.index("--out_flex") + 1])
        _write(
            flex_path,
            "MODEL        1\n"
            + _pdb_atom(1, "CB", "ALA", "A", 1, 4.0, 0.0, 0.0, "C")
            + "ENDMDL\n",
        )
        log_path = Path(command[command.index("--log") + 1])
        _write(log_path, "gnina log\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    manifest_text = (run_dir / "results" / "flexible_complexes_manifest.csv").read_text(encoding="utf-8")
    assert "completed" in manifest_text
    assert "pose and flex model counts differ" not in manifest_text
    assert list((run_dir / "results" / cfg.flexible_complex_output_dir_name).glob("*_complex.pdb"))


def test_gnina_run_multisdf_splits_records_and_writes_rows(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    multi = _write(
        tmp_path / "ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b"),
    )
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_multi"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=multi,
        autobox_ligand_path=autobox,
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    scores = iter([-6.0, -7.0])

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=next(scores)))
        log_path = Path(command[command.index("--log") + 1])
        if not log_path.exists():
            _write(log_path, "gnina log\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    csv_text = (run_dir / "results" / "best_scores.csv").read_text(encoding="utf-8")
    assert csv_text.count("\n") == 3
    payload = json.loads((run_dir / "results" / "results.json").read_text(encoding="utf-8"))
    assert payload["ligands_total"] == 2
    assert payload["best_score_overall"] == -7.0


def test_gnina_multisdf_staging_preserves_sdf_terminators(tmp_path: Path) -> None:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    multi = _write(
        tmp_path / "ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b"),
    )
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=multi,
        autobox_ligand_path=autobox,
    )
    wf = GninaWorkflow(cfg)

    ligand_inputs = wf._collect_ligand_inputs(tmp_path / "staged_inputs")

    assert len(ligand_inputs) == 2
    for ligand_input in ligand_inputs:
        assert ligand_input.input_path.read_text(encoding="utf-8").rstrip().endswith("$$$$")


def test_gnina_marks_missing_pose_output_as_failed_ligand(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job_missing_pose"
    registry = tmp_path / "runs" / "registry.sqlite"
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        run_directory=run_dir,
        registry_path=registry,
    )
    wf = GninaWorkflow(cfg)

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        del command, cwd
        stdout_path.write_text("$ gnina ...\n", encoding="utf-8")
        stderr_path.write_text("", encoding="utf-8")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    result = wf.run(job)

    assert result.status == JobStatus.FAILED
    payload = json.loads((run_dir / "results" / "results.json").read_text(encoding="utf-8"))
    assert "All ligands failed" in payload["error"]


def test_gnina_slurm_tmpdir_cleans_temporary_inputs(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    multi = _write(
        tmp_path / "ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b"),
    )
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_slurm_clean"
    registry = tmp_path / "runs" / "registry.sqlite"
    slurm_tmpdir = tmp_path / "slurm_tmp"
    slurm_tmpdir.mkdir()
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=multi,
        autobox_ligand_path=autobox,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=False,
    )
    wf = GninaWorkflow(cfg)

    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setenv("SLURM_TMPDIR", str(slurm_tmpdir))

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=-6.0))
        log_path = Path(command[command.index("--log") + 1])
        if not log_path.exists():
            _write(log_path, "gnina log\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    temp_root = wf._resolve_temp_work_root(run_dir, job.id)
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    assert not temp_root.exists()
    assert not (run_dir / "staged_inputs").exists()


def test_gnina_slurm_tmpdir_copies_temporary_inputs_when_requested(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    multi = _write(
        tmp_path / "ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b"),
    )
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_slurm_keep"
    registry = tmp_path / "runs" / "registry.sqlite"
    slurm_tmpdir = tmp_path / "slurm_tmp_keep"
    slurm_tmpdir.mkdir()
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=multi,
        autobox_ligand_path=autobox,
        run_directory=run_dir,
        registry_path=registry,
        keep_temporary_files=True,
    )
    wf = GninaWorkflow(cfg)

    monkeypatch.setenv("SLURM_JOB_ID", "456")
    monkeypatch.setenv("SLURM_TMPDIR", str(slurm_tmpdir))

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=-6.0))
        log_path = Path(command[command.index("--log") + 1])
        if not log_path.exists():
            _write(log_path, "gnina log\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)

    job = wf.prepare_job()
    temp_root = wf._resolve_temp_work_root(run_dir, job.id)
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    assert not temp_root.exists()
    staged_inputs = run_dir / "staged_inputs"
    assert staged_inputs.exists()
    staged_files = sorted(path.name for path in staged_inputs.rglob("*.sdf"))
    assert len(staged_files) == 2


def test_gnina_workflow_submits_to_slurm_through_core_executor(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    files = _minimal_files(tmp_path)
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        backend="slurm",
        run_directory=tmp_path / "runs" / "job_slurm",
    )
    wf = GninaWorkflow(cfg, backend_name="slurm")

    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    calls: list[str] = []

    class _FakeBackend:
        def submit(self, submitted_job, run_callable):
            calls.append(submitted_job.id)
            assert callable(run_callable)
            return SimpleNamespace(slurm_job_id="99123")

    monkeypatch.setattr(execution, "build_backend", lambda *_a, **_k: _FakeBackend())

    job = execution.submit_workflow(wf, cfg, backend_name="slurm", runs_root=tmp_path / "runs")
    assert calls == [job.id]


def test_gnina_slurm_runs_entire_command_from_staged_scratch_inputs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job_scratch_runtime"
    scratch = tmp_path / "slurm_tmp"
    scratch.mkdir()
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        run_directory=run_dir,
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = GninaWorkflow(cfg)
    monkeypatch.setenv("SLURM_JOB_ID", "1234")
    monkeypatch.setenv("SLURM_TMPDIR", str(scratch))
    observed: dict[str, Path] = {}

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        observed["cwd"] = cwd
        observed["receptor"] = Path(command[command.index("-r") + 1])
        observed["ligand"] = Path(command[command.index("-l") + 1])
        observed["autobox"] = Path(command[command.index("--autobox_ligand") + 1])
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=-7.0))
        _write(Path(command[command.index("--log") + 1]), "progress\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)
    job = wf.prepare_job()
    scratch_root = wf._resolve_temp_work_root(run_dir, job.id)
    result = wf.run(job)

    assert result.status == JobStatus.COMPLETED
    assert observed["cwd"] == scratch_root
    assert all(path.is_relative_to(scratch_root) for path in observed.values())
    assert (run_dir / "results" / "docked_out" / "ligand_out.sdf").exists()
    csv_text = (run_dir / "results" / "best_scores.csv").read_text(encoding="utf-8")
    assert str(scratch_root) not in csv_text
    assert str(run_dir / "results" / "docked_out" / "ligand_out.sdf") in csv_text
    assert not scratch_root.exists()


def test_gnina_retries_ligand_copy_while_later_ligand_runs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    receptor = _write(tmp_path / "protein.pdbqt", "RECEPTOR\n")
    ligands = _write(
        tmp_path / "ligands.sdf",
        _minimal_sdf("lig_a") + _minimal_sdf("lig_b"),
    )
    autobox = _write(tmp_path / "autobox.sdf", _minimal_sdf("native"))
    run_dir = tmp_path / "runs" / "job_retry_copy"
    scratch = tmp_path / "slurm_tmp"
    scratch.mkdir()
    cfg = GninaConfig(
        receptor_path=receptor,
        ligand_path=ligands,
        autobox_ligand_path=autobox,
        run_directory=run_dir,
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = GninaWorkflow(cfg)
    monkeypatch.setenv("SLURM_JOB_ID", "2345")
    monkeypatch.setenv("SLURM_TMPDIR", str(scratch))
    original_copy = ArtifactSyncQueue._copy_atomically
    original_init = ArtifactSyncQueue.__init__
    failed_once = False

    def fast_init(self: ArtifactSyncQueue, *, interval_seconds: float = 5.0) -> None:
        original_init(self, interval_seconds=0.01)

    def flaky_copy(source: Path, destination: Path) -> None:
        nonlocal failed_once
        if source.name == "lig_a_out.sdf" and not failed_once:
            failed_once = True
            raise OSError("temporary share outage")
        original_copy(source, destination)

    monkeypatch.setattr(ArtifactSyncQueue, "__init__", fast_init)
    monkeypatch.setattr(ArtifactSyncQueue, "_copy_atomically", staticmethod(flaky_copy))

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        if pose_path.name == "lig_b_out.sdf":
            first_persistent = run_dir / "results" / "docked_out" / "lig_a_out.sdf"
            deadline = time.monotonic() + 2.0
            while time.monotonic() < deadline and not first_persistent.exists():
                time.sleep(0.01)
            assert first_persistent.exists(), "first ligand was not retried during second ligand"
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=-6.0))
        _write(Path(command[command.index("--log") + 1]), "progress\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)
    result = wf.run(wf.prepare_job())

    assert failed_once
    assert result.status == JobStatus.COMPLETED
    assert (run_dir / "results" / "docked_out" / "lig_a_out.sdf").exists()
    assert (run_dir / "results" / "docked_out" / "lig_b_out.sdf").exists()


def test_gnina_fails_after_final_copy_pass_leaves_pending_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    files = _minimal_files(tmp_path)
    run_dir = tmp_path / "runs" / "job_failed_copy"
    scratch = tmp_path / "slurm_tmp"
    scratch.mkdir()
    cfg = GninaConfig(
        receptor_path=files["receptor"],
        ligand_path=files["ligand"],
        autobox_ligand_path=files["autobox"],
        run_directory=run_dir,
        registry_path=tmp_path / "runs" / "registry.sqlite",
    )
    wf = GninaWorkflow(cfg)
    monkeypatch.setenv("SLURM_JOB_ID", "3456")
    monkeypatch.setenv("SLURM_TMPDIR", str(scratch))

    def unavailable(_source: Path, _destination: Path) -> None:
        raise OSError("share remains unavailable")

    monkeypatch.setattr(ArtifactSyncQueue, "_copy_atomically", staticmethod(unavailable))

    def fake_run_command(command: list[str], cwd: Path, stdout_path: Path, stderr_path: Path) -> str:
        pose_path = Path(command[command.index("-o") + 1])
        _write(pose_path, _minimal_sdf(pose_path.stem, affinity=-5.0))
        _write(Path(command[command.index("--log") + 1]), "progress\n")
        return ""

    monkeypatch.setattr(wf, "_run_command", fake_run_command)
    job = wf.prepare_job()
    scratch_root = wf._resolve_temp_work_root(run_dir, job.id)
    result = wf.run(job)

    assert result.status == JobStatus.FAILED
    assert result.extra["pending_copy_back"]
    payload = json.loads((run_dir / "results" / "results.json").read_text(encoding="utf-8"))
    assert payload["status"] == JobStatus.FAILED.value
    assert payload["pending_copy_back"]
    assert '"status": "FAILED"' in (run_dir / "results" / "result_record.json").read_text(
        encoding="utf-8"
    )
    assert not scratch_root.exists()


def test_flexible_models_require_exact_pose_and_atom_identity(tmp_path: Path) -> None:
    from cadd_docking.gnina.flexible_complex import apply_flex_model

    cb = _pdb_atom(1, "CB", "ALA", "A", 1, 3.0, 0.0, 0.0, "C")
    cg = _pdb_atom(2, "CG", "ALA", "A", 1, 4.0, 0.0, 0.0, "C")
    path = tmp_path / "flex.pdb"
    with pytest.raises(ValueError, match="pose order"):
        parse_flex_models(_write(path, "MODEL 2\n" + cb + "MODEL 1\n" + cb))
    reference = parse_flex_models(_write(path, "MODEL 1\n" + cb))[0]
    for bad in (cb + cb, cg):
        with pytest.raises(ValueError, match="flexible"):
            apply_flex_model(reference, parse_flex_models(_write(path, "MODEL 1\n" + bad))[0])
    for invalid in (cb + "MODEL 2\n" + cg, "MODEL 1\n" + cb + "MODEL 2\n"):
        with pytest.raises(ValueError):
            parse_flex_models(_write(path, invalid))
    with pytest.raises(ValueError, match="identities differ"):
        build_flexible_complexes(
            receptor_path=_write(tmp_path / "reference.pdb", cb + cg),
            ligand_template_path=_write(tmp_path / "input.sdf", _minimal_sdf()),
            pose_path=_write(tmp_path / "poses.sdf", _minimal_sdf() * 2),
            flex_pose_path=_write(path, "MODEL 1\n" + cb + cg + "MODEL 2\n" + cb),
            output_dir=tmp_path, output_stem="test", ligand_name="mol", ligand_resname="LIG",
        )
