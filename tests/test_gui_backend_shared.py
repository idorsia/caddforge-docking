from __future__ import annotations

from pathlib import Path

from cadd_docking.gui_backend_shared import _make_complex_pdb, _parse_sdf_atoms


def test_parse_sdf_atoms_accepts_whitespace_delimited_atom_lines() -> None:
    record = """ligand
  -

  2  1  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
    1.0 0.0 0.0 O 0 0 0 0 0
  1  2  1  0
M  END
"""
    atoms = _parse_sdf_atoms(record, include_hydrogens=False)
    assert atoms == [(0.0, 0.0, 0.0, "C"), (1.0, 0.0, 0.0, "O")]


def test_make_complex_pdb_includes_ligand_for_whitespace_delimited_sdf(tmp_path: Path) -> None:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    out_path = tmp_path / "complex.pdb"
    record = """ligand
  -

  2  1  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
    1.0 0.0 0.0 O 0 0 0 0 0
  1  2  1  0
M  END
"""
    _make_complex_pdb(receptor, record, out_path, include_ligand_hydrogens=False)
    text = out_path.read_text(encoding="utf-8")
    assert "HETATM" in text


def test_make_complex_pdb_includes_ligand_when_counts_line_is_third_line(tmp_path: Path) -> None:
    receptor = tmp_path / "receptor.pdb"
    receptor.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n",
        encoding="utf-8",
    )
    out_path = tmp_path / "complex_short_header.pdb"
    record = """ligand
  -
  2  1  0  0  0  0            999 V2000
   -15.7817    2.7908    7.6819 C   0  0  0  0  0  0  0  0  0  0  0  0
   -14.0000    3.0000    8.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
"""
    _make_complex_pdb(receptor, record, out_path, include_ligand_hydrogens=False)
    text = out_path.read_text(encoding="utf-8")
    assert "HETATM" in text
