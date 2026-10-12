from pathlib import Path

from cadd_docking.unidock.workflow import UniDockWorkflow


def test_split_sdf_to_single_structure_files(tmp_path: Path) -> None:
    sdf_path = tmp_path / "ligands.sdf"
    sdf_path.write_text(
        """mol1\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol2\n  -\n\n  1  0  0  0  0  0            999 V2000\n    1.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\nmol3\n  -\n\n  1  0  0  0  0  0            999 V2000\n    2.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n""",
        encoding="utf-8",
    )
    records = UniDockWorkflow._read_sdf_records(sdf_path)
    assert len(records) == 3

    out_dir = tmp_path / "single"
    written = UniDockWorkflow._write_single_structure_files(records[:2], output_dir=out_dir, start_index=4)
    assert len(written) == 2
    assert written[0].name == "mol1.sdf"
    assert written[1].name == "mol2.sdf"
    assert "$$$$" not in written[0].read_text(encoding="utf-8")


def test_iter_sdf_batches_streaming(tmp_path: Path) -> None:
    sdf_path = tmp_path / "ligands.sdf"
    sdf_path.write_text(
        """m1
  -

  0  0  0  0  0  0            999 V2000
M  END
$$$$
m2
  -

  0  0  0  0  0  0            999 V2000
M  END
$$$$
m3
  -

  0  0  0  0  0  0            999 V2000
M  END
$$$$
""",
        encoding="utf-8",
    )

    batches = list(UniDockWorkflow._iter_sdf_batches(sdf_path, batch_size=2))
    assert len(batches) == 2
    assert len(batches[0]) == 2
    assert len(batches[1]) == 1


def test_split_sdf_to_single_structure_files_fallback_name(tmp_path: Path) -> None:
    records = [
        "\n  -\n\n  1  0  0  0  0  0            999 V2000\n    0.0 0.0 0.0 C 0 0 0 0 0\nM  END\n$$$$\n",
    ]
    written = UniDockWorkflow._write_single_structure_files(records, output_dir=tmp_path, start_index=7)
    assert written[0].name == "ligand_000008.sdf"


def test_split_sdf_rejects_v3000_records(tmp_path: Path) -> None:
    records = [
        """mol_v3
  RDKit          3D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
""",
    ]
    try:
        UniDockWorkflow._write_single_structure_files(records, output_dir=tmp_path, start_index=0)
    except ValueError as exc:
        assert "Unsupported V3000 record" in str(exc)
    else:
        raise AssertionError("Expected ValueError for V3000 record")


def test_split_sdf_rejects_zero_atom_records(tmp_path: Path) -> None:
    records = [
        """mol_empty
  -

  0  0  0  0  0  0            999 V2000
M  END
$$$$
""",
    ]
    try:
        UniDockWorkflow._write_single_structure_files(records, output_dir=tmp_path, start_index=0)
    except ValueError as exc:
        assert "no atoms" in str(exc).lower()
    else:
        raise AssertionError("Expected ValueError for zero-atom record")


def test_aggregate_batch_pose_files_restores_titles(tmp_path: Path) -> None:
    poses_dir = tmp_path / "poses"
    poses_dir.mkdir()
    pose_a = poses_dir / "mol_a_out.sdf"
    pose_b = poses_dir / "mol_b_out.sdf"
    pose_a.write_text(
        """pose1
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
        encoding="utf-8",
    )
    pose_b.write_text(
        """pose2
  -

  1  0  0  0  0  0            999 V2000
    1.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
        encoding="utf-8",
    )

    batch_file = UniDockWorkflow._aggregate_batch_pose_files(
        batch_idx=1,
        pose_files=[pose_a, pose_b],
        poses_dir=poses_dir,
        pose_titles={"mol_a": "compound A", "mol_b": "compound B"},
    )

    text = batch_file.read_text(encoding="utf-8")
    assert text.splitlines()[0] == "compound A"
    assert "compound B" in text


def test_aggregate_batch_pose_files_normalizes_short_sdf_headers(tmp_path: Path) -> None:
    poses_dir = tmp_path / "poses"
    poses_dir.mkdir()
    pose_a = poses_dir / "mol_a_out.sdf"
    pose_a.write_text(
        """pose1

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
        encoding="utf-8",
    )

    batch_file = UniDockWorkflow._aggregate_batch_pose_files(
        batch_idx=1,
        pose_files=[pose_a],
        poses_dir=poses_dir,
        pose_titles={"mol_a": "compound A"},
    )

    lines = batch_file.read_text(encoding="utf-8").splitlines()
    assert lines[:4] == [
        "compound A",
        "",
        "",
        "  1  0  0  0  0  0            999 V2000",
    ]


def test_split_sdf_to_single_structure_files_normalizes_short_sdf_headers(tmp_path: Path) -> None:
    records = [
        """mol1

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
$$$$
""",
    ]

    written = UniDockWorkflow._write_single_structure_files(
        records,
        output_dir=tmp_path,
        start_index=0,
        include_terminator=True,
    )

    lines = written[0].read_text(encoding="utf-8").splitlines()
    assert lines[:4] == [
        "mol1",
        "",
        "",
        "  1  0  0  0  0  0            999 V2000",
    ]


def test_split_sdf_to_single_structure_files_separates_properties_from_terminator(tmp_path: Path) -> None:
    records = [
        """mol1
  -

  1  0  0  0  0  0            999 V2000
    0.0 0.0 0.0 C 0 0 0 0 0
M  END
>  <s_pdb_PDB_format_version>
3.0
$$$$
""",
    ]

    written = UniDockWorkflow._write_single_structure_files(
        records,
        output_dir=tmp_path,
        start_index=0,
        include_terminator=True,
    )

    assert written[0].read_text(encoding="utf-8").endswith(
        ">  <s_pdb_PDB_format_version>\n3.0\n\n$$$$\n"
    )


def test_compute_center_from_pdb_and_sdf(tmp_path: Path) -> None:
    pdb = tmp_path / "lig.pdb"
    pdb.write_text(
        """HETATM    1  C1  LIG A   1      10.000  20.000  30.000  1.00  0.00           C\nHETATM    2  C2  LIG A   1      20.000  30.000  40.000  1.00  0.00           C\n""",
        encoding="utf-8",
    )
    center_pdb = UniDockWorkflow._compute_center_of_geometry(pdb)
    assert center_pdb == (15.0, 25.0, 35.0)

    sdf = tmp_path / "lig.sdf"
    sdf.write_text(
        """mol\n  -\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0\n    2.0000    2.0000    2.0000 O   0  0  0  0  0\n  1  2  1  0\nM  END\n$$$$\n""",
        encoding="utf-8",
    )
    center_sdf = UniDockWorkflow._compute_center_of_geometry(sdf)
    assert center_sdf == (1.0, 1.0, 1.0)


def test_compute_center_from_sdf_with_short_mol_header(tmp_path: Path) -> None:
    sdf = tmp_path / "lig_short_header.sdf"
    sdf.write_text(
        """mol
  -
  2  1  0  0  0  0            999 V2000
   -15.7817    2.7908    7.6819 C   0  0  0  0  0  0  0  0  0  0  0  0
   -13.7817    4.7908    9.6819 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
""",
        encoding="utf-8",
    )
    center_sdf = UniDockWorkflow._compute_center_of_geometry(sdf)
    assert center_sdf == (-14.7817, 3.7908, 8.6819)


def test_extract_best_score_from_pdbqt(tmp_path: Path) -> None:
    pose = tmp_path / "pose.pdbqt"
    pose.write_text(
        "REMARK VINA RESULT: -6.5 0.0 0.0\nREMARK VINA RESULT: -7.2 0.0 0.0\n",
        encoding="utf-8",
    )
    assert UniDockWorkflow._extract_best_score(pose) == -7.2


def test_extract_best_score_from_unidock_sdf(tmp_path: Path) -> None:
    sdf = tmp_path / "ligand_out.sdf"
    sdf.write_text(
        """pose1
  -  

  1  0  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0
M  END
> <Uni-Dock RESULT> 
ENERGY=   -2.080  LOWER_BOUND=    0.000  UPPER_BOUND=    0.000
INTER + INTRA:          -2.080
INTER:                  -2.080
INTRA:                   0.000
UNBOUND:                 0.000

$$$$
pose2
  -  

  1  0  0  0  0  0            999 V2000
    1.0000    0.0000    0.0000 C   0  0  0  0  0
M  END
> <Uni-Dock RESULT> 
ENERGY=   -3.500  LOWER_BOUND=    0.000  UPPER_BOUND=    0.000
INTER + INTRA:          -3.500
INTER:                  -3.500
INTRA:                   0.000
UNBOUND:                 0.000

$$$$
""",
        encoding="utf-8",
    )
    assert UniDockWorkflow._extract_best_score(sdf) == -3.5
