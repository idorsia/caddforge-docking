from cadd_docking.gnina.workflow import GninaConfig, GninaWorkflow
from cadd_docking.tool import GninaTool, IDockYaTool, UniDockTool
from cadd_docking.idockya.workflow import IDockYaConfig, IDockYaWorkflow
from cadd_docking.unidock.workflow import UniDockConfig, UniDockWorkflow
from cadd_docking import tool
from caddforge.core import ToolPlugin


def test_package_exposes_only_supported_docking_plugins() -> None:
    plugins = {
        cls.name for cls in vars(tool).values()
        if isinstance(cls, type) and ToolPlugin in cls.__mro__[1:]
    }
    assert plugins == {"unidock", "idockya", "gnina"}


def test_tool_metadata_points_to_unidock_classes() -> None:
    assert UniDockTool.section == "docking"
    assert UniDockTool.name == "unidock"
    assert UniDockTool.config_cls is UniDockConfig
    assert UniDockTool.workflow_cls is UniDockWorkflow


def test_config_example_contains_expected_keys() -> None:
    example = UniDockConfig.example_dict()
    assert example["receptor_path"] == "protein.pdbqt"
    assert example["ligand_index_path"] == "ligands.index"
    assert example["search_mode"] == "balance"


def test_idockya_tool_metadata_points_to_idockya_classes() -> None:
    assert IDockYaTool.section == "docking"
    assert IDockYaTool.name == "idockya"
    assert IDockYaTool.config_cls is IDockYaConfig
    assert IDockYaTool.workflow_cls is IDockYaWorkflow


def test_idockya_config_example_contains_expected_keys() -> None:
    example = IDockYaConfig.example_dict()
    assert example["receptor_path"] == "receptor.sdf"
    assert example["native_ligand_path"] == "native_ligand.sdf"
    assert example["ligand_paths"] == ["lig1.sdf", "lig2.sdf"]
    assert example["output_format"] == "sdf"


def test_gnina_tool_metadata_points_to_gnina_classes() -> None:
    assert GninaTool.section == "docking"
    assert GninaTool.name == "gnina"
    assert GninaTool.config_cls is GninaConfig
    assert GninaTool.workflow_cls is GninaWorkflow
    assert {port.name for port in GninaTool.output_ports} >= {
        "scores",
        "poses",
        "flexible_complexes_manifest",
        "flexible_complexes",
        "flexible_proteins",
        "flexible_ligand_poses",
    }
    ports = {port.name: port for port in GninaTool.output_ports}
    assert ports["flexible_complexes"].path_collection_column == "complex_file"
    assert ports["flexible_proteins"].path_collection_column == "protein_file"
    assert ports["flexible_ligand_poses"].path_collection_column == "ligand_pose_file"
    assert not ports["flexible_complexes"].required
    assert not ports["flexible_proteins"].required
    assert not ports["flexible_ligand_poses"].required


def test_gnina_config_example_contains_expected_keys() -> None:
    example = GninaConfig.example_dict()
    assert example["receptor_path"] == "protein.pdb"
    assert example["ligand_path"] == "ligand.sdf"
    assert example["autobox_ligand_path"] == "reference_ligand.sdf"
    assert example["no_gpu"] is True
    assert example["write_flexible_complexes"] is True
