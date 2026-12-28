"""Plugin entry point wiring for docking tools."""

from __future__ import annotations

from caddforge.core import (
    ArtifactKind,
    InputCompressionPolicy,
    InputPort,
    OutputPort,
    ToolPlugin,
)

from .gnina.workflow import GninaConfig, GninaWorkflow
from .idockya.workflow import IDockYaConfig, IDockYaWorkflow
from .unidock.workflow import UniDockConfig, UniDockWorkflow


class UniDockTool(ToolPlugin):
    """Plugin entry class for UniDock workflows."""

    section = "docking"
    name = "unidock"
    config_cls = UniDockConfig
    workflow_cls = UniDockWorkflow
    input_ports = (
        InputPort("receptor", ArtifactKind.PROTEIN_STRUCTURE, "receptor_path"),
        InputPort("flex", ArtifactKind.PROTEIN_STRUCTURE, "flex_path", required=False),
        InputPort("ligand", ArtifactKind.MOLECULE_COLLECTION, "ligand_path", required=False),
        InputPort(
            "ligand_index",
            ArtifactKind.FILE,
            "ligand_index_path",
            required=False,
            compression=InputCompressionPolicy.NATIVE,
        ),
        InputPort(
            "ligand_multisdf",
            ArtifactKind.MOLECULE_COLLECTION,
            "ligand_multisdf_path",
            required=False,
        ),
        InputPort("reference_ligand", ArtifactKind.FILE, "reference_ligand_path", required=False),
    )

    output_ports = (
        OutputPort("scores", ArtifactKind.TABULAR_SCORES, "best_scores_csv"),
        OutputPort("poses", ArtifactKind.POSE_COLLECTION, "poses_dir"),
        OutputPort("pose_manifest", ArtifactKind.POSE_MANIFEST, "pose_manifest_csv", required=False),
    )


class IDockYaTool(ToolPlugin):
    """Plugin entry class for IDockYa workflows."""

    section = "docking"
    name = "idockya"
    config_cls = IDockYaConfig
    workflow_cls = IDockYaWorkflow
    input_ports = (
        InputPort("receptor", ArtifactKind.PROTEIN_STRUCTURE, "receptor_path"),
        InputPort("native_ligand", ArtifactKind.FILE, "native_ligand_path"),
        InputPort("ligand", ArtifactKind.MOLECULE_COLLECTION, "ligand_path", required=False),
        InputPort("ligands", ArtifactKind.MOLECULE_COLLECTION, "ligand_paths", required=False),
    )

    output_ports = (
        OutputPort("scores", ArtifactKind.TABULAR_SCORES, "best_scores_csv"),
        OutputPort("poses", ArtifactKind.POSE_COLLECTION, "poses_dir"),
        OutputPort("pose_manifest", ArtifactKind.POSE_MANIFEST, "pose_manifest_csv", required=False),
    )


class GninaTool(ToolPlugin):
    """Plugin entry class for gnina workflows."""

    section = "docking"
    name = "gnina"
    config_cls = GninaConfig
    workflow_cls = GninaWorkflow
    input_ports = (
        InputPort("receptor", ArtifactKind.PROTEIN_STRUCTURE, "receptor_path"),
        InputPort("ligand", ArtifactKind.MOLECULE_COLLECTION, "ligand_path", required=False),
        InputPort("ligands", ArtifactKind.MOLECULE_COLLECTION, "ligand_paths", required=False),
        InputPort("flex", ArtifactKind.PROTEIN_STRUCTURE, "flex_path", required=False),
        InputPort("flexdist_ligand", ArtifactKind.FILE, "flexdist_ligand_path", required=False),
        InputPort("autobox_ligand", ArtifactKind.FILE, "autobox_ligand_path", required=False),
        InputPort("cnn_model", ArtifactKind.FILE, "cnn_model", required=False),
    )
    output_ports = (
        OutputPort("pose_manifest", ArtifactKind.POSE_MANIFEST, "pose_manifest_csv", required=False),
        OutputPort("scores", ArtifactKind.TABULAR_SCORES, "best_scores_csv"),
        OutputPort("poses", ArtifactKind.POSE_COLLECTION, "poses_dir"),
        OutputPort(
            "flexible_complexes_dir",
            ArtifactKind.DIRECTORY,
            "flexible_complexes_dir",
            required=False,
        ),
        OutputPort(
            "flexible_complexes_manifest",
            ArtifactKind.POSE_MANIFEST,
            "flexible_complexes_manifest_csv",
            required=False,
        ),
        OutputPort(
            "flexible_complexes",
            ArtifactKind.COMPLEX_STRUCTURE,
            "flexible_complexes_manifest_csv",
            required=False,
            path_collection_column="complex_file",
        ),
        OutputPort(
            "flexible_proteins",
            ArtifactKind.PROTEIN_STRUCTURE,
            "flexible_complexes_manifest_csv",
            required=False,
            path_collection_column="protein_file",
        ),
        OutputPort(
            "flexible_ligand_poses",
            ArtifactKind.POSE_COLLECTION,
            "flexible_complexes_manifest_csv",
            required=False,
            path_collection_column="ligand_pose_file",
        ),
    )


# The installed pipeline remains usable with pre-Host Core versions.
from importlib.util import find_spec

if find_spec("caddforge.host") is not None:
    from importlib import import_module

    if hasattr(import_module("caddforge.host.catalog"), "host_outputs"):
        from .portable import configure

        for plugin in (GninaTool, IDockYaTool, UniDockTool):
            configure(plugin)
