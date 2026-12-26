"""Host declarations for reviewed docking inputs and worker-owned pose artifacts."""

from dataclasses import replace
from functools import partial
from pathlib import Path
from typing import Any
import re

from caddforge.core import OutputPort
from caddforge.core.molecule_files import iter_sdf_records
from caddforge.host import (
    Capabilities,
    Cardinality,
    Column,
    HostSpec,
    InputSemantics,
    Item,
    OutputSemantics,
    Requirement,
    Requirements,
)

ROWS = Cardinality(0, None)
BOX = (
    "center_x",
    "center_y",
    "center_z",
    "size_x",
    "size_y",
    "size_z",
    "seed",
    "exhaustiveness",
    "num_modes",
    "scoring",
)
OPTIONS = {
    "gnina": BOX
    + (
        "score_only",
        "local_only",
        "randomize_only",
        "minimize",
        "pose_sort_order",
        "cnn_scoring",
        "autobox_add",
        "flexdist",
        "flexres",
        "no_gpu",
    ),
    "unidock": BOX + ("batch_size", "search_mode", "run_ligandprep"),
    "idockya": ("grid_dimension", "num_workers"),
}
COLUMNS = (
    Column("source_id", "source_id"),
    Column("ligand_id", "ligand_id"),
    Column("pose_id", "derived_id"),
    Column("pose_rank", "engine order within ligand", ranking="ascending"),
    Column("pose_port", "SDF result key"),
    Column("sdf_record", "one-based pose record"),
    Column("coordinate_frame", "coordinate frame"),
    Column("receptor_policy", "static or flexible"),
    Column("receptor_member", "receptors:zip member"),
    Column("receptor_sha256", "receptor state SHA-256"),
    Column("mode", "execution mode"),
    Column("scene_error", "unavailable association"),
)
CNN_COLUMNS = (
    Column("CNNscore", "CNN score", ranking="descending"),
    Column("CNNaffinity", "CNN affinity", ranking="descending"),
)


def inspect(
    engine: str, name: str, value: Path, index: int, settings: dict[str, Any]
) -> Item:
    """Use the title retained by the native worker as a unique source key."""
    fmt = value.suffix.lower()[1:]
    if engine == "gnina" and settings.get("no_gpu") is not True:
        raise ValueError("Select no_gpu=true for local CPU execution")
    if engine == "unidock" and not settings.get("batch_size"):
        raise ValueError("Select a positive batch_size to retain ligand identities")
    if not value.stat().st_size:
        raise ValueError("Empty input")
    if fmt != "sdf":
        return Item(format=fmt, records=(name,))
    records = []
    seen = set()
    for record in iter_sdf_records(value):
        if "M  END" not in record:
            raise ValueError("Incomplete SDF record")
        key = record.splitlines()[0].strip() if name.startswith("ligand") else name
        if (
            not re.fullmatch(
                r"[A-Za-z0-9][A-Za-z0-9_.-]{0,126}[A-Za-z0-9]|[A-Za-z0-9]", key
            )
            or key in seen
        ):
            raise ValueError(
                "Use unique SDF titles with 1–128 safe identifier characters"
            )
        if name.startswith("ligand") and re.search(
            r"(?im)^\s*>\s*<(minimizedAffinity|CNNscore|CNNaffinity|Uni-DockRESULT|CADDForge_ligand_id)>",
            record.replace(" ", ""),
        ):
            raise ValueError("Remove engine result properties before docking")
        if engine in {"unidock", "gnina"} and "V3000" in record:
            raise ValueError("Docking batches require V2000")
        seen.add(key)
        records.append(key)
    return Item(format=fmt, records=tuple(records))


def requirements(engine: str) -> Requirements:
    """Keep setup available when local engine execution is unavailable."""
    if engine == "idockya":
        local = (
            Requirement(
                kind="package",
                name="pyocl-idor",
                versions=">=0.8.3",
                remedy="Install pyocl-idor",
            ),
            Requirement(
                kind="executable",
                name="java",
                arguments=("-version",),
                version_pattern=r'version "(\d+)',
                versions=">=21",
                remedy="Use Java 21 or newer",
            ),
        )
    else:
        local = (
            Requirement(
                kind="executable", name=engine, remedy=f"Install {engine} on PATH"
            ),
        )
        if engine == "unidock":
            local += (
                Requirement(
                    kind="executable",
                    name="unidocktools",
                    arguments=("--help",),
                    remedy="Install UniDock preparation commands on PATH",
                ),
                Requirement(
                    kind="executable",
                    name="nvidia-smi",
                    arguments=("--query-gpu=index", "--format=csv,noheader"),
                    version_pattern=r"^(\d+)",
                    remedy="Expose an NVIDIA GPU and driver",
                ),
                Requirement(
                    kind="package",
                    name="caddforge-unidock-tools",
                    remedy="Install the UniDock preparation tools",
                ),
            )
    return Requirements(planning=(), local=local)


def configure(tool: type) -> None:
    """Keep pipeline aliases and private engine paths separate from Host assets."""
    engine = tool.name
    tool.host_spec = HostSpec(
        editable=OPTIONS[engine],
        requirements=requirements(engine),
        setup=Capabilities(optional=("workbench.v1",)),
        execution=Capabilities(),
        results=Capabilities(),
    )
    ligand = "ligand_multisdf" if engine == "unidock" else "ligand"
    formats = {
        "receptor": {
            "idockya": ("sdf",),
            "gnina": ("pdb",),
            "unidock": ("pdb", "pdbqt"),
        }[engine],
        ligand: ("sdf",),
        "native_ligand": ("sdf",),
        "flex": ("pdbqt",),
        "flexdist_ligand": ("sdf",),
        "autobox_ligand": ("sdf",),
        "reference_ligand": ("sdf",),
    }
    box = {
        "gnina": "Provide all center and size values in Å or one autobox ligand. Set no_gpu=true.",
        "unidock": "Provide center in Å or one reference ligand. Set positive batch_size. Requires NVIDIA GPU.",
        "idockya": "A single native ligand defines the grid.",
    }[engine]
    tool.host_input_ports = tuple(
        replace(
            p,
            required=p.required or p.name == ligand,
            semantics=InputSemantics(
                p.name,
                formats[p.name],
                ordered=True,
                records_per_item=Cardinality(1, None)
                if p.name == ligand
                else Cardinality(),
                constraints=(
                    box,
                    "Remove existing docking score tags. Unique SDF title IDs, 1–128 ASCII alphanumerics with internal . _ -",
                )
                if p.name == ligand
                else ("Requires matching per-pose receptor for scenes",)
                if p.name.startswith("flex")
                else (),
            ),
        )
        for p in tool.input_ports
        if p.name in formats
    )
    tool.inspect_host_input = staticmethod(partial(inspect, engine))
    metric = "iDockYa score" if engine == "idockya" else "docking energy"
    unit = None if engine == "idockya" else "kcal/mol"
    tool.host_output_ports = (
        OutputPort(
            "pose_records",
            "file",
            "pose_records",
            semantics=OutputSemantics(
                "per-pose associations or explicit absence",
                "csv",
                "table",
                records_per_item=ROWS,
                columns=COLUMNS
                + (CNN_COLUMNS if engine == "gnina" else ())
                + (
                    Column("pose_score", metric, unit, ranking="ascending"),
                    Column(
                        "best_score", "ligand best " + metric, unit, ranking="ascending"
                    ),
                ),
            ),
        ),
        OutputPort(
            "receptors",
            "file",
            "receptors",
            required=False,
            semantics=OutputSemantics("verified receptor states", "zip", "artifact"),
        ),
        *(
            OutputPort(
                k + "_poses",
                "file",
                k + "_poses",
                required=False,
                semantics=OutputSemantics(
                    "exact records indexed by pose_records",
                    "sdf",
                    "pose",
                    records_per_item=ROWS,
                    unit="Å",
                    coordinate_frame="docking_coordinates",
                    receptor=k,
                ),
            )
            for k in ("static", "flexible")
            if engine != "idockya" or k == "static"
        ),
    )
