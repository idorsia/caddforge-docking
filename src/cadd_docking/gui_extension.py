"""GUI extension manifest for docking tools."""

from __future__ import annotations

from .gui_preparation import preparation_specs

import importlib.resources as resources
from importlib import metadata
from pathlib import Path
from urllib.parse import quote

from fastapi import APIRouter

from caddforge.gui import (
    GuiNavItem,
    GuiRemoteModule,
    GuiToolSpec,
    GuiFieldGroup,
    GuiResultView,
)
from .pose_manifest import docking_analysis

from .gui_api.gnina_api import router as gnina_router
from .gui_api.idockya_api import router as idockya_router
from .gui_api.unidock_api import router as unidock_router

router = APIRouter()
router.include_router(unidock_router)
router.include_router(idockya_router)
router.include_router(gnina_router)


class DockingGuiExtension:
    """GUI extension manifest for docking tools."""

    tools = (
        GuiToolSpec(
            "docking/gnina",
            "GNINA",
            "Dock and score binding poses with neural-network rescoring.",
            "Docking",
            "molecule",
            preparations=preparation_specs(),
            groups=(
                GuiFieldGroup(
                    "Structures",
                    ("receptor_path", "ligand_path", "ligand_paths"),
                    step="inputs",
                ),
                GuiFieldGroup(
                    "Additional inputs",
                    (
                        "flex_path",
                        "flexdist_ligand_path",
                        "autobox_ligand_path",
                        "cnn_model",
                    ),
                    step="inputs",
                    advanced=True,
                ),
                GuiFieldGroup(
                    "Search region",
                    ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z"),
                ),
                GuiFieldGroup(
                    "Sampling and scoring",
                    ("exhaustiveness", "num_modes", "scoring", "cnn_scoring", "seed"),
                ),
            ),
            results=(GuiResultView("poses", path_key="pose_manifest_csv"),),
            analysis_adapter=docking_analysis,
        ),
        GuiToolSpec(
            "docking/unidock",
            "UniDock",
            "Screen ligand libraries with GPU-accelerated docking.",
            "Docking",
            "molecule",
            preparations=preparation_specs(),
            groups=(
                GuiFieldGroup(
                    "Structures",
                    ("receptor_path", "ligand_path", "ligand_multisdf_path"),
                    step="inputs",
                ),
                GuiFieldGroup(
                    "Additional inputs",
                    ("flex_path", "ligand_index_path", "reference_ligand_path"),
                    step="inputs",
                    advanced=True,
                ),
            ),
            results=(GuiResultView("poses", path_key="pose_manifest_csv"),),
            analysis_adapter=docking_analysis,
        ),
        GuiToolSpec(
            "docking/idockya",
            "iDockYa",
            "Explore binding modes with interaction-guided docking.",
            "Docking",
            "molecule",
            preparations=preparation_specs(),
            results=(GuiResultView("poses", path_key="pose_manifest_csv"),),
            analysis_adapter=docking_analysis,
        ),
    )
    plugin_id = "docking"
    display_name = "Docking"
    api_version = "v1"
    ui_compat_version = "1"
    nav_items = [
        GuiNavItem(
            path="/docking",
            label="Docking",
            module="default",
            export="default",
            order=30,
        )
    ]
    remote_modules = [GuiRemoteModule(module="default", export="default")]
    router = router
    frontend_dir = str(resources.files("cadd_docking").joinpath("gui_static"))
    remote_entry = "docking.js"

    def __init__(self) -> None:
        try:
            version = metadata.version("caddforge-docking")
        except metadata.PackageNotFoundError:
            version = "dev"
        static_dir = Path(self.frontend_dir)
        entry_path = static_dir / "docking.js"
        cache_buster = "0"
        try:
            cache_buster = str(entry_path.stat().st_mtime_ns)
        except OSError:
            pass
        version_q = quote(version, safe="")
        self.remote_entry = f"docking.js?v={version_q}&cb={cache_buster}"
