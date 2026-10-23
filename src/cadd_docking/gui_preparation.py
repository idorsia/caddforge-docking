"""Optional receptor preparation without a runtime dependency on the MD plugin."""

from pathlib import Path

from caddforge.gui import GuiPreparationSpec


def compatibility(config: dict) -> list[str]:
    reasons = []
    if Path(str(config.get("receptor_path", ""))).suffix.lower() != ".pdb":
        reasons.append(
            "Integrated repair accepts PDB receptors; PDBQT and other formats use their existing preparation flow"
        )
    if any(
        config.get(k)
        for k in ("flex_path", "flexres", "flexdist_ligand_path", "flexdist")
    ):
        reasons.append(
            "Prepare flexible receptors independently before defining flexible selections"
        )
    return reasons


def preparation_specs() -> tuple[GuiPreparationSpec, ...]:
    return (
        GuiPreparationSpec(
            "repair-receptor",
            "Structure preparation",
            "md/fix-structure",
            "receptor",
            {"repaired_structure": "receptor"},
            compatibility=compatibility,
        ),
    )
