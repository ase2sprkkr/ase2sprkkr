"""Shared radial plotting selectors and initialization sections."""
from ....common.configuration_expressions import Value, WarnIf
from ...input_parameters_definitions import InputParametersDefinition
from ...task_file import TaskFile
from ..sections import CONTROL, TASK, TAU, ENERGY, MODE, SITES, STRCONST, SCF_FULLPOT
from ..sections.energy import ENERGY_NE_GT_ONE, RUNELOOP


_OUTPUTS = {
    "PLOTPOT": (TaskFile("{DATASET}_V_*.agr", kind="pattern"), TaskFile("{DATASET}_VNS_*.agr", kind="pattern")),
    "PLOTRHO": (TaskFile("{DATASET}_RHO_*.agr", kind="pattern"), TaskFile("{DATASET}_RNS_*.agr", kind="pattern")),
    "PLOTSFN": (TaskFile("{DATASET}_SFN_M*.agr", kind="pattern"),),
}


_OUTPUTS["PLOTPRS"] = (*_OUTPUTS["PLOTPOT"], *_OUTPUTS["PLOTRHO"], *_OUTPUTS["PLOTSFN"])


def plot_sections(task, task_section, *, fixed_fullpot=None):
    """Common startup for plots of stored radial data."""
    energy = ENERGY(allow_single_point=True, emax=None, grid=1, ne=1, split_grid_condition=RUNELOOP)
    energy["EMAX"].set_info("Upper energy for optional energy loops; omitted means the Fermi energy")
    energy["NE"].warning_condition = WarnIf(ENERGY_NE_GT_ONE,
        f"{task} plots stored radial data; ENERGY.NE does not define a plot spectrum.")
    task_section["HFF"].warning_condition = WarnIf(Value("TASK.HFF"),
        f"{task} plots stored radial data and does not run the hyperfine-field calculation loop.")
    return [
        CONTROL(task),
        MODE(allowed_op=("NONE", "BROOKS", "SIGMA")),
        TAU(),
        energy,
        SITES(),
        STRCONST(),
        SCF_FULLPOT(fixed=fixed_fullpot),
        task_section,
    ]


def plot_parameters(task, info):
    sections = plot_sections(task, TASK(task), fixed_fullpot=True if task == "PLOTSFN" else None)
    description = (
        "Plots existing radial data without an SCF or DOS calculation. "
        "ASA writes spherical potentials and densities; FULLPOT adds nonspherical components "
        "and shape functions per radial mesh. DMFT and LDA+U are unsupported."
    )
    if task in ("PLOTPRS", "PLOTRHO"):
        description += " Standalone PLOTRHO has a memory-allocation defect in SPR-KKR 9.7."
    if task == "PLOTSFN":
        description += " Requires an existing FULLPOT potential with shape-function data."
    return InputParametersDefinition(task.lower(), sections, info=info, description=description)
