"""Paramagnetic current density from integrated Green functions, SPR-KKR 9.7."""
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "JORB",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=("{DATASET}_JORB.dat", "{DATASET}_JORB_UP.dat", "{DATASET}_JORB_DN.dat"),
)


def definition():
    return InputParametersDefinition(
        "jorb",
        [
            CONTROL("JORB"),
            MODE(allowed_modes=("FREL",)),
            TAU(),
            ENERGY(emax=None, ne=30, allowed_grids=(5, 11), single_contour=True),
            SITES(),
            STRCONST(),
            TASK("JORB"),
        ],
        info="Valence paramagnetic current density in the full-potential formalism.",
        description="Requires a fully relativistic serial calculation."
    )
