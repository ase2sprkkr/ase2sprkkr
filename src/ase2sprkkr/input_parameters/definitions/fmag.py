"""Magnetic form factor from integrated densities, SPR-KKR 9.7."""
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "FMAG",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=True,
    result_files=(
        TaskFile("{DATASET_ADSI}_fmag_*.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}_dens_*.agr", kind="pattern"),
    ),
)


def definition():
    energy = ENERGY(emax=None, ne=30, single_contour=True)
    energy["GRID"].fixed_value = 5
    return InputParametersDefinition(
        "fmag",
        [
            CONTROL("FMAG"),
            MODE(allowed_modes=("FREL",)),
            TAU(),
            energy,
            SITES(),
            STRCONST(),
            TASK("FMAG"),
        ],
        info="Magnetic form factor from charge, spin and orbital densities (ASA).",
        description="The momentum mesh is fixed to 100 points. FULLPOT is unsupported. "
                    "A zero magnetic moment can lead to invalid normalization."
    )
