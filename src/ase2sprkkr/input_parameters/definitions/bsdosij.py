"""Experimental site-resolved back-scattering DOS, SPR-KKR 9.7."""
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU
from .shared.geometry import cluster_options


task = TaskDefinition(
    "BSDOSIJ",
    supports=(),
    experimental=True,
    executable="kkrgen",
    mpi=True,
    output_files=(
        "{DATASET_ADSI}_XCPLTEN_Jij.dat",
        TaskFile("{DATASET_ADSI}_XCPLTEN_Jij_*.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}_XCPLTEN_Dij_[xyz]_*.agr", kind="pattern"),
    ),
)


def definition():
    task_section = TASK("BSDOSIJ", add=cluster_options())
    return InputParametersDefinition(
        "bsdosij",
        [
            CONTROL("BSDOSIJ", fixed_nonmag=False),
            MODE(allowed_modes=("FREL",)),
            TAU(bzint="POINTS", allowed_bzint=("POINTS",)),
            ENERGY(allowed_grids=(3,), single_contour=True, emax=None, grid=3, ne=300, ime=0.01),
            SITES(),
            STRCONST(),
            task_section,
        ],
        info="Experimental site-resolved back-scattering DOS.",
        description="Suspected indexing defects in SPR-KKR 9.7 may affect numerical results and output. "
                    "Requires KMROT=0, NKM=NKMMAX and representative sites for each atomic type."
    )
