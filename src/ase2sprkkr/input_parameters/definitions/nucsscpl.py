"""Experimental nuclear spin-spin coupling tensor, SPR-KKR 9.7."""
from ...common.grammar_types import flag
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU
from .shared.geometry import cluster_options


task = TaskDefinition(
    "NUCSSCPL",
    supports=(),
    experimental=True,
    executable="kkrgen",
    mpi=False,
    output_files=(
        "{DATASET_ADSI}_A_ij.dat",
        "RK.dat",
        "tab_aij.dat",
        TaskFile("{DATASET_ADSI}_Aij_*.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}_Rij_*.agr", kind="pattern"),
    ),
)


def definition():
    control = CONTROL("NUCSSCPL", fixed_nonmag=True, add=[
        V("FINNUC", flag, fixed_value=False, info="Only point nuclei are supported."),
    ])
    tau = TAU(bzint="POINTS", allowed_bzint=("POINTS",))
    energy = ENERGY(allowed_grids=(5,), single_contour=True, emax=None, ne=30, ime=0.01)
    energy["EMAX"].set_info("GRID=5 uses the Fermi energy")
    task_section = TASK("NUCSSCPL", add=cluster_options(representative=False))
    return InputParametersDefinition(
        "nucsscpl",
        [
            control,
            MODE(allowed_modes=("FREL",)),
            tau,
            energy,
            SITES(),
            STRCONST(),
            task_section,
        ],
        info="Experimental nuclear spin-spin coupling tensor (ASA).",
        description="SPR-KKR 9.7 has memory-management defects at intermediate energies and overwrites "
                    "matrix elements for earlier atomic types. The calculation requires repair before numerical use. "
                    "FULLPOT and rotated moments (KMROT!=0) are unsupported. Isotopes come from internal tables; "
                    "the task does not read isotope or nuclear-moment input parameters."
    )
