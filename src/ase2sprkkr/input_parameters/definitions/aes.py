"""Fully relativistic Auger electron spectroscopy."""
from ...common.grammar_types import Integer
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_DIR
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "AES", supports={"3d", "2d"}, experimental=True,
    executable="kkrgen", mpi=False,
    input_files=(TAU_DIR,),
    cache_files=("ME", *(f"ME{i}" for i in range(1, 13))),
    result_files=(TaskFile("{DATASET_ADSI}*.{TASK.CL:xray_shell}.aes", kind="pattern"),),
)


def definition():
    energy = ENERGY(emax=None, grid=3, ne=300, ne_min=3, single_contour=True, ime=.01)
    energy["EMAX"].set_info("Native AES forces the upper bound to EF.")
    return InputParametersDefinition(
        "aes",
        [
            CONTROL("AES"),
            MODE(allowed_modes=("FREL",), allowed_op=("NONE", "BROOKS", "SIGMA")),
            TAU(directory=True),
            energy,
            SITES(),
            STRCONST(),
            TASK("AES", add=[
                V("IT", Integer(min=1), 1, is_always_added=False),
                V("CL", CoreShell(max_n=5, max_l=2), "2P", is_always_added=False),
                V("NEME", Integer(min=3), 10, is_always_added=False, info="Number of energies for the coarse matrix-element mesh, limited by the available TAU energies."),
                V("PRINTME", False, info="Print matrix elements for diagnostics."),
                V("PRINTAME", False, info="Print angular-matrix-element diagnostics."),
            ]),
        ],
        info="Fully relativistic Auger electron spectroscopy (ASA, NQ=1).",
        description="Requires an initial-state TAU directory on a uniform increasing mesh with at least three energies. "
                    "Only s, p and d core shells are supported. "
                    "Only single-site systems (NQ=1) are supported. ENERGY.NE must match the number of energies in the TAU file. "
                    "FULLPOT, DMFT and LDA+U are unsupported."
    )
