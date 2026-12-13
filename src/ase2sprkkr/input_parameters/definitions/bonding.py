"""Experimental molecular bonding analysis (SPR-KKR 9.7)."""
from ...common.configuration_expressions import Equal, WarnIf
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "BONDING",
    supports=(),
    experimental=True,
    executable="kkrgen",
    mpi=False,
    output_files=("fort.22",),
)


def definition():
    tau = TAU(fixed_bzint="CLUSTER", fixed_mol=True, nshlclu=0)
    energy = ENERGY(single_contour=True, emax=1.0, grid=3, ne=300, ne_min=2, ime=0.01)
    energy["EMAX"].set_info("Explicit upper scan bound in Ry")
    return InputParametersDefinition(
        "bonding",
        [
            CONTROL("BONDING"),
            # SP-SREL bonding analysis uses two spin blocks.
            MODE(allowed_modes=("FREL", "SP-SREL"), warning_condition=WarnIf(
                Equal("MODE.MODE", "SP-SREL"),
                "BONDING SP-SREL uses a two-spin-block scratch TAU workflow; compatibility is not established.")),
            tau,
            energy,
            SITES(),
            STRCONST(),
            TASK("BONDING"),
        ],
        info="Experimental bonding analysis of molecular site 1.",
        description="SPR-KKR 9.7 does not provide the scattering-path data required for bonding analysis; "
                    "the workflow needs repair before numerical use. Rotated moments (KMROT!=0) are unsupported."
    )
