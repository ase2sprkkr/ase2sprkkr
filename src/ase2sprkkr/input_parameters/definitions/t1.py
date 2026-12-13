"""Nuclear spin relaxation."""
from ...common.configuration_expressions import Equal, WarnIf
from ...common.grammar_types import flag
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


task = TaskDefinition(
    "T1",
    supports=(),
    experimental=True,
    executable="kkrgen",
    mpi=False,
)


def definition():
    control = CONTROL("T1", add=[V("RUNELOOP", flag, fixed_value=True, is_required=True,
                                    info="Calculate the scattering-path operator required for nuclear spin relaxation.")])
    control["PRINT"].type.min = 1
    control["PRINT"].default_value = 1
    control["PRINT"].set_info("SPR-KKR 9.7 requires PRINT>=1 for correct initialization.")
    energy = ENERGY(single_contour=True, allow_single_point=True, emin=False)
    energy["GRID"].fixed_value = 3
    energy["NE"].fixed_value = 1
    sites = SITES()
    # NL<=5 fits the ten relativistic angular-momentum channels.
    sites["NL"].type.type.max = 5
    return InputParametersDefinition(
        "t1",
        [
            control,
            MODE(allowed_modes=("FREL", "SP-SREL"), warning_condition=WarnIf(Equal("MODE.MODE", "SP-SREL"),
                "T1 SP-SREL enters RELT1; its relativistic channel assumptions are unverified."), allowed_op=("NONE", "BROOKS", "SIGMA")),
            TAU(),
            energy,
            sites,
            STRCONST(),
            TASK("T1"),
        ],
        info="Nuclear spin relaxation at EF (ASA, serial; SPR-KKR numerical caveats).",
        description="The energy is fixed at EF+i*ImE. "
                    "Nuclear data come from internal tables; no temperature or isotope option is read. "
                    "NREL/SREL, FULLPOT, DMFT and LDA+U are unavailable. PRINT=1 and RUNELOOP "
                    "are needed for correct initialization. SPR-KKR 9.7 additionally "
                    "has a relativistic angular-momentum indexing defect."
    )
