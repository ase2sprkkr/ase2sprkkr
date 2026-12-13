"""Resonant X-ray scattering."""
from ...common.configuration_expressions import RequireGreater
from ...common.grammar_types import Integer
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .shared.file_manifests import TAU_DIR, XRAY_RATE
from .sections import CONTROL, ENERGY, MODE, SITES, TAU
from .shared.xray import XRAY_TASK, TAUCORE


task = TaskDefinition(
    "XRS", supports=(), experimental=True, executable="kkrgen", mpi=False,
    cache_files=(TAU_DIR,),
    result_files=(XRAY_RATE,),
)


def definition():
    energy = ENERGY(single_contour=True, emin=False, emax=4.0, grid=6, ne=180, ne_min=2, ime=0.01)
    energy["EMAX"].set_info("Explicit upper scan bound in Ry")
    task_section = XRAY_TASK("XRS", add=[
        V("NE3", Integer(min=1), 40, is_always_added=False, info="Points on the third energy integration, GRID=7."),
        V("EMAX3", float, 8.0, is_always_added=False,
          validators=RequireGreater("TASK.EMAX3", "ENERGY.EMAX", "EMAX3 must be above ENERGY.EMAX."),
          info="Third integration upper bound in Ry."),
        V("TSELECT", Integer(min=0, max=2), 0, is_always_added=False, info="0 both terms; 1 resonant; 2 non-resonant."),
        TAUCORE(info="The effect of TAUCORE on the scattering rate has not been established."),
    ])
    return InputParametersDefinition(
        "xrs",
        [
            CONTROL("XRS"),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True),
            energy,
            SITES(),
            task_section,
        ],
        info="Resonant X-ray scattering",
        description="Three-integration resonant scattering tensor; requires NE matching the first TAU contour. "
                    "SPR-KKR 9.7 has an initialization defect that makes the scattering tensor unreliable. "
                    "OUTPUT is forced to SIGMA and MESPLIT to true. The dynamical workflow is unavailable for XRS."
    )
