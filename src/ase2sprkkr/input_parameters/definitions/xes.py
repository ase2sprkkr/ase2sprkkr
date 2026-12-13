"""X-ray emission spectroscopy."""
from ...common.grammar_types import Keyword
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from .shared.file_manifests import TAU_DIR, XRAY_RATE
from .sections import CONTROL, ENERGY, MODE, SITES, TAU
from .shared.xray import XRAY_TASK, TAUCORE


task = TaskDefinition(
    "XES", supports=(), experimental=True, executable="kkrgen", mpi=False,
    cache_files=(TAU_DIR,),
    result_files=(XRAY_RATE,),
)


def definition():
    energy = ENERGY(single_contour=True, emax=None, grid=3, ne=300, ne_min=2, ime=0.01)
    energy["EMAX"].set_info("XES forces the upper bound to EF")
    task_section = XRAY_TASK("XES", add=[
        V("OUTPUT", Keyword("BARN", "MBARN", "SIGMA"), "BARN", is_always_added=False),
        TAUCORE(info="The effect of TAUCORE on the emission rate has not been established."),
    ])
    return InputParametersDefinition(
        "xes",
        [
            CONTROL("XES"),
            MODE(allowed_modes=("FREL",)),
            TAU(directory=True),
            energy,
            SITES(),
            task_section,
        ],
        info="X-ray emission spectroscopy",
        description="Requires an occupied-state TAU directory with NE matching ENERGY.NE, or a workflow producing it. "
                    "The upper energy bound is the Fermi energy. MESPLIT is always enabled."
    )
