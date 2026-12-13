"""DOS input-parameter definition."""

from ...common.configuration_expressions import And, Contains, Equal, WarnIf
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_CACHE, TAU_OUTPUT
from .sections import CONTROL, TAU, RDTAU, WRTAU, ENERGY, TASK, SITES, MODE, CPA, STRCONST


task = TaskDefinition(
    "DOS",
    executable="kkrgen",
    supports={"3d", "2d", "embedded"},
    mpi=True,
    output_reader="DOS",
    cache_files=(TAU_CACHE,),
    output_files=(TAU_OUTPUT,),
    result_files=(TaskFile("{DATASET_ADSI}.dos", type="DOS", result_name="DOS"),),
)


def dos_energy():
    """Energy mesh for the native DOS and TDOBS energy loop."""
    energy = ENERGY(emax=1.0, grid=3, ne=300, ime=0.01)
    energy["ImE"].type.min = 0
    energy["ImE"].warning_condition = WarnIf(
        And(Contains("ENERGY.GRID", "3"), Equal("ENERGY.ImE", 0)),
        "DOS with GRID=3 and ImE=0 is evaluated on the real axis without "
        "imaginary-energy broadening, which may cause numerical convergence problems.",
    )
    return energy


def definition():
    return InputParametersDefinition(
        "dos",
        [
            CONTROL("DOS", add=[RDTAU(), WRTAU()]),
            MODE(),
            TAU(directory=True),
            dos_energy(),
            SITES(),
            STRCONST(),
            CPA(),
            TASK("DOS"),
        ],
        info="DOS - The density of states computation",
    )
