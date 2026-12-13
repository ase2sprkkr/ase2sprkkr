"""SCF input-parameter definition."""

from ...common.configuration_expressions import And, Equal, ErrorIf, Value
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_OUTPUT
from .sections import CONTROL, TAU, WRTAU, ENERGY, SCF, SITES, STRCONST, CPA, MODE, TASK


def _new_potential(parameters):
    embedded = parameters.CONTROL.CLUTYPE() == "embedded"
    potfil = parameters.CONTROL.POTFIL_CLU() if embedded else parameters.CONTROL.POTFIL()
    if embedded and not potfil:
        raise ValueError("Embedded SCF requires CONTROL.POTFIL_CLU")
    if potfil:
        return f"{potfil}_new"


task = TaskDefinition(
    "SCF",
    executable="kkrscf",
    supports={"3d", "2d", "embedded"},
    mpi=True,
    output_reader="SCF",
    cache_files=(TaskFile("{CONTROL.SFNFIL}",
                          condition=And(Value("SCF.FULLPOT"), Value("CONTROL.SFNFIL"))),),
    output_files=(TAU_OUTPUT, TaskFile(_new_potential),
                  TaskFile("*_SCFSTART.dos", optional=True, kind="pattern")),
)


def definition():
    return InputParametersDefinition(
        "scf",
        [
            CONTROL("SCF", add=[WRTAU()]),
            MODE(),
            TAU(directory=True),
            ENERGY(allowed_grids=range(12)),
            SITES(),
            STRCONST(),
            SCF(),
            CPA(),
            TASK("SCF"),
        ],
        info="Calculate a self-consistent potential",
        validators=ErrorIf(
            And(Value("SCF.FULLPOT"), Equal("SCF.ALG", "TCHEBY")),
            "Native TCHEBY is not available with FULLPOT.",
        ),
    )
