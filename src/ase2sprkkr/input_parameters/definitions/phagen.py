"""PHAGEN input-parameter definition."""


from ...common.configuration_expressions import Value
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, TASK, TAU, ENERGY, SCF, MODE


task = TaskDefinition(
    "PHAGEN",
    supports={"3d", "2d"},
    executable="kkrscf",
    mpi=False,
    result_files=tuple(TaskFile("{CONTROL.POTFIL}" + suffix,
                                condition=Value("CONTROL.POTFIL"))
                       for suffix in ("_ex_sprkkr", ".only_coulomb_new")),
)


def definition():
    return InputParametersDefinition(
        "phagen",
        [
            CONTROL("PHAGEN"),
            MODE(allowed_op=("NONE", "BROOKS", "SIGMA")),
            TAU(),
            ENERGY(allowed_grids=range(12), single_contour=True),
            SCF(phagen=True),
            TASK("PHAGEN"),
        ],
        info="Export radial potential, charge density and Coulomb potential for PHAGEN/MsSpec.",
        description="Requires an existing non-spin-polarized ASA VWN potential with NT=1, no CPA/NLCPA "
                    "and no thermal fluctuations. The export performs one Hartree SCF step with NITER=1 "
                    "and MIX=1 regardless of the input values, writing POTFIL_ex_sprkkr and "
                    "POTFIL.only_coulomb_new. No phase shifts are calculated.",
    )
