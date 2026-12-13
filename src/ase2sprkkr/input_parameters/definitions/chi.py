"""Serial ASA magnetic susceptibility; native iterations are disabled."""
from ...common.grammar_types import Integer
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, TAU, MODE, CPA, STRCONST, ENERGY, TASK, SITES, SCF_FULLPOT


task = TaskDefinition(
    "CHI",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrchi",
    mpi=False,
    result_files=(
        TaskFile("{DATASET_ADSI}*_dens.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}*_chifmag.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}_*_GAMMA-OP.dat", kind="pattern"),
        TaskFile("{DATASET_ADSI}_*_CHI-r.dat", kind="pattern"),
        TaskFile("{DATASET_ADSI}_*_*_I-spin.dat", kind="pattern"),
    ),
    cache_files=("{DATASET_ADSI}.tau", "TKTK_tables"),
)


def definition():
    mode = MODE(
        allowed_modes=("FREL",),
        allowed_op=("NONE", "BROOKS"),
        is_expert=False,
        is_optional=False,
        add=[
            V("PRINT", Integer(min=0), is_optional=True,
              info="Susceptibility output verbosity; overrides CHIPRINT."),
            V("NCHIITER", Integer(min=1, max=1), 1, is_always_added=True,
              info="Only one susceptibility iteration is supported in SPR-KKR 9.7."),
        ],
    )
    return InputParametersDefinition(
        "chi",
        [
            CONTROL("CHI"),
            mode,
            TAU(allowed_bzint=("POINTS",)),
            ENERGY(allowed_grids=(5,), single_contour=True, ne=30, ime=0.01),
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("CHI", add=[
                V("CHIPRINT", Integer(min=0), is_optional=True, info="Output verbosity during preparation of the response calculation."),
                V("NOSYMCHI", False, info="Disable response symmetry; also disables global symmetry."),
            ]),
        ],
        info="Magnetic susceptibility in the serial ASA workflow",
        description="Periodic, fully relativistic ASA calculation with a single susceptibility iteration. MPI and self-consistent magnetization iteration are unavailable. FULLPOT is unavailable in the public version. "
                    "Converge energy and k meshes. Restart, explicit antiferromagnetic signs and manual NEF arrays "
                    "are not supported."
    )
