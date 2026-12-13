"""Periodic ASA FREL DC conductivity, surface or sea plus surface."""
from ...common.configuration_expressions import If, In, WarnIf
from ...common.grammar_types import Integer, SetOf
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, TAU, MODE, CPA, STRCONST, ENERGY, TASK, SITES, SCF_FULLPOT
from .sections.energy import ENERGY_NE_GT_ONE
from .shared.geometry import frame_angles


task = TaskDefinition(
    "SIGMA",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrchi",
    mpi=False,
    result_files=(TaskFile("sigma?????.dat", kind="pattern"),),
)


def _validate_sigsproj(value):
    if value[0] not in (1, 9):
        return "The first SIGSPROJ must be 1 or 9, as required by native SIG."
    return len(value) == len(set(value)) or "SIGSPROJ must not contain duplicates."

def definition():
    energy = ENERGY(allowed_grids=(0, 5), single_contour=True, ne=1, ime=0.01)
    energy["GRID"].fixed_value = If(ENERGY_NE_GT_ONE, [5], [0])
    energy["ImE"].type.gt = 0
    return InputParametersDefinition(
        "sigma",
        [
            CONTROL("SIGMA"),
            # SP-SREL is unsupported; nonmagnetic NREL and SREL have a separate conductivity branch.
            MODE(allowed_modes=("FREL", "NREL", "SREL"), allowed_op=("NONE", "BROOKS"),
                 warning_condition=WarnIf(In("MODE.MODE", ("NREL", "SREL")),
                     "SIGMA NREL/SREL uses only response projector 9; the complete workflow is unverified.")),
            TAU(allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("SIGMA", add=[
                V("SIGSPROJ", SetOf(Integer(min=1, max=16), min_length=1, max_length=16,
                                  condition=_validate_sigsproj), is_optional=True,
                  info="Response operator indices; first must be 1 or 9. Omitted native FREL selection is 1..16; NREL/SREL always uses projector 9."),
                V("SP_NO_ALPHA", False, info="Disable alpha part of the spin-polarization operator."),
                V("SP_NO_NABLA", False, info="Disable nabla part of the spin-polarization operator."),
                V("NOSYMSIG", False, info="Disable symmetry in both the response and electronic-structure calculations."),
                *frame_angles(),
            ]),
        ],
        info="DC conductivity and selected response tensors",
        description="Standard periodic ASA Kubo-Streda SIGMA (NREL/SREL not verified numerically). Default NE=1 omits the Fermi-sea integral; "
                    "set NE>1 to include it (GRID is selected automatically). The Fermi-surface contribution is evaluated at EF+i*ImE. "
                    "Layer, NLCPA, PROJECT, thermal, many-body and MPI calculations have not been verified."
    )
