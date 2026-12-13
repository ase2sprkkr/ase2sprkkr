"""Absorptive optical conductivity, periodic ASA FREL workflow."""
from ...common.grammar_types import Integer, Real
from ...common.configuration_expressions import ErrorIf, Greater
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .shared.file_manifests import TAU_DIR
from .sections import CONTROL, TAU, MODE, CPA, STRCONST, ENERGY, TASK, SITES, SCF_FULLPOT
from .shared.geometry import frame_angles


task = TaskDefinition(
    "OPTABS",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrchi",
    mpi=False,
    cache_files=(TAU_DIR,),
    result_files=(
        TaskFile("sig_?????_ISPR??_NV.dat", kind="pattern"),
        TaskFile("sig_?????_ISPR??_VC.dat", kind="pattern"),
    ),
)


def definition():
    energy = ENERGY(single_contour=True, emin=False, ime=0.01)
    energy["GRID"].fixed_value = 0
    energy["NE"].fixed_value = 1
    energy["ImE"].type.gt = 0
    return InputParametersDefinition(
        "optabs",
        [
            CONTROL("OPTABS"),
            MODE(allowed_modes=("FREL",), allowed_op=("NONE", "BROOKS")),
            TAU(directory=True, allowed_bzint=("POINTS",)),
            energy,
            SITES(),
            STRCONST(),
            CPA(),
            SCF_FULLPOT(fixed=False),
            TASK("OPTABS", validators=ErrorIf(
                Greater("TASK.NEB", "TASK.NOMEGA"),
                "NOMEGA must be at least NEB to prevent native OMEGATAB overflow.",
                paths=(("TASK", "NEB"), ("TASK", "NOMEGA")),
            ), add=[
                V("OMEGA1", float, fixed_value=0.0, is_always_added=True, info="The lowest nonzero photon energy is OMEGA2/NEB."),
                V("OMEGA2", Real(gt=0), 8.0, info="Maximum photon energy in eV."),
                V("NEB", Integer(min=3), 30, info="Number of initial-state energy points; also determines the photon-energy spacing."),
                V("NOMEGA", Integer(min=3), 100, info="Upper limit on the number of frequency points; NEB determines the actual grid."),
                V("TEMPEL", Real(gt=1), 300.0, info="Electronic temperature in K. SPR-KKR requires temperatures above 1 K for a well-defined calculation."),
                V("NKT", Integer(min=1), 6, info="Thermal energy extension in multiples of kT."),
                *frame_angles(),
            ]),
        ],
        info="Absorptive optical conductivity",
        description="Absorptive optical conductivity for periodic ASA FREL calculations. "
                    "TASK.NEB controls energy and photon grids; initialization ENERGY bounds are unused by OPT_ABS."
    )
