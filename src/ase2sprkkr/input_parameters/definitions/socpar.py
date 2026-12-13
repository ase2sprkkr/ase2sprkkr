"""SOCPAR: single-site SOC and exchange parameters (SPR-KKR 9.7)."""
from ...common.configuration_expressions import IsSet, First, Equal, Not, WarnIf
from ...common.grammar_types import Integer
from ..input_parameters_definitions import InputParametersDefinition, InputSectionDefinition as Section, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, STRCONST, TASK, TAU


task = TaskDefinition(
    "SOCPAR",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=(
        TaskFile("{DATASET_ADSI}_soc_*.agr", kind="pattern"),
        TaskFile("{DATASET_ADSI}_exc_*.agr", kind="pattern"),
    ),
)



def definition():
    energy = ENERGY(single_contour=True, allow_single_point=True, emax=None, grid=1, ne=300)
    energy["SPLITSS"].fixed_value = False
    energy["ImE"].fixed_value = 0.0
    energy["GRID"].warning_condition = WarnIf(Not(Equal(First("ENERGY.GRID"), "1")),
        "SOCPAR uses the real part of ETAB; GRID=1 supplies a direct real-energy scan. "
        "Complex contours are projected onto the real axis.")
    mode = MODE(allowed_op=("NONE", "BROOKS", "SIGMA"), warning_condition=WarnIf(Not(Equal("MODE.MODE", "FREL")),
        "SOCPAR uses relativistic wave-function channels and forces BS-SOC; "
        "non-fully-relativistic MODE settings are unverified."))
    mode["SOC"].warning_condition = WarnIf(IsSet("MODE.SOC", explicit=True),
        "SOCPAR overwrites MODE.SOC scaling with SOCTL=1e-3.")
    return InputParametersDefinition(
        "socpar",
        [
            CONTROL("SOCPAR"),
            mode,
            TAU(),
            energy,
            Section("SITES", [V("NL", Integer(min=2, max=51), 3,
                info="Common angular momentum cutoff (NL = l_max + 1)",
                description="Use the same angular-momentum cutoff for every atomic type: the calculation needs "
                            "wave functions for every type up to the common cutoff. "
                            "NL>=2 includes p states; "
                            "NL<=51 is required by the output format.")]),
            STRCONST(),
            TASK("SOCPAR"),
        ],
        info="Calculate single-site spin-orbit and exchange parameters (ASA, serial).",
        description="All atomic types and l=1..NL-1 are evaluated. "
                    "SPR-KKR forces BS-SOC, suppresses the magnetic field and sets SOC scaling to 1e-3. "
                    "FULLPOT, DMFT and LDA+U are unsupported. SPR-KKR 9.7 labels the exchange parameters as eV although the numerical values are in Ry."
    )
