"""Phase-shift diagnostics, based on PSHIFT in SPR-KKR 9.7."""
from ...common.configuration_expressions import Equal, Not, Value, And, First, IsSet, WarnIf
from ..input_parameters_definitions import InputParametersDefinition
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU


fully_relativistic = Equal(Value("MODE.MODE", allow_dangerous=True), "FREL")


task = TaskDefinition(
    "PSHIFT",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=(TaskFile("{DATASET_ADSI}_pshift_*.agr", kind="pattern"),
                  TaskFile("{DATASET_ADSI}_logdrv_*.agr", kind="pattern", condition=fully_relativistic),
                  TaskFile("{DATASET_ADSI}_t-matrix_*.agr", kind="pattern", condition=Not(fully_relativistic))),
)


def _warn_nl(option, why):
    nl = option(allow_dangerous=False)
    if nl is None or not len(nl) or (why == "set" and not option.is_being_edited()):
        return
    if fully_relativistic(option):
        if max(nl) > 5:
            return "PSHIFT formats 2*j with I1; NL>5 produces invalid legends for j>=11/2."
    elif len(set(nl)) > 1:
        return ("Nonrelativistic PSHIFT fills only each type's local NL but writes global NL curves; "
                "nonuniform SITES.NL may expose uninitialized output entries.")


def definition():
    energy = ENERGY(single_contour=True, allow_single_point=True, emax=1.0, grid=1, ne=300)
    energy["SPLITSS"].fixed_value = False
    energy["ImE"].fixed_value = 0.0
    energy["EMAX"].set_info("Upper absolute energy in Ry; 1 Ry includes the resonance search window")
    energy["GRID"].warning_condition = WarnIf(Not(Equal(First("ENERGY.GRID"), "1")),
        "PSHIFT unwraps phases along the ordered real parts of ETAB. "
        "GRID=1 gives a direct ascending real-energy scan; other grids may repeat or reverse energies.")
    mode = MODE(allowed_op=("NONE", "BROOKS", "SIGMA"))
    mode["SOC"].warning_condition = WarnIf(And(fully_relativistic, IsSet("MODE.SOC", explicit=True)),
        "Relativistic PSHIFT calls DIRBS directly without SOCTL; MODE.SOC does not scale its SOC.")
    sites = SITES()
    sites["NL"].warning_condition = _warn_nl
    return InputParametersDefinition(
        "pshift",
        [
            CONTROL("PSHIFT"),
            mode,
            TAU(),
            energy,
            sites,
            STRCONST(),
            TASK("PSHIFT"),
        ],
        info="Calculate single-site phase shifts and resonance diagnostics (ASA, serial).",
        description="All atomic types are evaluated. "
                    "Supports fully relativistic and NREL/SREL/SP-SREL branches. "
                    "Energies on the output axis are absolute eV, not relative to the Fermi energy. "
                    "FULLPOT, DMFT and LDA+U are unsupported. "
                    "Relativistic output includes logarithmic derivatives; nonrelativistic output includes t matrices."
    )
