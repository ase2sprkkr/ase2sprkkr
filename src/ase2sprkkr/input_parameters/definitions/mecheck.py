"""Matrix-element consistency diagnostics."""

from ...common.configuration_definitions import switch
from ...common.configuration_expressions import And, Equal, IsSet, Or, Value, WarnIf
from ...common.grammar_types import Integer, Keyword, SetOf
from ...sprkkr.sprkkr_grammar_types import CoreShell
from ...common.warnings import DataValidityError, DataValidityWarning, only_complete
from ..input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ..task_definition import TaskDefinition
from ..task_file import TaskFile
from .sections import CONTROL, ENERGY, MODE, SITES, STRCONST, TASK, TAU
from .sections.energy import AUXILIARY_MESH, ENERGY_NE_GT_ONE, RUNELOOP, conditional_energy_parameters


core_energy_scan = And(Equal("TASK.INITIALSTATE", "CORE"), ENERGY_NE_GT_ONE)


task = TaskDefinition(
    "MECHECK",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    # SPR-KKR 9.7 does not produce the J-to-Z consistency-check files.
    result_files=tuple(TaskFile(f"MPZAZB_{polarization}_*-*-*.dat", kind="pattern",
                                condition=core_energy_scan)
                       for polarization in ("-", "z", "+")),
)


@only_complete
def _validate_core_nl(option):
    shell = option(allow_dangerous=False)
    nl = option._root.SITES.NL(allow_dangerous=False)
    if shell is not None and nl is not None and len(set(nl)) == 1:
        if "SPDF".index(shell[1]) >= int(nl[0]):
            return DataValidityError("The selected core orbital requires SITES.NL > l.")


def _warn_near_zero_energy(option, why):
    if why != "set" or option.is_being_edited():
        value = option(allow_dangerous=False)
        if value is not None and abs(complex(*value)) < 1e-6:
            return (f"SPR-KKR replaces TASK.{option.name} with its BAND default "
                    "when its magnitude is <1e-6.")


@only_complete
def _validate_mecheck(parameters):
    TASK = parameters.TASK
    if TASK.INITIALSTATE(allow_dangerous=False) == "BAND" and any(
        parameters.ENERGY[name].is_set() for name in
        ("GRID", "NE", "ImE", "EMIN", "EMAX", "EMINEV", "EMAXEV")
    ):
        yield DataValidityWarning(
            "MECHECK BAND uses TASK.ERYDI and TASK.ERYDF; ENERGY does not select these energies.")


def definition():
    energy = ENERGY(
        allow_single_point=True, emax=None, grid=3, ne=1, ime=0.01,
        split_grid_condition=RUNELOOP,
    )
    energy["EMAX"].set_info("Upper CORE final-state energy in Ry; omitted means the Fermi energy")
    conditional_energy_parameters(energy, Or(Equal("TASK.INITIALSTATE", "CORE"), AUXILIARY_MESH))
    return InputParametersDefinition(
        "mecheck",
        [
            CONTROL("MECHECK"),
            MODE(allowed_modes=("FREL",), allowed_op=("NONE", "BROOKS", "SIGMA")),
            TAU(),
            energy,
            SITES(),
            STRCONST(),
            TASK("MECHECK", add=[
                V("ITSEL", Integer(min=1), 1, is_always_added=False,
                  info="One-based atomic-type index; native default 1."),
                V("PRINT", int, Value("CONTROL.PRINT"), is_required=False, is_always_added=False,
                  info="Output verbosity for the matrix-element comparison; overrides CONTROL.PRINT."),
                V("INITIALSTATE", Keyword("BAND", "CORE"), "BAND", is_always_added=False),
                *switch("INITIALSTATE", {
                    "CORE": [
                        V("CL", CoreShell(max_n=6), "2P", is_always_added=False,
                          validators=_validate_core_nl, info="Initial core shell."),
                    ],
                    "BAND": [
                        V("ERYDI", SetOf(float, length=2), [0.5, 0.01], is_always_added=False,
                          warning_condition=_warn_near_zero_energy,
                          info="Initial BAND energy {real, imaginary} in Ry. Omitted or near-zero means {0.5,0.01}."),
                        V("ERYDF", SetOf(float, length=2), [0.8, 0.01], is_always_added=False,
                          warning_condition=_warn_near_zero_energy,
                          info="Final BAND energy {real, imaginary} in Ry. Omitted or near-zero means {0.8,0.01}."),
                    ],
                }),
                V("NONMAG", False, info="Suppress the magnetic field of the selected atomic type."),
                V("NMEFORM", Integer(min=1, max=3), 3, is_always_added=False,
                  warning_condition=WarnIf(IsSet("TASK.NMEFORM", explicit=True),
                      "SPR-KKR 9.7 overwrites TASK.NMEFORM with 2: only NAB and ADA are compared."),
                  info="SPR-KKR 9.7 always uses NMEFORM=2 (comparison of NAB and ADA)."),
            ]),
        ],
        validators=_validate_mecheck,
        info="Compare NAB and ADA matrix elements (fully relativistic, serial).",
        description="BAND uses two complex TASK energies; CORE uses CL and the ENERGY mesh. "
                    "Full-potential branches exist but are numerically unverified. "
                    "The J-to-Z consistency test is disabled in the distributed SPR-KKR 9.7 source."
    )
