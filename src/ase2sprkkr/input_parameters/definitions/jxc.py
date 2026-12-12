"""JXC task definition."""

from ...common.configuration_expressions import Value
from ...common.generated_configuration_definitions import GeneratedValueDefinition
from ...common.grammar_types import flag, Integer, SetOf
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import (
    InputParametersDefinition, InputValueDefinition as V, InputSectionDefinition as Section,
)
from ..expressions import RequestedTask
from .sections import CONTROL, TAU, ENERGY, SITES, STRCONST, MODE


task_selectors = ("JXC", "DMI")


def _initialize_from_result(parameters, result):
    parameters.ENERGY.EMIN.set_default(result.last_iteration.energy.EMIN())


def definition():
    schema = InputParametersDefinition(
        "jxc",
        [
            CONTROL("JXC"),
            TAU(bzint="POINTS"),
            MODE(warning_condition=_jxc_mode_warning_condition),
            STRCONST(),
            ENERGY(single_contour=True, ne=30, ime=0.01),
            Section(
                "TASK",
                [
                    V("JXC", flag, default_value=_jxc_default, is_required=False,
                      info="Calculate exchange couplings and exchange tensor."),
                    V("DMI", flag, default_value=RequestedTask("DMI"), is_required=False,
                      info="Calculate Dzyaloshinskii-Moriya interaction vectors."),
                    GeneratedValueDefinition("TASK", _selected_task_name),
                    V("HFF", False, info="Enable the hyperfine-field calculation."),
                    V("NSHLCLU", Integer(min=0), is_optional=True,
                      info="Shell count; overrides CLURAD."),
                    V("SELECT", SetOf(str, min_length=1, max_length=100),
                      is_optional=True, info="Included element symbols."),
                    V("EXCLUDE", SetOf(str, min_length=1, max_length=100),
                      is_optional=True, info="Excluded element symbols."),
                    V("QREPONLY", False, info="Treat only representative central sites."),
                    V(
                        "CLURAD",
                        2.2,
                        info="""The radius of a sphere restricting the cluster
        of atoms for which the exchange coupling
        constants will be calculated""",
                    ),
                ],
            ),
            SITES(),
        ],
        task_name=Value("TASK.TASK"),
        initialize_from_result=_initialize_from_result,
        info="JXC / DMI",
        validators=_validate_jxc,
        description="Magnetic E-INTEGRAL JXC/DMI: periodic FREL tensor and DMIVECTOR "
                    "or SP-SREL scalar Jij; embedded CLUGEN supports the FREL "
                    "CLUXCPLTENSOR branch with separate output filenames.",
    )
    schema["CONTROL"]["NONMAG"].warning_condition = _jxc_nonmag_warning_condition
    return schema


def _jxc_default(option):
    """Use the requested task for new inputs; infer native DMI-only on read."""
    requested = option._root.requested_task_name
    if requested is not None:
        return requested == "JXC"
    return not option._parent.DMI()


def _selected_task_name(section):
    return "JXC" if section.JXC() or not section.DMI() else "DMI"


def _jxc_mode_warning_condition(option, why):
    return (
        "JXC task does not support SREL (scalar relativity without spin) or "
        "NREL (no relativity at all) MODE. Please change SCF.MODE, or "
        "the computation will fail."
        if option() in ("SREL", "NREL")
        else None
    )


def _jxc_nonmag_warning_condition(option, why):
    return (
        "JXC task does not support non-magnetic computation. Please disable "
        "CONTROL.NONMAG, or the computation will fail."
        if option()
        else None
    )


@only_complete
def _validate_jxc(parameters):

    jxc = parameters.TASK.JXC()
    dmi = parameters.TASK.DMI()
    mode = parameters.MODE.MODE()

    if not jxc and not dmi:
        yield DataValidityError("At least one of TASK.JXC or TASK.DMI must be enabled.")
    if parameters.CONTROL.NONMAG():
        yield DataValidityError("JXC/DMI requires a magnetic calculation.")
    embedded = parameters.CONTROL.CLUTYPE() == "embedded"
    if dmi and mode is not None:
        yield DataValidityError("DMI requires magnetic FREL.")
    elif embedded and mode is not None:
        # The explicit embedded tensor route (CLUXCPLTENSOR) is FREL-only.
        # In SP-SREL, GEN chooses XCPLJIJ vs CLUXCPLJIJ using IBZINT,
        # which is also needed for host TAUIJ setup. Do not claim that
        # this variant works until its full native workflow is validated.
        yield DataValidityError(
            "Embedded JXC/DMI currently requires FREL (unset MODE.MODE)."
        )
    elif jxc and mode in ("NREL", "SREL"):
        yield DataValidityError("JXC requires magnetic FREL or SP-SREL.")
    if parameters.ENERGY.GRID()[0] != "5":
        yield DataValidityError("JXC/DMI requires one GRID=5 integration contour.")
    if parameters.TAU.BZINT() != "POINTS":
        yield DataValidityError("JXC/DMI requires BZINT=POINTS for host TAUIJ construction.")
    if parameters.TASK.SELECT() is not None and parameters.TASK.EXCLUDE() is not None:
        yield DataValidityError("SELECT and EXCLUDE are mutually exclusive.")
