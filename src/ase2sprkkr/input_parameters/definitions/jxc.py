"""JXC task definition."""

from ...common.configuration_expressions import In, Value, WarnIf
from ...common.generated_configuration_definitions import GeneratedValueDefinition
from ...common.grammar_types import flag
from ...common.warnings import DataValidityError, only_complete
from ..input_parameters_definitions import (
    InputParametersDefinition, InputValueDefinition as V, InputSectionDefinition as Section,
)
from ..expressions import RequestedTask
from .sections import CONTROL, TAU, ENERGY, SITES, STRCONST, MODE
from .shared.geometry import cluster_options


task_selectors = ("JXC", "DMI")


def _initialize_from_result(parameters, result):
    parameters.ENERGY.EMIN.set_default(result.last_iteration.energy.EMIN())


def _jxc_default(option):
    """Use the requested task for new inputs; infer native DMI-only on read."""
    requested = option._root.requested_task_name
    if requested is not None:
        return requested == "JXC"
    return not option._parent.DMI()


def _selected_task_name(section):
    return "JXC" if section.JXC() or not section.DMI() else "DMI"


@only_complete
def _validate_jxc(parameters):
    jxc = parameters.TASK.JXC()
    dmi = parameters.TASK.DMI()
    mode = parameters.MODE.MODE()

    if not jxc and not dmi:
        yield DataValidityError("At least one of TASK.JXC or TASK.DMI must be enabled.",
                                paths=(("TASK", "JXC"), ("TASK", "DMI")))
    embedded = parameters.CONTROL.CLUTYPE() == "embedded"
    if dmi and mode != "FREL":
        yield DataValidityError("DMI requires magnetic FREL.",
                                paths=(("TASK", "DMI"), ("MODE", "MODE")))
    elif embedded and mode != "FREL":
        # Embedded exchange tensors require FREL. The embedded SP-SREL scalar
        # exchange workflow has not been verified.
        yield DataValidityError(
            "Embedded JXC/DMI currently requires FREL.",
            paths=(("CONTROL", "CLUTYPE"), ("MODE", "MODE")),
        )
    elif jxc and mode in ("NREL", "SREL"):
        yield DataValidityError("JXC requires magnetic FREL or SP-SREL.", path=("MODE", "MODE"))


def definition():
    return InputParametersDefinition(
        "jxc",
        [
            CONTROL("JXC", fixed_nonmag=False),
            MODE(
                warning_condition=WarnIf(
                    In("MODE.MODE", ("SREL", "NREL")),
                    "JXC requires MODE.MODE=FREL or SP-SREL.",
                ),
            ),
            TAU(bzint="POINTS", allowed_bzint=("POINTS",)),
            ENERGY(allowed_grids=(5,), single_contour=True, ne=30, ime=0.01),
            SITES(),
            STRCONST(),
            Section(
                "TASK",
                [
                    V("JXC", flag, default_value=_jxc_default, is_required=False,
                      info="Calculate exchange couplings and exchange tensor."),
                    V("DMI", flag, default_value=RequestedTask("DMI"), is_required=False,
                      info="Calculate Dzyaloshinskii-Moriya interaction vectors."),
                    GeneratedValueDefinition("TASK", _selected_task_name),
                    V("HFF", False, info="Enable the hyperfine-field calculation."),
                    *cluster_options(),
                ],
            ),
        ],
        task_name=Value("TASK.TASK"),
        initialize_from_result=_initialize_from_result,
        info="JXC / DMI",
        validators=_validate_jxc,
        description="Magnetic exchange and Dzyaloshinskii-Moriya interactions: periodic FREL exchange tensor and DMI vectors, "
                    "or SP-SREL scalar Jij. Embedded-cluster calculations support the FREL "
                    "exchange tensor.",
    )
