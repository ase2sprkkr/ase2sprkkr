"""Shared input options and validation for native XRAYSPEC tasks."""

from ....common.configuration_expressions import And, Equal, NotIn, Value, WarnIf
from ....common.grammar_types import Integer, Keyword, Real, SetOf
from ....sprkkr.sprkkr_grammar_types import CoreShell
from ...input_parameters_definitions import InputValueDefinition as V
from ..sections import TASK
from .geometry import frame_angles


warn_nr_mode = WarnIf(
    NotIn("MODE.MODE", ("NREL", "SREL")),
    "Native spectroscopy forces IREL=min(1,IREL); use explicit SREL or NREL for clarity.",
)


def XRAY_TASK(task, add=(), *, core_always_added=False, frame_default=None, frame_expert=False):
    """Common XRAYSPEC options with task-specific additions and defaults."""
    return TASK(task, add=[
        V("IT", Integer(min=1), 1, is_always_added=core_always_added, info="Atom type index, not site index."),
        V("CL", CoreShell(max_n=5), "2P", is_always_added=core_always_added, info="Initial core shell."),
        V("ME", Keyword("ADA", "NAB", "GRV"), "ADA", is_always_added=False),
        V("POLOBS", Keyword("S", "C"), "S", is_always_added=False,
          info="Spherical (+,-,z) or Cartesian (x,y,z) polarization."),
        V("DIPOL", Integer(min=0, max=1), 0, is_always_added=False,
          warning_condition=WarnIf(And(Equal("TASK.ME", "NAB"), Equal("TASK.DIPOL", 0)),
              "ME=NAB forces DIPOL=1 in XRAYSPEC."),
          info="0 includes non-dipole terms; NAB forces 1."),
        *frame_angles(frame_default, expert=frame_expert),
        *add,
        V("GFCONVRH", False), V("WRREGIRR", False),
        V("NONDIPE2", False),
        V("NONDIPM1", False, warning_condition=WarnIf(
            And(Value("TASK.NONDIPE2"), Value("TASK.NONDIPM1")),
            "NONDIPE2 takes precedence over NONDIPM1.")),
    ])


def TAUCORE(*, info):
    return V("TAUCORE", SetOf(Real(min=0), min_length=1, max_length=2),
             is_optional=True,
             info="Core-level widths in eV; zero uses tabulated widths. If fewer widths than levels are supplied, the last width is repeated. " + info)
