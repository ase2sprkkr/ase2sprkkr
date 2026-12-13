"""Input options and validation shared by the electron and positron momentum-density tasks."""

import numpy as np
from ....common.configuration_expressions import IsSet, Not
from ....common.grammar_types import Integer, Keyword, Real
from ...input_parameters_definitions import InputValueDefinition as V
from ....common.warnings import DataValidityError, DataValidityWarning

from .geometry import direction_vector


def momentum_options():
    """Common longitudinal and transverse momentum meshes and output modes."""
    return [
        V("PNVEC", direction_vector(), is_optional=True, info="Longitudinal momentum direction."),
        V("PNMAX", Real(min=0), 0.0, info="Longitudinal momentum maximum in atomic units; zero gives one point."),
        V("NPN", Integer(min=1), 50, info="Number of longitudinal momentum points."),
        V("PPVEC1", direction_vector(), is_optional=True, info="First transverse momentum direction."),
        V("PPVEC2", direction_vector(), is_optional=True,
          condition=Not(IsSet("TASK.PNVEC", allow_dangerous=True)),
          info="Second transverse momentum direction; ignored when PNVEC is specified."),
        V("PPMAX", Real(min=0), 10.0, info="Transverse momentum maximum in atomic units."),
        V("NPP", Integer(min=1), 50, info="Number of transverse momentum points."),
        V("MEMODE", Integer(min=1, max=2), 1, info="1 interpolates radial matrix elements; 2 evaluates each momentum."),
        V("NPMAX", Integer(min=2, max=10000), 250, info="Radial interpolation point count for MEMODE=1."),
        V("USE_PEQUIV", Integer(min=0, max=2), 0, info="Momentum symmetry reuse mode."),
        V("OUTPUT_MODE", Keyword("MD2D", "EMD2D"), name_in_grammar=False, is_optional=True,
          info="Two-dimensional momentum density integrated along PNVEC (MD2D), or a momentum-density cut (EMD2D)."),
        V("SHIFT", Keyword("SHFT", "SHFT_PP", "SHFT_PN"), name_in_grammar=False, is_optional=True,
          info="Center both, transverse or longitudinal momentum grids, respectively."),
        V("INSIDE_SPHERE", False),
        V("SQQ_RESOLVED", False),
    ]


def _validate_geometry(task):
    names = ("PNVEC", "PPVEC1", "PPVEC2")
    if any(task[name].is_allowed() and task[name].is_dangerous() for name in names):
        return
    normal, first, second = (task[name](allow_dangerous=False) for name in names)
    if normal is not None:
        pair, pair_names = (normal, first), ("PNVEC", "PPVEC1")
    else:
        if (first is None) != (second is None):
            yield DataValidityError("Without PNVEC, supply both PPVEC1 and PPVEC2 or neither.",
                                    paths=("TASK.PPVEC1", "TASK.PPVEC2"))
        pair, pair_names = (first, second), ("PPVEC1", "PPVEC2")
    if all(value is not None for value in pair):
        a, b = pair
        norms = np.linalg.norm(a) * np.linalg.norm(b)
        if norms and abs(np.dot(a, b)) > 1e-10 * norms:
            yield DataValidityError("Momentum basis vectors must be perpendicular; native code does not orthogonalize them.",
                                    paths=[f"TASK.{name}" for name in pair_names])


def validate_momentum(TASK, why, *, sqq_2d=True):
    """Validate momentum geometry and native output-mode combinations."""
    if why == "set":
        return
    yield from _validate_geometry(TASK)

    shift = TASK.SHIFT(allow_dangerous=False)
    mode = TASK.OUTPUT_MODE(allow_dangerous=False)
    pnmax = TASK.PNMAX(allow_dangerous=False)
    for axis, bound, label in (("PP", TASK.PPMAX(allow_dangerous=False), "transverse"),
                               ("PN", pnmax, "longitudinal")):
        # The native reader collapses near-zero ranges and EMD2D's longitudinal grid.
        if (bound is not None and bound <= 1e-8) or (axis == "PN" and mode == "EMD2D"):
            continue
        count = "N" + axis
        points = TASK[count](allow_dangerous=False)
        if shift in ("SHFT", "SHFT_" + axis) and points is not None and points % 2 == 0:
            yield DataValidityWarning(f"Shifted {label} grids use {points - 1} points instead of {points}; use odd {count} to retain both endpoints.",
                                    paths=(f"TASK.{count}", "TASK.SHIFT"))
    if mode == "EMD2D" and pnmax is not None and pnmax != 0:
        yield DataValidityError("Native EMD2D applies the longitudinal scaling twice; use PNMAX=0.",
                                paths=("TASK.OUTPUT_MODE", "TASK.PNMAX"))
    if not sqq_2d and TASK.SQQ_RESOLVED(allow_dangerous=False) and mode is not None:
        yield DataValidityError("SQQ_RESOLVED is not implemented for 2D output.",
                                paths=("TASK.SQQ_RESOLVED", "TASK.OUTPUT_MODE"))
    if pnmax == 0 and mode != "EMD2D":
        yield DataValidityWarning("PNMAX=0 collapses the longitudinal grid to one point; set PNMAX for a profile.",
                                  path="TASK.PNMAX")
