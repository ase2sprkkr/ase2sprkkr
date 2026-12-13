"""Native PLOT2DPR input selectors and their geometry."""
import numpy as np
from ....common.configuration_expressions import And, Equal, Not, Value, WarnIf
from ....common.grammar_types import DefKeyword, Integer, SetOf
from ....common.warnings import DataValidityError, DataValidityWarning, only_complete
from ...input_parameters_definitions import InputParametersDefinition, InputValueDefinition as V
from ...task_file import TaskFile
from ..sections import TASK
from .plot_selectors import plot_sections


_PLY_OUTPUTS = (
    TaskFile("PLY-V-ASA-*.ply", kind="pattern"),
    "POT-ASA-LINES.ply",
    TaskFile("PLY-V-FP-*.ply", kind="pattern"),
    TaskFile("PLY-V-MT-*.ply", kind="pattern"),
    TaskFile("PLY-FP-RWS-*.ply", kind="pattern"),
    TaskFile("PLY-FP-RATM-*.ply", kind="pattern"),
    "PLY-V-IS.ply",
    TaskFile("PLY-FP-CELL-*.ply", kind="pattern"),
    "PLY-FP-RMT.ply",
    "PLY-FP-CELL-BOUND-V.ply",
    "PLY-FP-CELL-BOUND-0.ply",
    "PLY-FP-RATM.ply",
    "PLY-FP-RWS.ply",
)


def plot_window_options():
    """Cartesian plane window with the native default aspect ratio."""
    return [
        V("AVEC", SetOf(float, length=3), [2., 0., 0.], is_always_added=False,
          info="First plot-window edge in Cartesian coordinates, units ALAT."),
        V("BVEC", SetOf(float, length=3), [0., 2., 0.], is_always_added=False,
          info="Second edge in units ALAT; orthogonalized against AVEC with its length preserved."),
        V("DVEC", SetOf(float, length=3), [0., 0., 0.], is_always_added=False,
          info="Plot-window displacement from the common origin in units ALAT."),
        V("NA", Integer(min=1), 50, is_always_added=False,
          info="Intervals along AVEC; the regular grid has NA+1 points."),
        V("NB", Integer(min=1), is_optional=True,
          info="Intervals along BVEC; if omitted, the number is chosen to give approximately equal spacing along both edges."),
    ]


@only_complete
def validate_plot_window(task):
    a, b = task.AVEC(allow_dangerous=False), task.BVEC(allow_dangerous=False)
    if a is None or b is None:
        return
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    paths = ("TASK.AVEC", "TASK.BVEC")
    if na == 0 or nb == 0 or np.linalg.norm(np.cross(a, b)) <= 1e-12 * na * nb:
        yield DataValidityError("Plot window needs nonzero, nonparallel AVEC/BVEC.", paths=paths)
        return
    if abs(np.dot(a, b)) > 1e-12:
        yield DataValidityWarning(
            "SPR-KKR orthogonalizes BVEC against AVEC while preserving the length of BVEC.", paths=paths)
    count = task.NA(allow_dangerous=False)
    if task.NB(allow_dangerous=False) is None and not task.NB.is_dangerous() and count is not None:
        if int(np.floor(count * nb / na + 0.5)) < 1:
            yield DataValidityError("The native automatic NB rounds to zero; set NB>=1.",
                                    paths=(*paths, "TASK.NA", "TASK.NB"))


def plot2d_parameters(task):
    selector = DefKeyword("PLOT2DPR", "PLOT2DPOT", "PLOT2DRHO") if task == "PLOT2DPR" else task
    task_section = TASK(selector, add=plot_window_options(), validators=validate_plot_window)
    if task == "PLOT2DPR":
        task_section["TASK"].warning_condition = WarnIf(
            And(Equal("TASK.TASK", "PLOT2DRHO"), Not(Value("SCF.FULLPOT"))),
            "ASA PLOT2DRHO still writes potential, not density.")
    return InputParametersDefinition(
        task.lower(),
        plot_sections(task, task_section, fixed_fullpot=True if task == "PLOT2DRHO" else None),
        info=f"{task}: plane-window plots of stored potential/density data (serial).",
        description="ASA writes only potential PLY files and ignores the density selection. "
                    "In FULLPOT, the experimental PLY output contains both potential and density regardless of "
                    "the selected quantity; regular plane-grid output is not available. "
                    "Requires consistent stored data; FULLPOT does not convert an ASA potential. "
                    "Window vectors are Cartesian in units ALAT. DMFT and LDA+U are unsupported."
    )
