"""2D plot windows for ASA and experimental FULLPOT PLY output."""
from ..task_definition import TaskDefinition
from .shared.plot2d_selectors import _PLY_OUTPUTS, plot2d_parameters


task = TaskDefinition(
    "PLOT2DPR",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=_PLY_OUTPUTS,
)


def definition():
    return plot2d_parameters("PLOT2DPR")
