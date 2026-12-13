"""Radial potential, density and shape-function plots (SPR-KKR 9.7)."""
from ..task_definition import TaskDefinition
from .shared.plot_selectors import plot_parameters, _OUTPUTS


task = TaskDefinition(
    "PLOTPRS",
    supports={"3d", "2d"},
    experimental=True,
    executable="kkrgen",
    mpi=False,
    result_files=_OUTPUTS["PLOTPRS"],
)


def definition():
    return plot_parameters("PLOTPRS", "Plot existing radial potentials, densities and full-potential shape functions (serial).")
