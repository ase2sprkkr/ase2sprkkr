"""Canonical JXC task using the common JXC/DMI input schema."""

from ..task_definition import TaskDefinition, TaskFile
from ...sprkkr.jxc import coupling_files


task = TaskDefinition(
    "JXC", executable="kkrgen", mpi=True,
    supports={"3d", "2d", "embedded"},
    output_reader="JXC", result_files=(TaskFile(coupling_files),),
)
