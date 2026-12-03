from ..task_definition import TaskDefinition
from ._spec_files import SPEC_FILES


def task_definition():
    return TaskDefinition(
        "ARPES",
        supports={"3d", "2d"},
        name="ARPES",
        executable="kkrspec",
        mpi=False,
        output_reader="ARPES", **SPEC_FILES,
    )
