"""Public result types expose the historical loading and attribution contracts."""

def test_public_result_types():
    from ase2sprkkr import FileAttribution
    from ase2sprkkr.outputs import (
        OutputOnlyResult, ProjectResultUnavailableError, TaskResult,
        UnrecoverableProjectResultError,
    )

    assert issubclass(OutputOnlyResult, TaskResult)
    assert issubclass(UnrecoverableProjectResultError, ProjectResultUnavailableError)
    assert set(FileAttribution.__members__) == {"UNKNOWN", "NOT_THIS_RESULT", "LIKELY", "VERIFIED"}
