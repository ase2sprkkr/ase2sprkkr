"""Cache invalidation affects the run manifest, never the task registry."""

from ase2sprkkr.input_parameters.task_file import TaskFile

from ..calculation import _run_cache_files


class _Parameters:
    def output_files(self, directory):
        return (f"{directory}/result.dat",)

    def cache_files(self, directory):
        return (
            TaskFile(f"{directory}/tau.dir", kind="directory"),
            TaskFile(f"{directory}/table.dat", optional=False),
        )


def test_clear_cache_changes_only_run_declarations():
    parameters = _Parameters()
    outputs, caches = _run_cache_files(parameters.output_files("/tmp/work"), parameters.cache_files("/tmp/work"))
    assert outputs == ("/tmp/work/result.dat",)
    assert caches == parameters.cache_files("/tmp/work")

    cleared, remaining = _run_cache_files(outputs, caches, clear_cache=True)
    assert not remaining
    assert cleared[0] == outputs[0]
    assert tuple(item.kind for item in cleared[1:]) == ("directory", "file")
    assert all(item.optional for item in cleared[1:])
    assert parameters.cache_files("/tmp/work") == caches
