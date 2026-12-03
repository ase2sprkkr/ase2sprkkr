"""Common parent for all specialized readers and outputs and
default reader for the tasks without specialized reader and output."""

from ..task_result import TaskResult, KkrOutputReader
from ..sprkkr_output_reader import SprKkrOutputParser


class DefaultResult(TaskResult):
    pass


class DefaultOutputParser(SprKkrOutputParser):
    async def read_output(self, stdout, result):
        await self.read_commons(stdout, result)
        return await self.read_output_lines(stdout, result)

    @staticmethod
    async def read_output_lines(stdout, result, on_line=None):
        """Collect body lines and optionally report task-specific observations."""
        result.output_lines = []
        errors = "strict" if on_line is None else "replace"
        async for raw_line in stdout:
            line = raw_line.decode("utf-8", errors=errors).rstrip()
            result.output_lines.append(line)
            if on_line is not None:
                on_line(line)
        return result


class DefaultOutputReader(KkrOutputReader):
    result_class = DefaultResult
    parser_class = DefaultOutputParser
