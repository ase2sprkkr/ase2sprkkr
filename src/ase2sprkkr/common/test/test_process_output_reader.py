import asyncio
import io
import threading

import pytest

from ..async_utils import run_coro_sync
from ..process_output_reader import (
    AsyncioFileReader, ProcessOutputParser, LineProgressParser, ObservedLineStream,
)


class _OutputParser(ProcessOutputParser):
    async def read_output(self, stdout, *args):
        out = b""
        while line := await stdout.readline():
            out += line
        return out

    async def read_error(self, stderr, *args):
        out = b""
        while line := await stderr.readline():
            out += line
        return out


def test_run_coro_sync_inside_event_loop_returns_and_propagates_worker_errors():
    async def check():
        event_loop_thread = threading.get_ident()

        async def operation():
            return threading.get_ident()

        assert run_coro_sync(operation()) != event_loop_thread

        # Reuse the same running event loop for independent error types.
        for error in (ValueError("failed"), KeyboardInterrupt("interrupted")):
            async def fail(error=error):
                raise error

            with pytest.raises(type(error)) as raised:
                run_coro_sync(fail())
            assert raised.value is error

    asyncio.run(check())


@pytest.mark.parametrize("running_loop", (False, True))
@pytest.mark.parametrize("borrowed", (False, True))
@pytest.mark.parametrize("return_code", (None, 0))
def test_process_parser_reads_output_without_owning_caller_streams(tmp_path, running_loop, borrowed, return_code):
    if borrowed:
        output, error = io.BytesIO(b"out\n"), io.BytesIO(b"err\n")
    else:
        output, error = tmp_path / "stdout", tmp_path / "stderr"
        output.write_bytes(b"out\n")
        error.write_bytes(b"err\n")

    def check():
        assert _OutputParser().read_from_file(output, error, return_code=return_code) == (
            b"out\n", b"err\n", return_code,
        )

    if running_loop:
        async def run():
            check()
        asyncio.run(run())
    else:
        check()
    if borrowed:
        for stream, expected in ((output, b"out\n"), (error, b"err\n")):
            assert not stream.closed
            stream.seek(0)
            assert stream.read() == expected


def test_reader_only_closes_streams_that_it_opens(tmp_path):
    source = tmp_path / "output"
    source.write_bytes(b"data")

    with AsyncioFileReader(source) as reader:
        owned = reader.file
        assert not owned.closed
    assert owned.closed


def test_observed_line_stream_preserves_structured_reads():
    async def check():
        source = asyncio.StreamReader()
        source.feed_data(b"first  \nraw table ENDlast\n")
        source.feed_eof()
        observed = []
        stream = ObservedLineStream(source, observed.append)
        assert await stream.readline() == b"first  \n"
        assert await stream.readuntil(b"END") == b"raw table END"
        assert await stream.readline() == b"last\n"
        assert await stream.readline() == b""
        assert observed == ["first  \n", "last\n"]

    asyncio.run(check())


def test_progress_framing_and_info_delivery(capsys):
    class Parser(LineProgressParser, ProcessOutputParser):
        def observe_line(self, line):
            self.emit_info("line", line)

        def format_info(self, kind, data):
            return f"{kind}: {data}" if data else None

    lines = []
    parser = Parser(lambda **event: lines.append(event["data"]), print_info=True)
    parser.feed("one\n\ntw")
    parser.feed("o\nlast")
    assert lines == ["one", "", "two"]
    parser.finish()
    parser.finish()
    assert lines == ["one", "", "two", "last"]
    assert capsys.readouterr().out.splitlines() == ["line: one", "line: two", "line: last"]
