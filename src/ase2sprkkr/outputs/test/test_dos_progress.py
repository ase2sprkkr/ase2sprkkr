"""DOS INFO callbacks report measured serial and estimated MPI progress."""

from types import SimpleNamespace

import pytest

from ase2sprkkr.outputs.task_result import OutputMatch, TaskResult
from ase2sprkkr.outputs.readers.dos import (
    DosOutputParser,
    DosOutputReader,
    DosProgressInfo,
    DosProgressParser,
)


def test_dos_files_entry_is_tentative_not_decisive():
    output = b"TASK = NONE\nFILES:\n potential : Fe2.pot\n DOS : x.dos\n\n"
    assert DosOutputReader.matches_output(output) is OutputMatch.MAYBE
    assert DosOutputReader.matches_output(b"TASK = NONE\nFILES:\n potential : Fe2.pot\n\n") is False


def test_dos_progress_is_structured_chunk_safe_and_deduplicated(capsys):
    events = []
    parser = DosProgressParser(print_info=True, on_info=lambda **event: events.append(event))
    parser.feed("ENERGY NE=300\n13/300\n1/0 done.\n301/300 done.\n")
    assert [e for e in events if e["kind"] != "progress"] == [{"kind": "dos_started", "data": None}]
    parser.feed(" 13/300 do")
    assert len([e for e in events if e["kind"] != "progress"]) == 1
    parser.feed("ne.\n13/300 done.\n14/300 completed\nDOS energy points: 15 of 300 processed\n")
    assert [e for e in events if e["kind"] != "progress"] == [
        {"kind": "dos_started", "data": None},
        *({"kind": "dos_progress", "data": DosProgressInfo(n, 300)} for n in (13, 14, 15)),
    ]
    assert capsys.readouterr().out == (
        "Calculating density of states...\n13/300 done.\n14/300 done.\n15/300 done.\n"
    )


def test_standalone_dos_output_loads_with_mpi_header(tmp_path):
    """Importing a saved DOS .out must not confuse the MPI regex with its count."""
    from ase2sprkkr.outputs.task_result import TaskResult

    output = tmp_path / "Fe_DOS.out"
    output.write_text(
        "TASK = DOS\n"
        "FILES:\n\n"
        "DOS: Fe_DOS.dos\n\n"
        "MPI calculation with NPROCS = 4\n"
        " 151 E= 0.4101 0.0010 IT= 1 Fe\n",
        encoding="utf-8",
    )

    result = TaskResult.from_file(output)

    assert result.task_name == "dos"
    assert result.output_lines == [
        "MPI calculation with NPROCS = 4",
        " 151 E= 0.4101 0.0010 IT= 1 Fe",
    ]


def test_full_dos_output_parser_emits_same_events_and_retains_lines(tmp_path):
    class ParserWithoutHeader(DosOutputParser):
        async def read_commons(self, stdout, result):
            pass

    path = tmp_path / "dos.out"
    path.write_text("13/300 done.\n14/300 done.\nUnrelated native message\n")
    events = []
    parser = ParserWithoutHeader(on_info=lambda **event: events.append(event))
    result = TaskResult(None, None, tmp_path, task_name="DOS")
    parsed, error, return_code = parser.read_from_file(path, read_args=[result])
    assert parsed is result
    assert error is None and return_code == 0
    assert result.output_lines == [
        "13/300 done.",
        "14/300 done.",
        "Unrelated native message",
    ]
    assert [event["data"].completed for event in events if event["kind"] == "dos_progress"] == [13, 14]
    assert events[0] == {"kind": "dos_started", "data": None}



@pytest.mark.parametrize("total", [300, None])
def test_native_dos_energy_headers_are_per_energy_not_per_atomic_type(total):
    events = []
    parser = DosProgressParser(on_info=lambda **event: events.append(event), total_points=total)
    for index in (13, 14, 15):
        parser.feed(f" {index} E= 0.4061 0.0100 L= 2 IT= 1 Ti\n")
        parser.feed(f" {index} E= 0.4061 0.0100 IT= 2 Co\n")
        assert [e["data"] for e in events if e["kind"] == "dos_progress"] == [
            DosProgressInfo(n, total) for n in range(13, index)
        ]
    assert parser.format_info(**events[-1]) == (
        "14/300 done." if total else "14 energy points done."
    )


def test_dos_total_requires_one_unambiguous_energy_segment():
    from ase2sprkkr.outputs.readers.dos import dos_total_points_from_parameters

    def params(ne):
        return SimpleNamespace(ENERGY=SimpleNamespace(NE=lambda: ne))

    assert dos_total_points_from_parameters(params([300])) == 300
    assert dos_total_points_from_parameters(params(300)) == 300
    assert dos_total_points_from_parameters(params([100, 200])) is None
    assert dos_total_points_from_parameters(params([])) is None
    assert dos_total_points_from_parameters(None) is None



def test_native_dos_mpi_rank_zero_block_provides_approximate_progress():
    """GEN MPI_SET_IPROCE assigns high contiguous IE block to rank 0."""
    from ase2sprkkr.outputs.progress import ProgressInfo
    events = []
    parser = DosProgressParser(
        on_info=lambda **event: events.append(event), total_points=200
    )
    parser.feed("MPI calculation with NPROCS = 4\n")
    # Rank 0 gets IE=151..200. It is NOT 75% done on IE=151.
    parser.feed(" 151 E= 0.4101 0.0010 IT= 1 Fe\n")
    parser.feed(" 151 E= 0.4101 0.0010 IT= 2 Fe\n")
    parser.feed(" 152 E= 0.4111 0.0010 IT= 1 Fe\n")
    parser.feed(" 176 E= 0.4121 0.0010 IT= 1 Fe\n")
    progress = [e["data"] for e in events if e["kind"] == "dos_progress"]
    assert progress == [
        DosProgressInfo(0, 200, estimated=True),
        DosProgressInfo(4, 200, estimated=True),
        DosProgressInfo(100, 200, estimated=True),
    ]
    assert parser.format_info("dos_progress", progress[-1]) == (
        "~50% done (estimated from MPI rank 0)."
    )
    generic = [e["data"] for e in events if e["kind"] == "progress"]
    assert generic[0] == ProgressInfo(0, 200, estimated=True)
    assert generic[-1] == ProgressInfo(100, 200, estimated=True)
    assert not any(e["kind"] == "dos_energy_index" for e in events)
    parser.feed(" 200 E= 0.4131 0.0010 IT= 1 Fe\n")
    assert [e["data"] for e in events if e["kind"] == "dos_progress"][-1] == (
        DosProgressInfo(196, 200, estimated=True)
    )
    parser.feed("program stopped regularly via STOP_REGULAR\n")
    assert [e["data"] for e in events if e["kind"] == "dos_progress"][-1] == (
        DosProgressInfo(200, 200)
    )
    assert [e["data"] for e in events if e["kind"] == "progress"][-1] == ProgressInfo(200, 200)


@pytest.mark.parametrize("total,ranks,indices,expected", [
    (10, 4, (8, 9), (0, 3)),
    (3, 8, (3,), (0,)),
])
def test_native_dos_mpi_partition_sizes(total, ranks, indices, expected):
    events = []
    parser = DosProgressParser(on_info=lambda **e: events.append(e), total_points=total)
    parser.feed(f"MPI calculation with NPROCS = {ranks}\n")
    for index in indices:
        parser.feed(f" {index} E= 0.4 0.01 IT= 1 Fe\n")
    assert [e["data"] for e in events if e["kind"] == "dos_progress"] == [
        DosProgressInfo(n, total, estimated=True) for n in expected
    ]


@pytest.mark.parametrize("total,index", [(None, 8), (200, 100), (200, 152)])
def test_mpi_does_not_invent_progress_for_incomplete_log(total, index):
    from ase2sprkkr.outputs.readers.dos import DosEnergyInfo

    events = []
    parser = DosProgressParser(on_info=lambda **e: events.append(e), total_points=total)
    parser.feed("MPI calculation with NPROCS = 4\n")
    parser.feed(f" {index} E= 0.41 0.01 IT= 1 Fe\n")
    assert events[-1] == {"kind": "dos_energy_index", "data": DosEnergyInfo(index, total)}
    assert parser.format_info(**events[-1]).endswith("(MPI completion unknown)")
