"""Live SCF progress uses the full parser's iteration formatting."""

from pathlib import Path

import pytest

from ase2sprkkr.outputs.readers.scf import (
    ScfOutputParser, ScfProgressParser, ScfIterationInfo, ScfToleranceInfo, ScfResult
)
from ase2sprkkr.outputs.task_result import TaskResult
from ase2sprkkr.common.formats import fortran_format


EXAMPLE = Path(__file__).parent.parent / "examples" / "scf.out"


def test_latest_scf_iteration_matches_complete_parser():
    result = TaskResult.from_file(EXAMPLE)
    latest = ScfProgressParser.latest_from_file(EXAMPLE)
    last = result.last_iteration
    assert latest["iteration"] == last.iteration()
    assert latest["error"] == last.error()
    assert latest["moment"]["spin"] == last.moment.spin()
    assert latest["converged"] == last.converged()


def test_scf_progress_ignores_incomplete_iteration(tmp_path):
    output = []
    parser = ScfProgressParser(on_info=lambda **event: output.append(event))
    header = "  8 ERR 0.123E-04 0.456E-06 EF 0.6 0.01 D 12.00 M 1.2 0.3\n"
    footer = "    ETOT    -42.5    SCF - cycle not converged - continue\n"
    parser.feed(header)
    assert not output
    parser.feed(footer)
    assert len(output) == 1
    assert output[0]["kind"] == "scf_iteration"
    assert isinstance(output[0]["data"], ScfIterationInfo)
    assert output[0]["data"].iteration == 8
    assert output[0]["data"].convergence_error == 0.0000123
    assert output[0]["data"].error == 0.0000123
    assert output[0]["data"].b_error == 0.000000456
    formatted = ScfOutputParser.format_info(**output[0])
    assert formatted.startswith("Iteration")
    assert "RMS(V)" in formatted and "RMS(B)" in formatted
    assert f"RMS(V) {fortran_format(0.0000123, ':>12e')}" in formatted
    assert f"RMS(B) {fortran_format(0.000000456, ':>12e')}" in formatted
    partial = "  9 ERR 0.111E-05 0.000E+00 EF 0.6 0.0 D 11 M 1.2 0.3\n"
    parser.feed(partial)
    assert parser.last_iteration["iteration"] == 8
    path = tmp_path / "unfinished.out"
    path.write_text(header + footer + partial)
    assert ScfProgressParser.latest_from_file(path)["iteration"] == 8


@pytest.mark.smoke
def test_full_parser_emits_typed_info_and_retains_native_tolerance(capsys):
    events = []
    result = ScfResult(None, None, EXAMPLE.parent)
    parser = ScfOutputParser(print_info=True, on_info=lambda **event: events.append(event))
    parser.read_from_file(EXAMPLE.parent / "Al_SCF.out", read_args=[result])
    tolerance = [e["data"].tolerance for e in events if e["kind"] == "scf_tolerance"]
    iterations = [e["data"] for e in events if e["kind"] == "scf_iteration"]
    assert tolerance == [1e-5]
    assert parser.format_info("scf_tolerance", ScfToleranceInfo(1e-5)) == "SCF tolerance: 1e-05"
    assert result.scf_tolerance == 1e-5
    assert len(iterations) == 1
    assert iterations[0].converged
    assert events[-1] == {"kind": "scf_finished", "data": True}
    assert len(result.iterations) == 1 and result.iterations[0].energy.EMIN() is None
    assert "OK: The computation converged." in capsys.readouterr().out


def test_native_scf_all_three_iteration_footers_and_qmvec_branch():
    """scf.f 2321-2372 writes 99011 for converged/continue/exhausted."""
    headers = [
        "  1 ERR 0.300E-04 0.200E-04 EF 0.6 0.01 D 12.0 M 1.2 0.3\n",
        "  2 ERR 0.100E-05 0.200E-05 EF 0.6 0.01 D 12.0 M 1.2 0.3\n",
        "  3 ERR 0.100E-07 0.200E-07 EF 0.6 0.01 D 12.0 M 1.2 0.3\n",
    ]
    footers = [
        " ETOT    -42.5    SCF - cycle not converged  -  continue\n",
        " ETOT    -42.6    SCF - cycle not converged - NSCFITER exhausted\n",
        " ETOT    -42.7    SCF - cycle converged !!!!!!!!!\n",
    ]
    events = []
    parser = ScfProgressParser(on_info=lambda **e: events.append(e))
    parser.feed(" SCF-tol : 0.0000100000\n" * 2)
    for index, (header, footer) in enumerate(zip(headers, footers), 1):
        parser.feed(header + footer)
        assert parser.last_iteration["iteration"] == index
        assert parser.last_iteration["converged"] is (index == 3)
    parser.feed(" 1 # QMVEC ETOT MSPIN SPIRAL\n")
    cycles = [e["data"] for e in events if e["kind"] == "scf_iteration"]
    assert len(cycles) == 3
    assert [cycle.converged for cycle in cycles] == [False, False, True]
    assert [cycle.iteration for cycle in cycles] == [1, 2, 3]
    assert [e["data"] for e in events if e["kind"] == "scf_tolerance"] == [ScfToleranceInfo(1e-5)]
    assert events[0]["kind"] == "scf_tolerance"
    assert cycles[1].convergence_error == 2e-6


