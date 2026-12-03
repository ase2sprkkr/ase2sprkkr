"""Live SCF progress uses the full parser's iteration formatting."""

from pathlib import Path

import pytest

from ase2sprkkr.outputs.readers.scf import (
    ScfOutputParser, ScfProgressParser, ScfIterationInfo, ScfToleranceInfo, ScfResult
)
from ase2sprkkr.common.formats import fortran_format
from ase2sprkkr.outputs import looks_like_scf_output


EXAMPLE = Path(__file__).parent.parent / "examples" / "scf.out"


@pytest.mark.smoke
def test_full_parser_emits_typed_info_and_retains_native_tolerance(capsys):
    events = []
    result = ScfResult(None, None, EXAMPLE.parent)
    parser = ScfOutputParser(print_info=True, on_info=lambda **event: events.append(event))
    output = EXAMPLE.parent / "Al_SCF.out"
    assert looks_like_scf_output(output)
    assert looks_like_scf_output(output, output.parent / "Al.pot_new_new")
    assert not looks_like_scf_output(output, output.parent / "unrelated.pot_new")
    parser.read_from_file(output, read_args=[result])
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


def test_native_scf_all_three_iteration_footers_and_qmvec_branch(tmp_path):
    """scf.f 2321-2372 writes 99011 for converged/continue/exhausted."""
    headers = [
        "  1 ERR 0.123E-04 0.456E-06 EF 0.6 0.01 D 12.00 M 1.2 0.3\n",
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
        count = len(events)
        parser.feed(header)
        assert len(events) == count
        parser.feed(footer)
        assert len(events) == count + 1
        assert parser.last_iteration["iteration"] == index
        assert parser.last_iteration["converged"] is (index == 3)
    parser.feed(" 1 # QMVEC ETOT MSPIN SPIRAL\n")
    cycles = [e["data"] for e in events if e["kind"] == "scf_iteration"]
    assert len(cycles) == 3
    assert [cycle.converged for cycle in cycles] == [False, False, True]
    assert [cycle.iteration for cycle in cycles] == [1, 2, 3]
    assert [e["data"] for e in events if e["kind"] == "scf_tolerance"] == [ScfToleranceInfo(1e-5)]
    assert events[0]["kind"] == "scf_tolerance"
    assert isinstance(cycles[0], ScfIterationInfo)
    assert cycles[0].error == cycles[0].convergence_error == 0.0000123
    assert cycles[0].b_error == 0.000000456
    formatted = ScfOutputParser.format_info("scf_iteration", cycles[0])
    assert formatted.startswith("Iteration")
    assert f"RMS(V) {fortran_format(0.0000123, ':>12e')}" in formatted
    assert f"RMS(B) {fortran_format(0.000000456, ':>12e')}" in formatted
    assert cycles[1].convergence_error == 2e-6

    partial = "  4 ERR 0.111E-05 0.000E+00 EF 0.6 0.0 D 11 M 1.2 0.3\n"
    count = len(events)
    parser.feed(partial)
    assert len(events) == count
    assert parser.last_iteration["iteration"] == 3
    path = tmp_path / "unfinished.out"
    path.write_text("".join(h + f for h, f in zip(headers, footers)) + partial)
    assert ScfProgressParser.latest_from_file(path)["iteration"] == 3


