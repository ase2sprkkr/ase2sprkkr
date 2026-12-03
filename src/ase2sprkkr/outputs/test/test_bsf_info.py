"""INFO events for both native BSF modes; no fabricated MPI progress."""

import pytest

from ase2sprkkr.outputs.readers.bsf import (
    BsfEnergyInfo,
    BsfFinishedInfo,
    BsfGridInfo,
    BsfRankProgressInfo,
    BsfProgressParser,
)


def _collect():
    events = []
    return BsfProgressParser(on_info=lambda **event: events.append(event)), events


def test_bsf_kk_has_grid_fixed_energy_and_warnings_but_no_kpoint_progress():
    parser, events = _collect()
    parser.feed(
        "constant E mode for:\n"
        "         fixed energy         0.125439  0.000000\n"
        "         k-space parameters:\n"
        "         NK1 =  200    K1 =  (   1.000   0.000   0.000 )\n"
        "         NK2 =  100    K2 =  (   0.000   1.000   0.000 )\n"
        "    IE=   1  E=    1.254D-01    2.0D-03    all matrices set up  -  enter k-loop\n"
    )
    assert any(event == {"kind": "bsf_grid", "data": BsfGridInfo("KK", nk1=200, nk2=100)}
               for event in events)
    assert any(event == {"kind": "bsf_fixed_energy", "data": 0.125439}
               for event in events)
    energies = [event["data"] for event in events if event["kind"] == "bsf_energy"]
    assert energies == [BsfEnergyInfo(1, 0.1254, 0.002, None)]

    parser.feed("outer k-loop:   100 k-points done\ninner k-loop:     1 k-points done\n")
    assert {"kind": "bsf_outer_krow", "data": 100} in events
    assert "not yet complete" in parser.format_info("bsf_outer_krow", 100)
    assert not any(event["kind"] == "bsf_rank_progress" for event in events)

    # Native output may contain thousands of identical diagnostics.
    parser.feed("WARNING <BLOCHBSF>: Spectral function negative\n" * 1461)
    assert parser.negative_warnings == 1461
    counts = [event["data"] for event in events if event["kind"] == "bsf_negative_warnings"]
    assert counts == [1, 10, 100, 1000]
    assert len([event for event in events if event["kind"] == "bsf_energy"]) == 1

    parser.feed("         finished in subroutine <BLOCHSF>\n")
    assert events[-1] == {"kind": "bsf_finished", "data": BsfFinishedInfo(1461)}
    assert "1,461" in parser.format_info(**events[-1])
    assert not any(event["kind"] in {"bsf_progress", "progress"} for event in events)


@pytest.mark.parametrize(("ranks", "total", "nk", "indices", "block", "start"), [
    (None, 200, 1, (151, 200), None, None),
    (None, 200, 297, (151, 200), None, None),
    (4, 200, 297, (151, 175, 200), 50, 151),
    (1, 3, 20, (1, 2), 3, 1),
])
def test_bsf_ek_rank_progress_from_partitioned_energy_indices(ranks, total, nk, indices, block, start):
    from ase2sprkkr.outputs.progress import ProgressInfo

    parser, events = _collect()
    if ranks is not None:
        parser.feed(f"MPI calculation with NPROCS = {ranks}\n")
    parser.feed(f"E(k)-relation mode for:\nwith  NE = {total} NK = {nk}\n")
    assert {"kind": "bsf_mode", "data": "EK"} in events
    assert {"kind": "bsf_grid", "data": BsfGridInfo("EK", total, nk)} in events
    for index in indices:
        energy = -1. if index == 200 else -.8079
        parser.feed(f"    IE= {index} E= {energy:.4f} 0.0010 all matrices set up - enter k-loop\n")
        event = {"kind": "bsf_energy", "data": BsfEnergyInfo(index, energy, .001, total)}
        assert event in events
        if ranks is None:
            assert parser.format_info(**event).startswith(f"Entering k-loop for energy index {index} (NE={total})")
            assert "completed" not in parser.format_info(**event).lower()
    assert not any(e["kind"] == "bsf_finished" for e in events)
    if ranks is None:
        assert not any(e["kind"] in ("progress", "bsf_rank_progress") for e in events)
        parser.feed("finished in subroutine <BLOCHSF>\n")
        assert events[-1] == {"kind": "bsf_finished", "data": BsfFinishedInfo(0)}
        return
    progress = [e["data"] for e in events if e["kind"] == "bsf_rank_progress"]
    assert progress == [BsfRankProgressInfo(i - start + 1, block, start, i) for i in indices]
    assert [p.completed for p in progress] == [i - start for i in indices]
    assert not any(e["kind"] == "bsf_finished" for e in events)
    if ranks > 1:
        assert parser.format_info("bsf_rank_progress", progress[-1]).startswith("Reporting MPI rank")
        parser.feed("finished in subroutine <BLOCHSF>\n")
        assert events[-1]["kind"] == "bsf_finished"
        assert [e["data"] for e in events if e["kind"] == "progress"] == [
            ProgressInfo(n, block, label="Reporting MPI rank: energy loops")
            for n in (*(i - start for i in indices), block)
        ]


def test_native_bsf_photon_shift_two_windows_reset_rank_progress():
    """BLOCHSF EPHOT>0 writes 99002 energy loop twice."""
    parser, events = _collect()
    parser.feed(
        "MPI calculation with NPROCS = 2\n"
        "E(k)-relation mode for:\n"
        "with  NE =  4  NK =  30\n"
        "energy loop   1\n"
        "IE= 3 E= 0.2000 0.0010 all matrices set up - enter k-loop\n"
        "energy loop   2\n"
        "IE= 3 E= 0.3000 0.0010 all matrices set up - enter k-loop\n"
    )
    assert [event["data"] for event in events
            if event["kind"] == "bsf_energy_window"] == [1, 2]
    rank = [event["data"] for event in events
            if event["kind"] == "bsf_rank_progress"]
    assert rank == [BsfRankProgressInfo(1, 2, 3, 3)] * 2
    energy = [event["data"] for event in events if event["kind"] == "bsf_energy"]
    assert len(energy) == 2
    assert energy[0].real_ry == 0.2
    assert energy[1].real_ry == 0.3
    assert not any(event["kind"] == "bsf_finished" for event in events)
