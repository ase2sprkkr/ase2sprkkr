"""ARPES INFO callbacks reflect only native SPEC.out milestones."""

from ase2sprkkr.outputs.readers.arpes import (
    ArpesBarrierInfo,
    ArpesOutputReader,
    ArpesPhotonInfo,
    ArpesProgressParser,
    ArpesStokesInfo,
)

# Copied from the native SPEC.out geometry/polarization example used by
# test_spec_parser.py. No synthetic energy-point counter is introduced.
NATIVE = (
    "parameter for potential barrier:\n"
    "# ibar:  1\n"
    "# epsx: 0.5000000D-02\n"
    "** start new input **\n"
    "lattice constant      :     4.6298300\n"
    "vacuum-wavevector of the photonfield:   0.00000000   0.00000000   0.00611428\n"
    "stookes-vector    of the photonfield  0.10000E+01  100.000%    0.000%    0.000%\n"
)


def test_arpes_live_info_reports_native_milestones():
    events = []
    parser = ArpesProgressParser(on_info=lambda **event: events.append(event))
    parser.feed(NATIVE)
    parser.feed("lattice constant: 4.6298300\n")  # repeated setup
    assert events == [
        {"kind": "arpes_started", "data": None},
        {"kind": "arpes_barrier", "data": ArpesBarrierInfo("ibar", 1.)},
        {"kind": "arpes_barrier", "data": ArpesBarrierInfo("epsx", 0.005)},
        {"kind": "arpes_lattice", "data": 4.62983},
        {"kind": "arpes_photon", "data": ArpesPhotonInfo((0., 0., 0.00611428))},
        {"kind": "arpes_stokes", "data": ArpesStokesInfo(1., (100., 0., 0.))},
    ]
    assert parser.format_info(**events[4]).startswith("Photon wavevector:")
    assert not any(event["kind"] == "arpes_progress" for event in events)

    parser.feed("100 of 300 energy points\n")
    parser.feed("lattice constant: 4.5")
    assert events[-1]["kind"] == "arpes_stokes"
    parser.finish()
    assert events[-1] == {"kind": "arpes_lattice", "data": 4.5}
    assert not any(e["kind"] in ("arpes_finished", "arpes_progress") for e in events)
    parser.feed("program stopped regularly via STOP_REGULAR\n" * 2)
    assert events[-1] == {"kind": "arpes_finished", "data": None}
    assert [event["kind"] for event in events].count("arpes_finished") == 1


def test_arpes_saved_output_reader_uses_same_info_and_keeps_output(tmp_path):
    output = tmp_path / "Fe_SPEC.out"
    output.write_bytes(
        b"SPRKKR VERSION 9.7 build\nFILES:\n\n\n"
        + NATIVE.encode()
        + b"program stopped regularly via STOP_REGULAR\n"
    )
    events = []
    reader = ArpesOutputReader(
        None, None, str(tmp_path), task_name="ARPES",
        on_info=lambda **event: events.append(event),
    )
    result = reader.read_from_file(output)
    assert result.output_lines[0] == "parameter for potential barrier:"
    assert result.output_lines[-1] == "program stopped regularly via STOP_REGULAR"
    live_events = []
    ArpesProgressParser(on_info=lambda **event: live_events.append(event)).feed(
        NATIVE + "program stopped regularly via STOP_REGULAR\n"
    )
    assert events == live_events


