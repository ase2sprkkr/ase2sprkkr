"""Strict TASK-selector input autodetection, with a declarative cached IPD."""

import io
from pathlib import Path

import pyparsing as pp
import pytest

from ..input_parameters import InputParameters
from ..input_parameters_definitions import (
    InputParametersDefinition,
    MAX_INPUT_FILE_SIZE,
    _read_input_text,
    _TaskSelectorMap,
    _scan_task_selectors,
    _task_selector_map,
)


_EXAMPLES = Path(__file__).parent.parent / "examples"


def test_mapping_is_declarative_and_independent_of_adsi():
    mapping = _task_selector_map()
    assert mapping.definitions("JXC", user_defined=False) == mapping.definitions(
        "DMI", user_defined=False
    )
    for task in ("ARPES", "SPLEED", "AIPES", "BAND", "BSF"):
        assert mapping.definitions(task, user_defined=False) == (
            InputParameters.definition(task),
        )
        assert mapping.definitions(task) == mapping[task]
        assert all(
            definition.is_user_defined
            for definition in mapping.definitions(task, user_defined=True)
        )
    for definition in InputParameters.definitions.values():
        assert definition.accepted_task_selectors()


def test_ipd_origin_defaults_registration_and_copy(tmp_path):
    from types import SimpleNamespace

    builtin = InputParameters.definition("ARPES")
    assert builtin.is_user_defined is False
    assert builtin.copy().is_user_defined is False

    custom = InputParametersDefinition("MYARPES", [])
    assert custom.is_user_defined is True
    assert custom.copy().is_user_defined is True

    module = SimpleNamespace(
        __name__="_user_myarpes",
        __file__=str(tmp_path / "myarpes.py"),
        __doc__="",
    )
    InputParameters.input_parameters_registry.prepare_value(
        "MYARPES", module, custom
    )
    assert custom.is_user_defined is True
    assert custom.copy().is_user_defined is True

    mapping = _TaskSelectorMap({"ARPES": (builtin, custom)})
    assert mapping["ARPES"] == (builtin, custom)
    assert mapping.definitions("ARPES") == (builtin, custom)
    assert mapping.definitions("ARPES", user_defined=False) == (builtin,)
    assert mapping.definitions("ARPES", user_defined=True) == (custom,)
    with pytest.raises(TypeError, match="user_defined"):
        mapping.definitions("ARPES", user_defined="False")

    assert custom.accepted_task_selectors() == ("MYARPES",)
    custom.task_selectors = "dmi"
    assert custom.accepted_task_selectors() == ("DMI",)
    custom.task_selectors = ("jxc", "dmi")
    assert custom.accepted_task_selectors() == ("JXC", "DMI")
    for invalid in ((), ("JXC", "jxc"), ("",), ("JXC", 3)):
        custom.task_selectors = invalid
        with pytest.raises(ValueError):
            custom.accepted_task_selectors()


@pytest.fixture
def small_input_limit(monkeypatch):
    # Preserve the configured production cap but use a tiny boundary for
    # byte-counting cases that never need a megabyte of payload.
    from .. import input_parameters_definitions as definitions

    assert definitions.MAX_INPUT_FILE_SIZE == MAX_INPUT_FILE_SIZE
    assert MAX_INPUT_FILE_SIZE == 1024 * 1024
    limit = 64
    monkeypatch.setattr(definitions, "MAX_INPUT_FILE_SIZE", limit)
    return limit


def test_limit_from_path_and_binary_and_text_stream(tmp_path, small_input_limit):
    data = b"x" * (small_input_limit + 1)
    path = tmp_path / "oversize.inp"
    path.write_bytes(data)
    for source in (path, io.BytesIO(data), io.StringIO("x" * (small_input_limit + 1))):
        with pytest.raises(ValueError, match="exceeds"):
            InputParametersDefinition.from_file(source)
    limit = small_input_limit
    assert _read_input_text(io.BytesIO(b"x" * limit)) == "x" * limit
    for source in (io.StringIO("č" * (limit // 2 + 1)),
                   io.BytesIO("č".encode("utf-8") * (limit // 2 + 1))):
        with pytest.raises(ValueError, match="exceeds"):
            _read_input_text(source)


@pytest.mark.parametrize(("source", "expected"), (
    ("TASK ARPES", ("ARPES",)),
    ("TASK DMI JXC", ("DMI", "JXC")),
    ("CONTROL ADSI=unrelated", ()),
    ("TASK UNKNOWN", ()),
    ("TASK DMI CLURAD=4.0 JXC", ("DMI", "JXC")),
    ("TASK JXC CLURAD=4.0 DMI", ("JXC", "DMI")),
    ("TASK DMI CLURAD=4.0 JXC NSHLCLU=3 DMI", ("DMI", "JXC", "DMI")),
    ("TASK\n  DMI\n  CLURAD=4.0 JXC # DMI\nOTHER X=JXC", ("DMI", "JXC")),
    ("TASK\n# JXC\n  DMI", ("DMI",)),
    ("TASK SELECT={DMI JXC} DMI", ("DMI",)),
    ("TASK SELECT= {DMI, JXC} DMI", ("DMI",)),
    ("TASK SELECT=[DMI,JXC] DMI", ("DMI",)),
    ("TASK SELECT=(DMI JXC) DMI", ("DMI",)),
    ("TASK SELECT=JXC DMI", ("DMI",)),
    ("TASK TUT-TASK=ARPES DMI", ("DMI",)),
    ("TASK TUT-TASK = ARPES DMI", ("DMI",)),
    ("TASK SELECT = JXC", ()),
    ("TASK DMI=1 JXC", ("JXC",)),
    ("TASK JXC # DMI", ("JXC",)),
    ("TASK=JXC", ("JXC",)),
    ("TASK DMI\nSITES X=JXC", ("DMI",)),
    ("TASK DMI\n   # JXC\n  JXC", ("DMI", "JXC")),
    ("TASKER JXC\nCONTROL JXC", ()),
    ("CONTROL TEST=JXC\n  DMI", ()),
    ("TASK " + " " * 80 + "DMI", ()),
    ("TASK\t" + " " * 70 + "JXC", ("JXC",)),
))
def test_scanner_ignores_values_comments_and_other_sections(source, expected):
    assert _scan_task_selectors(source, _task_selector_map()) == expected



def test_autodetection_candidate_outcomes(monkeypatch):
    from .. import input_parameters_definitions as mod

    class Candidate:
        def __init__(self, name, result):
            self.name, self.result, self.calls = name, result, []

        def read_from_file(self, stream, allow_dangerous=False, *, filename=None):
            self.calls.append(stream.read())
            if isinstance(self.result, Exception):
                raise self.result
            return self.result

    first = Candidate("IPD-DMI", pp.ParseException("missing parameter DMI"))
    success = object()
    second = Candidate("IPD-JXC", success)
    unrelated = Candidate("SCF-IPD", object())
    monkeypatch.setattr(mod, "_task_selector_map", lambda: {
        "DMI": (first,), "JXC": (second,), "SCF": (unrelated,),
    })
    with pytest.raises(pp.ParseException, match="missing parameter DMI"):
        InputParametersDefinition.from_file(io.StringIO("TASK DMI"))
    assert first.calls == ["TASK DMI"] and not second.calls and not unrelated.calls
    first.calls.clear()

    source = "TASK DMI CLURAD=4.0 JXC"

    def read():
        return InputParametersDefinition.from_file(io.StringIO(source))

    assert read() is success
    assert first.calls == second.calls == [source]
    first.result = object()
    with pytest.raises(ValueError, match="Ambiguous"):
        read()
    first.result = TypeError("programmer error")
    with pytest.raises(TypeError, match="programmer error"):
        read()
    first.result = pp.ParseException("missing parameter DMI")
    second.result = pp.ParseException("bad ENERGY grid")
    with pytest.raises(ValueError) as exc:
        read()
    assert "IPD-DMI: ParseException: missing parameter DMI" in str(exc.value)
    assert "IPD-JXC: ParseException: bad ENERGY grid" in str(exc.value)
    assert exc.value.__cause__ is not None
    assert unrelated.calls == []


def test_autodetection_preserves_source_and_reads_once(monkeypatch):
    from .. import input_parameters_definitions as mod

    source = _EXAMPLES / "scf.in"
    text = source.read_text()
    calls = []
    original = mod._scan_task_selectors

    def scan(value, mapping):
        calls.append(value)
        return original(value, mapping)

    monkeypatch.setattr(mod, "_scan_task_selectors", scan)
    for parser, expected_scans in ((InputParametersDefinition, [text]),
                                   (InputParameters.definition("SCF"), [])):
        calls.clear()
        parsed = parser.from_file(source)
        assert parsed.original_filename == str(source)
        assert parsed.definition_name == "SCF"
        assert calls == expected_scans

    for stream_type in (io.StringIO, io.BytesIO):
        class CountedStream(stream_type):
            calls = 0
    
            def read(self, *args):
                self.calls += 1
                return super().read(*args)

        calls.clear()
        stream = CountedStream(text if stream_type is io.StringIO else text.encode("utf-8"))
        stream.name = "origin-from-stream.inp"
        parsed = InputParameters.from_file(stream, allow_dangerous=True)
        assert parsed.original_filename == stream.name
        assert parsed.definition_name == "SCF"
        assert stream.calls == 1
        assert calls == [text]

    # The same real input also exercises the explicit task entry point.
    calls.clear()
    task = InputParameters.task_registry["SCF"]
    parsed = InputParameters.input_parameters_registry.read_for_task(task, source)
    assert parsed.task_name == parsed.task_definition.name == parsed.requested_task_name == "SCF"
    assert calls == []

    # An explicitly selected schema must not redispatch even on a different selector.
    from unittest.mock import Mock
    scf = InputParameters.definition("SCF")
    parse = Mock(return_value=object())
    monkeypatch.setattr(scf, "read_from_file", parse)
    calls.clear()
    assert scf.from_file(io.StringIO("TASK ARPES")) is parse.return_value
    parse.assert_called_once()
    assert parse.call_args.args[0].read() == "TASK ARPES"
    assert calls == []


@pytest.mark.filterwarnings("ignore:^Set finite positive incident EMINEV:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^This SPLEED definition uses fixed finite incidence angles:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^Fixed-angle SPLEED requires NT=NP=1:ase2sprkkr.common.warnings.DataValidityError")
@pytest.mark.filterwarnings("ignore:^This dedicated definition requires TASK SPLEED:ase2sprkkr.common.warnings.DataValidityError")
def test_incomplete_explicit_ipd_accepts_missing_required_selector():
    from ...common.warnings import DataValidityError, DataValidityWarning
    from ..task_definition import TaskMismatchError
    import warnings
    source = (_EXAMPLES / "arpes.in").read_text()
    incomplete = source.replace("TASK     ARPES\n", "TASK\n", 1)
    assert source != incomplete
    definition = InputParameters.definition("ARPES")

    with pytest.raises(pp.ParseBaseException):
        definition.read_from_file(io.StringIO(incomplete))

    with pytest.warns(UserWarning, match="Missing non-optional input item.*TASK"):
        parsed = definition.read_from_file(
            io.StringIO(incomplete), allow_incomplete=True
        )
    assert parsed.definition_name == "ARPES"
    assert not parsed.TASK.TASK.is_set()
    with pytest.raises(ValueError, match="Cannot autodetect incomplete"):
        InputParameters.from_file(io.StringIO(incomplete), allow_incomplete=True)

    with pytest.warns(DataValidityError, match=r"Missing non-optional input item.*TASK"):
        parsed = definition.read_from_file(io.StringIO(incomplete), allow_incomplete=True,
                                           report_invalid="warn")
    assert not parsed.TASK.TASK.is_set()

    with pytest.raises(DataValidityError, match="TASK"):
        definition.read_from_file(io.StringIO(incomplete), allow_incomplete=True,
                                  report_invalid="raise")

    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always", DataValidityWarning)
        parsed = definition.read_from_file(io.StringIO(incomplete), allow_incomplete=True,
                                           report_invalid="ignore")
    assert not any(issubclass(w.category, DataValidityWarning) for w in recorded)
    assert not parsed.TASK.TASK.is_set()


    registry = InputParameters.input_parameters_registry
    spleed = InputParameters.task_registry["SPLEED"]

    # Strict parsing still requires the native task selector.
    with pytest.raises(pp.ParseBaseException, match=r"Missing non-optional input item TASK.TASK"):
        registry.read_for_task(spleed, io.StringIO(incomplete))

    # Incomplete parsing is an explicit opt-in, with a diagnostic.
    with pytest.warns(DataValidityWarning, match="TASK.TASK"):
        parsed = registry.read_for_task(
            spleed, io.StringIO(incomplete), allow_incomplete=True
        )
    assert parsed.task_name == "SPLEED"
    assert parsed.requested_task_name == "SPLEED"
    assert not parsed.TASK.TASK.is_set()

    # An explicitly supplied, incompatible selector cannot be overridden.
    for allow_incomplete in (False, True):
        with pytest.raises(TaskMismatchError, match="read for task 'SPLEED'.*task 'ARPES'"):
            registry.read_for_task(spleed, io.StringIO(source), allow_incomplete=allow_incomplete)

    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always")
        with pytest.raises(pp.ParseBaseException):
            definition.read_from_string(
                "TASK ARPES\nSPEC_EL NT=not_an_integer\n",
                allow_incomplete=True,
            )

    assert not any(issubclass(w.category, DataValidityWarning) for w in recorded)
