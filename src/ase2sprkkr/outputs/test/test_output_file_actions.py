"""Scriptable result-file operations must not depend on a Qt application."""
import subprocess
from types import SimpleNamespace

import pytest
from kkrunner.files import FileVersion

from ase2sprkkr.outputs.result_options import (
    FileAttribution, OutputFileOption, create_output_section, generated_output,
)
from ase2sprkkr.outputs.task_result import TaskResult


def _file(tmp_path):
    path = tmp_path / "result.dat"
    path.write_text("original", encoding="utf-8")
    result = TaskResult(None, None, str(tmp_path), task_name="DOS")
    option = result.files.add_file("extra", str(path))
    return option, path


def test_generated_output_uses_declared_display_and_plot_metadata():
    calls = []
    section = create_output_section("RESULTS", [
        generated_output("plain", lambda _section: 1),
        generated_output(
            "curve", lambda _section: 2, display_name="Curve data",
            plot=lambda option, **kwargs: calls.append((option(), kwargs)),
        ),
    ])
    assert section["plain"].display_name == "plain"
    assert section["plain"].actions() == ()
    assert section["curve"].display_name == "Curve data"
    assert section["curve"].actions() == ("plot",)
    section["curve"].plot(show=False)
    assert calls == [(2, {"show": False})]


def test_open_and_open_directory_launch_nonblocking_system_opener(
    tmp_path, monkeypatch,
):
    option, path = _file(tmp_path)
    destination = tmp_path / "copy.dat"
    assert option.display_name == "extra"
    assert {"open", "open_directory", "copy_to"} <= set(option.actions())
    assert "save" not in option.actions()
    assert option.copy_to(destination) == destination
    assert destination.read_bytes() == path.read_bytes()
    assert destination.stat().st_mtime_ns == path.stat().st_mtime_ns
    destination.unlink()
    calls = []
    monkeypatch.setattr(
        "ase2sprkkr.outputs.result_options.platform.system", lambda: "Linux",
    )
    monkeypatch.setattr(
        "ase2sprkkr.outputs.result_options.subprocess.Popen",
        lambda argv, **kwargs: calls.append((argv, kwargs)),
    )

    option.open()
    data = path.read_bytes()
    path.unlink()
    assert option.actions() == ("open_directory",)
    option.open_directory()
    path.write_bytes(data)
    assert "open" in option.actions()
    path.unlink()
    tmp_path.rmdir()
    assert option.actions() == ()

    assert [argv for argv, _ in calls] == [
        ["xdg-open", str(path)],
        ["xdg-open", str(tmp_path)],
    ]
    assert all(kwargs["start_new_session"] for _, kwargs in calls)
    assert all(kwargs["stdout"] == subprocess.DEVNULL for _, kwargs in calls)
    assert all("stderr" not in kwargs for _, kwargs in calls)


def test_plot_forwards_options_to_native_plotter(tmp_path, monkeypatch):
    option, _ = _file(tmp_path)
    calls = []
    monkeypatch.setattr(
        OutputFileOption, "parsed_file",
        lambda self: SimpleNamespace(plot=lambda **kw: calls.append(kw) or "plot"),
    )

    assert option.plot(show=False, color="black") == "plot"
    assert calls == [{"show": False, "color": "black"}]


def test_export_nexus_preserves_owned_input_and_explicit_overrides(
    tmp_path, monkeypatch,
):
    source = tmp_path / "spectrum.spc"
    source.write_text("SPC data", encoding="utf-8")
    original = tmp_path / "input.inp"
    original.write_text("INPUT DATA", encoding="utf-8")
    result = TaskResult(
        None, None, str(tmp_path), input_file=str(original),
        task_name="ARPES",
    )
    option = result.files.add_file("SPC", str(source), "spc")
    calls = []
    monkeypatch.setattr(
        OutputFileOption, "parsed_file",
        lambda self: SimpleNamespace(
            to_nexus=lambda filename, **kw: calls.append(kw)
        ),
    )
    option.export_nexus(tmp_path / "first.nxs")
    assert calls[-1] == {
        "discover_input": False, "input_file": str(original),
    }

    # A neighboring file must not be silently read after the registered
    # historical input was proven to be from a different version.
    result.files["input"].set_attribution(
        FileAttribution.VERIFIED,
        recorded_version=FileVersion.capture(original, require_digest=True),
    )
    original.write_text("REPLACED INPUT", encoding="utf-8")
    option.export_nexus(tmp_path / "second.nxs")
    assert calls[-1] == {"discover_input": False}

    from ase2sprkkr import InputParameters
    known = InputParameters.create("ARPES")
    result.input_parameters = known
    original.unlink()
    option.export_nexus(tmp_path / "cached.nxs")
    assert calls[-1] == {"input_parameters": known, "discover_input": False}

    other = InputParameters.create("ARPES")
    option.export_nexus(tmp_path / "override.nxs", input_parameters=other, discover_input=True)
    assert calls[-1] == {"input_parameters": other, "discover_input": True}


@pytest.mark.parametrize("task,expected", [(None, False), ("ARPES", True), ("SPLEED", False),
                                          ("BAND", False), ("AIPES", False)])
def test_spc_actions_depend_on_task_without_parsing(tmp_path, task, expected):
    result = TaskResult(None, None, str(tmp_path), task_name=task)
    path = tmp_path / "spectrum.spc"
    path.write_text("not a parseable spectrum")
    option = result.files.add_file("SPC", str(path), "spc")
    actions = option.actions()
    assert {"open", "copy_to"} <= set(actions)
    assert ("export_nexus" in actions) is expected
