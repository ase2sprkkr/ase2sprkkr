"""Scriptable result-file operations must not depend on a Qt application."""
import subprocess
from types import SimpleNamespace

import pytest

from ase2sprkkr.outputs.result_options import (
    OutputFileOption, create_output_section, generated_output,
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


def test_scriptable_file_actions_and_nonblocking_opener(tmp_path, monkeypatch):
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
    monkeypatch.setattr("ase2sprkkr.outputs.result_options.platform.system", lambda: "Linux")
    monkeypatch.setattr("ase2sprkkr.outputs.result_options.subprocess.Popen",
                        lambda argv, **kwargs: calls.append((argv, kwargs)))
    option.open()
    data = path.read_bytes()
    path.unlink()
    assert option.actions() == ("open_directory",)
    option.open_directory()
    path.write_bytes(data)
    assert "open" in option.actions()
    assert [argv for argv, _ in calls] == [
        ["xdg-open", str(path)], ["xdg-open", str(tmp_path)],
    ]
    assert all(kw["start_new_session"] and kw["stdout"] == subprocess.DEVNULL
               and "stderr" not in kw for _, kw in calls)

    path.unlink()
    assert option.actions() == ("open_directory",)
    tmp_path.rmdir()
    assert option.actions() == ()


def test_plot_forwards_options_to_native_plotter(tmp_path, monkeypatch):
    option, _ = _file(tmp_path)
    calls = []
    monkeypatch.setattr(OutputFileOption, "parsed_file", lambda self: SimpleNamespace(
        plot=lambda **kw: calls.append(kw) or "plot",
    ))
    assert option.plot(show=False, color="black") == "plot"
    assert calls == [{"show": False, "color": "black"}]


@pytest.mark.parametrize("task,expected", [("ARPES", True), ("SPLEED", False),
                                          ("BAND", False), ("AIPES", False), (None, False)])
def test_spc_actions_depend_on_task_without_parsing(tmp_path, task, expected):
    result = TaskResult(None, None, str(tmp_path), task_name=task)
    path = tmp_path / "spectrum.spc"
    path.write_text("not a parseable spectrum")
    option = result.files.add_file("SPC", str(path), "spc")
    actions = option.actions()
    assert {"open", "copy_to"} <= set(actions)
    assert ("export_nexus" in actions) is expected
