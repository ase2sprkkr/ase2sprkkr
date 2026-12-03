"""CLI parser and workflow tests for YAML presets."""
import argparse

import pytest

from ase2sprkkr import InputParameters
from ase2sprkkr_cli.commands import presets, run
from ase2sprkkr_cli.errors import CLIUsageError


def _args(*args):
    parser = argparse.ArgumentParser()
    presets.parser(parser)
    return parser.parse_args(args)


@pytest.fixture(autouse=True)
def preset_directory(tmp_path, monkeypatch):
    import ase2sprkkr.input_parameters.presets as module
    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))


def _run_args(*argv):
    parser = argparse.ArgumentParser()
    run.parser(parser)
    args, unknown = parser.parse_known_args(argv)
    args.options.extend(unknown)
    return args


@pytest.mark.parametrize("task_scoped", [False, True])
def test_preset_cli_lifecycle_and_run_option_precedence(tmp_path, monkeypatch, capsys, task_scoped):
    import ase2sprkkr as package

    task, mesh = ("BSFKK", 1) if task_scoped else ("DOS", 415)
    scope, owner, bare = ("task", "bsfkk", "fermi") if task_scoped else ("input_parameters", "dos", "fine")
    name = f"task:{owner}.{bare}" if task_scoped else f"{owner}.{bare}"
    qualified = f"{scope}:{owner}.{bare}"
    preset = InputParameters.for_task(task)
    preset.ENERGY.NE.set([mesh])
    input_file = tmp_path / "source.inp"
    preset.save_to_file(input_file, validate=False)
    destination = tmp_path / "presets" / scope / owner / f"{bare}.yaml"
    presets.run(_args("create", name, str(input_file)), None)
    assert destination.is_file()
    if task_scoped:
        presets.run(_args("list", "input_parameters:bsf"), None)
        assert qualified in capsys.readouterr().out
        presets.run(_args("list", "task:bsfek"), None)
        assert qualified not in capsys.readouterr().out
    else:
        presets.run(_args("--list", owner), None)
        assert bare in capsys.readouterr().out
    presets.run(_args("list"), None)
    assert qualified in capsys.readouterr().out
    presets.run(_args("show", bare), None)
    assert str(mesh) in capsys.readouterr().out
    observed = {}

    class FakeCalculator:
        def __init__(self, **kwargs):
            self._input_parameters = InputParameters.for_task("SCF")

        @property
        def input_parameters(self):
            return self._input_parameters

        @input_parameters.setter
        def input_parameters(self, value):
            self._input_parameters = InputParameters.create(value)

        def calculate(self, **kwargs):
            observed.update(kwargs)
            return "success"

    sentinel = object()
    monkeypatch.setattr(package, "SPRKKR", FakeCalculator)
    monkeypatch.setattr(package.Potential, "from_file", lambda *args, **kwargs: sentinel)
    argv = ["--preset", "task:bsfkk.fermi"] if task_scoped else ["--task", "dos", "--preset", "fine", "NE=521"]
    args = _run_args("sample.pot", *argv)
    assert args.preset == ("task:bsfkk.fermi" if task_scoped else "fine")
    assert run.run(args, None) == "success"
    assert observed["potential"] is sentinel
    parameters = observed["input_parameters"]
    if task_scoped:
        assert parameters.task_name == parameters.requested_task_name == "BSFKK"
    else:
        assert int(parameters.ENERGY.NE()[0]) == 415
        assert observed["options"] == {"NE": 521}

    if task_scoped:
        with pytest.raises(CLIUsageError, match="explicitly requested"):
            run.run(_run_args("sample.pot", "--task", "BSFEK", "--preset", name), None)
        common = InputParameters.for_task("BSFEK")
        common.TAU.NKTAB.set(523)
        common.save_preset("input_parameters:bsf.common")
        with pytest.raises(CLIUsageError, match="select --task"):
            run.run(_run_args("sample.pot", "--preset", "input_parameters:bsf.common"), None)
    presets.run(_args("delete", name), None)
    assert not destination.exists()
    if not task_scoped:
        with pytest.raises(CLIUsageError, match="Cannot load preset"):
            run.run(_run_args("sample.pot", "--task", "DOS", "--preset", bare), None)


@pytest.mark.parametrize("action", ("create", "show"))
def test_invalid_preset_cli_usage(tmp_path, action):
    bad = tmp_path / "bad.inp"
    bad.write_text("ENERGY\n\tNE=NOT_A_NUMBER\n")
    argv = ("dos.bad", str(bad)) if action == "create" else ("dos.no_such_preset",)
    with pytest.raises(CLIUsageError, match="Preset .* failed"):
        presets.run(_args(action, *argv), None)
