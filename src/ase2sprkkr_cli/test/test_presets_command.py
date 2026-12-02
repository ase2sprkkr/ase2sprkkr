"""CLI parser and workflow tests for YAML presets."""
import argparse

import pytest

from ase2sprkkr import InputParameters
from ase2sprkkr_cli.commands import presets


def _args(*args):
    parser = argparse.ArgumentParser()
    presets.parser(parser)
    return parser.parse_args(args)


def test_preset_cli_roundtrip(tmp_path, monkeypatch, capsys):
    import ase2sprkkr.input_parameters.presets as module
    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
    source = InputParameters.for_task("DOS")
    source.ENERGY.NE.set(417)
    input_file = tmp_path / "source.inp"
    source.save_to_file(input_file, validate=False)

    presets.run(_args("create", "dos.my_mesh", str(input_file)), None)
    assert (tmp_path / "presets" / "input_parameters" / "dos" / "my_mesh.yaml").is_file()

    presets.run(_args("--list", "dos"), None)
    assert "my_mesh" in capsys.readouterr().out
    presets.run(_args("list"), None)
    assert "input_parameters:dos.my_mesh" in capsys.readouterr().out
    presets.run(_args("show", "my_mesh"), None)
    assert "417" in capsys.readouterr().out
    presets.run(_args("delete", "dos.my_mesh"), None)
    assert not (tmp_path / "presets" / "input_parameters" / "dos" / "my_mesh.yaml").exists()


def test_cli_create_from_yaml(tmp_path, monkeypatch, capsys):
    import ase2sprkkr.input_parameters.presets as module

    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
    source = tmp_path / "symmetry.yaml"
    source.write_text("version: 1\nparameters: {CONTROL: {NOSYM: false}}\n")
    presets.run(_args("create", "dos.symmetry", str(source)), None)
    target = InputParameters.for_task("DOS")
    target.CONTROL.NOSYM = True
    target.load_preset("symmetry", clear_first=False)
    assert target.CONTROL.NOSYM() is False
    capsys.readouterr()
    presets.run(_args("show", "symmetry"), None)
    assert "NOSYM: false" in capsys.readouterr().out


def test_create_invalid_source_is_cli_usage_error(tmp_path, monkeypatch):
    import ase2sprkkr.input_parameters.presets as module
    from ase2sprkkr_cli.errors import CLIUsageError

    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
    bad = tmp_path / "bad.inp"
    bad.write_text("ENERGY\n\tNE=NOT_A_NUMBER\n")
    with pytest.raises(CLIUsageError, match="Preset .* failed"):
        presets.run(_args("create", "dos.bad", str(bad)), None)


def test_missing_show_is_cli_usage_error(tmp_path, monkeypatch):
    import ase2sprkkr.input_parameters.presets as module
    from ase2sprkkr_cli.errors import CLIUsageError

    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
    with pytest.raises(CLIUsageError, match="Preset .* failed"):
        presets.run(_args("show", "dos.no_such_preset"), None)



def test_cli_task_scoped_create_and_list(tmp_path, monkeypatch, capsys):
    import ase2sprkkr.input_parameters.presets as module

    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
    source = InputParameters.for_task("BSFKK")
    source.ENERGY.NE.set([1])
    native = tmp_path / "kk.inp"
    source.save_to_file(native, validate=False)
    presets.run(_args("create", "task:bsfkk.fermi", str(native)), None)
    destination = tmp_path / "presets" / "task" / "bsfkk" / "fermi.yaml"
    assert destination.is_file()

    presets.run(_args("list", "input_parameters:bsf"), None)
    assert "task:bsfkk.fermi" in capsys.readouterr().out
    presets.run(_args("list", "task:bsfek"), None)
    assert "task:bsfkk.fermi" not in capsys.readouterr().out


@pytest.mark.parametrize("case", ["options", "task-specific", "conflict", "missing", "neutral"])
def test_run_preset_contract(tmp_path, monkeypatch, case):
    import ase2sprkkr as package
    import ase2sprkkr.input_parameters.presets as module
    from ase2sprkkr_cli.commands import run
    from ase2sprkkr_cli.errors import CLIUsageError

    monkeypatch.setattr(module, "user_preferences_directory", lambda: str(tmp_path))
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

        def calculate(self, *, potential, input_parameters, options=None, **kwargs):
            observed.update(input=input_parameters, options=options, potential=potential)
            return "success"

    sentinel = object()
    monkeypatch.setattr(package, "SPRKKR", FakeCalculator)
    monkeypatch.setattr(package.Potential, "from_file", lambda *_args, **_kwargs: sentinel)
    if case == "options":
        source = InputParameters.for_task("DOS")
        source.ENERGY.NE.set(415)
        source.save_preset("dos.fine")
        command = ["--task", "dos", "--preset", "fine", "NE=521"]
        error = None
    elif case in ("task-specific", "conflict"):
        source = InputParameters.for_task("BSFKK")
        source.ENERGY.NE.set([1])
        source.save_preset("task:bsfkk.fermi")
        command = ["--preset", "task:bsfkk.fermi"]
        error = None
        if case == "conflict":
            command += ["--task", "BSFEK"]
            error = "explicitly requested"
    elif case == "neutral":
        source = InputParameters.for_task("BSFEK")
        source.TAU.NKTAB.set(523)
        source.save_preset("input_parameters:bsf.common")
        command = ["--preset", "input_parameters:bsf.common"]
        error = "select --task"
    else:
        command = ["--task", "dos", "--preset", "missing"]
        error = "Cannot load preset"

    parser = argparse.ArgumentParser()
    run.parser(parser)
    args, unknown = parser.parse_known_args(["sample.pot", *command])
    args.options.extend(unknown)
    if error:
        with pytest.raises(CLIUsageError, match=error):
            run.run(args, None)
        assert not observed
        return

    assert run.run(args, None) == "success"
    assert observed["potential"] is sentinel
    if case == "options":
        assert int(observed["input"].ENERGY.NE()[0]) == 415
        assert observed["options"] == {"NE": 521}
    else:
        assert observed["input"].task_name == observed["input"].requested_task_name == "BSFKK"
