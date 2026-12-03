"""CLI project tracking uses the existing calculator and KKRunner lifecycle."""

import argparse
from types import SimpleNamespace
from uuid import uuid4

import pytest

from ase2sprkkr_cli.commands import run as command
from ase2sprkkr_cli.errors import CLIUsageError


def _args(*argv):
    parser = argparse.ArgumentParser()
    command.parser(parser)
    return parser.parse_args(argv)


def test_cli_profile_is_independent_of_global_python_profiler(monkeypatch):
    from ase2sprkkr_cli.main import run as dispatch

    received = []
    monkeypatch.setattr(command, "run", lambda args, global_args: received.append(
        (args.profile, global_args["profile"])
    ))
    dispatch(["run", "sample.pot", "--profile", "cluster"])
    assert received == [("cluster", False)]


def test_submit_only_needs_project_before_loading_calculation():
    with pytest.raises(CLIUsageError, match="requires --project-id"):
        command.run(_args("missing.pot", "--submit-only"), None)


def test_invalid_project_id_has_helpful_error():
    with pytest.raises(CLIUsageError, match="Invalid project ID"):
        command._project_manager("not-a-uuid")


def test_project_id_resolves_existing_application_project(monkeypatch, tmp_path):
    from kkrunner.projects import ProjectRepository
    from ase2sprkkr.sprkkr import projects

    repository = ProjectRepository(tmp_path / "projects")
    project = repository.create("Example", directory=tmp_path / "calculations")
    monkeypatch.setattr(projects, "default_project_repository", lambda: repository)

    manager, resolved = command._project_manager(project.id)
    assert manager.project_repository is repository
    assert resolved == project
    assert manager.store.directory == tmp_path / "projects_runs"

    with pytest.raises(CLIUsageError, match="does not exist"):
        command._project_manager(uuid4().hex)


def _fake_calculator(monkeypatch, *, detached=True, state=None):
    import ase2sprkkr
    from kkrunner import RunState

    calls = []
    runner = SimpleNamespace(
        id="run-123",
        detached=detached,
        state=RunState.FINISHED if state is None else state,
        record=SimpleNamespace(return_code=0, message=None),
    )
    def submit(*, on_submitted):
        calls.append(("submit",))
        on_submitted(runner)

    def run(*, on_submitted):
        calls.append(("run",))
        on_submitted(runner)
        return "result"

    runner.submit = submit
    runner.run = run
    runner.close = lambda: calls.append(("close",))

    class Calculator:
        def __init__(self, *, profile=None):
            calls.append(("profile", profile))

        def create_run(self, **kwargs):
            calls.append(("create", kwargs))
            return runner

        def calculate(self, **kwargs):
            calls.append(("calculate", kwargs))
            return "result"

    monkeypatch.setattr(ase2sprkkr, "SPRKKR", Calculator)
    monkeypatch.setattr(ase2sprkkr.Potential, "from_file", lambda _: "potential")
    return calls


@pytest.mark.parametrize(("submit_only", "detached"), [(True, True), (False, True), (False, False)])
def test_project_execution_uses_profile_and_directory(monkeypatch, capsys, submit_only, detached):
    calls = _fake_calculator(monkeypatch, detached=detached)
    project_id = uuid4().hex
    manager = SimpleNamespace(project_id=project_id)
    project = SimpleNamespace(id=project_id, directory="/project/work")
    monkeypatch.setattr(command, "_project_manager", lambda identity: (manager, project))
    mode = ("--submit-only",) if submit_only else ("--directory", "/another")
    command.run(_args("sample.pot", "--profile", "cluster", "--project-id", project_id, *mode), None)

    assert calls[0] == ("profile", "cluster")
    assert calls[1][0] == "create"
    assert calls[1][1]["project"] == project_id
    assert calls[1][1]["execution_manager"] is manager
    assert calls[1][1]["directory"] == ("/project/work" if submit_only else "/another")
    assert [c[0] for c in calls[2:]] == (["submit", "close"] if submit_only else ["run"])
    assert "Run ID: run-123" in capsys.readouterr().out


@pytest.mark.parametrize("submit_only, message", [
    (True, "requires detached execution"),
    (False, "calculation failed"),
])
def test_project_execution_failure(monkeypatch, submit_only, message):
    from ase.calculators.calculator import CalculationFailed
    from kkrunner import RunState

    calls = _fake_calculator(monkeypatch, detached=False, state=RunState.FAILED)
    monkeypatch.setattr(command, "_project_manager", lambda identity: (
        object(), SimpleNamespace(id=identity, directory=None),
    ))
    mode = ("--submit-only",) if submit_only else ()
    with pytest.raises(CLIUsageError if submit_only else CalculationFailed, match=message):
        command.run(_args("sample.pot", "--project-id", uuid4().hex, *mode), None)
    assert [c[0] for c in calls[1:]] == (["create", "close"] if submit_only else ["create", "run"])


def test_normal_run_remains_untracked(monkeypatch):
    calls = _fake_calculator(monkeypatch)
    assert command.run(_args("sample.pot", "--profile", "local"), None) == "result"
    assert calls[0] == ("profile", "local")
    assert calls[1][0] == "calculate"
    assert "project" not in calls[1][1]


def test_global_profiler_has_distinct_option_name(capsys):
    from ase2sprkkr_cli.main import run as dispatch

    with pytest.raises(SystemExit) as exc:
        dispatch(["--help"])
    assert exc.value.code == 0
    assert "--cprofile" in capsys.readouterr().out

    with pytest.raises(SystemExit) as exc:
        dispatch(["run", "--help"])
    assert exc.value.code == 0
    help_text = capsys.readouterr().out
    assert "--profile NAME" in help_text
    assert "--project-id UUID" in help_text
