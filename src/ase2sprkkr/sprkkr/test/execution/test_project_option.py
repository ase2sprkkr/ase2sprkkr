"""Project-scoped SPR-KKR runs using the KKRunner Run lifecycle."""

from contextlib import ExitStack
from dataclasses import replace
import pytest
from types import SimpleNamespace
import sys

from kkrunner import RunManager, RunState
from kkrunner.execution import MpiSpec
from kkrunner.projects import ProjectRepository

from ase2sprkkr.input_parameters.input_parameters import InputParameters
from ase2sprkkr.input_parameters.task_definition import TaskDefinition
from ase2sprkkr.sprkkr.calculation import PreparedCalculation
from ase2sprkkr.sprkkr.calculator import SPRKKR
from ase2sprkkr.sprkkr.profile import SPRKKRProfile


def _parameters(monkeypatch, task="DOS"):
    parameters = InputParameters.create(task)
    parameters.CONTROL.DATASET = "sample"
    parameters.CONTROL.POTFIL = "sample.pot"
    monkeypatch.setattr(
        TaskDefinition, "output_reader",
        lambda self, *args, **kwargs: SimpleNamespace(
            read_from_file=lambda *args, **kwargs: SimpleNamespace(return_code=0)
        ),
    )
    monkeypatch.setattr(InputParameters, "input_files", lambda self, directory: ())
    monkeypatch.setattr(InputParameters, "output_files", lambda self, directory: ())
    monkeypatch.setattr(InputParameters, "cache_files", lambda self, directory: ())
    return parameters


def _manager(tmp_path):
    projects = ProjectRepository(tmp_path / "projects")
    project = projects.create("Calculation project")
    return RunManager(project_repository=projects), project


def _use_python_as_test_executable(monkeypatch):
    """Test the real client lifecycle without requiring an SPR-KKR binary."""
    original = SPRKKRProfile.create_execution

    def create_execution(self, *args, **kwargs):
        spec = original(self, *args, **kwargs)
        return replace(
            spec, argv=(sys.executable, "-c", "print('test calculation')"),
            mpi=MpiSpec(), mpi_argv=None, mpi_uses_stdin=True, stdin=None,
        )

    monkeypatch.setattr(SPRKKRProfile, "create_execution", create_execution)


def _runner(parameters, tmp_path, manager, project, *, metadata=None, profile=None):
    input_file = (tmp_path / "test.inp").open("w+")
    input_file.write("input")
    input_file.flush()
    output_file = (tmp_path / "test.out").open("wb")
    resources = ExitStack()
    resources.callback(input_file.close)
    resources.callback(output_file.close)
    prepared = PreparedCalculation(
        parameters, input_file, None, output_file, str(tmp_path),
        0, resources, None,
    )
    return prepared.create_run(
        result_context=SimpleNamespace(directory=str(tmp_path)),
        profile=SPRKKRProfile(mpi=False) if profile is None else profile,
        project=project, execution_manager=manager,
        metadata=metadata,
    )


def _project_record(parameters, tmp_path, monkeypatch, **kwargs):
    _use_python_as_test_executable(monkeypatch)
    manager, project = _manager(tmp_path)
    runner = _runner(parameters, tmp_path, manager, project, **kwargs)
    runner.run()
    record = manager.store.get(runner.id)
    assert record.project_id == project.id
    assert record.state == RunState.FINISHED
    return record


@pytest.mark.parametrize("requested, effective, schema, named", [
    ("DOS", "DOS", "DOS", True),
    ("ARPES", "SPLEED", None, False),
    ("BSFEK", "BSFEK", "BSF", False),
])
def test_project_persists_task_and_application_metadata(tmp_path, monkeypatch, requested, effective, schema, named):
    parameters = _parameters(monkeypatch, requested)
    if requested != effective:
        parameters.change_task(effective)
    data = {"guy4ase": {"profile_name": "cluster"}}
    profile = SPRKKRProfile(name="cluster", mpi=False) if named else None
    record = _project_record(parameters, tmp_path, monkeypatch, metadata=data, profile=profile)
    native = record.metadata["ase2sprkkr"]
    assert native["task"] == effective
    assert native["input_definition"] == (schema or parameters.definition_name.upper())
    if requested == "DOS":
        assert native["dataset"] == "sample"
    assert native["profile"] == ("cluster" if named else None)
    assert record.metadata["guy4ase"] == data["guy4ase"] == {"profile_name": "cluster"}


@pytest.mark.parametrize("override", [False, True])
def test_calculator_forwards_persistence_and_profile_settings(tmp_path, monkeypatch, override):
    manager, project = _manager(tmp_path)
    target = object()
    calculator = SPRKKR(directory=tmp_path, target=target, project=project, execution_manager=manager)
    captured = {}
    planned = {}
    profile = SPRKKRProfile(executor="ssh", host="cluster")
    runner = object()

    def create_run(**kwargs):
        captured.update(kwargs)
        return runner

    def plan(**kwargs):
        planned.update(kwargs)
        return SimpleNamespace(create_run=create_run)

    monkeypatch.setattr(calculator, "plan", plan)
    options = dict(input_file="custom.inp", potential_file="custom.pot", output_file="custom.out",
                   directory=False if override else tmp_path, create_subdirs=True)
    assert calculator.create_run(**options, **({"profile": profile} if override else {})) is runner
    assert all(planned[key] == value for key, value in options.items())
    assert captured["result_context"] is calculator
    assert captured["project"] is project
    assert captured["execution_manager"] is manager
    assert captured["target"] is (None if override else target)
    if override:
        assert captured["profile"] is profile


def test_project_rejects_overriding_core_run_metadata(tmp_path, monkeypatch):
    parameters = _parameters(monkeypatch)
    _use_python_as_test_executable(monkeypatch)
    manager, project = _manager(tmp_path)
    with pytest.raises(ValueError, match="reserved"):
        _runner(parameters, tmp_path, manager, project, metadata={"ase2sprkkr": {}})
