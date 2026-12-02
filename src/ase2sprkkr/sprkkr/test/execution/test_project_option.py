"""Project-scoped SPR-KKR runs using the KKRunner EndpointClient/Run lifecycle."""

from contextlib import ExitStack
from dataclasses import replace
import pytest
from types import SimpleNamespace
import sys

from kkrunner import RunState
from kkrunner.execution import MpiSpec
from kkrunner.projects import ProjectRunManager, ProjectRepository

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
    return ProjectRunManager(project_repository=projects).for_project(project)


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


def _runner(parameters, tmp_path, manager, *, metadata=None, profile=None):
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
        project=manager,
        metadata=metadata,
    )


@pytest.mark.parametrize("task,expected,schema,profile_name", [
    ("DOS", "DOS", "DOS", None),
    ("ARPES", "SPLEED", "SPLEED", None),
    ("BSFEK", "BSFEK", "BSF", None),
    ("DOS", "DOS", "DOS", "cluster"),
])
def test_project_persists_native_identity_and_provenance(tmp_path, monkeypatch, task, expected, schema, profile_name):
    parameters = _parameters(monkeypatch, task)
    if task != expected:
        parameters.change_task(expected)
        parameters.CONTROL.DATASET = "sample"
        parameters.CONTROL.POTFIL = "sample.pot"
    _use_python_as_test_executable(monkeypatch)
    manager = _manager(tmp_path)
    data = {"guy4ase": {"profile_name": "cluster"}} if profile_name else None
    runner = _runner(parameters, tmp_path, manager, metadata=data,
                     profile=SPRKKRProfile(name=profile_name, mpi=False))
    assert runner.id
    runner.run()
    record = manager.store.get(runner.id)
    assert record.project_id == manager.project_id and record.project_id is not None
    assert record.state == RunState.FINISHED
    metadata = record.metadata["ase2sprkkr"]
    assert metadata["task"] == parameters.task_name == expected
    assert metadata["input_definition"] == parameters.definition_name.upper() == schema
    assert metadata["dataset"] == "sample"
    assert metadata["profile"] == profile_name
    if task == "BSFEK":
        assert parameters.TASK.TASK() == "BSF"
    if profile_name:
        assert record.metadata["guy4ase"] == {"profile_name": "cluster"}
        assert data == {"guy4ase": {"profile_name": "cluster"}}


def test_calculator_forwards_persistence_settings(tmp_path, monkeypatch):
    manager = _manager(tmp_path)
    client = object()
    calculator = SPRKKR(directory=tmp_path, executor=client, project=manager)
    assert calculator.project is manager
    captured = {}

    class Prepared:
        def create_run(self, **kwargs):
            captured.update(kwargs)
            return object()

    monkeypatch.setattr(calculator, "prepare", lambda **kwargs: Prepared())
    calculator.create_run()
    assert captured["project"] is manager
    assert captured["executor"] is client
    profile = SPRKKRProfile(executor="ssh", host="cluster")
    calculator.create_run(profile=profile)
    assert captured["profile"] is profile
    assert captured["executor"] is None


def test_project_rejects_overriding_core_run_metadata(tmp_path, monkeypatch):
    parameters = _parameters(monkeypatch)
    _use_python_as_test_executable(monkeypatch)
    manager = _manager(tmp_path)
    with pytest.raises(ValueError, match="reserved"):
        _runner(parameters, tmp_path, manager, metadata={"ase2sprkkr": {}})
