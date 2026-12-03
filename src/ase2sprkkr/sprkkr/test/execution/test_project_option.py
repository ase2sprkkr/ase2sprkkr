"""Project-scoped SPR-KKR runs using the KKRunner Run lifecycle."""

import pytest
from types import SimpleNamespace

from kkrunner import RunManager
from kkrunner.projects import ProjectRepository

from ase2sprkkr.sprkkr.calculator import SPRKKR
from ase2sprkkr.sprkkr.profile import SPRKKRProfile


def _manager(tmp_path):
    projects = ProjectRepository(tmp_path / "projects")
    project = projects.create("Calculation project")
    return RunManager(project_repository=projects), project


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
