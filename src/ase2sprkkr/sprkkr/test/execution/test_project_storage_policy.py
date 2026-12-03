"""Existing project definitions and new runner records have independent storage."""

import pytest

from kkrunner import MemoryRunStore, RunManager
from kkrunner.projects import ProjectRepository

from ase2sprkkr.sprkkr.projects import default_project_repository, project_execution_manager, resolve_run_tracking


def test_default_projects_remain_visible_without_loading_old_development_runs(tmp_path, monkeypatch):
    monkeypatch.setenv("XDG_STATE_HOME", str(tmp_path))
    projects = ProjectRepository(tmp_path / "ase2sprkkr/projects")
    project = projects.create("Existing", directory=tmp_path)
    old = tmp_path / "ase2sprkkr/projects_runs/2026-01-01/old.json"
    old.parent.mkdir(parents=True)
    old.write_text('{"schema_version":3}')

    manager, project_id = resolve_run_tracking(project.id)
    assert project_id == project.id
    assert default_project_repository().project(project.id) == project
    assert manager.store.directory == tmp_path / "kkrunner/projects_runs"
    assert manager.store.runs() == ()
    assert old.read_text() == '{"schema_version":3}'


def test_project_choice_does_not_replace_explicit_manager(tmp_path):
    projects = ProjectRepository(tmp_path / "projects")
    manager = project_execution_manager(projects)
    assert manager.store.directory == tmp_path / "projects_runs"
    first, second = projects.create("First"), projects.create("Second")
    memory = RunManager(MemoryRunStore())

    assert resolve_run_tracking(None) == (None, None)
    assert resolve_run_tracking(False) == (None, None)
    assert resolve_run_tracking(first, manager) == (manager, first.id)
    assert resolve_run_tracking(second.id, manager) == (manager, second.id)
    assert resolve_run_tracking(None, memory) == (memory, None)
    with pytest.raises(TypeError):
        resolve_run_tracking(True)
    with pytest.raises(ValueError, match="requires a store"):
        resolve_run_tracking(None, RunManager())
    with pytest.raises(ValueError, match="configured"):
        resolve_run_tracking(first, memory)
