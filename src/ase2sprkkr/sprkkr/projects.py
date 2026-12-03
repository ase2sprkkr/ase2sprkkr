"""SPR-KKR project storage policy, independent of KKRunner's defaults."""

from pathlib import Path

from platformdirs import user_state_dir

from kkrunner.projects import Project, ProjectRepository
from kkrunner import RunManager, RunStore


def default_project_repository():
    """Keep existing user project definitions in the ASE2SPRKKR namespace."""
    return ProjectRepository(
        Path(user_state_dir("ase2sprkkr")) / "projects",
        run_store=RunStore(Path(user_state_dir("kkrunner")) / "projects_runs"),
    )


def project_execution_manager(project_repository=None):
    """Retain project definitions while keeping current run records separate.

    Old development RunRecord formats in the ASE2SPRKKR state directory are
    intentionally neither loaded nor migrated. Explicit repositories retain
    their own colocated run store, including isolated application/test stores.
    """
    projects = project_repository if project_repository is not None else default_project_repository()
    return RunManager(project_repository=projects)


def resolve_run_tracking(project, execution_manager=None):
    """Select storage separately from the project membership of this calculation."""
    if execution_manager is not None:
        if not isinstance(execution_manager, RunManager):
            raise TypeError("execution_manager must be a RunManager")
        if execution_manager.store is None:
            raise ValueError("An explicit RunManager requires a store")
    if project is None or project is False:
        return execution_manager, None
    if isinstance(project, Project):
        project_id = project.id
    elif isinstance(project, str):
        project_id = project
    else:
        raise TypeError("project must be a Project or project ID")
    manager = project_execution_manager() if execution_manager is None else execution_manager
    if manager.project_repository is None:
        raise ValueError("Project tracking requires a manager configured with its project repository")
    return manager, manager.project_repository.project(project_id).id
