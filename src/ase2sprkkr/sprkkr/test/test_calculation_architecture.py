import os
from pathlib import Path

from ase.build import bulk
import pytest

from kkrunner.client import EndpointClient
from ...input_parameters.input_parameters import InputParameters
from ...input_parameters.task_definition import TaskDefinition
from ...potentials.potentials import Potential
from .. import _preparation as preparation
from .. import calculation
from ..calculator import SPRKKR
from ..profile import SPRKKRProfile


@pytest.fixture(scope="module")
def fe_bulk():
    # Construct the same lattice once; each calculator receives its own copy.
    return bulk("Fe")


def test_temporary_input_and_potential_are_path_backed_until_runner_close(tmp_path, fe_bulk):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(),
        directory=tmp_path,
        input_file=True, potential_file=True,
        profile=SPRKKRProfile(mpi=False),
        empty_spheres=False,
    )

    runner = calculator.create_run(
        input_file=False,
        potential_file=False,
        output_file=False,
        executor=EndpointClient(),
    )

    input_name = runner.spec.input_file.name
    potential_names = [
        value for value in runner.spec.input_files if isinstance(value, str)
    ]

    assert isinstance(input_name, str)
    assert Path(input_name).is_file()
    assert len(potential_names) == 1
    assert Path(potential_names[0]).is_file()

    runner.close()

    assert not Path(input_name).exists()
    assert not Path(potential_names[0]).exists()


def test_preparation_snapshots_input_parameters(tmp_path, fe_bulk):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(),
        directory=tmp_path,
        profile=SPRKKRProfile(mpi=False),
        empty_spheres=False,
    )
    defaults = calculator.input_parameters
    original_potfil = defaults.CONTROL.POTFIL.result

    prepared = calculator.prepare(
        output_file=False,
        allow_temporary_files=True,
    )

    try:
        assert prepared.input_parameters is not defaults
        assert prepared.input_parameters.CONTROL.POTFIL.result
        assert defaults.CONTROL.POTFIL.result == original_potfil

        prepared_ne = prepared.input_parameters.ENERGY.NE()
        defaults.ENERGY.NE = prepared_ne + 1
        assert prepared.input_parameters.ENERGY.NE() == prepared_ne
        task = prepared.input_parameters.task_definition_required()
        runner = prepared.create_run(result_context=calculator, profile=calculator.profile, executor=EndpointClient())
        assert runner.spec.directory == str(tmp_path)
        assert runner.spec.input_file is prepared.input_file
        assert runner.spec.argv == (task.executable,)
        runner.close()
        assert prepared.closed
    finally:
        prepared.close()


def test_task_survives_preparation_snapshot(tmp_path, fe_bulk):
    parameters = InputParameters.create("ARPES")
    parameters.change_task("SPLEED")
    calculator = SPRKKR(
        atoms=fe_bulk.copy(),
        directory=tmp_path,
        profile=SPRKKRProfile(mpi=False),
        empty_spheres=False,
    )

    prepared = calculator.prepare(
        input_parameters=parameters,
        output_file=False,
        allow_temporary_files=True,
    )

    try:
        assert prepared.input_parameters.requested_task_name == "SPLEED"
        assert prepared.input_parameters.task_name == "SPLEED"
        assert prepared.input_parameters.task_definition.name == "SPLEED"
        assert not hasattr(prepared.input_parameters, "execution_task_name")
    finally:
        prepared.close()


def test_preparation_requires_task_definition(monkeypatch, tmp_path, fe_bulk):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(),
        directory=tmp_path,
        profile=SPRKKRProfile(mpi=False),
        empty_spheres=False,
    )

    def detached(self):
        raise RuntimeError("detached parameters cannot be prepared")

    monkeypatch.setattr(InputParameters, "task_definition_required", detached)

    with pytest.raises(RuntimeError, match="detached parameters cannot be prepared"):
        calculator.prepare(output_file=False, allow_temporary_files=True)


@pytest.mark.parametrize("temporary", [False, True])
def test_failed_potential_serialization_preserves_primary_error_and_cleans_files(
    monkeypatch, tmp_path, fe_bulk, temporary
):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(), directory=tmp_path, mpi=False, empty_spheres=False,
    )
    opened = []
    real_open_file = preparation.open_file

    def tracked_open_file(*args, **kwargs):
        file = real_open_file(*args, **kwargs)
        opened.append(file)
        return file

    def fail_save(self, file, atoms=None, **kwargs):
        raise RuntimeError("potential serialization failed")

    monkeypatch.setattr(preparation, "open_file", tracked_open_file)
    monkeypatch.setattr(Potential, "save_to_file", fail_save)
    if temporary:
        real_close = preparation.TemporaryNamedFile.close

        def fail_close(self):
            real_close(self)
            raise RuntimeError("cleanup failed")

        monkeypatch.setattr(preparation.TemporaryNamedFile, "close", fail_close)

    with pytest.raises(RuntimeError, match="potential serialization failed"):
        if temporary:
            calculator.prepare(directory=False, input_file=False, potential_file=False)
        else:
            calculator.save_input()

    assert len(opened) == 2
    assert all(file.closed for file in opened)
    if temporary:
        assert all(not Path(file.name).exists() for file in opened)
        assert not Path(opened[0].name).parent.exists()


def test_reader_file_not_found_is_not_relabelled_as_missing_executable(
    monkeypatch, tmp_path, fe_bulk
):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(),
        directory=tmp_path,
        profile=SPRKKRProfile(mpi=False),
        empty_spheres=False,
    )
    prepared = calculator.prepare(
        allow_temporary_files=True,
        output_file=False,
        empty_spheres=False,
    )

    def missing_reader(self, *args, **kwargs):
        raise FileNotFoundError("reader dependency missing")

    monkeypatch.setattr(TaskDefinition, "output_reader", missing_reader)

    with pytest.raises(FileNotFoundError, match="reader dependency missing"):
        prepared.create_run(
            result_context=calculator,
            profile=calculator.profile,
            executor=EndpointClient(),
        )

    assert prepared.closed
    assert prepared.input_file.closed


@pytest.mark.parametrize("temporary_directory", [False, True])
def test_tracked_run_rejects_temporary_resources(tmp_path, fe_bulk, temporary_directory):
    from kkrunner.projects import ProjectRunManager, ProjectRepository
    projects = ProjectRepository(tmp_path / 'projects')
    manager = ProjectRunManager(project_repository=projects, project=projects.create('Persistent'))
    calculator = SPRKKR(atoms=fe_bulk.copy(), mpi=False, empty_spheres=False)
    prepared = calculator.prepare(directory=False if temporary_directory else tmp_path)
    directory = Path(prepared.directory)
    message = "persistent calculation directory" if temporary_directory else "persistent stderr"
    with pytest.raises(ValueError, match=message):
        prepared.create_run(profile=SPRKKRProfile(mpi=False), executor=EndpointClient(),
                            project=manager, **({} if temporary_directory else {"error_file": False}))
    assert prepared.closed
    assert directory.exists() is not temporary_directory


@pytest.mark.parametrize("clear_cache", [False, True])
def test_untracked_run_owns_temporary_directory(fe_bulk, clear_cache):
    calculator = SPRKKR(
        atoms=fe_bulk.copy(), profile=SPRKKRProfile(mpi=False), empty_spheres=False,
    )
    runner = calculator.create_run(
        directory=False, executor=EndpointClient(), clear_cache=clear_cache,
    )
    directory = Path(runner.spec.directory)
    try:
        assert runner.record is None
        assert directory.is_dir()
        assert Path(runner.spec.input_file.name).is_file()
    finally:
        runner.close()
    assert not directory.exists()
