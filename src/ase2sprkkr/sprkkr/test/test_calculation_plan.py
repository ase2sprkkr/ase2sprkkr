"""The planned filename/parameter snapshot is independent of file writes."""

from pathlib import Path
from kkrunner import FileSpec

from ase.build import bulk
import pytest

from ..calculator import SPRKKR


def _calculator(tmp_path):
    return SPRKKR(atoms=bulk("Li"), directory=tmp_path, empty_spheres=False, mpi=False)


@pytest.mark.parametrize("temporary", (False, True))
def test_plan_resolves_paths_before_materializing(tmp_path, temporary, monkeypatch):
    from ase2sprkkr.sprkkr import _preparation
    from ase2sprkkr.input_parameters.input_parameters import InputParameters
    from ase2sprkkr.sprkkr.sprkkr_atoms import SPRKKRAtoms

    calls = []
    derived = []
    derive = InputParameters.set_from_atoms

    def add(atoms, **kwargs):
        calls.append(atoms)
        atoms += SPRKKRAtoms("X", positions=[[0, 0, 1]], cell=atoms.cell, pbc=atoms.pbc, symmetry=False)

    def track(self, atoms, *args, **kwargs):
        derived.append(len(atoms))
        return derive(self, atoms, *args, **kwargs)

    monkeypatch.setattr(_preparation, "add_empty_spheres", add)
    monkeypatch.setattr(InputParameters, "set_from_atoms", track)
    calculator = _calculator(tmp_path)
    if temporary:
        calculator.input_file = calculator.potential_file = calculator.output_file = True
    names = (False, False, False) if temporary else ("case.inp", "case.pot", "case.out")
    plan = calculator.plan(input_file=names[0], potential_file=names[1], output_file=names[2],
                           empty_spheres=True, directory=False if temporary else tmp_path,
                           clear_cache=temporary)
    directory = Path(plan.directory)
    paths = (*plan.written_inputs, *((plan.output_file,) if plan.output_file else ()))
    try:
        assert len(paths) == (2 if temporary else 3)
        if temporary:
            assert plan.input_plan.temporary and plan.potential_plan.temporary
            assert plan.output_plan is None
        else:
            assert set(paths) == {str(tmp_path / name) for name in names}
            assert plan.input_parameters.CONTROL.DATASET.result == "case"
            assert plan.input_parameters.CONTROL.POTFIL.result == str(tmp_path / "case.pot")
        assert not any(Path(path).exists() for path in paths)
        if temporary:
            plan.create_run(profile=calculator.profile).close()
            assert directory.is_dir()
            assert not any(Path(path).exists() for path in paths)
        assert not calls
        prepared = plan.prepare()
        assert calls == [plan.resolved_potential.atoms]
        assert derived == [1, 2]
        assert prepared.input_file.name == plan.input_file
        assert prepared.potential_file == plan.potential_file
        assert prepared.temporary_potential == temporary
        if not temporary:
            assert prepared.output_file.name == plan.output_file
        assert all(Path(path).exists() for path in paths)
        with pytest.raises(RuntimeError, match="already materialized"):
            plan.prepare()
    finally:
        plan.close()
    if temporary:
        assert not directory.exists()
        assert not any(Path(path).exists() for path in paths)


def test_unstarted_runner_does_not_truncate_and_conflicts_before_materialization(tmp_path):
    from kkrunner import MemoryRunStore, RunManager, RunStore
    from kkrunner.runs import RunRecord
    from kkrunner.files import FileManifest
    from kkrunner.runs import DuplicateSubmissionError

    disk = RunStore(tmp_path / "runs")
    memory = MemoryRunStore()
    manager = RunManager(memory, conflict_stores=(disk,))
    persistent = RunManager(disk, conflict_stores=(memory,))
    calculator = _calculator(tmp_path)
    paths = [tmp_path / name for name in ("case.inp", "case.pot", "case.out", "case.out.err")]
    for path in paths:
        path.write_text("original")
    names = dict(input_file="case.inp", potential_file="case.pot", output_file="case.out")
    files = FileManifest.from_declarations(directory=tmp_path,
        input_files=(FileSpec(tmp_path / "case.pot", write=True),))
    with persistent.preprocessing_reservation(files):
        with pytest.raises(DuplicateSubmissionError):
            calculator.save_input(**{**names, "output_file": False})
    assert all(path.read_text() == "original" for path in paths)
    calculator.save_input(**{**names, "output_file": False}, run_manager=persistent)
    assert (tmp_path / "case.pot").read_text() != "original"
    assert not disk.runs()
    for path in paths:
        path.write_text("original")
    runner = calculator.create_run(**names, execution_manager=manager)
    assert runner.manager.store is memory
    try:
        assert all(path.read_text() == "original" for path in paths)
        old = persistent.reserve(RunRecord.new(
            directory=tmp_path, files=FileManifest.from_declarations(
                directory=tmp_path, input_file="case.pot")))
        with pytest.raises(DuplicateSubmissionError):
            runner.run()
        assert all(path.read_text() == "original" for path in paths)
        remaining, = disk.runs()
        assert (remaining.id, remaining.files) == (old.id, old.files)
        assert not memory.runs()
    finally:
        runner.close()


@pytest.mark.parametrize("materialize", [False, True])
def test_borrowed_stream_uses_absolute_cwd_path(tmp_path, monkeypatch, materialize):
    monkeypatch.chdir(tmp_path)
    work = tmp_path / "work"
    work.mkdir()
    calculator = _calculator(work)
    from ...input_parameters.input_parameters import InputParameters

    with (open("outside.inp", "w+") as input_file,
          open("outside.pot", "w+") as potential_file,
          open("outside.out", "w+b") as output_file):
        prepare = calculator.prepare if materialize else calculator.plan
        plan = prepare(input_file=input_file, potential_file=potential_file, output_file=output_file)
        from unittest.mock import patch
        with patch.object(InputParameters, "file_declarations", autospec=True,
                          side_effect=InputParameters.file_declarations) as declared:
            runner = plan.create_run(profile=calculator.profile)
        try:
            assert declared.call_count == 1 and declared.call_args.args[2:] == ("input", "output", "cache")
            files = runner.record.files
            assert files.input_path == str(tmp_path / "outside.inp") and files.input.write
            assert plan.potential_file == str(tmp_path / "outside.pot")
            assert str(tmp_path / "outside.pot") in {entry.local_path for entry in files.inputs}
            if materialize:
                assert plan.input_file is input_file
                input_file.flush()
                saved = InputParameters.from_file("outside.inp")
                assert saved.CONTROL.POTFIL() == "../outside.pot"
            assert files.outputs.stdout.local_path == str(tmp_path / "outside.out")
            assert files.outputs.stderr.local_path == str(tmp_path / "outside.out.err")
            assert not (work / "outside.inp").exists()
            if not materialize:
                assert not list(work.iterdir())
        finally:
            runner.close()
            plan.close()
        if not materialize:
            assert not input_file.closed


def test_execution_preprocessing_does_not_open_output_streams(tmp_path, monkeypatch):
    from ase2sprkkr.sprkkr import _preparation
    from kkrunner.client import file_session

    from ...potentials.potentials import Potential

    potential = Potential.from_file(Path(__file__).parents[2] / "potentials" / "examples" / "FePt.new.pot")
    potential.SCF_INFO.SCFSTATUS = "START"
    calculator = SPRKKR(directory=tmp_path, empty_spheres=False, mpi=False)
    runner = calculator.create_run(potential=potential, input_parameters="SCF", task="DOS",
                                   input_file="case.inp", potential_file="case.pot",
                                   output_file="case.out")
    opened = []
    original = _preparation.open_file

    def record(filename, *args, **kwargs):
        opened.append(str(filename))
        return original(filename, *args, **kwargs)

    monkeypatch.setattr(_preparation, "open_file", record)
    def preflight(record, **kwargs):
        assert (tmp_path / "case.inp").is_file()
        assert Potential.from_file(tmp_path / "case.pot").SCF_INFO.SCFSTATUS() == "CONVERGED"
        assert not (tmp_path / "case.out").exists()
        assert not (tmp_path / "case.out.err").exists()
        raise ValueError("stop after preprocessing")

    monkeypatch.setattr(file_session, "prepare_submission", preflight)
    with pytest.raises(ValueError, match="stop after preprocessing"):
        runner.run()
    assert potential.SCF_INFO.SCFSTATUS() == "START"
    assert set(opened) == {str(tmp_path / "case.inp"), str(tmp_path / "case.pot")}
    assert {entry.local_path for entry in runner.record.files.inputs if entry.write} == set(opened)


def test_uncertain_submission_keeps_temporary_paths_and_closes_handles(tmp_path, monkeypatch):
    import shutil
    from kkrunner import RunState

    calculator = _calculator(tmp_path)
    plan = calculator.plan(directory=False, input_file=False, potential_file=False, output_file="case.out")
    runner = plan.create_run(profile=calculator.profile, error_file=False)
    directory = Path(plan.directory)
    try:
        def uncertain(*args, **kwargs):
            raise ConnectionError("lost submission reply")
        monkeypatch.setattr(runner, "_submit_native", uncertain)
        with pytest.raises(ConnectionError, match="lost submission reply"):
            runner.run()
        # An uncertain native submission must preserve its working paths.
        assert runner.record.state == RunState.SUBMITTING
        assert plan._prepared.closed
        assert plan._prepared.input_file.closed
        assert Path(plan.input_file).is_file() and Path(plan.potential_file).is_file()
    finally:
        shutil.rmtree(directory, ignore_errors=True)


@pytest.mark.parametrize("execute", [False, True])
def test_reused_input_changed_after_planning_is_rejected_before_writes(tmp_path, execute):
    calculator = _calculator(tmp_path)
    prepared = calculator.prepare(input_file="source.inp", potential_file="source.pot", output_file=False)
    prepared.close()
    source = tmp_path / "source.inp"
    plan = calculator.plan(input_parameters=source, potential=False, output_file="new.out")
    assert not plan.resolved_input.write
    source.write_text(source.read_text() + "\\n# changed after planning\\n")
    try:
        if execute:
            runner = plan.create_run(profile=calculator.profile)
            with pytest.raises(ValueError, match="Input parameters changed after planning"):
                runner.run()
        else:
            with pytest.raises(ValueError, match="Input parameters changed after planning"):
                plan.prepare()
        assert not (tmp_path / "new.out").exists()
    finally:
        plan.close()
