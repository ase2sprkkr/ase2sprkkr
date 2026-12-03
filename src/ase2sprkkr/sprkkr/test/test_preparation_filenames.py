"""Preparation paths must describe the same files in Python and in SPR-KKR."""

import os
from pathlib import Path

import pytest
from ase.build import bulk

from ...common.warnings import DataValidityError, DataValidityErrors
from ...input_parameters.input_parameters import InputParameters
from ..calculator import SPRKKR

# The filename tests deliberately write valid-but-default longitudinal grids.
# Their purpose is file placement, not the physical adequacy of PNMAX=0.
pytestmark = pytest.mark.filterwarnings(
    "ignore:^PNMAX=0 collapses the longitudinal grid:ase2sprkkr.common.warnings.DataValidityWarning"
)


@pytest.fixture(scope="module")
def li_bulk():
    return bulk("Li")


def _calculator(directory, atoms=None):
    return SPRKKR(
        atoms=atoms.copy() if atoms is not None else None,
        directory=directory,
        empty_spheres=False,
        mpi=False,
    )


def test_default_scf_is_initialized_only_without_explicit_parameters(tmp_path):
    calculator = _calculator(tmp_path)
    assert calculator._input_parameters is None
    parameters = InputParameters.create("DOS")
    parameters.CONTROL.POTFIL = "existing.pot"
    prepared = calculator.prepare(input_parameters=parameters, potential=False, output_file=False)
    try:
        assert prepared.input_parameters.task_name == "DOS"
        assert calculator._input_parameters is None
    finally:
        prepared.close()
    with pytest.raises(ValueError, match="Potential in the input parameters is not set"):
        calculator.prepare(potential=False)
    assert calculator._input_parameters.task_name == "SCF"


def test_nested_files_use_calculation_directory_for_serialized_references(
    tmp_path, monkeypatch, li_bulk
):
    monkeypatch.chdir(tmp_path)
    work = tmp_path / "runs" / "case"
    work.mkdir(parents=True)
    shape = tmp_path / "shared" / "shape.sfn"
    calculator = _calculator("runs/case", li_bulk)

    prepared = calculator.prepare(
        input_file="inputs/main.inp",
        potential_file="potentials/main.pot",
        output_file="logs/main.out",
        options={"SFNFIL": str(shape)},
        create_subdirs=True,
    )
    try:
        assert Path(prepared.input_file.name) == work / "inputs/main.inp"
        assert Path(prepared.potential_file) == work / "potentials/main.pot"
        assert Path(prepared.output_file.name) == work / "logs/main.out"
        assert prepared.input_parameters.directory == str(work)
        assert calculator.input_parameters.directory is None

        saved = InputParameters.from_file(prepared.input_file.name)
        assert saved.CONTROL.POTFIL() == "potentials/main.pot"
        assert saved.CONTROL.SFNFIL() == os.path.relpath(shape, work)
        assert (work / saved.CONTROL.POTFIL()).is_file()
        assert (work / saved.CONTROL.SFNFIL()).resolve() == shape
    finally:
        prepared.close()


@pytest.mark.parametrize("selection,input_name,output_name", [
    ("absolute", "case.inp", "case.out"),
    ("relative", "case.in", "case.out"),
    ("reuse", "case.data", "case.data.out"),
    ("override", "case.inp", None),
    ("options", "case.inp", None),
    ("different-potential", "case.inp", None),
])
def test_reused_input_paths_and_output_name(tmp_path, li_bulk, selection, input_name, output_name, monkeypatch):
    _, saved_input, saved_potential, _ = _calculator(tmp_path, li_bulk).save_input(
        input_file="inputs/" + input_name,
        potential_file="potentials/case.pot",
        output_file=False,
        create_subdirs=True,
    )
    original = Path(saved_input).read_bytes()
    mtime = Path(saved_input).stat().st_mtime_ns
    expected = Path(saved_potential)
    if selection in ("override", "different-potential"):
        expected = tmp_path / "replacement.pot"
        expected.write_text("existing potential, not to be rewritten\n")
        kwargs = (dict(potential=False, input_file="modified.inp", options={"POTFIL": expected.name})
                  if selection == "override" else dict(potential=expected))
    elif selection == "options":
        kwargs = dict(potential=False, options={"NITER": 2})
    else:
        potential = {"absolute": expected, "relative": Path("subdir/../potentials/case.pot"),
                     "reuse": False}[selection]
        kwargs = dict(potential=potential, output_file=True)
    original_potential = expected.read_bytes()
    potential_mtime = expected.stat().st_mtime_ns
    with monkeypatch.context() as patch:
        patch.setattr(InputParameters, "copy", lambda *args, **kw: pytest.fail("freshly parsed input must not be copied"))
        calculator = _calculator(tmp_path)
        prepared = calculator.prepare(input_parameters="inputs/" + input_name, **kwargs)
    try:
        assert prepared.potential_file == str(expected)
        assert Path(saved_input).read_bytes() == original
        assert expected.read_bytes() == original_potential and expected.stat().st_mtime_ns == potential_mtime
        if output_name is None:
            assert prepared.input_file.name != saved_input
            saved = InputParameters.from_file(prepared.input_file.name)
            assert saved.CONTROL.POTFIL() == os.path.relpath(expected, tmp_path)
            if selection == "options":
                assert saved.SCF.NITER() == 2
        else:
            assert prepared.input_file.name == saved_input
            assert Path(saved_input).stat().st_mtime_ns == mtime
            assert expected.is_file()
            assert Path(prepared.output_file.name) == tmp_path / output_name
    finally:
        prepared.close()
    if selection == "reuse":
        source = Path(saved_input)
        plans = [calculator.plan(input_parameters=source, potential=False, output_file="new.out")
                 for _ in range(2)]
        assert all(not plan.resolved_input.write for plan in plans)
        source.write_text(source.read_text() + "\\n# changed after planning\\n")
        try:
            runner = plans[1].create_run(profile=calculator.profile)
            for materialize in (plans[0].prepare, runner.run):
                with pytest.raises(ValueError, match="Input parameters changed after planning"):
                    materialize()
                assert not (tmp_path / "new.out").exists()
        finally:
            for plan in plans:
                plan.close()


def test_filename_templates_share_one_counter_per_preparation(tmp_path, li_bulk):
    calculator = _calculator(tmp_path, li_bulk)
    for number in (1, 2):
        prepared = calculator.prepare(
            input_file="input_%c.inp",
            potential_file="potential_%c.pot",
            output_file="output_%c.out",
        )
        try:
            assert Path(prepared.input_file.name).name == f"input_{number}.inp"
            assert Path(prepared.potential_file).name == f"potential_{number}.pot"
            assert Path(prepared.output_file.name).name == f"output_{number}.out"
            assert prepared.counter == number
            saved = InputParameters.from_file(prepared.input_file.name)
            assert saved.CONTROL.POTFIL() == f"potential_{number}.pot"
            assert saved.CONTROL.DATASET() == f"input_{number}"
        finally:
            prepared.close()


@pytest.mark.parametrize("task, parent, from_dataset, adsi", [
    ("TDOBS", None, True, None), ("TDOBS", ".", False, ""),
    ("TDOBS", "relative", True, "CUSTOM"), ("TDOBS", "absolute", False, None),
    ("POSANI", "relative", False, None), ("POSANI", "absolute", True, ""),
    ("COMPTON", None, True, "CUSTOM"), ("COMPTON", ".", False, None),
    *((task, "relative_taudir", False, "") for task in ("TDOBS", "POSANI", "COMPTON")),
])
def test_tau_path_pair_keeps_native_and_declared_paths_equal(
    tmp_path, task, parent, from_dataset, adsi
):
    work = tmp_path / "work"
    work.mkdir()
    parameters = InputParameters.create(task)
    parameters.CONTROL.POTFIL = "existing.pot"
    if adsi is not None:
        parameters.CONTROL.ADSI = adsi
    dataset = tmp_path / "shared" / "existing"
    suffix = parameters.CONTROL.ADSI() if from_dataset else ""
    tau_directory = Path(str(dataset) + (f"_{suffix}" if suffix else "") + ".tau.dir")
    tau_directory.mkdir(parents=True)
    if from_dataset:
        parameters.CONTROL.DATASET = str(dataset)
    else:
        parameters.TAU.TAUDIR = str(tau_directory)
    if parent == "relative_taudir":
        parameters.TAU.TAUDIR = tau_directory.name
        parameters.TAU.TAUPATH = str(tau_directory.parent)
    elif parent == "relative":
        (work / "cache").mkdir()
        parameters.TAU.TAUPATH = "cache"
    elif parent == "absolute":
        parameters.TAU.TAUPATH = str(tmp_path / "shared")
    elif parent is not None:
        parameters.TAU.TAUPATH = parent

    prepared = _calculator(work).prepare(input_parameters=parameters, potential=False)
    try:
        saved = InputParameters.from_file(prepared.input_file.name)
        taupath = saved.TAU.TAUPATH() or "."
        taudir = saved.TAU.TAUDIR()
        assert not os.path.isabs(taupath)
        assert not os.path.isabs(taudir)
        if parent == "relative_taudir":
            assert taudir == tau_directory.name and taupath == "../shared"
            assert saved.CONTROL.ADSI() == ""
        # Native kkrmain.f concatenates TAUPATH, '/', and TAUDIR.
        assert (work / taupath / taudir).resolve() == tau_directory
        assert (work / taupath / taudir).is_dir()
        declared = (
            prepared.input_parameters.cache_files(work)
            if task == "TDOBS"
            else prepared.input_parameters.input_files(work)
        )
        assert str(tau_directory) in tuple(map(str, declared))
        assert parameters.TAU.TAUDIR.is_set() is not from_dataset
    finally:
        prepared.close()


@pytest.mark.parametrize("task", ("DOS", "GILBERT"))
def test_external_file_references_are_relative_to_run_directory(tmp_path, task):
    work = tmp_path / "work"
    work.mkdir()
    parameters = InputParameters.create(task)
    parameters.CONTROL.POTFIL = "existing.pot"
    if task == "GILBERT":
        path = tmp_path / "shared" / "magnetization.dat"
        parameters.TASK.SETFLUCT = "M_T"
        with pytest.raises((DataValidityError, DataValidityErrors), match="FLUCTFIL"):
            parameters.validate("save")
        parameters.TASK.FLUCTFIL = str(path)
        select = lambda p: p.TASK.FLUCTFIL()
        declared = lambda p: p.input_files(work)
        expected = str(path)
    else:
        path = tmp_path / "results" / "Fe"
        parameters.CONTROL.DATASET = str(path)
        select = lambda p: p.CONTROL.DATASET()
        declared = lambda p: p.output_files(work)
        expected = str(path) + "_DOS.dos"
    prepared = _calculator(work).prepare(input_parameters=parameters, potential=False)
    try:
        saved = InputParameters.from_file(prepared.input_file.name)
        assert select(saved) == os.path.relpath(path, work)
        assert tuple(map(str, declared(prepared.input_parameters))) == (expected,)
        assert select(parameters) == str(path)
        if task == "GILBERT":
            saved.TASK.NTMP = 4
            with pytest.raises((DataValidityError, DataValidityErrors), match="temperature mesh"):
                saved.validate("save")
    finally:
        prepared.close()


def test_serialization_without_run_directory_keeps_parent_paths(tmp_path, monkeypatch):
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    parameters = InputParameters.create("SCF")
    potential_file = tmp_path / "shared" / "existing.pot"
    shape_file = tmp_path / "shared" / "existing.sfn"
    parameters.CONTROL.POTFIL = str(potential_file)
    parameters.CONTROL.SFNFIL = str(shape_file)

    assert parameters.directory is None
    saved = parameters._definition.read_from_string(parameters.to_string())
    assert saved.CONTROL.POTFIL() == "../shared/existing.pot"
    assert saved.CONTROL.SFNFIL() == "../shared/existing.sfn"
    assert parameters.CONTROL.POTFIL() == str(potential_file)


def test_embedded_preparation_writes_both_potentials_and_selects_cluster_executable(tmp_path):
    from ...potentials.cluster_potentials import ClusterPotential
    from ...potentials.potentials import Potential
    from ..executables import executables
    from ..sprkkr_atoms import SPRKKRAtoms

    host = Potential.from_atoms(bulk("Cu"))
    embedded = SPRKKRAtoms.from_embedding(host, [(0, (0, 0, 0), "Fe")])
    cluster = Potential.from_atoms(embedded)
    embedded.sites[0].occupation.set({"Ni": 1.0})
    embedded.sites[0].embedding.displacement = (0.1, 0.0, 0.0)
    cluster.HEADER.TITLE = "Edited cluster"

    calculator = SPRKKR(
        potential=cluster, directory=tmp_path, mpi=False, empty_spheres=False
    )
    prepared = calculator.prepare(
        input_file="cluster.inp", potential_file="host.pot", output_file=False
    )
    try:
        assert Path(prepared.potential_file) == tmp_path / "host.pot"
        assert Path(prepared.cluster_potential_file) == tmp_path / "host.clu.pot"
        assert Path(prepared.potential_file).is_file()
        assert prepared.input_parameters.CONTROL.CLUTYPE() == "embedded"
        assert Path(prepared.input_parameters.CONTROL.POTFIL_CLU()) == tmp_path / "host.clu.pot"
        assert calculator.input_parameters.CONTROL.CLUTYPE() is None
        assert executables["kkrscf"].resolve(prepared.input_parameters) == "embscf"

        saved = InputParameters.from_file(prepared.input_file.name)
        assert saved.CONTROL.POTFIL() == "host.pot"
        assert saved.CONTROL.POTFIL_CLU() == "host.clu.pot"
        assert saved.CONTROL.CLUTYPE() == "embedded"
        assert str(tmp_path / "host.clu.pot") in tuple(map(str, saved.input_files(str(tmp_path))))
        saved.CONTROL.POTFIL_CLU.clear()
        with pytest.raises(ValueError, match="CONTROL.POTFIL_CLU"):
            saved.input_files(str(tmp_path))

        reloaded = ClusterPotential.from_file(
            prepared.cluster_potential_file, host=host
        )
        assert calculator.potential is embedded.potential is cluster
        assert reloaded.HEADER.TITLE() == "Edited cluster"
        assert reloaded.atoms.sites[0].occupation.as_dict == {"Ni": 1.0}
        assert reloaded.atoms.sites[0].embedding.displacement == pytest.approx((0.1, 0.0, 0.0))
    finally:
        prepared.close()
