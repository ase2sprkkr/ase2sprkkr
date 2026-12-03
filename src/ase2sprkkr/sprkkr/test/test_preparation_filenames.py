"""Preparation paths must describe the same files in Python and in SPR-KKR."""

import os
from pathlib import Path

import pytest
from ase.build import bulk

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


@pytest.mark.parametrize("explicit", (False, True))
def test_default_scf_is_initialized_only_without_explicit_parameters(tmp_path, explicit):
    calculator = _calculator(tmp_path)
    assert calculator._input_parameters is None
    if explicit:
        parameters = InputParameters.create("DOS")
        parameters.CONTROL.POTFIL = "existing.pot"
        prepared = calculator.prepare(input_parameters=parameters, potential=False, output_file=False)
        try:
            assert prepared.input_parameters.task_name == "DOS"
            assert calculator._input_parameters is None
        finally:
            prepared.close()
    else:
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


@pytest.mark.parametrize("selection", ("absolute", "relative", "override"))
def test_reused_input_is_not_rewritten_when_selecting_potential(tmp_path, li_bulk, selection):
    _, input_name, potential_name, _ = _calculator(tmp_path, li_bulk).save_input(
        input_file="source.inp", potential_file="source.pot", output_file=False
    )
    original = Path(input_name).read_bytes()
    mtime = Path(input_name).stat().st_mtime_ns
    expected = Path(potential_name)
    if selection == "override":
        expected = tmp_path / "replacement.pot"
        expected.write_text("existing potential, not to be rewritten\n")
        kwargs = dict(potential=False, input_file="modified.inp",
                      options={"POTFIL": expected.name})
    else:
        kwargs = dict(potential=expected if selection == "absolute" else Path("subdir/../source.pot"))
    prepared = _calculator(tmp_path).prepare(input_parameters="source.inp", **kwargs)
    try:
        assert prepared.potential_file == str(expected)
        assert Path(input_name).read_bytes() == original
        if selection == "override":
            assert InputParameters.from_file(prepared.input_file.name).CONTROL.POTFIL() == expected.name
            assert expected.read_text() == "existing potential, not to be rewritten\n"
        else:
            assert prepared.input_file.name == input_name
            assert Path(input_name).stat().st_mtime_ns == mtime
    finally:
        prepared.close()


def test_caller_owned_file_names_keep_their_process_cwd_base(
    tmp_path, monkeypatch, li_bulk
):
    monkeypatch.chdir(tmp_path)
    work = tmp_path / "work"
    work.mkdir()

    with open("external.inp", "w+") as input_file, open("external.pot", "w+") as potential_file:
        prepared = _calculator(work, li_bulk).prepare(
            input_file=input_file, potential_file=potential_file
        )
        try:
            assert prepared.input_file is input_file
            assert prepared.potential_file == str(tmp_path / "external.pot")
            saved = InputParameters.from_file("external.inp")
            assert saved.CONTROL.POTFIL() == "../external.pot"
        finally:
            prepared.close()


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


@pytest.mark.parametrize(
    ("input_name", "output_name"),
    [("case.inp", "case.out"), ("case.in", "case.out"), ("case.data", "case.data.out")],
)
def test_automatic_output_name_follows_reused_input_basename(
    tmp_path, li_bulk, input_name, output_name
):
    source = _calculator(tmp_path, li_bulk)
    _, saved_input, saved_potential, _ = source.save_input(
        input_file="inputs/" + input_name,
        potential_file="potentials/case.pot",
        output_file=False,
        create_subdirs=True,
    )
    original = Path(saved_input).read_bytes()
    prepared = _calculator(tmp_path).prepare(
        input_parameters="inputs/" + input_name,
        potential=False,
        output_file=True,
    )
    try:
        assert prepared.input_file.name == saved_input
        assert prepared.potential_file == saved_potential
        assert Path(saved_potential).is_file()
        assert Path(saved_input).read_bytes() == original
        assert Path(prepared.output_file.name) == tmp_path / output_name
        assert Path(prepared.potential_file) == tmp_path / "potentials/case.pot"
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
    cluster = ClusterPotential.from_atoms(embedded)
    assert cluster.host is host
    assert cluster.atoms is embedded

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
        assert Path(prepared.cluster_potential_file).is_file()
        assert prepared.input_parameters.CONTROL.CLUTYPE() == "embedded"
        assert Path(prepared.input_parameters.CONTROL.POTFIL_CLU()) == tmp_path / "host.clu.pot"
        assert calculator.input_parameters.CONTROL.CLUTYPE() is None
        assert executables["kkrscf"].resolve(prepared.input_parameters) == "embscf"

        saved = InputParameters.from_file(prepared.input_file.name)
        assert saved.CONTROL.POTFIL() == "host.pot"
        assert saved.CONTROL.POTFIL_CLU() == "host.clu.pot"
        assert saved.CONTROL.CLUTYPE() == "embedded"
        assert str(tmp_path / "host.clu.pot") in tuple(
            map(str, saved.input_files(str(tmp_path)))
        )

        reloaded = ClusterPotential.from_file(
            prepared.cluster_potential_file, host=host
        )
        assert reloaded.host is host
        assert len(reloaded.atoms) == 1
    finally:
        prepared.close()


def test_embedded_input_without_cluster_file_is_rejected(tmp_path):
    from ..executables import executables

    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "host.pot"
    parameters.CONTROL.CLUTYPE = "embedded"
    assert executables["kkrscf"].resolve(parameters) == "embscf"
    with pytest.raises(ValueError, match="CONTROL.POTFIL_CLU"):
        parameters.input_files(str(tmp_path))
