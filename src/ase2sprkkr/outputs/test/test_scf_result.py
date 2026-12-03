import os
from pathlib import Path
from shutil import copyfile

import pytest

from ...input_parameters.input_parameters import InputParameters
from ..readers import scf as scf_reader
from ..readers.scf import ScfOutputParser, ScfResult
from ..task_result import TaskResult


POTENTIAL_EXAMPLES = Path(__file__).resolve().parents[2] / "potentials" / "examples"
CLUSTER_OUTPUT = Path(__file__).parent / "data" / "native_cluster_restart.txt"


@pytest.fixture
def embedded_scf_result(tmp_path):
    for example, filename in (
        ("Fe3CoFe3.host.pot", "host.pot"),
        ("Fe3CoFe3.clu.pot", "cluster.pot"),
        ("Fe3CoFe3.clu.iterating.pot", "cluster.pot_new"),
    ):
        copyfile(POTENTIAL_EXAMPLES / example, tmp_path / filename)

    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "host.pot"
    parameters.CONTROL.POTFIL_CLU = "cluster.pot"
    parameters.CONTROL.CLUTYPE = "embedded"
    return ScfResult(parameters, None, tmp_path)


def test_native_magnetic_dipole_table_is_preserved():
    text = CLUSTER_OUTPUT.read_text()
    start = text.index("  33 E=")
    end = text.index("\n -------------------------------------------------------------------------------", start)
    atom = scf_reader.atomic_types_definition.parse(text[start:end])
    assert atom["IT"] == 1
    data = atom["magnetic_dipole"]
    assert list(data["l"]) == ["s", "p", "d", "sum"]
    assert data["P"][-1] == pytest.approx(0.0052)


def test_cluster_restart_before_first_iteration(tmp_path, embedded_scf_result):
    result = embedded_scf_result
    truncated = tmp_path / "truncated.out"
    truncated.write_text(CLUSTER_OUTPUT.read_text().split("   1 ERR", 1)[0])
    ScfOutputParser().read_from_file(truncated, None, [result])
    assert not result.iterations
    assert result.converged is False
    with pytest.raises(AttributeError, match="No iteration has been finished"):
        _ = result.last_iteration


@pytest.mark.parametrize("source_kind", ("no-input", "import", "reader"))
def test_scf_import_resolves_native_input_before_parsing(tmp_path, source_kind):
    from ..readers.scf import ScfOutputReader

    source = Path(__file__).parent.parent / "examples" / "scf.out"
    output = tmp_path / "scf.out"
    output.write_bytes(source.read_bytes())
    if source_kind != "no-input":
        parameters = InputParameters.create("SCF")
        parameters.CONTROL.POTFIL = "native-input.pot"
        (tmp_path / "scf.inp").write_text(parameters.to_string(validate=False))
    result = (ScfOutputReader(None, None, tmp_path).read_from_file(output)
              if source_kind == "reader" else TaskResult.from_file(output))
    assert isinstance(result, ScfResult)
    assert result.task_name == "scf"
    assert result.produces_potential
    if source_kind == "no-input":
        assert result.input_parameters is None
    else:
        assert result.input_parameters.task_name == "SCF"
        assert result.start_potential_filename == str(tmp_path / "native-input.pot")
        assert result.files["converged"].path() == str(tmp_path / "native-input.pot_new")


@pytest.mark.parametrize("has_original_calculator", (False, True))
def test_new_task_continuation_is_independent_of_original_calculator(
    tmp_path, has_original_calculator,
):
    from types import SimpleNamespace
    class OriginalCalculator:
        def copy_with_potential(self, potential):
            raise AssertionError("continuation must not copy the original calculator")

    original = OriginalCalculator() if has_original_calculator else None
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "Fe.pot"
    result = TaskResult(parameters, original, tmp_path, task_name="SCF")
    from kkrunner.files import FileEntry, FileManifest, FileVersion, OutputFiles

    potential = tmp_path / "Fe.pot"
    copyfile(POTENTIAL_EXAMPLES / "FePt.new.pot", potential)
    result.files.add_file("potential", potential)
    result.file_manifest = FileManifest(
        input_declarations=None, input_members=(FileEntry(potential, version=FileVersion.capture(potential)),),
        outputs=OutputFiles(declarations=None, captured_at="recorded"),
    )
    result.last_iteration = SimpleNamespace(energy=SimpleNamespace(EMIN=lambda: -0.35))
    calculator = result.new_task("JXC")
    potential.write_text("overwritten")
    assert calculator.potential is result.potential
    assert calculator.atoms is result.atoms
    another = result.new_task("JXC")
    assert another.potential is calculator.potential
    assert another.input_parameters is not calculator.input_parameters
    assert calculator.input_parameters.ENERGY.EMIN() == -0.35
    calculator.input_parameters.ENERGY.EMIN = -0.5
    assert another.input_parameters.ENERGY.EMIN() == -0.35
    del result.potential
    with pytest.raises(OSError, match="Result file"):
        result.new_task("JXC")
    assert calculator.input_parameters.task_definition.name == "JXC"


def test_embedded_scf_result_reads_clupot_and_continues_with_dos(tmp_path, embedded_scf_result, monkeypatch):
    """SCF output must not replace CLUPOT by the unchanged periodic host."""
    from ...potentials.cluster_potentials import ClusterPotential
    from ...sprkkr.calculator import SPRKKR
    from ...sprkkr.executables import executables
    from ..result_loader import ResultLoader

    result = embedded_scf_result
    _, error, return_code = ScfOutputParser().read_from_file(
        CLUSTER_OUTPUT, None, [result], return_code=0
    )
    result.complete(error, return_code)
    original = SPRKKR(input_parameters="JXC", directory=tmp_path)
    original.results["energy"] = -999
    result._calculator = original
    assert len(result.iterations) == 1 and result.converged
    assert [atom.IT() for atom in result.last_iteration.atomic_types.values()] == [3, 4, 5]
    assert result.last_iteration.energy.EMIN() == pytest.approx(-0.2)
    start = tmp_path / "cluster.pot"
    converged = tmp_path / "cluster.pot_new"

    assert result.start_potential_filename == str(start)
    assert result.potential_filename == str(converged)
    assert result.is_embedded
    parsed = []
    read = ClusterPotential.from_file

    def remember(cls, *args, **kwargs):
        potential = read(*args, **kwargs)
        parsed.append(potential)
        return potential

    monkeypatch.setattr(ClusterPotential, "from_file", classmethod(remember))
    assert isinstance(result.start_potential, ClusterPotential)
    assert result.get_atoms(loader=ResultLoader()) is result.atoms
    assert result.potential is parsed[-1]
    assert result.potential.host is result.start_potential.host
    assert result.start_potential.SCF_INFO.SCFSTATUS() == "START"
    assert result.potential.SCF_INFO.SCFSTATUS() == "CONVERGED"
    assert str(result.atoms.symbols) == "Fe3CoFe3"
    assert result.atoms.sites[0].embedding.cell_index == (-1, 0, 0)
    assert result.calculator.potential is result.potential
    assert result.calculator.directory == original.directory
    assert result.calculator.profile is original.profile
    assert result.calculator.input_parameters.task_name == "JXC"
    assert result.calculator.input_parameters is not original.input_parameters
    result.calculator.change_task("DOS")
    assert original.input_parameters.task_name == "JXC"
    assert result.calculator.results == {} and original.results == {"energy": -999}

    output_paths = {
        item.pathname for item in result.input_parameters.output_files(str(tmp_path))
    }
    assert str(converged) in output_paths
    assert str(tmp_path / "host.pot_new") not in output_paths

    dos = result.new_task("DOS")
    assert dos.potential is result.potential
    assert dos.potential.host is dos.atoms.embedding_host
    assert dos.potential.SCF_INFO.SCFSTATUS() == "CONVERGED"
    assert dos.input_parameters.task_name == "DOS"
    prepared = dos.prepare(
        directory=tmp_path / "dos",
        input_file="dos.inp",
        potential_file="host.pot",
        output_file=False,
        create_subdirs=True,
        empty_spheres=False,
    )
    try:
        assert prepared.cluster_potential_file is not None
        assert prepared.input_parameters.CONTROL.CLUTYPE() == "embedded"
        assert executables.resolve(
            prepared.input_parameters.task_definition_required().executable,
            prepared.input_parameters,
        ) == "embgen"
        assert os.path.isfile(prepared.cluster_potential_file)
        assert os.path.isfile(prepared.potential_file)
    finally:
        prepared.close()


def test_direct_cluster_reads_share_only_the_same_host_version(embedded_scf_result):
    result = embedded_scf_result
    start = result.start_potential
    host = Path(result.host_potential_filename)
    host.write_bytes(host.read_bytes() + b"\n")
    assert result.potential.host is not start.host
    assert result.start_potential is start


def test_embedded_result_requires_clupot_and_validates_host_file(tmp_path):
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "host.pot"
    parameters.CONTROL.CLUTYPE = "embedded"
    result = ScfResult(parameters, None, tmp_path)
    with pytest.raises(ValueError, match="CONTROL.POTFIL_CLU"):
        _ = result.potential_filename

    parameters.CONTROL.POTFIL_CLU = "cluster.pot"
    result = ScfResult(parameters, None, tmp_path)
    (tmp_path / "cluster.pot").touch()
    with pytest.raises(OSError, match="host.pot"):
        _ = result.start_potential


def test_saving_existing_embedded_result_derives_native_settings(tmp_path, embedded_scf_result):
    # The SCF result now resolves the cluster and host itself; preparation no
    # longer exposes a separate load_existing_potential_input helper.
    potential = embedded_scf_result.start_potential
    assert potential.atoms.embedding_host is potential.host

    parameters = InputParameters.for_task("SCF")
    parameters.CONTROL.POTFIL = "host.pot"
    parameters.CONTROL.POTFIL_CLU = "cluster.pot"
    parameters.CONTROL.CLUTYPE.clear()
    path = tmp_path / "embedded.inp"
    parameters.save_to_file(path, atoms=potential.atoms)

    reread = InputParameters.from_file(path)
    assert reread.CONTROL.CLUTYPE() == "embedded"
    assert reread.TAU.NKTAB.is_set()
    assert parameters.CONTROL.POTFIL() == "host.pot"


def test_embedded_scf_parser_registers_converged_cluster_not_host(tmp_path, embedded_scf_result):
    """The parsed FILES table must not redirect embedded SCF to host.pot_new."""
    parameters = embedded_scf_result.input_parameters

    original = Path(__file__).parent.parent / "examples" / "scf.out"
    output = tmp_path / "cluster_scf.out"
    output.write_bytes(original.read_bytes())

    reader = parameters.task_definition_required().output_reader(
        input_parameters=parameters, directory=str(tmp_path)
    )
    result = reader.read_from_file(output)

    assert result.is_embedded
    assert result.start_potential_filename == str(tmp_path / "cluster.pot")
    assert result.potential_filename == str(tmp_path / "cluster.pot_new")
    assert os.fspath(result.files["converged"]()) == str(tmp_path / "cluster.pot_new")


def test_scf_result_does_not_reinterpret_periodic_status(tmp_path):
    """Convergence reconciliation is specific to embedded result potentials."""
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "GeTeX5.pot"
    result = ScfResult(parameters, None, tmp_path)
    result.iterations = [{"converged": lambda: True}]
    copyfile(POTENTIAL_EXAMPLES / "GeTeX5.pot", result.potential_filename)
    assert result.potential.SCF_INFO.SCFSTATUS() == "ITR-BULK"


@pytest.mark.parametrize(
    ("converged", "return_code", "expected"),
    [
        (True, 0, "CONVERGED"),
        (False, 0, "ITERATING"),
        (None, 0, "ITERATING"),
        (True, 139, "ITERATING"),
    ],
)
def test_result_loader_embedded_interpretation_does_not_mutate_shared_clupot(
    embedded_scf_result, converged, return_code, expected,
):
    """A parsed CLUPOT belongs to the batch; SCF status belongs to the result."""
    from ..result_loader import ResultLoader

    result = embedded_scf_result
    result.return_code = return_code
    if converged is not None:
        result.iterations = [{"converged": lambda: converged}]

    loader = ResultLoader()
    raw = loader.potential(
        result.potential_filename, host=result.host_potential_filename
    )
    cached_atoms = raw.atoms
    assert raw.SCF_INFO.SCFSTATUS() == "ITERATING"

    selected = result.get_atoms(loader=loader)
    assert selected.potential.SCF_INFO.SCFSTATUS() == expected
    assert selected.info["sprkkr_embedding_scf_status"] == expected
    assert raw.SCF_INFO.SCFSTATUS() == "ITERATING"
    assert raw.atoms is cached_atoms
    assert raw.host.SCF_INFO.SCFSTATUS() == "CONVERGED"
    assert result.potential is selected.potential
    assert result.atoms is selected and result.get_atoms(loader=loader) is selected
    assert result.start_potential.host is selected.embedding_host
    if expected == "CONVERGED":
        assert selected is not cached_atoms
        assert selected.potential is not raw
        assert selected.embedding_host is cached_atoms.embedding_host
    else:
        assert selected is cached_atoms

    # A second result sees the original file interpretation from the same cache.
    other = ScfResult(result.input_parameters, None, result.directory)
    assert other.get_atoms(loader=loader) is cached_atoms


@pytest.mark.parametrize("embedded", [False, True])
def test_registered_scf_output_never_replaces_start_potential(
    tmp_path, embedded,
):
    """Converged output attribution cannot modify the SCF input reference."""
    parameters = InputParameters.create("SCF")
    parameters.CONTROL.POTFIL = "host.pot" if embedded else "Fe.pot"
    if embedded:
        parameters.CONTROL.CLUTYPE = "embedded"
        parameters.CONTROL.POTFIL_CLU = "cluster.pot"

    result = ScfResult(parameters, None, tmp_path)
    start = result.start_potential_filename
    output = tmp_path / ("cluster.pot_new" if embedded else "Fe.pot_new")
    result.files.add_file("converged", output)

    assert result.start_potential_filename == start == str(tmp_path / ("cluster.pot" if embedded else "Fe.pot"))
    result.input_parameters = None
    assert result.potential_filename == str(output)


def test_periodic_result_atoms_work_with_or_without_shared_loader(tmp_path):
    """The loader changes only parse reuse, not the reconstructed structure."""
    from ..result_loader import ResultLoader

    potential = tmp_path / "FePt.pot"
    copyfile(POTENTIAL_EXAMPLES / "FePt.new.pot", potential)
    result = ScfResult(None, None, tmp_path)
    result.files.add_file("converged", potential)

    standalone = result.atoms
    assert result.calculator.potential is result.potential
    assert result.calculator.atoms is standalone
    loader = ResultLoader()
    assert result.get_atoms(loader=loader) is standalone
    other = ScfResult(None, None, tmp_path)
    other.files.add_file("converged", potential)
    cached = other.get_atoms(loader=loader)
    assert str(cached.symbols) == str(standalone.symbols)
    assert other.atoms is cached and other.get_atoms(loader=loader) is cached


@pytest.mark.parametrize("changed", ("potential", "host", "host_before", "direct"))
def test_embedded_structure_requires_recorded_sources(embedded_scf_result, monkeypatch, changed):
    from types import SimpleNamespace
    from kkrunner.files import FileEntry, FileManifest, FileVersion, OutputFiles
    from ..result_loader import ResultLoader

    result = embedded_scf_result
    primary = Path(result.potential_filename)
    host = Path(result.host_potential_filename)
    original = FileVersion.capture(host)
    outputs = [FileEntry(primary, version=FileVersion.capture(primary))]
    if changed == "host_before":
        host.write_bytes(host.read_bytes() + b"\n")
        outputs.append(FileEntry(host, version=FileVersion.capture(host)))
    start = Path(result.start_potential_filename)
    result.file_manifest = FileManifest(
        input_declarations=None, input_members=(FileEntry(host, version=original),
                                                FileEntry(start, version=FileVersion.capture(start))),
        outputs=OutputFiles(declarations=None, members=tuple(outputs), captured_at="recorded"),
    )

    class Parsed:
        @property
        def atoms(self):
            (host if changed == "host" else primary).write_text("changed")
            return SimpleNamespace()

    def parse(cls, filename, **kwargs):
        if changed == "host_before":
            pytest.fail("Changed host was accepted")
        assert Path(filename) == primary
        return Parsed()

    from ...potentials.cluster_potentials import ClusterPotential
    monkeypatch.setattr(ClusterPotential, "from_file", classmethod(parse))
    loader = None if changed == "direct" else ResultLoader()
    with pytest.raises(OSError, match="Result file"):
        result.get_atoms(loader=loader)
    if changed == "host_before":
        # The start potential must use the original host, not a collected replacement.
        with pytest.raises(OSError, match="host.pot"):
            _ = result.start_potential
