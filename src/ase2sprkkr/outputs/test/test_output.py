import asyncio
import os
from io import BytesIO
from pathlib import Path
from shutil import copyfile

import pytest

from ...common.file_utils import FilePath, filename_from_file
from ...common.process_output_reader import AsyncioFileReader
from ...common.options import Option
from ...input_parameters.input_parameters import InputParameters
from ...result_files.definitions.sfn import SFNResultFile
from ...result_files import ResultFile
from ..readers.bsf import BsfResult
from ..readers.dos import DosResult
from ..readers.jxc import (
    JxcCurieTemperatureInfo, JxcOutputFileInfo, JxcOutputReader, JxcPairCountInfo,
    JxcProgressParser,
)
from ..readers.scf import ScfProgressParser, ScfResult
from ..task_result import TaskResult
from .. import looks_like_scf_output
from ..sprkkr_output_reader import SprKkrOutputParser


EXAMPLES = Path(__file__).parent.parent / "examples"


class TestOutput:
    def test_task_result_normalizes_existing_files(self, tmp_path):
        filename = tmp_path / "result.out"
        filename.write_bytes(b"output")
        input_filename = tmp_path / "result.inp"

        with filename.open("rb") as output:
            assert filename_from_file(output) == str(filename)
            assert filename_from_file(filename) == str(filename)
            result = TaskResult(
                None,
                None,
                str(tmp_path),
                output_file=output,
                input_file=str(input_filename),
            )
            assert result.sfn_generated is None
            assert result.output_file is result.files["output"]()
            assert isinstance(result.input_file, FilePath)
            assert str(result.output_file) == "result.out"
            assert os.fspath(result.output_file) == str(filename)
            assert os.fspath(result.input_file) == str(input_filename)
            assert result.path_to("output") == str(filename)
            assert isinstance(result.files["output"], Option)
            assert result.files["output"].value_label() == "result.out"
            assert "open" in result.files["output"].actions()

        relative = TaskResult(None, None, str(tmp_path), output_file="result.out")
        assert relative.path_to("output") == str(filename)

        inferred = TaskResult(None, None, None, output_file=str(filename))
        assert inferred.directory == str(tmp_path)
        assert inferred.path_to("output") == str(filename)

        nested = TaskResult(None, None, None, output_file=os.path.join("subdir", "result.out"))
        assert nested.path_to("output") == os.path.join(os.getcwd(), "subdir", "result.out")
        path = FilePath("results/output.out", str(tmp_path))
        absolute = str(tmp_path / "results/output.out")
        assert str(path) == "results/output.out"
        assert os.fspath(path) == os.path.abspath(path) == absolute
        assert path == FilePath(absolute, str(tmp_path))

        stream = BytesIO(b"output")
        with pytest.raises(TypeError):
            filename_from_file(stream)
        assert filename_from_file(stream, None) is None
        stream_result = TaskResult(None, None, str(tmp_path), output_file=stream)
        assert stream_result.output_file is None
        assert "output" not in stream_result.files

        no_output = TaskResult(None, None, str(tmp_path))
        assert no_output.output_file is None and no_output.input_parameters is None
        with pytest.raises(ValueError, match="Cannot determine the task"):
            _ = no_output.task_name
        no_output.files.add_file("output", filename)
        assert no_output.output_file is no_output.files["output"]()

    def test_output(self):
        directory = os.path.realpath(EXAMPLES)
        filename = FilePath("scf.out", directory)
        assert looks_like_scf_output(EXAMPLES / "scf.out")
        assert looks_like_scf_output(EXAMPLES / "scf.out", EXAMPLES / "CoPt_mag001-bas.pot_new")
        assert not looks_like_scf_output(EXAMPLES / "scf.out", EXAMPLES / "unrelated.pot_new")
        result = InputParameters.create("scf").read_output_from_file(filename)
        assert str(result.output_file) == "scf.out"
        assert os.fspath(result.output_file) == result.path_to("output") == os.path.join(directory, "scf.out")

        assert result.iterations[-1]["energy"]["EMIN"]() == -0.5
        atomic_types = result.iterations[-1]["atomic_types"]
        assert len(atomic_types) == 2
        for atom in atomic_types.values():
            assert len(atom.orbitals()) >= 4
            assert len(atom["dipole moment"]()[1]) == 3
        assert result.iterations[0].converged() is False
        assert result.iterations[-1].converged() is True
        latest = ScfProgressParser.latest_from_file(EXAMPLES / "scf.out")
        last = result.last_iteration
        assert latest["iteration"] == last.iteration()
        assert latest["error"] == last.error()
        assert latest["moment"]["spin"] == last.moment.spin()
        assert latest["converged"] == last.converged()
        values = result.output_values
        assert isinstance(values["Converged"], Option)
        assert values["Converged"]._definition.is_generated
        assert values["Number of iterations"]() == len(result.iterations)
        assert values["Fermi energy"].actions() == ("plot",)
        assert values["Fermi energy"].info == "Fermi energy at the final SCF iteration."
        assert values["Error"].display_name == "Convergence error"
        assert values["Data"].display_name == "SCF result data"
        assert values["Data"].actions() == ("data",)
        assert values["Data"].data() is result
        assert values["potential"] is result.files["potential"]

    def test_output_files_prefer_existing_result_potential(self, tmp_path):
        result = ScfResult(None, None, tmp_path)
        old_potential = tmp_path / "Fe.pot"
        new_potential = tmp_path / "Fe.pot_new"
        copyfile(EXAMPLES.parents[1] / "potentials" / "examples" / "GeTeX5.pot", old_potential)
        result.iterations = [{"converged": lambda: True}]
        result.files.add_file("potential", old_potential.name)
        start_potential = result.any_potential
        assert start_potential.original_filename == str(old_potential)
        copyfile(old_potential, new_potential)
        potential = result.any_potential
        assert potential.original_filename == str(new_potential)
        assert result.any_potential is potential
        assert potential.SCF_INFO.SCFSTATUS() == "ITR-BULK"

        from ...result_files.test.test_dos_header_only import native_header
        source = tmp_path / "Fe.dos"
        source.write_text(native_header("DOS") + "DOS-FMT:  OLD-SPRKKR\n")
        option = result.files.add_file("DOS", source.name, "dos")
        parsed = option.parsed_file()
        assert parsed.potential is potential
        assert parsed.potential_filename == str(new_potential)

        from ..result_loader import ResultLoader
        standalone = result.atoms
        assert result.calculator.potential is potential
        assert result.calculator.atoms is standalone
        loader = ResultLoader()
        assert result.get_atoms(loader=loader) is standalone
        other = ScfResult(None, None, tmp_path)
        other.files.add_file("converged", new_potential)
        cached = other.get_atoms(loader=loader)
        assert str(cached.symbols) == str(standalone.symbols)
        assert other.potential.SCF_INFO.SCFSTATUS() == "ITR-BULK"
        assert other.atoms is cached and other.get_atoms(loader=loader) is cached


    @pytest.mark.parametrize("generated", [True, False])
    def test_scf_parser_registers_reported_sfn(self, tmp_path, generated, monkeypatch):
        output = EXAMPLES / "Fe2Al_SCF.out"
        assert looks_like_scf_output(output)
        if not generated:
            content = output.read_bytes()
            report = (b"          the shape functions have been read successfully\n"
                      b"          from file: Fe2Al_SCF.sfn\n")
            marker = b" fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff\n"
            unavailable = b"              shape function file not available:  Fe2Al_SCF.sfn\n"
            assert content.count(report) == content.count(unavailable) == 1
            assert marker in content
            output = tmp_path / "fullpot-restart.out"
            output.write_bytes(content.replace(report, b"", 1).replace(unavailable, b"", 1)
                               .replace(marker, report + marker, 1))
        result = TaskResult.from_file(output)
        assert result.input_parameters is None
        assert result.program_info["version"] == "9.7"
        assert result.program_info["executable"] == "KKRSCF"
        assert result.sfn_filename == str(output.parent / "Fe2Al_SCF.sfn")
        assert result.files["SFN"].file_type == "sfn"
        assert result.sfn_generated is generated
        if generated:
            read = ResultFile.from_file
            parsed = None
            def parse_sfn(filename, **kwargs):
                nonlocal parsed
                assert filename == result.sfn_filename
                assert kwargs == {"try_only": "sfn", "potential": None, "potential_source": result}
                if parsed is None:
                    parsed = read(filename, **kwargs)
                return parsed
            monkeypatch.setattr(ResultFile, "from_file", parse_sfn)
            assert isinstance(result.sfn, SFNResultFile)
            assert result.sfn.nm == 2 and result.sfn is parsed
            option = result.files["SFN"]
            assert result.output_values["SFN"] is option
            assert option.display_name == "Shape functions (SFN)"
            actions = ("cell", "periodic", "shape", "slice", "radial")
            assert option.actions() == ("open", "open_directory", "copy_to", "plot",
                                        *(f"plot_{action}" for action in actions))
            calls = []
            for action in actions:
                monkeypatch.setattr(SFNResultFile, f"plot_{action}",
                                    lambda self, action=action: calls.append(action))
                getattr(option, f"plot_{action}")()
            assert calls == list(actions)

            asa = ScfResult(None, None, tmp_path)
            assert asa.sfn_filename is None and asa.sfn is None
            assert "SFN" not in asa.output_values

    @pytest.mark.parametrize("result_class, name, suffix, accessor, display, info", [
        (DosResult, "DOS", "dos", "dos", "Density of states (DOS)",
         "Density-of-states data produced by the calculation."),
        (BsfResult, "Bloch-SF", "bsf", "bsf", None, None),
    ])
    def test_result_file_types_are_inferred_without_duplicate_aliases(
        self, tmp_path, result_class, name, suffix, accessor, display, info,
    ):
        result = result_class(None, None, tmp_path)
        assert name not in result.output_values
        with pytest.raises(FileNotFoundError, match=f"{suffix.upper()} result file is not listed"):
            getattr(result, accessor)
        filename = "result.dat"
        (tmp_path / filename).write_bytes(b"result")
        stream = AsyncioFileReader(BytesIO(f"FILES:\n\n{name}: {filename}\n\n".encode()))
        asyncio.run(SprKkrOutputParser().parse_files(stream, result))
        option = result.files[name]
        assert option.file_type == suffix and option.value_label() == filename
        assert getattr(result, accessor + "_filename") == str(tmp_path / filename)
        assert result.output_values[name] is option
        assert "plot" in option.actions()
        assert list(result.files.items()) == [name] and next(iter(result.output_values)) == name
        if display:
            assert option.display_name == display and option.info == info

    @pytest.mark.parametrize("stream", [False, True])
    def test_jxc(self, stream):
        directory = os.path.realpath(EXAMPLES)
        filename = os.path.join(directory, "Fe_jxc.out")
        if not stream:
            assert not looks_like_scf_output(filename)
        if stream:
            with open(filename, "rb") as output:
                result = JxcOutputReader.read_from_file(output, directory=directory)
        else:
            events = []
            reader = JxcOutputReader(None, None, directory, on_info=lambda **event: events.append(event))
            result = reader.read_from_file("Fe_jxc.out")
            live = []
            parser = JxcProgressParser(on_info=lambda **event: live.append(event))
            parser.feed(Path(filename).read_text())
            parser.finish()
            kinds = {"jxc_pair_count", "jxc_result_file", "jxc_curie_temperature"}
            assert [e for e in live if e["kind"] in kinds] == [e for e in events if e["kind"] in kinds]
            assert result.tau_pair_count == 89
            assert JxcPairCountInfo(89) in [e["data"] for e in events if e["kind"] == "jxc_pair_count"]
            assert JxcCurieTemperatureInfo(763.4) in [e["data"] for e in events if e["kind"] == "jxc_curie_temperature"]
            produced = [e["data"] for e in events if e["kind"] == "jxc_result_file"]
            for kind, name in (("jxc", "XCPLTEN_Jij"), ("dij", "XCPLTEN_Dij"), ("dmi", "DMIVEC_Dij")):
                assert JxcOutputFileInfo(kind, f"Fe_JXC_{name}.dat") in produced
            assert reader.parser.format_info("jxc_pair_count", JxcPairCountInfo(89)) == "Calculating 89 TAU(I,J) pairs"
        assert result.path_to("output") == result.files["output"].path() == filename
        assert result.file_manifest.outputs.stdout.local_path == filename
        assert result.files["output"].recorded_version is result.file_manifest.outputs.stdout.version
        assert result.jxc_filename == os.path.join(directory, "Fe_JXC_XCPLTEN_Jij.dat")
        assert result.dij_filename == os.path.join(directory, "Fe_JXC_XCPLTEN_Dij.dat")
        assert result.dmi_filename == os.path.join(directory, "Fe_JXC_DMIVEC_Dij.dat")
        assert isinstance(result.output_values["jxc"], Option)
        assert isinstance(result.output_values["jxc"](), FilePath)
        assert str(result.output_values["jxc"]()) == "Fe_JXC_XCPLTEN_Jij.dat"
        assert os.fspath(result.output_values["jxc"]()) == os.path.join(
            directory, "Fe_JXC_XCPLTEN_Jij.dat"
        )
        assert callable(result.output_values["jxc"].parsed_file)
        assert result.mean_field_curie_temperature == 763.4

