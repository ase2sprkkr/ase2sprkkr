import sys

import pytest
from ...common.test.registry_helpers import package as _reader_package

from ...common.module_registry import RegistryDefinitionError
from ..reader_registry import OutputReaderRegistry, reader_registry
from ..readers.default import DefaultOutputReader


def test_legacy_output_detection_confidence(tmp_path, monkeypatch):
    package = _reader_package(
        tmp_path, monkeypatch, "_ase2sprkkr_reader_confidence",
        {
            name: (
                "from ase2sprkkr.outputs.task_result import KkrOutputReader, OutputMatch\n"
                f"class {name.title()}OutputReader(KkrOutputReader):\n"
                "    @classmethod\n"
                "    def matches_output(cls, output):\n"
                f"        if b'{name} strong' in output: return True\n"
                f"        if b'{name} weak' in output: return OutputMatch.MAYBE\n"
                "        return False\n"
            )
            for name in ("alpha", "beta")
        },
    )
    registry = OutputReaderRegistry(package)
    output = tmp_path / "legacy.out"
    module_name = f"{package.__name__}.alpha"
    assert "ALPHA" in registry and module_name not in sys.modules
    output.write_bytes(b" header\n TASK = ALPHA\n")
    assert registry.detect(output) == "ALPHA"
    assert module_name not in sys.modules
    assert registry["ALPHA"].__name__ == "AlphaOutputReader"
    assert module_name in sys.modules

    for content, expected in (
        (b"alpha strong", "ALPHA"),
        (b"alpha weak", "ALPHA"),
        (b"alpha weak\nbeta strong", "BETA"),
        (b"TASK = BETA\nalpha strong", "BETA"),
    ):
        output.write_bytes(b"TASK = NONE\n" + content if not content.startswith(b"TASK") else content)
        assert registry.detect(output) == expected

    for strength in (b"strong", b"weak"):
        output.write_bytes(b"TASK = NONE\nalpha " + strength + b"\nbeta " + strength)
        with pytest.raises(RegistryDefinitionError, match="multiple task-specific readers"):
            registry.detect(output)


def test_tentative_dos_can_be_overridden_by_matching_native_inp(tmp_path):
    """Reading a reliable sibling INP is stronger than DOS output artifacts."""
    from ase2sprkkr import InputParameters

    output = tmp_path / "Fe2_SPLEED.out"
    inp = tmp_path / "Fe2_SPLEED.inp"
    native = (b" * KKRSPEC VERSION 9.7 *\nTASK = NONE\n"
              b"FILES:\n potential : Fe2.pot\n DOS : Fe2_SPLEED_SPLEED.dos\n\n")
    output.write_bytes(native + b"********************\nSpin polarised LEED\n********************\n")
    assert reader_registry.detect(output) == "SPLEED"
    from ..readers.spleed import SpleedOutputReader, SpleedOutputParser
    assert reader_registry.class_for_task_name("SPLEED") is SpleedOutputReader
    assert SpleedOutputReader.parser_class is SpleedOutputParser
    assert not SpleedOutputReader.matches_output(native.split(b"FILES:")[0])
    output.write_bytes(native)

    from ..task_result import OutputMatch
    from ..readers.dos import DosOutputReader
    assert DosOutputReader.matches_output(output.read_bytes()) is OutputMatch.MAYBE
    assert reader_registry.detect(output) == "DOS"
    spleed_input = InputParameters.create("SPLEED").to_string(validate=False)
    unrelated = tmp_path / "other.inp"
    unrelated.write_text(spleed_input)
    assert reader_registry.detect(output) == "DOS"
    for content in ("CONTROL\n  DATASET = example\n", "not a valid SPR-KKR input"):
        inp.write_text(content)
        assert reader_registry.detect(output) == "DOS"
    inp.write_text(spleed_input)
    ambiguous = output.with_suffix(".in")
    ambiguous.write_text(InputParameters.create("SCF").to_string(validate=False))
    assert reader_registry.detect(output) == "DOS"
    ambiguous.unlink()
    assert reader_registry.detect(output) == "SPLEED"
    # Historical reads may only use their selected original input.
    assert reader_registry.detect(output, input_candidates=()) == "DOS"
    assert reader_registry.detect(output, input_candidates=(inp,)) == "SPLEED"
    output.write_bytes(b"TASK = NONE\nFILES:\n potential : Fe2.pot\n\n")
    assert DosOutputReader.matches_output(output.read_bytes()) is False
    assert reader_registry.detect(output) == "SPLEED"

    # A definite native fingerprint wins even if the paired INP disagrees.
    output.write_bytes(
        b"TASK = NONE\nFILES:\n\n DOS : x.dos\n\n"
        b"Components of Dzyaloshinski-Moriya vector Dij\n"
    )
    assert reader_registry.detect(output) == "JXC"
    output.write_bytes(
        b"TASK = DOS\nFILES:\n\n DOS : x.dos\n\n"
    )
    assert reader_registry.detect(output) == "DOS"
    output.write_bytes(b"DOS: not part of a FILES section\n")
    assert reader_registry.detect(output, input_candidates=()) is None
    assert reader_registry.class_for_task_name("definitely_missing_reader") is DefaultOutputReader


def test_reader_registry_invalid_exports_and_dependencies(tmp_path, monkeypatch):
    dependency = "_ase2sprkkr_missing_reader_dependency"
    registry = OutputReaderRegistry(_reader_package(
        tmp_path, monkeypatch, "_ase2sprkkr_reader_invalid",
        {"missing": "class SomethingElse:\n    pass\n",
         "wrong": "WrongOutputReader = object()\n",
         "broken": f"import {dependency}\n"},
    ))
    for task, diagnostic in (("MISSING", "MissingOutputReader"),
                             ("WRONG", "KkrOutputReader subclass")):
        with pytest.raises(RegistryDefinitionError, match=diagnostic):
            registry.class_for_task_name(task)
    with pytest.raises(ModuleNotFoundError) as exc_info:
        registry.class_for_task_name("BROKEN")
    assert exc_info.value.name == dependency


@pytest.mark.parametrize("task", ("PLOT2DPOT", "PLOT2DRHO", "PLOTSFN", "SCF", "scf"))
def test_explicit_output_detection_accepts_native_selectors(tmp_path, task, monkeypatch):
    import importlib
    module = importlib.import_module("ase2sprkkr.outputs.reader_registry")
    output = tmp_path / "native.out"
    output.write_bytes(f" header\n TASK = {task}\n".encode("ascii"))
    if task == "SCF":
        sizes = []
        class Stream:
            def __enter__(self):
                return self
            def __exit__(self, *_):
                return False
            def read(self, size=-1):
                sizes.append(size)
                assert size > 0, "Modern task detection must not read the full OUT"
                return output.read_bytes() + b" " * 1024
        monkeypatch.setattr(module, "open", lambda *a, **kw: Stream(), raising=False)
    assert reader_registry.detect(output) == task.upper()
    if task == "SCF":
        assert sizes == [module._TASK_HEADER_BYTES]


@pytest.mark.parametrize("offset, expected", [(256 * 1024 + 1, "DOS"),
                                             (256 * 1024 - len(b"\n TASK = DOS"), "DOS2")])
def test_explicit_task_after_or_crossing_header_limit(tmp_path, offset, expected):
    output = tmp_path / "native.out"
    output.write_bytes(b" " * offset + b"\n TASK = " + expected.encode() + b"\n")
    assert reader_registry.detect(output) == expected
