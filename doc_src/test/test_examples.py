"""Tests for the source-driven examples gallery."""

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "examples.py"
spec = importlib.util.spec_from_file_location("docs_example_generator", SCRIPT)
generator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(generator)


def test_gallery_generation(tmp_path):
    source = tmp_path / "examples"
    for folder, script, content in (
        ("A03_DOS", "dos.py", '"""DOS calculation.\n\nMore information."""\nimport nonexistent_package\n'),
        ("A01_Fe", "scf.py", '"""SCF example.\nA second line."""\n'),
        ("A01_Fe", "__init__.py", '"""Not an example."""\n'),
        ("other", "ignored.py", '"""Not an example."""\n'),
    ):
        directory = source / folder
        directory.mkdir(parents=True, exist_ok=True)
        (directory / script).write_text(content, encoding="utf-8")

    output = tmp_path / "gallery.inc"
    with pytest.raises(RuntimeError, match="missing or outdated"):
        generator.generate_gallery(source, output, check=True)
    generator.generate_gallery(source, output)
    generator.generate_gallery(source, output, check=True)

    rst = output.read_text(encoding="utf-8")
    assert rst.index("A01_Fe") < rst.index("A03_DOS")
    assert "SCF example. A second line." in rst
    assert "DOS calculation." in rst
    assert "More information." not in rst
    assert "Not an example." not in rst
    assert rst.count(".. literalinclude::") == 2
    assert ":download:`Download dos.py <../src/ase2sprkkr/examples/A03_DOS/dos.py>`" in rst
    assert ".. literalinclude:: ../src/ase2sprkkr/examples/A03_DOS/dos.py" in rst
    assert "ase2sprkkr example 3 --copy" in rst

    (source / "A03_DOS" / "dos.py").write_text('"""Changed example."""\n', encoding="utf-8")
    with pytest.raises(RuntimeError, match="missing or outdated"):
        generator.generate_gallery(source, output, check=True)
