"""Regression for header-only DOS produced alongside SPLEED runs."""

import numpy as np
import pytest

from .native_header import native_header


def test_header_only_dos_parses_without_loading_associated_potential(tmp_path, monkeypatch):
    from ase2sprkkr.outputs.task_result import TaskResult

    source = tmp_path / "Fe2_SPLEED_SPLEED.dos"
    source.write_text(native_header("DOS") + "DOS-FMT:  OLD-SPRKKR\n")
    result = TaskResult(None, None, tmp_path, task_name="DOS")
    option = result.files.add_file("DOS", str(source), "dos")
    calls = []

    def unavailable(self):
        calls.append(self)
        raise OSError("Potential changed")

    monkeypatch.setattr(TaskResult, "potential", property(unavailable))
    monkeypatch.setattr(TaskResult, "potential_filename", property(lambda self: str(tmp_path / "Fe.pot")))
    parsed = option.parsed_file()
    assert parsed.KEYWORD() == "DOS"
    assert parsed.NE() == 200
    assert np.asarray(parsed.RAW_DATA()).size == 0
    with pytest.raises(ValueError, match="no numerical DOS data"):
        parsed.plot(filename=str(tmp_path / "invalid_dos.png"), show=False)
    assert parsed.potential_filename == str(tmp_path / "Fe.pot")
    assert calls == []
    with pytest.raises(OSError, match="Potential changed"):
        _ = parsed.potential
    assert calls == [result]
