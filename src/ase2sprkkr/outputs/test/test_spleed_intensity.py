"""SPLEED intensity is parsed inside SPEC.out, not a separate ResultFile."""

from io import StringIO

import numpy as np
import pytest

from ase2sprkkr.outputs.readers.spec import (
    SpecOutputParser,
    SpecResult,
    SpleedIntensity,
)
from ase2sprkkr.result_files import ResultFile


def test_two_column_log_is_parsed_from_main_output(tmp_path, monkeypatch):
    filename = tmp_path / "Fe_SPEC.out"
    result = SpecResult(None, None, tmp_path, output_file=filename, task_name="SPLEED")
    assert result.spleed_intensity is None
    filename.write_text(
        " rotation diagram\n"
        " 0.11000E+02  0.45000E+02  0.50000E+00  "
        "0.10000E+00  0.20000E+00  0.30000E+00  0.40000E+00\n"
    )
    assert result.spleed_intensity is None
    filename.write_text("# ibar: 2\n i(e)-diagram\n 0.11000D+02   0.10000D+00\n")
    assert result.potential_barrier == {"ibar": 2}
    np.testing.assert_allclose(result.spleed_intensity.INTENSITY(), [.1])
    filename.write_text(
        "diagnostic\n i(e)-diagram\n"
        " 0.11000D+02   0.10000D+00\n"
        " 0.12000D+02   0.20000D+00\n"
        " finished SPLOUT\n"
    )
    spectrum = result.spleed_intensity
    assert isinstance(spectrum, SpleedIntensity)
    np.testing.assert_allclose(spectrum.ENERGY(), [11, 12])
    np.testing.assert_allclose(spectrum.INTENSITY(), [.1, .2])
    assert spectrum.RAW_DATA().shape == (2, 2)
    assert "SPLEED_INTENSITY" not in result.files
    assert "SPLEED_INTENSITY" not in result.output_values
    assert "spleed_intensity" not in ResultFile.definitions
    parse = SpecOutputParser.parse_spleed_intensity

    def rewrite(stream):
        value = parse(stream)
        filename.write_text("changed during parsing")
        return value

    monkeypatch.setattr(SpecOutputParser, "parse_spleed_intensity", staticmethod(rewrite))
    with pytest.raises(OSError, match="changed during parsing"):
        _ = result.spleed_intensity


@pytest.mark.parametrize("prefix", ["unrelated\n", " i(e)-diagram\n", " i(e)-diagram\n\n"])
def test_parser_stops_at_first_unrelated_nonempty_line(prefix):
    content = prefix + " 0.11000D+02   0.10000D+00\n finished SPLOUT\n 0.14000D+02   0.99900D+00\n"
    spectrum = SpecOutputParser.parse_spleed_intensity(StringIO(content))
    np.testing.assert_allclose(spectrum.RAW_DATA(), [[11., .1]])
