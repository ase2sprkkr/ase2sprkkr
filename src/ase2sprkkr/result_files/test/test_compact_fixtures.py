"""Compact real-data-derived smoke fixtures, independent of full-size examples.

The BSF files retain native column block ordering and a selected subgrid.
The SPC energy slice retains native rows; kx_ky uses a small orthogonal grid.
Full-resolution datasets remain in result_files/examples for numerical tests.
"""
from pathlib import Path

import numpy as np
import pytest

from .. import ResultFile

DATA = Path(__file__).parent / "data"


@pytest.mark.parametrize("name, mode, small", [
    pytest.param("SnTe_BLOCHSF_small.bsf", "EK-REL", True, marks=pytest.mark.smoke),
    pytest.param("SnTe_BLOCHSF_spol_small.bsf", "EK-REL", True, marks=pytest.mark.smoke),
    pytest.param("Mo2Se4_ARPES_small.spc", "energy", True, marks=pytest.mark.smoke),
    pytest.param("Mo2Se4_ARPES_kx_ky_small.spc", "kx_ky", True, marks=pytest.mark.smoke),
    pytest.param("FePt.new_BSFEK_BLOCHSF.bsf", "EK-REL", False, marks=pytest.mark.slow),
    pytest.param("FePt.new_BSFEK_BLOCHSF_spol.bsf", "EK-REL", False, marks=pytest.mark.slow),
    pytest.param("WSe2_BLOCHSF_spol_kx_ky.bsf", "CONST-E", False, marks=pytest.mark.slow),
    pytest.param("WSe2_ARPES.spc", "energy", False, marks=pytest.mark.slow),
    pytest.param("Au_kx_ky_ARPES_data.spc", "kx_ky", False, marks=pytest.mark.slow),
])
def test_compactor_round_trip(tmp_path, name, mode, small):
    import re
    from .compact_spectral_data import compact_bsf, compact_spc

    source = (DATA if small else DATA.parents[1] / "examples") / name
    bsf = source.suffix == ".bsf"
    text = source.read_text()
    if small:
        original = ResultFile.from_file(source, unknown=False)
        assert original.MODE() == mode
        if bsf:
            assert original.KEYWORD() == ("BSF-SPOL" if "spol" in name else "BSF")
            assert original.NE() == 4 and original.NK() == original.INDKDIR()[-1] == 5
            assert original.RAW_DATA().size == (320 if "spol" in name else 240)
            assert original.I().shape == (4, 4, 5)
            channels = ("I_UP", "I_DOWN") if original.KEYWORD() == "BSF" else ("I_X", "I_Y", "I_Z")
            for channel in channels:
                assert original[channel]().shape == original.I().shape
                assert np.isfinite(original[channel]()).all()
        else:
            assert original.KEYWORD() == "ARPES"
            assert (original.NP(), original.NT(), original.NE()) == ((1, 1, 7) if mode == "energy" else (5, 7, 1))
            assert original.RAW_DATA().shape == ((7, 8) if mode == "energy" else (35, 7))
            assert np.isfinite(original.TOTAL()).all()
            assert np.isfinite(original.POLARIZATION()).all()
            if mode == "kx_ky":
                target = tmp_path / "arpes_kx_ky.png"
                original.plot(filename=str(target), dpi=72)
                assert target.stat().st_size > 0
    reducer = compact_bsf if bsf else compact_spc
    reduced = reducer(text, max_e=(3 if bsf else 4) if small else 6, max_k=3 if small else 8)
    if not small:
        assert len(reduced) < len(text) / 4
    dest = tmp_path / name
    dest.write_text(reduced)
    result = ResultFile.from_file(dest, unknown=False)
    assert result.MODE() == mode
    if bsf:
        if small:
            assert result.KEYWORD() == ("BSF-SPOL" if "spol" in name else "BSF")
            assert result.NE() == result.NK() == 3
            assert result.INDKDIR()[-1] == 3
            assert result.I().shape == (4, 3, 3)
        elif name.startswith("FePt.new_BSFEK_"):
            original = re.findall(r"(?m)^\s*INDKDIR\s+(\d+)\s*$", text)
            boundaries = list(map(int, re.findall(r"(?m)^\s*INDKDIR\s+(\d+)\s*$", reduced)))
            assert len(boundaries) == len(original)
            assert boundaries == sorted(set(boundaries))
            assert boundaries[-1] == result.NK()
        assert result.I().size > 0 and np.isfinite(result.I()).all()
        channels = ("I_UP", "I_DOWN") if result.KEYWORD() == "BSF" else ("I_X", "I_Y", "I_Z")
        for channel in channels:
            assert result[channel]().shape == result.I().shape
    else:
        assert result.TOTAL().size > 0 and np.isfinite(result.TOTAL()).all()
        if small:
            if mode == "energy":
                assert result.NE() == 4
            else:
                assert result.NP() == result.NT() == 3
