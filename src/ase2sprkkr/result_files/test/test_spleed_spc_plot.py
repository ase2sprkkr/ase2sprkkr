"""Regression for native seven-column SPLEED SPC parsing and plotting.

The header and records reproduce the supplied Fe2 SPLEED format
(NE=200, NT=NP=1).
"""

import numpy as np
import pytest

from .. import ResultFile
from ..definitions.spleed_spc import SPLEEDSPCResultFile


from .native_header import native_header


def spleed_content():
    # Use the supplied first native data row, and 199 records of identical
    # format to exercise the full 200-energy-point output.
    first = (
        " 0.11000E+02   0.45000E+02   0.70057E-02   0.00000E+00"
        "  -0.22607E-01  -0.64191E-03   0.56930E-01"
    )
    rows = [first]
    for i in range(1, 200):
        energy = 11 + 49 * i / 199
        intensity = .007 + .08 * (i / 199)
        rows.append(
            f" {energy:.5E}  4.50000E+01  {intensity:.5E}  0.00000E+00"
            "  1.00000E-02  -2.00000E-02  3.00000E-02"
        )
    return (
        native_header("SPLEED")
        + "NT                 1\nNP                 1\n"
        + "#Decription of the columns\n"
        + "#1.-Energy, 2.-Theta\n"
        + "#3.-RINTG(G), 4.ASYMM(G)\n"
        + "#5.-P(1,G), 6.P(2,G)\n"
        + "#7.-P(3,G)\n"
        + "\n".join(rows) + "\n"
    )


@pytest.mark.parametrize("hint", [None, "spc", "spleed_spc"])
def test_spleed_parsed_by_keyword_with_shared_spc_extension(tmp_path, hint):
    source = tmp_path / "Fe2_SPLEED_SPLEED_data.spc"
    source.write_text(spleed_content())
    result = ResultFile.from_file(source, try_only=hint, unknown=False)
    assert isinstance(result, SPLEEDSPCResultFile)
    assert result.KEYWORD() == "SPLEED"
    assert result.RAW_DATA().shape == (200, 7)
    np.testing.assert_allclose(result.THETA(), 45.)
    assert result.INTENSITY()[0] == pytest.approx(0.0070057)
    assert result.P_Z()[0] == pytest.approx(0.05693)

    # Hints affect reader selection, not the already validated plotting data.
    if hint is not None:
        return
    single = ResultFile.definitions["spleed_spc"].read_from_dict({"RAW_DATA": result.RAW_DATA()[:1]})
    assert single.RAW_DATA().shape == (1, 7)
    assert single.ENERGY()[0] == 11.
    target = tmp_path / "spleed.png"
    figure = result.plot(filename=str(target), show=False, dpi=72)
    try:
        assert target.stat().st_size > 0
        assert len(figure.axes) == 3
        assert len(figure.axes[2].lines) == 3
    finally:
        from matplotlib import pyplot as plt
        plt.close(figure)
