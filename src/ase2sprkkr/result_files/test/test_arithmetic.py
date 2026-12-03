"""Regression for Python 3 arithmetic of structured result data."""

import numpy as np
import pytest
from pathlib import Path

from .. import ResultFile
from ..definitions.dos import DOS


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture(scope="module")
def bsf_result():
    return ResultFile.from_file(str(EXAMPLES / "SnTe_BLOCHSF.bsf"), unknown=False)


def _dos():
    return DOS(
        energy=np.array([-1.0, 0.0, 1.0]),
        dos=np.array([2.0, 4.0, 6.0]),
    )


@pytest.mark.parametrize("operation,expected", [
    (lambda dos: dos / 2., [1., 2., 3.]),
    (lambda dos: dos / DOS(dos.energy, np.array([2., 2., 3.])), [1., 2., 2.]),
    (lambda dos: 3 * dos, [6., 12., 18.]),
    (lambda dos: dos + 1, [3., 5., 7.]),
    (lambda dos: dos - 1, [1., 3., 5.]),
    (lambda dos: dos * np.array([2., 3., 4.]), [4., 12., 24.]),
])
def test_dos_arithmetic_returns_independent_values(operation, expected):
    original = _dos()
    result = operation(original)
    np.testing.assert_array_equal(result.dos, expected)
    np.testing.assert_array_equal(original.dos, [2., 4., 6.])
    assert not np.shares_memory(result.dos, original.dos)
    if expected == [1., 2., 3.]:
        values = original.dos
        original /= 2.
        assert original.dos is values
        np.testing.assert_array_equal(original.dos, result.dos)
        original *= np.array([2., 3., 4.])
        np.testing.assert_array_equal(original.dos, [2., 6., 12.])


def test_dos_rejects_incompatible_operands_for_all_binary_ops():
    left = _dos()
    right = DOS(left.energy + 0.25, left.dos.copy())
    for operation in (
        lambda: left + right,
        lambda: left - right,
        lambda: left * right,
        lambda: left / right,
        lambda: left.__iadd__(right),
        lambda: left.__imul__(right),
    ):
        with pytest.raises(ValueError, match="energy grids"):
            operation()
    with pytest.raises(TypeError, match="Cannot combine"):
        left * "invalid"
    right = DOS(left.energy, np.ones((2, 3)))
    with pytest.raises(ValueError, match="different shapes"):
        left * right
    with pytest.raises(ValueError, match="different shapes"):
        left *= np.ones((2, 3))
    np.testing.assert_array_equal(left.dos, [2., 4., 6.])


def test_bsf_arithmetic_preserves_source_and_checks_energy_grid(bsf_result):
    file = bsf_result
    original = file.RAW_DATA().copy()

    for operation in (lambda: 2 * file, lambda: file + file):
        np.testing.assert_allclose(operation().RAW_DATA(), original * 2)
        np.testing.assert_array_equal(file.RAW_DATA(), original)

    shifted = file.copy(copy_values=True)
    before = shifted.E()
    shifted.EMIN.set(file.EMIN() + 0.01)
    assert shifted.E[0] != before[0] and not shifted.E.is_set()
    np.testing.assert_array_equal(file.E(), before)
    with pytest.raises(ValueError, match="BSF E grids"):
        file * shifted
    spol = ResultFile.from_file(str(EXAMPLES / "SnTe_BLOCHSF_spol.bsf"), unknown=False)
    with pytest.raises(ValueError, match="BSF KEYWORD"):
        file + spol
    np.testing.assert_array_equal(file.RAW_DATA(), original)


def test_arpes_arithmetic_preserves_geometry_and_recomputes_polarization():
    file = ResultFile.from_file(
        str(EXAMPLES / "Mo2Se4_ARPES_ARPES_data.spc"), unknown=False,
    )
    original = file.RAW_DATA().copy()

    for scaled, factor in ((2 * file, 2), (file * 2, 2), (file / 2, .5), (file + file, 2)):
        # The intensity channels change, but the original geometry does not.
        np.testing.assert_array_equal(scaled.ENERGY(), file.ENERGY())
        np.testing.assert_array_equal(scaled.THETA(), file.THETA())
        np.testing.assert_array_equal(scaled.K(), file.K())
        np.testing.assert_array_equal(scaled.DETERMINANT(), file.DETERMINANT())
        for channel in ("TOTAL", "UP", "DOWN"):
            np.testing.assert_allclose(scaled[channel](), factor * file[channel]())
        up, down = scaled.UP(), scaled.DOWN()
        expected = np.divide(
            up - down, up + down, out=np.zeros_like(up), where=(up + down) != 0,
        )
        np.testing.assert_allclose(scaled.POLARIZATION(), expected, atol=1e-12)
        np.testing.assert_array_equal(file.RAW_DATA(), original)

    shifted = file.copy(copy_values=True)
    shifted.RAW_DATA()[:, 1] += 0.1
    with pytest.raises(ValueError, match="ARPES ENERGY"):
        file * shifted
    np.testing.assert_array_equal(file.RAW_DATA(), original)
