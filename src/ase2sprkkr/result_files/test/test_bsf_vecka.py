"""Native rectangular CONST-E BSF geometry and optional VECKA."""

from pathlib import Path

import numpy as np
import pytest

from .. import ResultFile


FIXTURE = Path(__file__).parent / "data" / "KK_BLOCHSF_VECKA_small.bsf"


@pytest.mark.smoke
def test_const_e_bsf_grid(tmp_path, monkeypatch):
    from ...common.configuration_definitions import switch
    from ...input_parameters import input_parameters_definitions as cd
    from ..definitions import bsf, dos

    # Common header members are owned by their respective schemas.
    for definition in (bsf.definition, dos.definition):
        assert definition["TITLE"].container is definition
        assert definition["TYPES"].container is definition

    # Compiling an input switch must not make BSF hash separators comments.
    V = cd.InputValueDefinition
    inp = cd.InputParametersDefinition.definition_from_dict({
        "ENERGY": [V("A", 1), *switch("A", {1: V("B", int), 2: V("C", int)})],
    })
    inp.custom_class = inp["ENERGY"].custom_class = None
    inp["ENERGY"].force_order = True
    assert inp.read_from_string("ENERGY A=1 B=4").ENERGY.B() == 4
    bsf.definition.clear_grammar_cache()
    result = ResultFile.from_file(FIXTURE, unknown=False)
    assert (result.KEYWORD(), result.MODE()) == ("BSF", "CONST-E")
    assert (result.NK1(), result.NK2(), result.NQ_EFF()) == (2, 3, 2)
    np.testing.assert_array_equal([result.VECKA(), result.VECK1(), result.VECK2()],
                                  [[0, 0, 0], [1, 0, 0], [0, 1, 0]])
    assert result.RAW_DATA().size == 36
    assert result.I().shape == result.I_UP().shape == result.I_DOWN().shape == (2, 2, 3)
    assert np.isfinite(result.RAW_DATA()).all()
    # The sole nonzero sample is at native offset 16: site 1, K1=1, K2=1.
    expected = np.zeros((2, 2, 3))
    expected[1, 1, 1] = -1.2309e-5
    np.testing.assert_array_equal(result.I_UP(), expected)

    exported = result.K2.as_dict(only_changed=False, generated=True, copy=True)
    np.testing.assert_array_equal(exported, [0., 0.5, 1.])
    np.testing.assert_array_equal(result.MESH(), np.meshgrid([0., 1.], exported))
    assert not any(result[name].is_set() for name in ("K1", "K2", "MESH"))
    result.K2()[1] = -1
    assert result.K2[1] == 0.5
    result.NK2.set(4)
    assert result.MESH().shape == (2, 4, 2)
    result.NK2.set(3)
    with pytest.raises(ValueError, match="not allowed"):
        result.K2.set(exported)

    path = tmp_path / "plane.bsf"
    path.write_text("".join(line for line in FIXTURE.read_text().splitlines(keepends=True)
                            if not line.startswith("VECKA ")))
    assert ResultFile.from_file(path, unknown=False).VECKA() is None
    shifted = result.copy(copy_values=True)
    shifted.VECKA.set([0.25, 0, 0])
    with pytest.raises(ValueError, match="BSF VECKA grids"):
        _ = result + shifted

    pytest.importorskip("matplotlib")
    from ase2sprkkr.gui.plot import colormesh

    channels = iter((result.I(), expected, result.I_DOWN()))

    def check_grid(x, y, intensity, **kwargs):
        assert (kwargs["xlabel"], kwargs["ylabel"]) == ("K1", "K2")
        np.testing.assert_array_equal(x, [0., 1.])
        np.testing.assert_array_equal(y, exported)
        np.testing.assert_array_equal(intensity, next(channels).sum(axis=0).T)
        return colormesh(x, y, intensity, **kwargs)

    monkeypatch.setattr(bsf, "colormesh", check_grid)
    destination = tmp_path / "bsf.png"
    result.plot(filename=str(destination), show=False, dpi=72)
    assert destination.stat().st_size > 0
