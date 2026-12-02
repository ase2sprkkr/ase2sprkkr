from os import listdir
from os.path import dirname, join as path_join, isfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import tempfile

from ase.units import Rydberg as Ry
import numpy as np
import pytest

from .. import ResultFile
from ..definitions.jxc import JXCResultFile, Coordinates, Selector
from ...common.configuration_containers import DisabledAttributeError


# Reading every native example exercises each parser, including the large BSF
# and SPC files. Plotting every one of those full-resolution datasets adds
# costly, redundant rendering; use representative lightweight examples instead.
_PLOT_SMOKE_EXAMPLES = {
    "SnTe_BLOCHSF.bsf",
    "SnTe_BLOCHSF_spol.bsf",
    "Cu_XAS_Cu_L23.rat",
}


class TestOutput:

    @pytest.mark.slow
    def test_output(self):
        directory = path_join(dirname(dirname(__file__)), "examples")
        for filename in listdir(directory):
            path = path_join(directory, filename)
            if not isfile(path):
                continue

            extension = path.rsplit(".", 1)[1]
            if extension == "nxs":
                # NeXus is an exported binary HDF5 format, not a native
                # text result file parsed by ResultFile.
                continue
            output = ResultFile.from_file(path, unknown=False)
            if extension == "spc":
                assert output.KEYWORD() == "ARPES"
                if filename == "WSe2_ARPES.spc":
                    assert output.ENERGY().shape == (200, 160)
            elif extension == "dos":
                if filename == "TaAs_DOS.dos":
                    assert output.n_orbitals(1) == 3
                    assert output.n_spins() == 2
                    assert output.dos_for_site_type("Ta").shape == (2, 3, 1200)
                    np.testing.assert_equal(
                        output.DOS["Ta"][5] / Ry,
                        output.dos_for_site_type("Ta", 1, 2)[:],
                    )
                    np.testing.assert_equal(output["Ta"].dos, output[0].dos)
                    np.testing.assert_equal(
                        output.total_dos().dos,
                        (output[0] * 2 + output[1] * 2 + output[2] * 4).dos,
                    )
            elif extension == "bsf":
                if output.MODE() == "EK-REL":
                    first = output.NE()
                    second = output.NK()
                else:
                    first = output.NK1()
                    second = output.NK2()
                assert output.I().shape == (output.NQ_EFF(), first, second)
                if output.KEYWORD() == "BSF":
                    assert output.I_UP().shape == (output.NQ_EFF(), first, second)
                    with pytest.raises(DisabledAttributeError):
                        output.I_X
                else:
                    assert output.I_X().shape == (output.NQ_EFF(), first, second)
                    with pytest.raises(DisabledAttributeError):
                        output.I_UP

                if output.MODE() == "EK-REL":
                    assert len(output.K()) == output.NK()
                    assert len(output.E()) == output.NE()
                else:
                    assert len(output.K1()) == output.NK1()
                    assert len(output.K2()) == output.NK2()

            if filename in _PLOT_SMOKE_EXAMPLES and hasattr(output, "plot"):
                if isinstance(output, JXCResultFile):
                    continue
                with tempfile.NamedTemporaryFile() as target:
                    # Smoke-test plotting at screen resolution. Using the
                    # production default (600–800 DPI) rasterizes large BSF,
                    # SPC and RAT figures at tens of millions of pixels.
                    kwargs = {"filename": target, "dpi": 72}
                    if "exclude_vc" in getattr(output, "plot_parameters", {}):
                        kwargs["exclude_vc"] = False
                    output.plot(**kwargs)

    def test_potential_property_accepts_filename_or_potential(self, tmp_path):
        from ase.build import bulk
        from ...potentials.potentials import Potential

        package = Path(__file__).resolve().parents[2]
        native_output = package / "result_files/examples/Mo2Se4_SCF_SCF_SCFSTART.dos"
        native_potential = package / "potentials/examples/FePt.pot"
        output_path = tmp_path / "Fe_DOS.dos"
        output_path.write_bytes(native_output.read_bytes())
        guessed = tmp_path / "Fe.pot"
        guessed.write_bytes(native_potential.read_bytes())
        output = ResultFile.from_file(output_path, try_only="dos", unknown=False)

        assert Path(output.potential_filename) == guessed
        assert Path(output.potential.original_filename) == guessed

        explicit_path = tmp_path / "explicit.pot"
        explicit_path.write_bytes(native_potential.read_bytes())
        explicit = Potential.from_file(explicit_path)
        output.potential = explicit
        assert output.potential is explicit
        assert output.atoms is explicit.atoms
        assert Path(output.potential_filename) == explicit_path

        generated = Potential.from_atoms(bulk("Fe", "bcc", a=2.87))
        output.potential = generated
        assert output.potential is generated
        assert output.potential_filename is None
        assert output.atoms is generated.atoms

        output.set_potential_filename(guessed)
        assert Path(output.potential_filename) == guessed
        output.potential = guessed
        assert Path(output.potential.original_filename) == guessed

    def test_jxc_labels_are_taken_from_atoms(self):
        class FakeAtomicType:
            def __init__(self, symbol):
                self.symbol = symbol

        type_fe_1 = FakeAtomicType("Fe")
        type_ni = FakeAtomicType("Ni")
        type_fe_2 = FakeAtomicType("Fe")
        atoms = SimpleNamespace(
            sites=[
                SimpleNamespace(occupation={type_fe_1: 1.0}),
                SimpleNamespace(occupation={type_ni: 1.0}),
                SimpleNamespace(occupation={type_fe_2: 1.0}),
            ]
        )

        output = JXCResultFile.from_atoms(atoms)
        assert output.it_labels == {1: "Fe_1", 2: "Ni", 3: "Fe_2"}

    def test_dij_plot_accepts_axis_argument(self):
        filename = (
            Path(dirname(dirname(__file__)))
            / "examples"
            / "SrTiO3_JXC_XCPLTEN_Dij.dat"
        )
        output = ResultFile.from_file(str(filename), unknown=False)

        with tempfile.NamedTemporaryFile() as target:
            assert "axis" in output.plot_parameters
            output.plot(filename=target, exclude_vc=False, axis="y", dpi=72)

    @pytest.mark.parametrize("jij", [True, False])
    def test_write_uppasd_file_dispatches_to_current_binding_writer(self, jij):
        class DummyJxc(JXCResultFile):
            def is_Jij(self):
                return jij

        output = object.__new__(DummyJxc)
        selector = Selector(iq=[1], it={1}) if jij else None
        radius = 6.5 if jij else None
        coordinates = Coordinates.cartesian if jij else Coordinates.lattice
        writer = "write_jfile" if jij else "write_dmfile"
        filename = "jfile.dat" if jij else "dmfile.dat"
        options = dict(selector=selector, exchange_radius=radius, coordinates=coordinates) if jij else {}
        with patch("ase2sprkkr.bindings.uppasd." + writer) as write:
            output.write_uppasd_file(filename, directory="exports", **options)
        write.assert_called_once_with(
            output, filename, directory="exports", selector=selector,
            iq=None, it=None, exclude_it=None, exclude_vc=True,
            exchange_radius=radius, coordinates=coordinates,
        )


@pytest.mark.smoke
@pytest.mark.parametrize(
    ("filename", "readers", "failing", "options", "expected", "attempted_names"),
    (
        pytest.param(
            "result.dat", ("dos", "bsf"), (),
            dict(first_try="dos", try_only="bsf", unknown=False, potential="given.pot"),
            "bsf", ("bsf",), id="hint-cannot-bypass-allowed-types",
        ),
        pytest.param(
            "test.out", ("dos", "bsf", "spc"), ("bsf",),
            dict(first_try=("bsf", "dos", "bsf"), try_only=("dos", "bsf"), unknown=False),
            "dos", ("bsf", "dos"), id="priority-and-no-retry",
        ),
        pytest.param(
            "test.out", ("dos", "bsf", "spc"), ("bsf",),
            dict(first_try="spc", try_only=("dos", "bsf"), unknown=False),
            "dos", ("dos",), id="hint-outside-allowed-types",
        ),
        pytest.param(
            "result.bsf", ("dos", "bsf"), (),
            dict(unknown=False),
            "bsf", ("bsf",), id="filename-extension-preferred",
        ),
    ),
)
def test_result_file_parser_selection(
    tmp_path, filename, readers, failing, options, expected, attempted_names,
):
    path = tmp_path / filename
    path.write_bytes(b"fake result")
    attempted = []

    class Reader:
        def __init__(self, name):
            self.name = name
            self.extension = name

        def read_from_file(self, source, potential=None):
            attempted.append((self.name, source, potential))
            if self.name in failing:
                raise ValueError(f"{self.name} parse failed")
            return self.name

    class TestResult(ResultFile):
        definitions = {name: Reader(name) for name in readers}

    assert TestResult.from_file(str(path), **options) == expected
    assert attempted == [
        (name, str(path), options.get("potential")) for name in attempted_names
    ]
