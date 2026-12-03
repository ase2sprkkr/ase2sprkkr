from os import listdir
from os.path import dirname, join as path_join, isfile
from pathlib import Path
import tempfile

from ase.units import Rydberg as Ry
import numpy as np
import pytest

from .. import ResultFile
from ..definitions.jxc import JXCResultFile
from ...common.configuration_containers import DisabledAttributeError


# Reading every native example exercises each parser, including the large BSF
# and SPC files. Plotting every one of those full-resolution datasets adds
# costly, redundant rendering; use representative lightweight examples instead.
_PLOT_SMOKE_EXAMPLES = {
    "SnTe_BLOCHSF.bsf",
    "SnTe_BLOCHSF_spol.bsf",
    "Cu_XAS_Cu_L23.rat",
    "Mo2Se4_SCF_SCF_SCFSTART.dos",
    "TaAs_DOS.dos",
}


class TestOutput:

    @pytest.mark.slow
    def test_output(self, tmp_path):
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
                shapes = {"Mo2Se4_SCF_SCF_SCFSTART.dos": (65, 20), "TaAs_DOS.dos": (1200, 20)}
                if filename in shapes:
                    assert output.RAW_DATA().shape == shapes[filename]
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
                target = tmp_path / (filename + ".png")
                kwargs = {"filename": str(target), "dpi": 72, "show": False}
                if "exclude_vc" in getattr(output, "plot_parameters", {}):
                    kwargs["exclude_vc"] = False
                output.plot(**kwargs)
                assert target.stat().st_size > 0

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
