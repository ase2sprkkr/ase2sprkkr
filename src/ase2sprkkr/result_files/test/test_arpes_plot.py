"""Quick real-SPC regression tests for ARPES figure content and sliders."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import CenteredNorm
import numpy as np
import pytest

from ase2sprkkr.result_files import ResultFile


_EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "Mo2Se4_ARPES_ARPES_data.spc"


def _artists(figure):
    controls = getattr(figure, "_ase2sprkkr_controls", None)
    control_axes = set() if controls is None else {
        widget.ax for widget in controls.widgets.values()
    }
    return [
        axis for axis in figure.axes
        if axis not in control_axes and (axis.lines or axis.collections)
    ]


@pytest.fixture(scope="module")
def single_angle_spc():
    return ResultFile.from_file(str(_EXAMPLE), unknown=False)


@pytest.fixture(scope="module")
def multi_azimuth_spc(tmp_path_factory):
    directory = tmp_path_factory.mktemp("arpes-np3")
    return ResultFile.from_file(str(_multi_azimuth_file(directory)), unknown=False)


def test_real_single_angle_spectrum_is_not_blank(single_angle_spc):
    spc = single_angle_spc
    assert spc.NP() == spc.NT() == 1
    try:
        spc.plot(show=False)
        figure = plt.gcf()
        panels = _artists(figure)
        assert len(panels) == 4
        assert all(len(ax.lines) == 1 for ax in panels)
        for axis in panels:
            line = axis.lines[0]
            assert len(line.get_xdata()) == spc.NE()
            assert len(line.get_ydata()) == spc.NE()
            assert np.max(line.get_ydata()) > 0
        assert len(figure.axes) == 4  # NP=1: no artificial slider
    finally:
        plt.close("all")


def _multi_azimuth_file(tmp_path, np_points=3, nt_points=1):
    """Expand native NP=NT=1 records into a small angular grid."""
    header, payload = _EXAMPLE.read_text().split("#######################", 1)
    for name, count in (("NP", np_points), ("NT", nt_points)):
        header = header.replace(f"{name}                 1", f"{name}                 {count}")
        assert f"{name}                 {count}" in header
    output = tmp_path / "synthetic.spc"
    lines = []
    for line in payload.splitlines():
        if not line.strip():
            continue
        values = np.fromstring(line, sep=" ")
        assert len(values) == 8
        for ip in range(np_points):
            for it in range(nt_points):
                modified = values.copy()
                if nt_points > 1:
                    modified[0] = -10 + 10 * it
                modified[2:5] *= (ip + 1) * (it + 1)
                if nt_points == 1:
                    modified[5] = (modified[3] - modified[4]) / (modified[3] + modified[4])
                lines.append(" ".join(f"{x:.9E}" for x in modified))
    output.write_text(header + "#######################\n" + "\n".join(lines) + "\n")
    return output


def test_plot_with_momentum_input_parameters():
    from ase2sprkkr import InputParameters

    spc = ResultFile.from_file(str(_EXAMPLE.with_name("Au_kx_ky_ARPES_data.spc")), unknown=False)
    params = InputParameters.create("ARPES")
    params.SPEC_EL.set(K1=[1., 0.], NK1=spc.NT(), K2=[0., 1.], NK2=spc.NP())
    try:
        spc.plot(show=False, input_parameters=params)
        assert len(_artists(plt.gcf())) == 4
    finally:
        plt.close("all")


def test_sample_tilt_uses_slice_indices(multi_azimuth_spc):
    from ase2sprkkr import InputParameters

    spc = multi_azimuth_spc
    params = InputParameters.create("ARPES")
    params.SPEC_EL.set(PHI=0., NP=spc.NP(), BETA1=-30., BETA2=30., ROTAXIS=[0., 1., 0.])
    try:
        spc.plot(show=False, live=True, input_parameters=params)
        controls = plt.gcf()._ase2sprkkr_controls
        widget = controls.widgets["slice"]
        widget.set_val(1)
        assert widget.valtext.get_text() == "1"
        with pytest.raises(ValueError, match="Azimuth angles require"):
            spc.plot(show=False, input_parameters=params, azimuths=[0.])
    finally:
        plt.close("all")


def test_controls_switch_np_nt_on_real_parser_grid(tmp_path):
    """A parsed NP x NT spectrum changes slice direction and slider limits."""
    path = _multi_azimuth_file(tmp_path, np_points=4, nt_points=3)
    spc = ResultFile.from_file(str(path), unknown=False)
    assert spc.TOTAL().shape == (spc.NE(), 4, 3)
    try:
        spc.plot(show=False, live=True)
        fig = plt.gcf()
        controls = fig._ase2sprkkr_controls
        assert len(_artists(fig)) == 4
        # The signed polarization panel uses the same rendering path as
        # ordinary 2D spectra; verify its normalization on this figure
        # rather than loading and plotting another large SPC fixture.
        polarization = _artists(fig)[3].collections[0]
        assert isinstance(polarization.norm, CenteredNorm)
        assert polarization.norm.vcenter == 0
        assert polarization.norm.halfrange == 1
        np.testing.assert_allclose(
            np.asarray(_artists(fig)[0].collections[0].get_array()),
            spc.TOTAL()[:, 0, :]
        )
        assert controls.state == {"direction": "NP", "slice": 0}
        assert len(controls._slider_values["slice"]) == 4
        assert _artists(fig)[0].get_xlabel() == r"$\theta$ (deg)"
        controls.widgets["slice"].set_val(3)
        controls.widgets["direction"].set_active(1)
        assert controls.state == {"direction": "NT", "slice": 0}
        assert len(controls._slider_values["slice"]) == 3
        assert _artists(fig)[0].get_xlabel() == "Azimuth index (NP)"
        np.testing.assert_allclose(
            np.asarray(_artists(fig)[0].collections[0].get_array()),
            spc.TOTAL()[:, :, 0]
        )
        controls.widgets["slice"].set_val(2)
        assert controls.state["slice"] == 2
        np.testing.assert_allclose(
            np.asarray(_artists(fig)[0].collections[0].get_array()),
            spc.TOTAL()[:, :, 2]
        )
        controls.widgets["direction"].set_active(0)
        assert controls.state == {"direction": "NP", "slice": 2}
        assert len(controls._slider_values["slice"]) == 4
        for axis, channel in zip(_artists(fig), (spc.TOTAL, spc.UP, spc.DOWN, spc.POLARIZATION)):
            np.testing.assert_allclose(np.asarray(axis.collections[0].get_array()), channel()[:, 2, :])
        assert len(_artists(fig)) == 4
    finally:
        plt.close("all")


@pytest.mark.parametrize("live", (False, True))
def test_azimuth_selection_keeps_requested_indices(multi_azimuth_spc, live):
    spc = multi_azimuth_spc
    assert spc.NP() == 3 and spc.TOTAL().shape == (spc.NE(), 3, 1)
    try:
        spc.plot(show=False, live=live, azimuths=2, phi_range=(15., 45.))
        fig = plt.gcf()
        if live:
            axes = _artists(fig)
            assert len(axes) == 4
            energy_label = r"$E-E_{\rm F}$ (eV)"
            assert all(axis.get_xlabel() == energy_label for axis in axes)
            before = np.asarray(axes[0].lines[0].get_ydata()).copy()
            controls = fig._ase2sprkkr_controls
            assert controls._slider_values["slice"] == (0, 2)
            widget = controls.widgets["slice"]
            assert widget.valtext.get_text() == "15°"
            widget.set_val(1)
            assert controls.state["slice"] == 2
            assert widget.valtext.get_text() == "45°"
            np.testing.assert_allclose(axes[0].lines[0].get_ydata(), 3 * before)
            assert all(axis.get_xlabel() == energy_label for axis in axes)
        else:
            assert len(_artists(fig)) == 8
            assert not hasattr(fig, "_ase2sprkkr_controls")
    finally:
        plt.close("all")
