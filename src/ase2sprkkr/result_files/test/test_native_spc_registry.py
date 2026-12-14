"""Several SPC parsers can coexist and results select one by task."""
from ase2sprkkr.result_files import ResultFile
from ase2sprkkr.result_files.definition_registry import result_file_definition_registry

def test_native_spc_definitions_are_distinct(monkeypatch):
    registry = result_file_definition_registry
    by_extension = registry.by_extension()
    lookups = []
    original = type(registry).__getitem__

    def getitem(self, name):
        if self is registry:
            lookups.append(name)
        return original(self, name)

    monkeypatch.setattr(type(registry), "__getitem__", getitem)
    names = registry.by_name()
    assert lookups == list(registry.names(include_aliases=False))
    assert ResultFile.definitions == names
    assert names["band_spc"].extension == "spc"
    assert names["spleed_spc"].extension == "spc"
    assert names["clpes_spc"].extension == "spc"
    assert names["spc"].extension == "spc"
    assert "spleed_intensity" not in names
    assert "out" not in by_extension
    grouped = by_extension["spc"]
    assert by_extension["dos"] == (names["dos"],)
    assert len(grouped) == 4
    assert all(any(item is names[key] for item in grouped) for key in ("spc", "band_spc", "spleed_spc", "clpes_spc"))
    assert names["dat"] is names["jxc"]
    for key in ("spc", "band_spc", "spleed_spc", "clpes_spc"):
        assert ("export_nexus" in names[key].result_class.additional_actions) == (key == "spc")

def test_band_and_spleed_results_register_typed_spectra(tmp_path):
    from ase2sprkkr.outputs.readers.spec import SpecResult
    from ase2sprkkr.outputs import ResultLoader
    (tmp_path / "Fe_data.spc").write_text("dummy")
    (tmp_path / "Fe_SPEC.out").touch()
    for task, kind in (("BAND", "band_spc"), ("SPLEED", "spleed_spc")):
        result = ResultLoader().associate_result(
            SpecResult(None, None, tmp_path, output_file="Fe_SPEC.out", task_name=task))
        assert result.spc_filename == str(tmp_path / "Fe_data.spc")
        assert result.output_values["SPC"].file_type == kind


def test_band_plot_uses_one_scatter_plot_and_correct_k_axis(tmp_path):
    """The actual BAND data, including complex components, is not an ARPES grid."""
    import numpy as np
    import matplotlib.pyplot as plt

    definition = ResultFile.definitions["band_spc"]
    for nt, axis_symbol in ((1, "k_z"), (2, "k_{\\parallel}")):
        data = np.array([[0., -1., .25, -.125], [.5, 1.5, 12., -.3]])
        band = definition.read_from_dict({"NT": nt, "RAW_DATA": data[:1]})
        assert band.RAW_DATA().shape == (1, 4)
        np.testing.assert_allclose(band.T_EIG(), [.25 - .125j])
        band.RAW_DATA.set(data)
        np.testing.assert_allclose(band.K_EIG(), data[:, 0])
        np.testing.assert_allclose(band.E_EIG(), data[:, 1])
        np.testing.assert_allclose(band.T_EIG_REAL(), data[:, 2])
        np.testing.assert_allclose(band.T_EIG_IMAG(), data[:, 3])

        filename = tmp_path / "band.png"
        axes = band.plot(filename=str(filename), show=False, dpi=72, latex=False)
        try:
            assert filename.stat().st_size > 0
            assert len(axes.collections) == len(axes.lines) == 1
            np.testing.assert_array_equal(axes.collections[0].get_offsets(), data[:, :2])
            np.testing.assert_array_equal(axes.lines[0].get_ydata(), [0, 0])
            assert axis_symbol in axes.get_xlabel() and "E" in axes.get_ylabel()
            axes.clear()
            assert band.plot(axis=axes, show_fermi=False, s=3) is axes
            assert len(axes.collections) == 1 and not axes.lines
            np.testing.assert_array_equal(axes.collections[0].get_sizes(), [3])
        finally:
            plt.close(axes.figure)


def test_aipes_uses_arpes_record_format_without_nexus(tmp_path):
    import numpy as np
    import pytest
    from .native_header import native_header
    from ase2sprkkr.outputs import ResultLoader
    from ase2sprkkr.outputs.readers.spec import SpecResult

    path = tmp_path / "Fe_data.spc"
    path.write_text(native_header("AIPES").replace("NE               200", "NE                 2")
                    + "NT 1\nNP 1\n# columns\n"
                    + "0 -1 3 2 1 0.333333 0 1\n0 0 6 4 2 0.333333 0 1\n")
    (tmp_path / "Fe_SPEC.out").touch()
    result = ResultLoader().associate_result(
        SpecResult(None, None, tmp_path, output_file="Fe_SPEC.out", task_name="AIPES"))
    spectrum = result.spectrum
    assert spectrum.KEYWORD() == "AIPES"
    np.testing.assert_equal(spectrum.TOTAL(), [[3.], [6.]])
    assert "export_nexus" not in result.output_values["SPC"].actions()
    with pytest.raises(ValueError, match="requires an ARPES"):
        spectrum.to_nexus(tmp_path / "aipes.nxs")
