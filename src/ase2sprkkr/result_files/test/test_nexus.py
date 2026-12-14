"""Regression tests of native SPR-KKR SPC → NeXus conversion."""
from pathlib import Path
import numpy as np
import pytest

h5py = pytest.importorskip("h5py")
from ase2sprkkr.result_files.nexus import write_arpes_nexus


def spectrum(mode="energy", np_=1):
    """Use the native data model rather than reimplement its generated fields."""
    from ..definitions.spc import definition

    nt, ne = 3, 2 if mode == "energy" else 1
    rows = []
    for ie in range(ne):
        for jp in range(np_):
            for jt in range(nt):
                if mode == "energy":
                    rows.append([10 + jt, -1. + ie, 1 + jt + 3*jp + 6*ie,
                                 1., 2., -.333, .5+jt, 3.])
                else:
                    rows.append([.5 + jt, -1. + .5*jp, 1+jt+3*jp, 1., 2., -.333, 3.])
    return definition.read_from_dict({
        "KEYWORD": "ARPES", "NT": nt, "NP": np_, "NE": ne, "RAW_DATA": np.asarray(rows, float),
        "COMMENT": "synthetic native spectrum", "TITLE": "SPR-KKR ARPES example",
        "SYSTEM": "Test material", "NQ_EFF": 2, "NT_EFF": 1,
        "IREL": 3, "EFERMI": .47291, "INFO": "FP-SPR-KKR",
    })


def test_atomic_output_on_failure(tmp_path):
    target=tmp_path/"existing.nxs"
    with pytest.raises(FileNotFoundError):
        write_arpes_nexus(spectrum(), target, input_file=tmp_path / "missing.inp")
    assert not target.exists()
    target.write_bytes(b"do not overwrite")
    from types import SimpleNamespace
    from ..definitions.spc import SPC_COLUMNS

    invalid = SimpleNamespace(KEYWORD=lambda: "ARPES", MODE=lambda: "energy",
                              spc_columns=lambda: SPC_COLUMNS["energy"],
                              RAW_DATA=lambda: np.ones((4, 7)))
    with pytest.warns(UserWarning, match="No SPR-KKR input"):
        with pytest.raises(ValueError, match="8 columns"):
            write_arpes_nexus(invalid, target)
    assert target.read_bytes()==b"do not overwrite"
    assert list(tmp_path.iterdir())==[target]


@pytest.mark.parametrize("filename,mode", [
    ("WSe2_ARPES.spc", "energy"),
    ("Mo2Se4_ARPES_ARPES_data.spc", "energy"),
    ("Au_kx_ky_ARPES_data.spc", "kx_ky"),
])
def test_native_spectrum_export(tmp_path, filename, mode, capsys, monkeypatch):
    from ase2sprkkr.result_files import ResultFile
    source = Path(__file__).resolve().parents[1] / "examples" / filename
    from shutil import copy2
    from ase2sprkkr_cli.main import run as cli_run

    source = Path(copy2(source, tmp_path / source.name))
    parsed = []
    read = ResultFile.from_file
    def capture(*args, **kwargs):
        result = read(*args, **kwargs)
        parsed.append(result)
        return result
    monkeypatch.setattr(ResultFile, "from_file", capture)
    params = None
    explicit_input = None
    if mode == "kx_ky":
        from ase2sprkkr import InputParameters
        from ase2sprkkr.outputs.task_result import TaskResult

        source.with_name("Au_kx_ky_ARPES.inp").write_text("INVALID FOREIGN INPUT", encoding="utf-8")
        params = InputParameters.create("ARPES")
        result = TaskResult(params, None, str(tmp_path), task_name="ARPES")
        option = result.files.add_file("SPC", str(source), "spc")
    out = tmp_path / "native.nxs"
    if params is not None:
        assert option.export_nexus(out) == out
    else:
        arguments = ["nexus", str(source)]
        if filename == "WSe2_ARPES.spc":
            out = source.with_suffix(".nxs")
        else:
            from ase2sprkkr import InputParameters

            explicit_input = tmp_path / "experiment.inp"
            parameters = InputParameters.create("ARPES")
            parameters.CONTROL.POTFIL = "Fe.pot"
            explicit_input.write_text(parameters.to_string(validate=False))
            arguments += ["--output", str(out), "--input-file", str(explicit_input)]
        if explicit_input is None:
            with pytest.warns(UserWarning, match="No SPR-KKR input"):
                cli_run(arguments)
        else:
            cli_run(arguments)
        assert str(out) in capsys.readouterr().out
    spc, = parsed
    assert spc.MODE() == mode
    assert spc.RAW_DATA().shape[1] == (7 if mode == "kx_ky" else 8)
    if filename == "WSe2_ARPES.spc":
        # At fixed theta, the free-electron dispersion independently fixes k units.
        assert spc.NP() == 1
        # The NT points at each energy have the same polar angles.
        last_angle_per_energy = spc.RAW_DATA()[spc.NT() - 1::spc.NT()]
        assert np.allclose(last_angle_per_energy[:, 0], 20)
        angle = np.deg2rad(last_angle_per_energy[:, 0])
        k_parallel = last_angle_per_energy[:, 6]
        kinetic_energy = 3.80998212 * (k_parallel / np.sin(angle))**2
        initial_energy = last_angle_per_energy[:, 1]
        slope = np.polyfit(initial_energy, kinetic_energy, 1)[0]
        assert slope == pytest.approx(1.0, abs=0.002)
        # Misinterpreting this momentum as pi/angstrom would give slope pi**2.
        assert slope * np.pi**2 != pytest.approx(1.0, abs=0.002)
    with h5py.File(out) as f:
        if params is not None:
            assert f["entry/calculation/parameters/sprkkr_input"].asstr()[()] == params.to_string(validate=False)
            assert "original_input" in f["entry/calculation"]
        if explicit_input is not None:
            provenance = f["entry/calculation/parameters"]
            assert provenance["sprkkr_input"].asstr()[()] == explicit_input.read_text()
            assert provenance["source_file"].asstr()[()] == str(explicit_input)
        data = f["entry/data"]
        assert data.attrs["sprkkr_mode"] == mode
        np.testing.assert_array_equal(data["data"], spc.TOTAL())
        np.testing.assert_array_equal(f["entry/sprkkr_spc/raw_data"], spc.RAW_DATA())
        if mode == "energy":
            assert list(data.attrs["axes"]) == ["energy", "theta"]
            assert np.atleast_1d(data.attrs["energy_indices"]).tolist() in ([0], [0, 1])
            assert np.atleast_1d(data.attrs["theta_indices"]).tolist() in ([1], [0, 1])
            ds = data["k_parallel"]
            assert ds.attrs["units"] == "1/angstrom"
            assert "native_units" not in ds.attrs
            np.testing.assert_array_equal(ds, spc.K())
        else:
            assert list(data.attrs["axes"]) == ["k_y", "k_x"]
            assert data["data"].shape == (spc.NP(), spc.NT())
            assert np.atleast_1d(data.attrs["k_y_indices"]).tolist() in ([0], [0, 1])
            assert np.atleast_1d(data.attrs["k_x_indices"]).tolist() in ([1], [0, 1])



def test_standalone_colormesh_controls():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ase2sprkkr.gui.plot import colormesh
    xx, yy = np.meshgrid(np.arange(3), np.arange(3))
    colormesh(xx, yy, lambda state: np.full((3, 3), state["slice"] + 1),
              live=True, live_options={"slice": {"slider": range(3)}}, show=False)
    fig = plt.gcf()
    assert fig._ase2sprkkr_controls.widgets["slice"] is not None
    plt.close(fig)
    colormesh(xx, yy, np.ones((3, 3)), show=False)
    assert not hasattr(plt.gcf(), "_ase2sprkkr_controls")
    plt.close("all")


def test_static_separate_plots_with_callable_data(tmp_path):
    """Shared initial live_options state works without a visible figure/widget."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from ase2sprkkr.gui.plot import Multiplot, colormesh, lineplot
    xx, yy = np.meshgrid(np.arange(3), np.arange(3))
    states = []
    filename = tmp_path / "section.png"
    with Multiplot(
        layout=(1, 2), separate_plots=True, live=False,
        live_options={"slice": {"slider": (1, 2, 3)}},
        filename=filename, show=False, dpi=50,
    ) as mp:
        with mp.new_axis(name="map") as (ax, kwargs):
            colormesh(
                xx, yy,
                lambda state: states.append(state.copy()) or
                np.full((3, 3), state["slice"]),
                axis=ax, **kwargs,
            )
        with mp.new_axis(name="line") as (ax, kwargs):
            lineplot([0, 1], lambda state: [state["slice"], 2], axis=ax, **kwargs)
    assert states == [{"slice": 1}]
    assert (tmp_path / "section_map.png").is_file()
    assert (tmp_path / "section_line.png").is_file()
    assert mp.controls.state == {"slice": 1}
    assert not mp.controls.widgets
    plt.close("all")


@pytest.mark.parametrize("small_offset", [False, True])
def test_nonseparable_k_grid_preserves_native_coordinates(tmp_path, small_offset):
    spc = spectrum("kx_ky", 2 if small_offset else 3)
    if small_offset:
        # np.allclose would silently drop this native offset.
        spc.RAW_DATA()[spc.NT(), 0] += 1e-10
    else:
        for i in range(spc.NP()):
            for j in range(spc.NT()):
                n = i * spc.NT() + j
                spc.RAW_DATA()[n, 0] = j + 0.3 * i
                spc.RAW_DATA()[n, 1] = i + 0.2 * j
    dest = tmp_path / "nonseparable.nxs"
    with pytest.warns(UserWarning, match="No SPR-KKR input"):
        write_arpes_nexus(spc, dest)
    with h5py.File(dest) as f:
        group = f["entry/data"]
        assert list(group.attrs["axes"]) == ["k_y", "k_x"]
        assert list(group.attrs["k_x_indices"]) == [0, 1]
        assert "coordinate_warning" not in group.attrs
        for axis in ("k_x", "k_y"):
            assert group[axis].attrs["units"] == "1/angstrom"
        np.testing.assert_array_equal(group["data"], spc.TOTAL())
        np.testing.assert_array_equal(group["k_x"], spc.KX())
        assert group["k_x"].shape == spc.TOTAL().shape
        if small_offset:
            assert group["k_y"].shape == (spc.NP(),)
            assert group.attrs["k_y_indices"] == 0
            assert group["k_x"][1, 0] != group["k_x"][0, 0]
        else:
            assert list(group.attrs["k_y_indices"]) == [0, 1]
            np.testing.assert_array_equal(group["k_y"], spc.KY())
            assert group["k_y"].shape == spc.TOTAL().shape
            assert [group["data"].dims[i].label for i in range(2)] == ["k_y", "k_x"]
            assert all(not list(group["data"].dims[i]) for i in range(2))


@pytest.mark.parametrize("np_", [1, 3])
def test_export_metadata_provenance_and_native_header(tmp_path, np_):
    """Labels, version provenance and native header must be recoverable."""
    from datetime import datetime

    spc = spectrum("energy", np_)
    spc._filename = str(tmp_path / "original.spc")
    target = tmp_path / "enriched.nxs"
    with pytest.warns(UserWarning, match="No SPR-KKR input"):
        write_arpes_nexus(spc, target)

    with h5py.File(target) as f:
        assert f.attrs["creator"] == "ase2sprkkr"
        assert f.attrs["file_name"] == target.name
        assert "original_input" not in f["entry/calculation"]
        datetime.fromisoformat(f.attrs["file_time"])
        assert f["entry/program_name"].asstr()[()] == "ase2sprkkr"
        assert f["entry/export"].attrs["NX_class"] == "NXprocess"
        assert f["entry/export/program"].asstr()[()] == "ase2sprkkr"
        datetime.fromisoformat(f["entry/export/date"].asstr()[()])
        assert f["entry/calculation/program"].asstr()[()] == "SPR-KKR"
        data = f["entry/data"]
        assert data["title"].asstr()[()].startswith("SPR-KKR ARPES")
        if np_ == 1:
            assert data["data"].attrs["interpretation"] == "image"
        else:
            assert "interpretation" not in data["data"].attrs
            assert list(data.attrs["default_slice"]) == [".", "0", "."]
            assert data["azimuth_index"].attrs["units"] == "1"
            assert "Zero-based" in data["azimuth_index"].attrs["long_name"]
        assert data["data"].attrs["units"] == "arbitrary"
        assert "intensity" in data["data"].attrs["long_name"].lower()
        assert data["spin_up"].attrs["units"] == "arbitrary"
        assert data["spin_down"].attrs["units"] == "arbitrary"
        assert data["spin_polarization"].attrs["units"] == "1"
        assert data["determinant"].attrs["long_name"]
        assert "units" not in data["determinant"].attrs
        assert data["energy"].attrs["units"] == "eV"
        assert data["k_parallel"].attrs["units"] == "1/angstrom"
        assert "native_units" not in data["k_parallel"].attrs
        energy = spc.ENERGY().reshape(spc.NE(), -1)[:, 0]
        theta = spc.THETA().reshape(-1, spc.NT())[0]
        np.testing.assert_array_equal(data["energy"], energy)
        np.testing.assert_array_equal(data["theta"], theta)
        assert data["energy"].attrs["long_name"] == "Initial-state energy E - E_F"
        assert data["theta"].attrs["long_name"] == "Photoelectron polar angle"
        assert data["k_parallel"].attrs["long_name"] == "Parallel photoelectron momentum"
        axes = ["energy", "theta"] if np_ == 1 else ["energy", "azimuth_index", "theta"]
        assert list(data.attrs["axes"]) == axes
        assert data.attrs["energy_indices"] == 0
        assert data.attrs["theta_indices"] == len(axes) - 1
        for i, axis in enumerate(axes):
            assert data["data"].dims[i].label == axis
            assert list(data["data"].dims[i]) == [axis]
        np.testing.assert_array_equal(data["data"], spc.TOTAL())

        native = f["entry/sprkkr_spc"]
        assert native["source_filename"].asstr()[()] == "original.spc"
        assert native["mode"].asstr()[()] == "energy"
        np.testing.assert_array_equal(native["raw_data"], spc.RAW_DATA())
        assert list(native["raw_data"].attrs["record_shape"]) == list(spc.TOTAL().shape)
        assert "NT fastest" in native["raw_data"].attrs["record_order"]
        assert len(native["raw_data"].attrs["columns"]) == len(native["raw_data"].attrs["column_units"]) == 8
        header = native["header"]
        assert header.attrs["NX_class"] == "NXcollection"
        assert header["keyword"].asstr()[()] == "ARPES"
        assert header["calculation_info"].asstr()[()] == "FP-SPR-KKR"
        assert header["fermi_energy_native"][()] == pytest.approx(.47291)
        assert "unit" in header["fermi_energy_native"].attrs["long_name"]
        assert header["number_of_energies"][()] == 2
        assert header["number_of_sites"][()] == 2


    if np_ > 1:
        # A coupled coordinate must retain all its physical values instead
        # of being silently replaced by a coordinate index.
        spc.RAW_DATA()[:, 0] += np.repeat(np.arange(spc.NE()), spc.NP() * spc.NT())
        with pytest.warns(UserWarning, match="No SPR-KKR input"):
            write_arpes_nexus(spc, tmp_path / "coupled3d.nxs")
        with h5py.File(tmp_path / "coupled3d.nxs") as f:
            data = f["entry/data"]
            assert data["theta"].shape == (spc.NE(), spc.NP(), spc.NT())
            assert list(data.attrs["theta_indices"]) == [0, 1, 2]
            np.testing.assert_array_equal(data["theta"], spc.THETA())


@pytest.mark.parametrize("source_kind", ["parameters", "explicit", "companion", "owned"])
def test_export_metadata_of_original_input_is_labelled_without_inference(tmp_path, monkeypatch, source_kind):
    class Opt:
        def __init__(self, value): self.value = value
        def __call__(self): return self.value
    class Sect:
        def __init__(self, **values):
            for name, value in values.items():
                setattr(self, name, Opt(value))
    class Parameters:
        TASK = Sect(INPVER=1, STRVER=1, MILLER_HKL=[1, 0, 0], IQ_AT_SURF=2, CRYS_VECS=True)
        ENERGY = Sect(EWORK_EV=4.5, IMV_FIN_EV=0.05)
        SPEC_PH = Sect(EPHOT=21.2, THETA=33., PHI=14., POL_P="P")
        SPEC_EL = Sect(KA=[.3,.4], K1=[1.5,0.], K2=[.5,2.], NK1=3, NK2=2,
                       BETA=5., BETA1=-30., BETA2=30., POL_TILT=True,
                       TYP=3, ISTR=[1,2], POL0=[0,0,1])
        SPEC_STR = Sect(NLAT_G_VEC=57, TRANSP_BAR=False)
        def to_string(self, *, validate): return "TASK ARPES"

    dest = tmp_path / "input-metadata.nxs"
    spc = spectrum("kx_ky", 2)
    if source_kind == "parameters":
        write_arpes_nexus(spc, dest, input_parameters=Parameters())
    else:
        from ase2sprkkr.input_parameters.input_parameters import InputParameters
        source = tmp_path / "Run.inp"
        source.write_text("TASK ARPES\n", encoding="utf-8")
        spc._filename = str(tmp_path / "Run_ARPES_data.spc")
        Path(spc._filename).touch()

        def read(cls, stream):
            assert Path(stream.name) == source
            assert stream.read() == "TASK ARPES\n"
            # A later replacement cannot change the exported snapshot.
            source.write_text("TASK SCF\n", encoding="utf-8")
            return Parameters()

        monkeypatch.setattr(InputParameters, "from_file", classmethod(read))
        kwargs = {"input_file": source, "input_parameters": object()} if source_kind == "explicit" else {}
        if source_kind == "owned":
            from ase2sprkkr.outputs.task_result import TaskResult

            result = TaskResult(None, None, str(tmp_path), input_file=source, task_name="ARPES")
            option = result.files.add_file("SPC", spc._filename, "spc")
            monkeypatch.setattr(type(option), "parsed_file", lambda self: spc)
            from ase2sprkkr.input_parameters import input_parameters_definitions as definitions

            read_text = definitions._read_input_text
            def replaced_during_capture(path):
                text = read_text(path)
                source.write_text("replacement during capture", encoding="utf-8")
                return text

            with monkeypatch.context() as patch:
                patch.setattr(definitions, "_read_input_text", replaced_during_capture)
                with pytest.raises(OSError, match="changed during parsing"):
                    option.export_nexus(dest)
            assert not dest.exists()
            source.write_text("TASK ARPES\n", encoding="utf-8")
            option.export_nexus(dest)
        else:
            write_arpes_nexus(spc, dest, **kwargs)
        if source_kind == "companion":
            (tmp_path / "Run.in").touch()
            with pytest.warns(UserWarning, match="No SPR-KKR input"):
                write_arpes_nexus(spc, tmp_path / "ambiguous.nxs")
    with h5py.File(dest) as f:
        text = f["entry/calculation/parameters/sprkkr_input"].asstr()[()]
        assert text == ("TASK ARPES" if source_kind == "parameters" else "TASK ARPES\n")
        if source_kind != "parameters":
            assert f["entry/calculation/parameters/source_file"].asstr()[()] == str(source)
        instrument = f["entry/instrument"]
        assert instrument["source/energy"][()] == pytest.approx(21.2)
        assert instrument["source/energy"].attrs["units"] == "eV"
        assert instrument["photon_geometry/theta"].attrs["units"] == "degree"
        assert instrument["photon_geometry/phi"].attrs["long_name"]
        sample = f["entry/sample"]
        assert sample["work_function"][()] == pytest.approx(4.5)
        assert sample["work_function"].attrs["units"] == "eV"
        np.testing.assert_array_equal(sample["miller_hkl"], [1, 0, 0])
        original = f["entry/calculation/original_input"]
        assert original["ENERGY/EWORK_EV"].attrs["units"] == "eV"
        assert original["ENERGY/IMV_FIN_EV"].attrs["units"] == "eV"
        assert original["SPEC_PH/EPHOT"].attrs["units"] == "eV"
        assert original["SPEC_PH/THETA"].attrs["units"] == "degree"
        assert original["SPEC_EL"].attrs["NX_class"] == "NXcollection"
        spec = original["SPEC_EL"]
        for key, expected in {"KA":[.3,.4], "K1":[1.5,0.], "K2":[.5,2.],
                              "NK1":3, "NK2":2, "BETA":5., "BETA1":-30.,
                              "BETA2":30., "POL_TILT":True, "TYP":3}.items():
            np.testing.assert_array_equal(spec[key], expected)
        assert all(spec[key].attrs["units"] == "degree" for key in ("BETA", "BETA1", "BETA2"))
        assert original["TASK/IQ_AT_SURF"][()] == 2
        assert original["TASK/CRYS_VECS"][()]
        assert "CRYS_VEC" not in original["TASK"]
        assert original["SPEC_STR/NLAT_G_VEC"][()] == 57
        assert not bool(original["SPEC_STR/TRANSP_BAR"][()])
        data = f["entry/data"]
        assert data.attrs["scan_definition"] == "../calculation/original_input/SPEC_EL"
        np.testing.assert_array_equal(data["k_x"], spc.KX()[0])
        np.testing.assert_array_equal(data["k_y"], spc.KY()[:,0])
        assert "k_basis" not in data and "k_origin" not in data and "energy" not in data
        assert "coordinate_warning" not in data.attrs
        assert list(data.attrs["axes"]) == ["k_y", "k_x"]
        assert data.attrs["k_y_indices"] == 0 and data.attrs["k_x_indices"] == 1
        assert data["k_x"].attrs["units"] == data["k_y"].attrs["units"] == "1/angstrom"
        np.testing.assert_array_equal(data["data"], spc.TOTAL())
        np.testing.assert_array_equal(f["entry/sprkkr_spc/raw_data"], spc.RAW_DATA())
        assert len(f["entry/sprkkr_spc/raw_data"].attrs["columns"]) == 7
        assert list(f["entry/data/data"].dims[0]) == ["k_y"]
        assert list(f["entry/data/data"].dims[1]) == ["k_x"]
    if source_kind == "parameters":
        try:
            from nexusformat.nexus import nxopen
        except ImportError:
            pass  # The independent reader is optional; the h5py assertions above are not.
        else:
            with nxopen(str(dest)) as root:
                assert root.get_default().nxsignal.shape == (2, 3)
