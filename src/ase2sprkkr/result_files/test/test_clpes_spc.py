"""Serial SPEC_CLPES records (formats 99007/99008), with the native SPEC header."""
import numpy as np
import pytest

from .. import ResultFile
from .native_header import native_header


def _content(rows, ne, nt, np_):
    # SPEC_RSLAB writes the same comments as ARPES for NE > 1, even
    # though SPEC_CLPES writes different data. Never infer columns from them.
    comments = "#Decription of the columns\n"
    if ne > 1:
        comments += ("#1.-Theta, 2.-Energy\n"
                     "#3.-Total Intensity, 4.-Spin up\n"
                     "#5.-Spin down, 6.-Spin pol.\n"
                     "#7.-k_paralel (1/A), 8.-determinant\n"
                     "#######################\n")
    elif nt > 1 and np_ > 1:
        comments += ("#1.-k_x (1/A), 2.-k_y (1/A)\n"
                     "#3.-Total Intensity, 4.-Spin up\n"
                     "#5.-Spin down, 6.-Spin pol.\n"
                     "#7.-determinant\n"
                     "#######################\n")
    return (native_header("CLPES").replace("NE               200", f"NE        {ne:10d}")
            + f"NT        {nt:10d}\nNP        {np_:10d}\n" + comments
            + "".join("".join(f" {value:14.7E}" for value in row) + "\n" for row in rows))


@pytest.mark.parametrize("ne,nt,np_", [(1, 1, 1), (2, 1, 1), (2, 2, 1), (1, 1, 3), (2, 3, 4)])
def test_clpes_native_records(tmp_path, ne, nt, np_):
    from ase2sprkkr.outputs import ResultLoader
    from ase2sprkkr.outputs.readers.spec import SpecResult

    angular = nt > 1 or np_ > 1
    rows = np.array([
        [-120. + e] + ([20. + t, 40. + p] if angular else [])
        + [3. + e + t + p, 4. + e + t + p, 2. + e + t + p, 1. / (3. + e + t + p)]
        for e in range(ne) for p in range(np_) for t in range(nt)
    ])
    path = tmp_path / ("Fe_data_pol1.spc" if angular else "Fe_data.spc")
    path.write_text(_content(rows, ne, nt, np_))
    columns = ("ENERGY", "THETA", "PHI", "TOTAL", "UP", "DOWN", "POLARIZATION") if angular else (
        "ENERGY", "TOTAL", "UP", "DOWN", "POLARIZATION")

    result = ResultFile.from_file(path, unknown=False)
    assert result._definition is ResultFile.definitions["clpes_spc"]
    assert result.MODE() == ("angles" if angular else "energy")
    assert result.RAW_DATA().shape == rows.shape
    for i, name in enumerate(columns):
        view = result[name]()
        np.testing.assert_allclose(view, rows[:, i].reshape(ne, np_, nt), rtol=1e-7)
        assert np.shares_memory(view, result.RAW_DATA())

    # CLPES opens a second file for NPOL=2, but never writes data there.
    if angular:
        (tmp_path / "Fe_data_pol2.spc").write_text(_content([], ne, nt, np_))
    (tmp_path / "Fe_SPEC.out").write_text("SPEC output")
    task = ResultLoader().associate_result(
        SpecResult(None, None, tmp_path, output_file="Fe_SPEC.out", task_name="CLPES"))
    assert task.output_values["SPC"].file_type == "clpes_spc"
    assert task.spc_filename == str(path)
    assert task.spectrum._definition is result._definition


@pytest.mark.parametrize("ne,nt,np_,nrows,width", [
    (1, 1, 1, 1, 6), (1, 1, 1, 1, 8),  # Unsupported MPI formats.
    (1, 1, 1, 1, 7), (1, 2, 1, 2, 5),  # Width contradicts header.
    (2, 1, 1, 1, 5), (1, 1, 1, 2, 5),  # Missing or excess records.
    (7, 1, 1, 5, 7),  # Correct scalar count, wrong record shape.
])
def test_clpes_rejects_invalid_record_shape(tmp_path, ne, nt, np_, nrows, width):
    import pyparsing as pp
    path = tmp_path / "mpi.spc"
    path.write_text(_content([range(width)] * nrows, ne, nt, np_))
    with pytest.raises((ValueError, pp.ParseBaseException)):
        ResultFile.from_file(path, try_only="clpes_spc", unknown=False)
