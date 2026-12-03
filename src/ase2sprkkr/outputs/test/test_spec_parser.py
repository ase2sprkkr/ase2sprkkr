import asyncio

import numpy as np
import pytest

from ase2sprkkr.outputs import ResultLoader

from ase2sprkkr.outputs.readers.spec import SpecResult, SpecOutputParser, SpecOutputReader


def test_spec_result_properties():
    content = """
 parameter for potential barrier:
# ibar:  1
# epsx: 0.5000000E-02
# zparup: 0.0000000E+00 -0.1000000E+01 0.1000000E+01
# zpardn: 0.0000000E+00 -0.1000000E+01 0.1000000E+01
# bparp: 0.1340000E+01 -0.2000000E+01 0.1018000E+01
=======================
** start new input **
===================
lattice constant      :     4.6298300
real basis 1          :   4.62983   0.00000
real basis 2          :  -2.31492   4.00955
reciprocal basis 1    :   1.35711   0.78353
reciprocal basis 2    :   0.00000   1.56706

vacuum-wavevector of the photonfield:   0.00000000   0.00000000   0.00611428
vector potential  of the photonfield:
aa(i=1,3)=  (  1.00000000  0.00000000) (  0.00000000  0.00000000) (  0.00000000  0.00000000)
stookes-vector    of the photonfield  0.10000E+01  100.000%    0.000%    0.000%
1.8937E+00  -9.6825E-02  6.1567E-08 -3.9380E-04  3.0771E-08  3.0795E-08
1.9000E+00  -9.6825E-02  5.7837E-08 -4.2368E-04  2.8906E-08  2.8931E-08
"""

    result = SpecResult(None, None, None, task_name="BAND")
    result._file_content = content

    assert result.potential_barrier == {
        "ibar": 1,
        "epsx": 0.005,
        "zparup": [0.0, -1.0, 1.0],
        "zpardn": [0.0, -1.0, 1.0],
        "bparp": [1.34, -2.0, 1.018],
    }
    assert result.lattice_constants == {"a": 4.62983}
    np.testing.assert_allclose(
        result.basis_vectors["real"],
        [[4.62983, 0.0], [-2.31492, 4.00955]],
    )
    np.testing.assert_allclose(
        result.basis_vectors["reciprocal"],
        [[1.35711, 0.78353], [0.0, 1.56706]],
    )
    np.testing.assert_allclose(result.spectral_data, [
        [1.8937, -9.6825e-02, 6.1567e-08, -3.9380e-04, 3.0771e-08, 3.0795e-08],
        [1.9000, -9.6825e-02, 5.7837e-08, -4.2368e-04, 2.8906e-08, 2.8931e-08],
    ])


def test_spec_reader_requires_a_native_structured_band_file(tmp_path):
    import pyparsing as pp
    from ase2sprkkr.outputs.readers.spec import SpecResult

    (tmp_path / "Fe_data.spc").write_text(
        "# Legacy three-column diagnostic: not a native BAND SPC file\\n"
        "NT 1\\nNP 1\\n1.0D+00 2.0D+00 3.0D+00\\n"
    )
    (tmp_path / "Fe_SPEC.out").write_text("SPEC output")
    result = ResultLoader().associate_result(
        SpecResult(None, None, tmp_path, output_file="Fe_SPEC.out", task_name="BAND"))
    with pytest.raises((pp.ParseBaseException, ValueError)):
        _ = result.spectral_data


@pytest.mark.parametrize("specialized, polarized", [(True, False), (True, True), (False, True)])
def test_spectra_result_values(tmp_path, monkeypatch, specialized, polarized):
    from ase2sprkkr.outputs.readers.arpes import ArpesResult

    names = ("Fe_data_pol1.spc", "Fe_data_pol2.spc") if polarized else ("Fe_data.spc",)
    paths = tuple(str(tmp_path / name) for name in names)
    for name in names:
        (tmp_path / name).write_text("# SPC\n")
    output = tmp_path / "Fe_SPEC.out"
    output.write_text("SPEC output")
    result_class = ArpesResult if specialized else SpecResult
    result = ResultLoader().associate_result(
        result_class(None, None, tmp_path, output_file=output, task_name="ARPES"))
    assert {entry.local_path for entry in result.file_manifest.outputs.entries if entry.version} == {
        str(output), *paths,
    }
    late = "Fe_data.spc" if polarized else "Fe_data_pol2.spc"
    (tmp_path / late).write_text("unrelated late spectrum")
    monkeypatch.setattr(result, "parse_result_file", lambda file, potential=None: file.path())
    assert result.spectra == paths
    assert result.spectra is result.spectra
    monkeypatch.setattr("os.path.isfile", lambda *_: pytest.fail("Presentation must not discover spectra"))
    assert result.spc_filename == paths[0]
    assert result.spc_filenames == paths
    keys = ("SPC", "SPC_2") if polarized else ("SPC",)
    assert tuple(k for k in result.output_values if k.startswith("SPC")) == keys
    for key, path in zip(keys, paths):
        assert result.path_to(key) == result.output_values[key].path() == path
    if not polarized:
        with pytest.warns(DeprecationWarning, match="result.spectra"):
            assert result.spc == paths[0]


@pytest.mark.parametrize("existing_output", (False, True))
def test_spec_parser_keeps_exact_stream_snapshot(tmp_path, monkeypatch, existing_output):
    output = tmp_path / "Fe_SPEC.out" if existing_output else None
    if output is not None:
        output.write_text("# ibar: 99\n")
        assert SpecResult(None, None, tmp_path, output_file=output, task_name="BAND").potential_barrier == {"ibar": 99}
    result = SpecResult(None, None, tmp_path, output_file=output, task_name="BAND")
    parser = SpecOutputParser()
    header = "# ibar: 2\n# header: ž\n"
    body = (
        "lattice constant: 4.5\n"
        "real basis 1: 1.0 0.0\n"
        "stookes-vector of the photonfield\n"
        "  1.0 2.0 3.0 4.0 5.0 6.0  \n"
    )

    async def read_commons(stream, _result):
        assert await stream.readline() + await stream.readline() == header.encode()

    monkeypatch.setattr(parser, "read_commons", read_commons)

    async def parse():
        stream = asyncio.StreamReader()
        stream.feed_data((header + body).encode())
        stream.feed_eof()
        await parser.read_output(stream, result)

    asyncio.run(parse())
    assert result._get_file_content() == header + body
    assert result.output_lines == [line.rstrip() for line in body.splitlines()]
    assert result.potential_barrier == {"ibar": 2}
    assert result.lattice_constants == {"a": 4.5}
    np.testing.assert_allclose(result.basis_vectors["real"][0], [1, 0])
    np.testing.assert_allclose(result.spectral_data, [[1, 2, 3, 4, 5, 6]])


def test_spec_parser_does_not_infer_input_from_filesystem(tmp_path):
    """The parser only registers paths explicitly named in the output."""
    from ase2sprkkr.common.process_output_reader import AsyncioFileReader

    output = tmp_path / "sample.out"
    (tmp_path / "sample.inp").write_text("placeholder")
    output.write_bytes(
        b"SPRKKR VERSION 9.7 build\n"
        b"FILES:\n"
        b"\n"
        b"\n"
        b"# ibar: 2\n"
    )
    result = SpecResult(None, None, tmp_path, output_file=output, task_name="BAND")
    with AsyncioFileReader(output) as stream:
        asyncio.run(SpecOutputParser().read_output(stream, result))
    assert "input" not in result.files
    assert result.potential_barrier == {"ibar": 2}


