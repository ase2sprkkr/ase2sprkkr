import asyncio

import numpy as np
import pytest

from ase2sprkkr.outputs import ResultLoader

from ase2sprkkr.outputs.readers.spec import SpecResult, SpecOutputParser, SpecOutputReader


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
        _ = result.spectrum


@pytest.mark.parametrize("existing_output", (False, True))
def test_spec_parser_keeps_exact_stream_snapshot(tmp_path, existing_output):
    output = tmp_path / "Fe_SPEC.out" if existing_output else None
    if output is not None:
        output.with_suffix(".inp").write_text("unrelated input")
        output.write_text("# ibar: 99\n")
        assert SpecResult(None, None, tmp_path, output_file=output, task_name="BAND").potential_barrier == {"ibar": 99}
    result = SpecResult(None, None, tmp_path, output_file=output, task_name="BAND")
    parser = SpecOutputParser()
    header = "# header: ž\nFILES:\n\n\n"
    body = """# ibar:  1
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

    async def parse():
        stream = asyncio.StreamReader()
        stream.feed_data((header + body).encode())
        stream.feed_eof()
        await parser.read_output(stream, result)

    asyncio.run(parse())
    if output is not None:
        output.unlink()
    assert "input" not in result.files
    assert result._get_file_content() == header + body
    assert result.output_lines == [line.rstrip() for line in body.splitlines()]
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
    assert result.spectrum is None and result.spleed_intensity is None

