from io import StringIO
import os
import sys
from types import ModuleType

import numpy as np
import pytest
from ase.build import bulk

from ..definitions.sfn import SFNResultFile, definition
from .. import ResultFile
from ...potentials.potentials import Potential
from ...sprkkr.calculator import SPRKKR
from ...common.warnings import DataValidityError


SFN = """    2    1    3
    1    3
    3
  1.00000000000000E-01  1.00000000000000E-02  2.00000000000000E-01  1.00000000000000E-02
  3.00000000000000E-01  1.00000000000000E-02
    2
    1
  1.00000000000000E+00  2.00000000000000E+00  3.00000000000000E+00
    5
  4.00000000000000E+00  5.00000000000000E+00  6.00000000000000E+00
    2    2
    1    1
  4.00000000000000E-01  2.00000000000000E-02  5.00000000000000E-01  2.00000000000000E-02
    1
    9
  7.00000000000000E+00  8.00000000000000E+00
IM RMTRED0_M(IM) RMTFILL_M(IM) VOL_M(IM)
         1  3.00000000000000000E-01  2.00000000000000000E+00  1.00000000000000000E+01
NFACE_M(IM)
         1
IFC NVERT_FCM(IFC,IM)
         1         3
  0.00000000000000000E+00  0.00000000000000000E+00  0.00000000000000000E+00
  1.00000000000000000E+00  0.00000000000000000E+00  0.00000000000000000E+00
  0.00000000000000000E+00  1.00000000000000000E+00  0.00000000000000000E+00
ACOEF_FM
  1.00000000000000000E+00  0.00000000000000000E+00  0.00000000000000000E+00  0.00000000000000000E+00
IM RMTRED0_M(IM) RMTFILL_M(IM) VOL_M(IM)
         2  5.00000000000000000E-01  3.00000000000000000E+00  2.00000000000000000E+01
NFACE_M(IM)
         1
IFC NVERT_FCM(IFC,IM)
         1         2
  0.00000000000000000E+00  0.00000000000000000E+00  1.00000000000000000E+00
  0.00000000000000000E+00  1.00000000000000000E+00  1.00000000000000000E+00
ACOEF_FM
  0.00000000000000000E+00  0.00000000000000000E+00  1.00000000000000000E+00 -1.00000000000000000E+00"""


def synthetic_potential():
    return Potential.from_atoms(bulk("Fe", "bcc", a=2.0))


@pytest.fixture(scope="module")
def parsed_sfn():
    """Read-only SFN model shared by grammar and plotting checks."""
    potential = synthetic_potential()
    result = SFNResultFile(definition=definition)
    result.read_from_file(StringIO(SFN), potential=potential)
    assert result.potential is potential
    assert result.alat == pytest.approx(2.0)
    return result


def test_sfn_grammar_and_generated_mesh_view(parsed_sfn):
    output = parsed_sfn

    assert output.nm == 2
    assert output.NL() == 3
    assert len(output.RADIAL_MESHES) == 2
    assert len(output.VORONOI_MESHES) == 2

    first = output.meshes[0]
    assert first.idx == 1
    assert first.npan == 1
    assert first.nr == 3
    assert first.nsfn == 2
    assert first.nface == 1
    np.testing.assert_array_equal(first.jrcut, [3])
    np.testing.assert_allclose(first.rmesh, [0.2, 0.4, 0.6])
    np.testing.assert_allclose(first.drmesh, [0.02, 0.02, 0.02])
    np.testing.assert_array_equal(first.sfn_lm, [1, 5])
    np.testing.assert_allclose(first.sfn, [[1, 2, 3], [4, 5, 6]])
    assert first.rmt == pytest.approx(0.6)
    assert first.faces[0].NVERT() == 3
    assert first.faces[0].VERTICES().shape == (3, 3)

    second = output.mesh_for_idx(2)
    assert second is not None
    assert second.sfn.shape == (1, 2)
    assert output.mesh_for_idx(3) is None


@pytest.mark.parametrize("short_header", [False, True])
def test_sfn_write_roundtrip(tmp_path, parsed_sfn, short_header):
    filename = tmp_path / "roundtrip.sfn"
    if short_header:
        filename.write_text(SFN.replace("    2    1    3", "    2    1", 1))
        output = ResultFile.from_file(filename, unknown=False)
        np.testing.assert_array_equal(output.HEADER(), [2, 1])
        assert output.NL() == 0
    else:
        output = parsed_sfn
    assert len(output.RADIAL_MESHES) == len(output.VORONOI_MESHES) == 2
    output.save_to_file(filename, validate=True)
    if short_header:
        assert filename.read_text().splitlines()[0] == "    2    1"
    reparsed = ResultFile.from_file(filename, unknown=False)
    assert isinstance(reparsed, SFNResultFile)
    assert reparsed.NM() == output.NM() == 2
    assert reparsed.NL() == (0 if short_header else 3)
    assert repr(reparsed) == "SFNResultFile(nm=2, alat=unknown)"
    with pytest.raises(ValueError, match="potential is required"):
        reparsed.plot_cell(mesh=0, show=False)
    for original, copy in zip(output.meshes, reparsed.meshes):
        np.testing.assert_array_equal(copy.jrcut, original.jrcut)
        np.testing.assert_allclose(copy.radial_mesh, original.radial_mesh)
        np.testing.assert_array_equal(copy.sfn_lm, original.sfn_lm)
        np.testing.assert_allclose(copy.sfn, original.sfn)
        np.testing.assert_allclose(
            copy.faces[0].VERTICES(), original.faces[0].VERTICES()
        )


@pytest.mark.slow
@pytest.mark.skipif(
    os.environ.get("DO_NOT_RUN_SPRKKR", "") != "",
    reason="The test requires a working SPR-KKR executable",
)
def test_written_sfn_is_accepted_by_sprkkr(tmp_path):
    """SPR-KKR can reuse an SFN file serialized by this implementation."""

    options = {
        "NL": 3,
        "NE": 5,
        "NKTAB": 5,
        "NITER": 1,
        "FULLPOT": True,
        "MODE": "SREL",
    }
    first = SPRKKR(atoms=bulk("Al", "fcc", a=4.0)).calculate(
        directory=tmp_path,
        mpi=False,
        options=options,
        empty_spheres=False,
        print_output=False,
    )
    assert first.sfn_generated is True

    second_directory = tmp_path / "reuse"
    second_directory.mkdir()
    rewritten = second_directory / "rewritten.sfn"
    first.sfn.save_to_file(rewritten, validate=True)

    second = SPRKKR(potential=first.potential_filename).calculate(
        directory=second_directory,
        mpi=False,
        options={**options, "SFNFIL": rewritten.name},
        empty_spheres=False,
        print_output=False,
    )

    assert second.sfn_generated is False
    assert second.sfn_filename == str(rewritten)
    assert len(second.iterations) == 1


@pytest.mark.parametrize("with_voronoi", [False, True])
def test_sfn_legacy_format(tmp_path, parsed_sfn, with_voronoi):
    """Old Fortran D records and a complete or absent Voronoi block."""
    radial, geometry = SFN.split("\nIM RMTRED0_M(IM)", 1)
    records = radial.splitlines()
    records[0] = "    2    0"
    for index, line in enumerate(records[1:], 1):
        if "E" in line:
            records[index] = "".join(
                f"{float(number):20.12E}".replace("E", "D")
                for number in line.split()
            )
    records[1:1] = ["  0.100000000000D+01"] * 2
    text = "\n".join(records)
    if with_voronoi:
        text += "\nIM RMTRED0_M(IM)" + geometry

    path = tmp_path / "legacy.sfn"
    path.write_text(text)
    result = ResultFile.from_file(path, unknown=False, potential=parsed_sfn.potential)
    assert result.IFMTSFN() == result.NL() == 0
    np.testing.assert_array_equal(result.LEGACY_MESH_VALUES(), [1, 1])
    assert len(result.VORONOI_MESHES) == (2 if with_voronoi else 0)
    for mesh, expected in zip(result.meshes, parsed_sfn.meshes):
        assert mesh.idx == expected.idx
        np.testing.assert_allclose(mesh.radial_mesh, expected.radial_mesh)
        np.testing.assert_allclose(mesh.sfn, expected.sfn)
        assert (mesh.voronoi is not None) == with_voronoi
    if not with_voronoi:
        assert result.meshes[0].faces == ()
        with pytest.raises(ValueError, match="no Voronoi geometry"):
            result.plot_mesh(show=False)

    # Include the three-digit exponent case in the same legacy write/read.
    result.meshes[0].radial.SHAPE_FUNCTIONS[0].VALUES.set(
        np.array([1.0, -1.23e-100, 1e100])
    )
    result.save_to_file(path, validate=True)
    text = path.read_text()
    lines = text.splitlines()
    assert lines[0] == "    2    0"
    assert len(lines[1]) == len(lines[2]) == 20
    assert "D" in lines[1]
    assert len(lines[5]) == 80 and "D" in lines[5]
    assert "  0.100000000000D+01 -0.123000000000D-99  0.100000000000+101" in text
    reread = ResultFile.from_file(path, unknown=False)
    assert len(reread.VORONOI_MESHES) == len(result.VORONOI_MESHES)
    np.testing.assert_allclose(reread.meshes[1].sfn, result.meshes[1].sfn)
    np.testing.assert_allclose(
        reread.meshes[0].sfn[0], [1.0, -1.23e-100, 1e100], atol=0
    )


def test_sfn_dependent_array_lengths_are_validated():
    output = definition.read_from_string(SFN)

    invalid_values = (
        (output.RADIAL_MESHES[0].RMESH, np.ones((2, 2))),
        (output.RADIAL_MESHES[0].SHAPE_FUNCTIONS[0].VALUES, np.ones(2)),
        (output.VORONOI_MESHES[0].FACES[0].VERTICES, np.ones((2, 3))),
    )
    for option, value in invalid_values:
        with pytest.raises(DataValidityError, match=r"expected \(3[,)]"):
            option.set(value)


def test_sfn_shape_reconstruction_and_plot_dispatch(tmp_path, parsed_sfn):
    import matplotlib.pyplot as plt

    output = parsed_sfn
    mesh = output.meshes[0]

    linear, grid = mesh.to_2d_grid(n=21)
    assert linear.shape == (21,)
    assert grid.shape == (21, 21)
    np.testing.assert_allclose(grid[10, 10], 1 / np.sqrt(4 * np.pi))
    np.testing.assert_allclose(mesh.panel_boundaries, [0.6])

    figure = plt.figure()
    mesh_axis = figure.add_subplot(131, projection="3d")
    shape_axis = figure.add_subplot(132)
    radial_axis = figure.add_subplot(133)
    assert mesh.plot(what="mesh", axis=mesh_axis) is mesh_axis
    assert mesh.plot(
        what="slice", axis=shape_axis, plane="xy", n=21, colorbar=False
    ) is shape_axis
    assert mesh.plot(what="radial", axis=radial_axis) is radial_axis
    assert mesh_axis.collections
    assert shape_axis.collections
    assert len(radial_axis.lines) >= mesh.nsfn
    plt.close(figure)

    figure = output.plot(
        what="slice",
        mesh=0,
        plane="xy",
        n=21,
        colorbar=False,
        show=False,
    )
    assert len(figure.axes) == 1
    plt.close(figure)

    output.plot_slice(
        separate_plots=True,
        filename=tmp_path / "shape.png",
        plane="xy",
        n=21,
        colorbar=False,
        show=False,
    )
    assert (tmp_path / "shape_IM1.png").is_file()
    assert (tmp_path / "shape_IM2.png").is_file()


def test_sfn_cell_isosurface_and_periodic_plots(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    path = tmp_path / "Fe_SCF.sfn"
    path.write_text(SFN)
    potential = Potential.from_atoms(bulk("Fe"))
    output = ResultFile.from_file(
        path, try_only="sfn", potential=potential
    )

    assert output.potential is potential
    assert output.alat == pytest.approx(2.87)
    figure = output.plot_cell(mesh=0, show=False)
    axis = figure.axes[0]
    assert len(axis.lines) == 12
    assert axis.collections
    plt.close(figure)

    colors = output._periodic_mesh_colors(
        {1: None, 2: None, 3: None, 4: None}, None
    )
    assert len({tuple(color) for color in colors.values()}) == 4
    assert output._periodic_mesh_colors({1: None}, "red") == {1: "red"}

    figure = output.plot_periodic(mesh=0, show=False)
    axis = figure.axes[0]
    assert len(axis.lines) == 12
    assert axis.collections
    assert [text.get_text() for text in axis.get_legend().texts] == ["IMQ 1: Fe"]
    plt.close(figure)

    measure = ModuleType("skimage.measure")
    requested_levels = []

    def marching_cubes(values, level, spacing):
        requested_levels.append(level)
        vertices = np.asarray(
            ((1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2)),
            dtype=float,
        )
        vertices *= spacing
        faces = np.asarray(
            ((0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)),
            dtype=int,
        )
        return vertices, faces, None, None

    measure.marching_cubes = marching_cubes
    skimage = ModuleType("skimage")
    skimage.__path__ = []
    skimage.measure = measure
    monkeypatch.setitem(sys.modules, "skimage", skimage)
    monkeypatch.setitem(sys.modules, "skimage.measure", measure)

    figure = output.plot_shape(mesh=0, n=9, show=False)
    axis = figure.axes[0]
    assert len(axis.lines) == 12
    assert requested_levels == [pytest.approx(0.5)]
    assert len(axis.collections) >= 3  # isosurface, mesh edges, and atoms
    plt.close(figure)

    atoms, _, meshes, cell, inverse_cell = output._cell_context(
        (output.meshes[0],), True
    )
    assert len(atoms) > 1
    mesh_indices = np.resize(np.asarray((1, 2)), len(atoms))
    monkeypatch.setattr(
        output,
        "_cell_context",
        lambda selected, conventional: (
            atoms,
            mesh_indices,
            meshes,
            cell,
            inverse_cell,
        ),
    )
    figure = output.plot_periodic(mesh=0, show=False)
    axis = figure.axes[0]
    axis.clear()
    # The same 3D axes must also accept mixed polygon vertex counts.
    triangle = np.asarray(((0, 0, 0), (1, 0, 0), (0, 1, 0)))
    quadrilateral = np.asarray(
        ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    )

    SFNResultFile._draw_polygon_edges(
        axis, (triangle, quadrilateral), "black", 0.8
    )

    assert len(axis.collections) == 2
    plt.close(figure)
