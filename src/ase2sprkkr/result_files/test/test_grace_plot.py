"""Matplotlib rendering of Grace projects, including real SPR-KKR XAS files."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from ase2sprkkr.result_files import GraceFile, read_agr
from ase2sprkkr.result_files.grace_plot import grace_text


def test_grace_text_formatting():
    assert grace_text(r"L\s2,3\N-XAS") == "L$_{2,3}$-XAS"
    assert grace_text(r"\xD\xm\f{}") == "Δμ"


@pytest.mark.parametrize("filename", ["xas_Cu_L23_x.agr", "xas_Cu_L23_sumrule.agr"])
def test_real_xas_plot_preserves_panels(tmp_path, filename):
    from pathlib import Path

    source = Path(__file__).with_name(filename)
    output = tmp_path / (source.stem + ".png")
    document = read_agr(source)
    assert set(document.datasets) == {"G0.S0", "G1.S0"}
    assert "Cu" in document.graphs[1].title
    for values in document.data.values():
        assert values.ndim == 2 and values.shape[1] == 2
        assert len(values) > 10 and np.isfinite(values).all()
    fig = document.plot(filename=output, dpi=75)
    try:
        assert output.stat().st_size > 0
        assert len(fig.axes) == 2
        assert all(len(axis.lines) == 1 for axis in fig.axes)
        assert fig.axes[0].get_xlabel() == "energy (eV)"
        assert fig.axes[0].get_position().bounds[1] == pytest.approx(0.15)
        assert fig.axes[1].get_position().bounds[1] == pytest.approx(0.50)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("kind,values", [
    ("xy", "0 1"),
    ("xydx", "0 1 .2"),
    ("xydy", "0 1 .2"),
    ("xydxdx", "0 1 .2 .3"),
    ("xydydy", "0 1 .2 .3"),
    ("xydxdy", "0 1 .2 .3"),
    ("xydxdxdydy", "0 1 .2 .3 .4 .5"),
    ("xyz", "0 1 3"),
    ("xycolor", "0 1 3"),
    ("xysize", "0 1 15"),
    ("xyvmap", "0 1 2 3"),
    ("bar", "0 1"),
    ("bardy", "0 1 .2"),
    ("bardydy", "0 1 .2 .3"),
])
def test_dataset_plot_types(kind, values):
    document = GraceFile.from_string(f"@target G0.S0\n@type {kind}\n{values}\n&\n")
    dataset = document.datasets["G0.S0"]
    assert dataset.type == kind and dataset.data.shape == (1, len(values.split()))
    np.testing.assert_allclose(dataset.data[0], list(map(float, values.split())))
    fig, ax = plt.subplots()
    try:
        assert dataset.plot(ax) is not None
    finally:
        plt.close(fig)


def test_plot_dataset_filter_and_errors(tmp_path, monkeypatch, capsys):
    import argparse
    from ase2sprkkr_cli.commands import plot
    from ase2sprkkr import result_files

    source = tmp_path / "spectrum.agr"
    source.write_text(
        '@target G0.S0\n@type xy\n0 1\n&\n'
        '@target G0.S1\n@type xy\n0 2\n&\n'
        '@target G1.S0\n@type xy\n0 3\n&\n'
    )
    from ase2sprkkr.outputs.task_result import TaskResult
    result = TaskResult(None, None, tmp_path)
    option = result.files.add_file("spectrum", source.name, "jxc")
    assert option.file_type == "agr" and option.display_name == "Grace plot (AGR)"
    assert "plot" in option.actions()
    document = option.parsed_file()
    assert isinstance(document, GraceFile)
    assert set(document.datasets) == {"G0.S0", "G0.S1", "G1.S0"}
    monkeypatch.setattr(result_files, "read_plottable_file", lambda *a, **kw: document)
    parser = argparse.ArgumentParser()
    plot.parser(parser)
    def run(*args):
        return plot.run(parser.parse_args([str(source), *args]), {"debug": False})

    assert run("-V") is None
    assert "G0.S0" in capsys.readouterr().out
    figures = []
    original = GraceFile.plot

    def capture(self, *args, **kwargs):
        fig = original(self, *args, **kwargs)
        figures.append(fig)
        return fig

    monkeypatch.setattr(GraceFile, "plot", capture)
    assert run("--value", "g0.s1", "-o", str(tmp_path / "one.png")) is None
    assert len(figures) == 1
    fig = figures[0]
    try:
        assert len(fig.axes) == 1
        assert len(fig.axes[0].lines) == 1
        assert fig.axes[0].lines[0].get_ydata()[0] == 2
        assert (tmp_path / "one.png").exists()
    finally:
        plt.close(fig)
    with pytest.raises(ValueError, match="Unknown Grace dataset"):
        run("-v", "G6.S9", "-o", str(tmp_path / "bad.png"))
    fig, ax = plt.subplots()
    try:
        with pytest.raises(ValueError, match="one selected Grace graph"):
            option.plot(axis=ax)
    finally:
        plt.close(fig)
