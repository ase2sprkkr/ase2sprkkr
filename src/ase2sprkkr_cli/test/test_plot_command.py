import argparse
from functools import cache

import pytest

from ase2sprkkr_cli.commands import plot
from ase2sprkkr.result_files import ResultFile
from ase2sprkkr.result_files.definitions.sfn import SFNResultFile


@cache
def _parser():
    parser = argparse.ArgumentParser()
    plot.parser(parser)
    return parser


def parse_args(*arguments):
    parser = _parser()
    return parser, parser.parse_args(arguments)


def test_sfn_plot_modes_are_mutually_exclusive():
    with pytest.raises(SystemExit):
        parse_args("file.sfn", "--shape", "--radial")


def test_sfn_mode_flag_is_rejected_for_non_sfn(monkeypatch):
    class OtherOutput:
        pass

    monkeypatch.setattr(
        ResultFile,
        "from_file",
        staticmethod(lambda *args, **kwargs: OtherOutput()),
    )
    _, args = parse_args("file.dos", "--shape")

    for debug in (True, False):
        with pytest.raises(ValueError, match="only valid for SFN files"):
            plot.run(args, {"debug": debug})


def test_sfn_mode_cannot_be_set_through_generic_option():
    _, args = parse_args("file.sfn", "--mesh", "-S", "what=shape")

    with pytest.raises(ValueError, match="cannot be set using"):
        plot.run(args, {"debug": False})


@pytest.mark.parametrize(
    "sites, expected",
    [
        ("2", 1),
        ("2,4", slice(1, 4)),
    ],
)
def test_sfn_mode_flag_and_deferred_sites_are_passed_to_plot(monkeypatch, sites, expected):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(plt, "show", lambda: None)

    class FakeSFN(SFNResultFile):
        def __init__(self):
            object.__setattr__(self, "plot_kwargs", None)

        def plot(self, **kwargs):
            object.__setattr__(self, "plot_kwargs", kwargs)

    output = FakeSFN()
    monkeypatch.setattr(
        ResultFile,
        "from_file",
        staticmethod(lambda *args, **kwargs: output),
    )
    parser, args = parse_args("file.sfn", "--shape", "--sites", sites)
    if sites == "2":
        assert all(f"--{mode}" in parser.format_help() for mode in plot.SFN_PLOT_MODES)
        assert args.what == "shape"

    assert args.sites == sites  # The parser preserves text for deferred conversion.
    assert plot.run(args, {"debug": True}) is None
    assert output.plot_kwargs["what"] == "shape"
    assert output.plot_kwargs["sites"] == expected



@pytest.fixture
def window_titles(monkeypatch):
    """Provide GUI-style window titles even with older noninteractive backends."""
    import matplotlib.pyplot as plt

    fig = plt.figure()
    manager_type = type(fig.canvas.manager)
    plt.close(fig)
    monkeypatch.setattr(manager_type, "set_window_title",
                        lambda self, title: setattr(self, "_test_window_title", title))
    monkeypatch.setattr(manager_type, "get_window_title",
                        lambda self: getattr(self, "_test_window_title", f"Figure {self.num}"))


@pytest.mark.parametrize("paths, split, expected", [
    (["first.dos", "second.dos"], True, ["first.dos", "second.dos", "second.dos — SPIN UP"]),
    (["one/Fe.dos", "two/Fe.dos"], False, ["one/Fe.dos", "two/Fe.dos"]),
])
def test_plot_windows_identify_sources_and_show_together(monkeypatch, window_titles, paths, split, expected, tmp_path):
    import matplotlib.pyplot as plt
    from ase2sprkkr import result_files

    plt.close("all")
    rendered, shown, saved = [], [], []

    class DummyFile:
        def __init__(self, path):
            self.path = path

        def plot(self, *, filename=None, show=None, **kwargs):
            assert show is False
            if filename is not None:
                saved.append(filename)
            rendered.append(self.path)
            plt.figure()
            if split and self.path == paths[-1]:
                plt.figure().canvas.manager.set_window_title("SPIN UP")

    monkeypatch.setattr(result_files, "read_plottable_file", lambda path, **kwargs: DummyFile(path))
    monkeypatch.setattr(plt, "show", lambda: shown.append([
        plt.figure(number).canvas.manager.get_window_title() for number in plt.get_fignums()
    ]))
    try:
        _, args = parse_args(*paths)
        plot.run(args, {"debug": False})
        assert rendered == paths
        assert shown == [expected]
        if not split:
            plt.close("all")
            destination = str(tmp_path / "image.png")
            _, args = parse_args(paths[0], "-o", destination)
            plot.run(args, {"debug": False})
            assert saved == [destination]
            assert shown == [expected]
    finally:
        plt.close("all")

