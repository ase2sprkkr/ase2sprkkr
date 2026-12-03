from types import SimpleNamespace, MethodType
from unittest.mock import Mock, call

import numpy as np
from ...sprkkr.sprkkr_atoms import SPRKKRAtoms

from ..uppasd import (
    DMFILE_FORMAT,
    JFILE_FORMAT,
    MOMFILE_FORMAT,
    POSFILE_FORMAT,
    write_mom_file,
    write_pos_file,
)
from ...result_files.definitions.jxc import JXCResultFile, Selector


def exchange_output(rows=None, selector=None, jij=True, selected_iqs=None):
    output = SimpleNamespace(
        it_labels={1: "Fe", 2: "Ni"},
        is_Jij=lambda: jij,
        filtered_data=Mock(return_value=rows),
        create_selector=Mock(return_value=selector),
        iq_selector=Mock(return_value=selected_iqs),
    )
    output.write_uppasd_file = MethodType(JXCResultFile.write_uppasd_file, output)
    return output


def exchange_data(row, *components):
    fields = [(name, int) for name in ("IT", "IQ", "JT", "JQ", "N1", "N2", "N3")]
    fields += [(name, float) for name in ("DRX", "DRY", "DRZ", "DR", *components)]
    return np.array([row], dtype=fields)


def make_atoms():
    atoms = SPRKKRAtoms(
        "FeNiFe", positions=[(0., .1, .2), (1., 1.1, 1.2), (2., 2.1, 2.2)],
        cell=np.eye(3), pbc=True, symmetry=False,
    )
    atoms.sites[0].atomic_type(0).moments = (0., 0., 2.5, 0., 0.)
    atoms.sites[1].atomic_type(0).moments = (0., 0., 1.5, 0., 0.)
    atoms.sites[2].site_type = atoms.sites[0].site_type
    return atoms


def test_uppasd_exports_through_cli_and_result_file(monkeypatch, tmp_path):
    from ase2sprkkr_cli.commands import uppasd
    from ...potentials.potentials import Potential
    from ...result_files import ResultFile

    atoms = make_atoms()
    selector = Selector(iq=[1, 3], it={1, 2})
    jxc = exchange_output(exchange_data(
        (1, 1, 1, 2, 3, 4, 5, .1, .2, .3, .75, 6.25, 0., 0., 0.),
        "JXX", "JYY", "JXY", "JYX"), selector=selector)
    dmi = exchange_output(exchange_data(
        (1, 2, 1, 3, 7, 8, 9, .25, .5, .75, 1.5, 2.5, 3.5, 4.5),
        "DX", "DY", "DZ"), jij=False)
    monkeypatch.setattr(Potential, "from_file", staticmethod(lambda _: SimpleNamespace(atoms=atoms)))
    monkeypatch.setattr(ResultFile, "from_file", staticmethod(
        lambda filename, **kwargs: {"jij.dat": jxc, "dij.dat": dmi}[filename]))
    args = SimpleNamespace(
        outfile=None, inpsd=None, pot_file="calc.pot", jxc_file="jij.dat",
        dmi_file="dij.dat", output_dir=str(tmp_path), no_write=True,
        plot=False, no_plot=False, separate_plots=False, axis="all",
        exchange_radius=4., coordinates="lattice", exclude=None, include=None,
        include_vacuum=False, font_size=14, quiet=True,
    )
    uppasd.run(args, {"debug": True})
    assert not list(tmp_path.iterdir())
    jxc.filtered_data.assert_not_called()
    dmi.filtered_data.assert_not_called()

    args.no_write = False
    args.exchange_radius = 7.5
    args.coordinates = "cartesian"
    args.exclude = ["Ni"]
    args.include = ["Fe"]
    args.include_vacuum = True
    uppasd.run(args, {"debug": True})
    assert jxc.create_selector.call_args_list == [
        call(iq=None, it=None, exclude_it=None, exclude_vc=True),
        call(iq=["Fe"], it=["Fe"], exclude_it=["Ni"], exclude_vc=False),
    ]
    expected = dict(selector=selector, iq=None, it=None, exclude_it=None,
                    exclude_vc=True, exchange_radius=7.5)
    jxc.filtered_data.assert_called_once_with(**expected)
    dmi.filtered_data.assert_called_once_with(**expected)
    assert (tmp_path / "jfile.dat").read_text() == JFILE_FORMAT.format(1, 2, .1, .2, .3, 6.25, .75)
    assert (tmp_path / "dmfile.dat").read_text() == DMFILE_FORMAT.format(2, 3, .25, .5, .75, 2.5, 3.5, 4.5, 1.5)
    assert {p.name for p in tmp_path.iterdir()} == {"jfile.dat", "dmfile.dat", "posfile.dat", "momfile.dat"}
    positions = POSFILE_FORMAT.format(1, 1, 0., .1, .2) + POSFILE_FORMAT.format(3, 1, 2., 2.1, 2.2)
    moments = MOMFILE_FORMAT.format(1, 1, 2.5, 0., 0., 1.) + MOMFILE_FORMAT.format(3, 1, 2.5, 0., 0., 1.)
    assert (tmp_path / "posfile.dat").read_text() == positions
    assert (tmp_path / "momfile.dat").read_text() == moments

    # The direct result-file API additionally exercises its default lattice
    # coordinates, separate directory argument, and unbounded radius.
    for output, name, content in (
        (jxc, "jfile.dat", JFILE_FORMAT.format(1, 2, 3, 4, 5, 6.25, .75)),
        (dmi, "dmfile.dat", DMFILE_FORMAT.format(2, 3, 7, 8, 9, 2.5, 3.5, 4.5, 1.5)),
    ):
        output.write_uppasd_file(name, directory=tmp_path, selector=selector)
        output.filtered_data.assert_called_with(**dict(expected, exchange_radius=None))
        assert (tmp_path / name).read_text() == content


    # Explicit selector-source overrides and direct writer return values.
    jxc.iq_selector.return_value = [1, 3]
    selector = Selector(iq=[1, 3], it={1})
    path = tmp_path / "posfile.dat"
    assert write_pos_file(atoms, path, selector=selector, jxc_ouput_file=jxc) is True
    jxc.iq_selector.assert_called_once_with(
        selector=selector, iq=None, it=None, exclude_it=None, exclude_vc=True)
    assert path.read_text() == positions
    selector = Selector(iq=..., it=...)
    jxc.create_selector.return_value = selector
    path = tmp_path / "momfile.dat"
    assert write_mom_file(atoms, path, selector=selector, jxc_ouput_file=jxc) is True
    jxc.create_selector.assert_called_with(
        selector=selector, iq=None, it=None, exclude_it=None, exclude_vc=True)
    assert path.read_text() == moments + MOMFILE_FORMAT.format(2, 1, 1.5, 0., 0., 1.)


def test_jxc_output_file_selector_excludes_vacuum_sites():
    atoms = SPRKKRAtoms("FeXNiFe", positions=np.arange(12).reshape(4, 3),
                        cell=np.eye(3), pbc=True, symmetry=False)

    jxc_output = JXCResultFile.from_atoms(atoms)
    assert jxc_output.it_labels == {1: "Fe_1", 2: "Vc", 3: "Ni", 4: "Fe_2"}
    selector = jxc_output.create_selector(it=[1, 2, 3, 4], exclude_it=set(), exclude_vc=True)
    assert selector.it == {1, 3, 4}
    assert jxc_output.iq_selector(selector=selector) == {1, 3, 4}
