"""The SCF prefilter must avoid parsing unrelated outputs."""

from pathlib import Path

import pytest

from ase2sprkkr.outputs import looks_like_scf_output


EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


def _banner(executable="KKRSCF", version="9.7"):
    return (
        b"**************************************************************\n"
        + f"  *       {executable}  VERSION  {version}     (C) H. Ebert    *\n".encode()
        + b"**************************************************************\n"
    )


@pytest.mark.parametrize("content,expected", [
    *[(_banner(version=v) + b" TASK = SCF\n", True)
      for v in ("9.7", "10.0", "2026.1", "8.5.aug08")],
    *[(banner, False) for banner in (
        b"  *       KKR DOS VERSION 9.7      *\n",
        b"  *       KKRBSF VERSION 9.7       *\n",
        b"  *       ANOTHERKKRSCF VERSION    *\n",
        b"  *       KKRSCF_SUFFIX VERSION    *\n", b"",
    )],
    (_banner("KKRGEN") + b" Previous executable: KKRSCF\n" + _banner() + b" TASK = BSF\n", False),
    *[(_banner() + f" TASK = {task}\n".encode(), False) for task in ("BSF", "DOS", "JXC", "ARPES")],
    *[(_banner() + b" preceding native output\n" * 700 + b" TASK       = " + task + b"   \n", expected)
      for task, expected in ((b"SCF", True), (b"BSF", False))],
    *[(_banner() + suffix, True) for suffix in (
        b"", b"  FILES:\n potential: Fe.pot\n", b"  TASK = NONE\n  FILES:\n",
    )],
    (_banner() + b" TASK = BSF\n TASK = SCF\n", False),
    (b" " * 8192 + _banner() + b" TASK = SCF\n", False),
])
def test_scf_header_probe(tmp_path, content, expected):
    output = tmp_path / "calculation.out"
    output.write_bytes(content)
    assert looks_like_scf_output(output) is expected


def test_scf_header_probe_treats_unreadable_paths_as_non_matches(tmp_path):
    assert not looks_like_scf_output(tmp_path / "missing.out")
    assert not looks_like_scf_output(tmp_path)


@pytest.mark.parametrize(("filename", "expected"), [
    ("Al_SCF.out", True),
    ("Fe2Al_SCF.out", True),
    ("scf.out", True),
    ("Fe_jxc.out", False),
])
def test_scf_header_probe_on_real_sprkkr_examples(filename, expected):
    assert looks_like_scf_output(EXAMPLES / filename) is expected


@pytest.mark.parametrize("task, line, expected, is_scf, matches", [
    ("SCF", " pot-file : Fe.pot_new", "Fe.pot_new", True, True),
    ("SCF", " pot-file : Fe_other.pot_new", "Fe.pot_new", True, False),
    ("SCF", " pot-file : subdir/Fe.pot_new", "subdir/Fe.pot_new", True, True),
    ("SCF", " pot-file : subdir/Fe.pot_new", "Fe.pot_new", True, False),
    ("SCF", "", "unavailable.pot_new", True, False),
    ("DOS", " pot-file : Fe.pot_new", "Fe.pot_new", False, False),
    ("SCF", " unrelated output text\n" * 13000 + " pot-file : Fe.pot_new", "Fe.pot_new", True, False),
    ("SCF", " pot-file : ", "Fe.pot_new", True, False),
    ("SCF", "          pot-file  :  Al.pot_new_new", "Al.pot_new_new", True, True),
    ("SCF", "\tpot-file\t: Fe.pot_new\r", "Fe.pot_new", True, True),
    ("SCF", "pot-file : Fe.pot_new", "Fe.pot_new", True, True),
])
def test_scf_header_probe_checks_produced_potential_not_input(tmp_path, task, line, expected, is_scf, matches):
    output = tmp_path / "calculation.out"
    output.write_bytes(_banner() + f" TASK = {task}\n FILES:\n potential: original.pot\n parameters for SCF-cycle\n{line}\n".encode())
    assert looks_like_scf_output(output) is is_scf
    assert looks_like_scf_output(output, tmp_path / expected) is matches
    assert not looks_like_scf_output(output, tmp_path / "unrelated.pot_new")


@pytest.mark.parametrize(("example", "produced"), [
    ("Al_SCF.out", "Al.pot_new_new"),
    ("scf.out", "CoPt_mag001-bas.pot_new"),
])
def test_scf_header_probe_matches_native_scf_pot_file(example, produced):
    out = EXAMPLES / example
    assert looks_like_scf_output(out, out.parent / produced)
    assert not looks_like_scf_output(out, out.parent / "unrelated.pot_new")
