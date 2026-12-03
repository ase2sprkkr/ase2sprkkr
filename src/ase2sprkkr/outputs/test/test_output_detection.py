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


@pytest.mark.parametrize(("content", "expected"), [
    *[(_banner(version=version) + b" TASK = SCF\n", True)
      for version in ("9.7", "10.0", "2026.1", "8.5.aug08")],
    *[(_banner() + suffix, True) for suffix in
      (b"", b" FILES:\n potential: Fe.pot\n", b" TASK = NONE\n FILES:\n")],
    (b"  *       KKR DOS VERSION 9.7      *\n", False),
    (b"  *       KKRBSF VERSION 9.7       *\n", False),
    (b"  *       ANOTHERKKRSCF VERSION    *\n", False),
    (b"  *       KKRSCF_SUFFIX VERSION    *\n", False),
    (b"", False),
    (_banner("KKRGEN") + b" Previous executable: KKRSCF\n" + _banner() + b" TASK = BSF\n", False),
    *[(_banner() + f" TASK = {task}\n".encode(), False) for task in ("BSF", "DOS", "JXC", "ARPES")],
    *[(_banner() + b" preceding native output\n" * 700 + f" TASK = {task}\n".encode(), task == "SCF")
      for task in ("SCF", "BSF")],
    (_banner() + b" TASK = BSF\n TASK = SCF\n", False),
    (b" " * 8192 + _banner() + b" TASK = SCF\n", False),
])
def test_scf_header_probe_distinguishes_native_tasks(tmp_path, content, expected):
    output = tmp_path / "calculation.out"
    output.write_bytes(content)
    assert looks_like_scf_output(output) is expected


def test_scf_header_probe_treats_unreadable_paths_as_non_matches(tmp_path):
    assert not looks_like_scf_output(tmp_path / "missing.out")
    assert not looks_like_scf_output(tmp_path)


@pytest.mark.parametrize("filename, expected, produced", [
    ("Al_SCF.out", True, "Al.pot_new_new"),
    ("Fe2Al_SCF.out", True, None),
    ("scf.out", True, "CoPt_mag001-bas.pot_new"),
    ("Fe_jxc.out", False, None),
])
def test_scf_header_probe_on_real_sprkkr_examples(filename, expected, produced):
    out = EXAMPLES / filename
    assert looks_like_scf_output(out) is expected
    if produced:
        assert looks_like_scf_output(out, out.parent / produced)
        assert not looks_like_scf_output(out, out.parent / "unrelated.pot_new")


@pytest.mark.parametrize("line, expected, matches", [
    (b"          pot-file  :  Al.pot_new_new\n", "Al.pot_new_new", True),
    (b"\tpot-file\t: Fe.pot_new\r\n", "Fe.pot_new", True),
    (b"pot-file : Fe.pot_new\n", "Fe.pot_new", True),
    (b"pot-file : Fe_other.pot_new\n", "Fe.pot_new", False),
    (b"pot-file : subdir/Fe.pot_new\n", "subdir/Fe.pot_new", True),
    (b"pot-file : subdir/Fe.pot_new\n", "Fe.pot_new", False),
])
def test_scf_header_probe_checks_produced_potential_not_input(tmp_path, line, expected, matches):
    output = tmp_path / "sample.out"
    output.write_bytes(_banner() + b"TASK = SCF\nFILES:\npotential : ( 4) original.pot\n"
                       b"parameters for SCF-cycle\n" + line)
    assert looks_like_scf_output(output)
    assert looks_like_scf_output(output, tmp_path / expected) is matches
    assert not looks_like_scf_output(output, tmp_path / "original.pot")


@pytest.mark.parametrize(("body", "scf"), [
    (b" TASK = SCF\n FILES:\n potential: Fe.pot\n", True),
    (b" TASK = DOS\n pot-file : Fe.pot_new\n", False),
    (b" pot-file : Fe.pot_new\n TASK = DOS\n", False),
    (b" TASK = SCF\n" + b" unrelated output text\n" * 13000 + b" pot-file : Fe.pot_new\n", True),
    (b" TASK = SCF\n pot-file : \n", True),
])
def test_scf_header_probe_requires_produced_potential_within_scan_limit(tmp_path, body, scf):
    output = tmp_path / "case.out"
    output.write_bytes(_banner() + body)
    assert looks_like_scf_output(output) is scf
    assert not looks_like_scf_output(output, tmp_path / "Fe.pot_new")


