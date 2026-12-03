"""Guard the public documentation's introductory links and positioning."""

from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("path", ("doc_src/introduction.rst", "doc_src/README.rst", "README.md"))
def test_public_introduction_uses_clickable_links(path):
    text = (ROOT / path).read_text(encoding="utf-8")
    rst = path.endswith(".rst")
    if rst:
        assert "modern, comprehensive replacement" in text
    for name, url in (
        ("SPR-KKR", "https://sprkkr.org/"),
        ("XBAND", "https://sprkkr.org/xband/"),
        ("Atomic Simulation Environment (ASE)", "https://wiki.fysik.dtu.dk/ase/"),
    ):
        assert (f"`{name} <{url}>`_" if rst else f"[{name}]({url})") in text
