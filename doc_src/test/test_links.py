"""Check local file links not resolved by Sphinx."""

from pathlib import Path
import re


DOCS = Path(__file__).resolve().parents[1]
ROOT = DOCS.parent


def test_local_rst_links():
    for path in DOCS.glob("*.rst"):
        for reference in re.findall(r"<((?:doc_src/)?[\w-]+\.rst)(?:#[\w-]+)?>", path.read_text(encoding="utf-8")):
            target = ROOT / reference if reference.startswith("doc_src/") else DOCS / reference
            assert target.is_file(), (path.name, reference)


def test_readme_links():
    for link in re.findall(r"\]\((doc_src/[^)]+)\)", (ROOT / "README.md").read_text(encoding="utf-8")):
        filename, _, anchor = link.partition("#")
        target = ROOT / filename
        assert target.is_file(), link
        if anchor:
            lines = target.read_text(encoding="utf-8").splitlines()
            headings = {
                line.lower().strip().replace(" ", "-")
                for index, line in enumerate(lines[:-1])
                if re.fullmatch(r"([=\-~])\1{2,}", lines[index + 1])
            }
            assert anchor in headings, (link, "missing heading anchor")
