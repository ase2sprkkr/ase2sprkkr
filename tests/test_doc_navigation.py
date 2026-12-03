"""Static checks for the hand-maintained documentation navigation.

These tests need neither Sphinx nor native SPR-KKR binaries.
"""

from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "doc_src"
DOC_ROLE = re.compile(r":doc:`([^`]+)`")
REF_ROLE = re.compile(r":ref:`([^`]+)`")
LABEL = re.compile(r"^\.\. _([\w-]+):", re.MULTILINE)
LOCAL_RST = re.compile(r"<((?:doc_src/)?[\w-]+\.rst)(#[\w-]+)?>")
README_LINK = re.compile(r"\]\((doc_src/[^)]+)\)")
SPECIAL_REFS = {"genindex", "modindex", "search"}


def _target(value):
    return value.split("<")[-1].removesuffix(">").strip()


def test_rst_pages_and_cross_references_exist():
    pages = {path: path.read_text(encoding="utf-8") for path in DOCS.glob("*.rst")}
    names = {path.stem for path in pages}
    labels = {label for source in pages.values() for label in LABEL.findall(source)}
    for path, source in pages.items():
        for reference in DOC_ROLE.findall(source):
            target = _target(reference).removesuffix(".rst")
            assert target in names, (path.name, "missing document", target)
        for reference in REF_ROLE.findall(source):
            target = _target(reference)
            assert target in labels or target in SPECIAL_REFS, (
                path.name, "missing reference", target
            )
        for reference, _fragment in LOCAL_RST.findall(source):
            target = ROOT / reference if reference.startswith("doc_src/") else DOCS / reference
            assert target.is_file(), (path.name, "missing local link", reference)
        lines = source.splitlines()
        for index, line in enumerate(lines[1:], 1):
            if re.fullmatch(r"([=~-])\1{2,}", line) and lines[index - 1].strip():
                assert len(line) >= len(lines[index - 1]), (
                    path.name, index + 1, lines[index - 1]
                )


def test_readme_file_links_and_anchors():
    source = (ROOT / "README.md").read_text(encoding="utf-8")
    for link in README_LINK.findall(source):
        filename, _, anchor = link.partition("#")
        target = ROOT / filename
        assert target.is_file(), link
        if anchor:
            lines = target.read_text(encoding="utf-8").splitlines()
            headings = (
                line.lower().strip().replace(" ", "-")
                for index, line in enumerate(lines[:-1])
                if re.fullmatch(r"-{3,}", lines[index + 1])
            )
            assert anchor in headings, (link, "missing heading anchor")
