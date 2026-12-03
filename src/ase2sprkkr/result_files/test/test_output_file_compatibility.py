import re
from pathlib import Path


def test_canonical_result_file_api_does_not_use_legacy_names():
    package_root = Path(__file__).resolve().parents[2]
    allowed = {
        package_root / "__init__.py",
        package_root / "result_files" / "output_files.py",
    }
    failures = []
    for path in package_root.rglob("*.py"):
        # Compatibility tests intentionally exercise deprecated aliases.
        # Enforce the canonical API in production code, not test fixtures.
        if path in allowed or "test" in path.relative_to(package_root).parts:
            continue
        text = path.read_text()
        if "ase2sprkkr.output_files." in text:
            failures.append((path, "ase2sprkkr.output_files"))
        if re.search(
            r"from\s+[.\w]*output_files(?:\s+import|\.)", text
        ):
            failures.append((path, "legacy output_files import"))
        if re.search(r"\bOutputFile\b", text):
            failures.append((path, "OutputFile"))
    assert not failures, failures
