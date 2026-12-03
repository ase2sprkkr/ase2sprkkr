"""Fast, non-authoritative probes of SPR-KKR output file headers."""

from __future__ import annotations

import os
import re
from pathlib import Path


# Only the program banner counts, not an incidental mention of KKRSCF
# elsewhere in a KKRGEN (DOS/BSF/...) output. Prefer the *first* banner.
_EXECUTABLE_BANNER = re.compile(
    rb"(?m)^[ \t]*\*[ \t]*(KKR[A-Z0-9_]+)[ \t]+VERSION\b",
    re.IGNORECASE,
)
NATIVE_TASK_LINE = re.compile(
    rb"^[ \t]*TASK[ \t]*=[ \t]*([A-Z][A-Z0-9_]*)[ \t]*\r?$",
    re.MULTILINE | re.IGNORECASE,
)
_FILES_LINE = re.compile(rb"^[ \t]*FILES:[ \t]*(?:\r?\n)?$", re.IGNORECASE)
# The SCF-cycle "pot-file:" entry names the produced potential; FILES/potential
# instead refers to the input POTFIL.
_SCF_POT_FILE = re.compile(rb"^[ \t]*pot-file[ \t]*:[ \t]*(.+?)[ \t]*(?:\r?\n)?$", re.IGNORECASE)
_HEADER_BYTES = 8192
_TASK_SEARCH_BYTES = 256 * 1024


def probe_scf_output(file: str | Path, *, find_potential=False):
    """Return SCF header recognition and the produced POTFIL, if requested.

    The first executable banner and native TASK identify the calculation.
    A companion requires the SCF-cycle pot-file, not FILES/potential.
    Scan at most 256 KiB; incomplete outputs may have no produced POTFIL.
    """
    path = Path(file)
    try:
        with path.open("rb") as stream:
            banner = _EXECUTABLE_BANNER.search(stream.read(_HEADER_BYTES))
            if banner is None or banner.group(1).upper() != b"KKRSCF":
                return False, None

            stream.seek(0)
            remaining = _TASK_SEARCH_BYTES
            recognized, produced = False, None
            while remaining > 0:
                line = stream.readline(min(remaining, 8192))
                if not line:
                    break
                remaining -= len(line)
                task = NATIVE_TASK_LINE.match(line)
                if task is not None:
                    value = task.group(1).upper()
                    if value != b"NONE":
                        if value != b"SCF":
                            return False, None
                        recognized = True
                if _FILES_LINE.match(line):
                    recognized = True
                if not find_potential:
                    if recognized:
                        break
                    continue

                found = _SCF_POT_FILE.match(line) if produced is None else None
                if found is not None:
                    name = os.fsdecode(found.group(1)).strip()
                    if not name:
                        continue
                    if len(name) >= 2 and name[0] == name[-1] and name[0] in ('"', "'"):
                        name = name[1:-1]
                    produced = (path.resolve().parent / name).resolve()
                if recognized and produced is not None:
                    break
            return True, produced
    except (OSError, ValueError):
        return False, None


def looks_like_scf_output(
    file: str | Path, potential_filename: str | Path | None = None,
) -> bool:
    """Quickly identify probable SCF outputs, optionally matching their POTFIL."""
    recognized, produced = probe_scf_output(file, find_potential=potential_filename is not None)
    if potential_filename is None:
        return recognized
    try:
        return produced is not None and produced == Path(potential_filename).resolve()
    except (OSError, ValueError):
        return False
