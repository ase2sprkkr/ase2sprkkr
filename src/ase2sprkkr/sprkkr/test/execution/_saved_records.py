"""Explicit historical record fixtures for application-level recovery tests."""

from dataclasses import replace
from datetime import datetime, timezone


def save_snapshot(record, **fields):
    now = datetime.now(timezone.utc).isoformat()
    if "file_state" in fields and fields["file_state"].is_terminal:
        fields.setdefault("finished_at", now)
    return record.store._update(record, lambda current: replace(current, updated_at=now, **fields))
