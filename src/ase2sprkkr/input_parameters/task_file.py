"""SPR-KKR task file templates and descriptive result metadata."""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Callable, Optional, Union

_FileTemplate = Union[str, os.PathLike, Callable]


@dataclass(frozen=True)
class TaskFile:
    """One task file declaration, or its resolved path with retained metadata.

    The task registry resolves templates and callbacks against InputParameters.
    ``type`` identifies a scientific result format; ``info`` describes
    the file's contents or purpose in this task.
    ``kind`` is a filesystem contract: a directory is never inferred from a suffix.
    ``collect=False`` retains producer-side write reservations and preflight cleanup
    but excludes the file from file collection and transfer.
    A pathname may be a template or callback; a callback returning None means
    the file is not declared for that parameter set.  An optional declared
    file may be absent even after successful execution.
    """

    pathname: _FileTemplate
    type: Optional[str] = None
    info: Optional[str] = None
    optional: bool = False
    kind: str = "file"
    collect: bool = True
    write: bool = False  # An input may be modified locally by preprocessing.
    scientific: bool = False  # Resolved output belongs to the task's scientific results.
    result_name: Optional[str] = None  # Public scientific accessor; defaults to basename.

    def __post_init__(self):
        path = self.pathname
        if not callable(path):
            path = os.fspath(path)
            if not isinstance(path, str):
                raise TypeError("TaskFile pathname must be a string")
            if not path:
                raise ValueError("TaskFile pathname must not be empty")
            object.__setattr__(self, "pathname", path)
        if self.type is not None:
            object.__setattr__(self, "type", str(self.type))
        if self.info is not None and not isinstance(self.info, str):
            raise TypeError("TaskFile info must be a string or None")
        if type(self.optional) is not bool:
            raise TypeError("TaskFile optional must be a bool")

    def __str__(self):
        return str(self.pathname)


def as_file_spec(value):
    """Project a resolved task declaration onto KKRunner's execution contract."""
    if not isinstance(value, TaskFile):
        return value

    from kkrunner import FileSpec

    return FileSpec(
        value.pathname, optional=value.optional, kind=value.kind,
        collect=value.collect, write=value.write,
    )
