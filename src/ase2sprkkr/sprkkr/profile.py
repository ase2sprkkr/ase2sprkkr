"""Machine-specific SPR-KKR execution profiles.

A runtime profile is deliberately separate from the mutable user configuration:
configuration profiles are resolved once into this small immutable value before
a calculation is prepared.
"""

from __future__ import annotations

import os
import shlex
from dataclasses import dataclass, replace
from typing import Any

from ..configuration import config, ExecutionProfile
from kkrunner import ExecutionSpec
from kkrunner.backends.config import BackendConfig
from kkrunner.files import FileMapping
from kkrunner.targets import LocalTarget, SshTarget
from kkrunner.execution import MpiSpec
from ..profiles import ASEProfile, LegacyProfile, ase_command_profile_values
from ..input_parameters.task_file import as_file_spec


@dataclass(frozen=True)
class LaunchParameters:
    """Profile-level parameters controlling how calculations are launched."""

    executable_dir: Any = False
    executable_suffix: Any = ""
    mpi: Any = "auto"
    local_root: Any = None
    remote_root: Any = None
    input_sync: str = "changed"
    output_sync: str = "changed"
    mpi_warning: bool = True
    shared_filesystem: bool = False


@dataclass(frozen=True)
class SPRKKRProfile:
    """Describe how and where SPR-KKR executables are invoked.

    The public/runtime profile stays flat for configuration ergonomics. Code
    that creates execution objects splits it into :attr:`target`, :attr:`backend_config`, and
    per-run staging and MPI options internally.
    """

    executable_dir: Any = False
    executable_suffix: Any = ""
    mpi: Any = "auto"
    executor: str = "local"
    backend: str | None = None
    host: Any = None
    local_root: Any = None
    remote_root: Any = None
    ssh_options: Any = ()
    remote_command: Any = ()
    remote_python: Any = ("python3",)
    input_sync: str = "changed"
    output_sync: str = "changed"
    psij_backend: Any = None
    psij_url: Any = None
    mpi_warning: bool = True
    ssh_zstd: bool = False
    filesystem_id: str | None = None
    shared_filesystem: bool = False
    # Provenance of the selected named configuration; not part of backend identity.
    name: str | None = None
    # Per-run option, deliberately not part of the pooled endpoint identity.
    detached: bool = False

    @property
    def target(self):
        """Client connection, independent of the selected execution backend."""
        if self.executor == "ssh" or (self.executor == "psij" and self.host):
            if not self.host:
                raise ValueError("SSH execution profile requires 'host'")
            python_command = self.remote_python
            # The obsolete kkrunner remote CLI is replaced by Python RPC.
            if self.remote_command and self.remote_command != ("kkrunner", "remote"):
                raise ValueError(
                    "remote_command is no longer supported by KKRunner; "
                    "configure remote_python with the remote Python interpreter instead"
                )
            return SshTarget(
                host=self.host,
                options=self.ssh_options,
                compression="zstd" if self.ssh_zstd else "auto",
                python_command=python_command,
            )
        if self.executor in ("local", "psij"):
            return LocalTarget()
        raise ValueError(f"Unknown execution location {self.executor!r}")

    @property
    def backend_config(self):
        """Backend identity is separate from the client transport and staging."""
        name = self.backend or (
            "psij" if self.executor == "psij" else
            "kkrunner" if self.executor == "ssh" else "direct"
        )
        if name not in ("direct", "kkrunner", "psij"):
            raise ValueError(f"Unknown KKRunner backend {name!r}")
        options = (
            {"executor_name": self.psij_backend or "slurm", "url": self.psij_url}
            if name == "psij" else {}
        )
        return BackendConfig(name, options)

    @property
    def launch_parameters(self):
        return LaunchParameters(
            executable_dir=self.executable_dir,
            executable_suffix=self.executable_suffix,
            mpi=self.mpi,
            local_root=self.local_root,
            remote_root=self.remote_root,
            input_sync=self.input_sync,
            output_sync=self.output_sync,
            mpi_warning=self.mpi_warning,
            shared_filesystem=self.shared_filesystem,
        )

    def with_overrides(self, **overrides):
        allowed = {"mpi", "executable_dir", "executable_suffix"}
        unknown = set(overrides) - allowed
        if unknown:
            names = ", ".join(sorted(unknown))
            raise TypeError(f"Unknown SPR-KKR profile override(s): {names}")

        if "mpi" in overrides and overrides["mpi"] is not None:
            overrides["mpi"] = _normalize_mpi(overrides["mpi"])
        changes = {
            name: value
            for name, value in overrides.items()
            if value is not None and value != getattr(self, name)
        }
        return replace(self, **changes) if changes else self

    def create_execution(
        self,
        executable,
        input_file,
        output_file,
        directory,
        *,
        error_file=None,
        input_files=(),
        output_files=(),
        cache_files=(),
        mpi_supported=False,
        gdb=False,
    ):
        """Create the concrete execution specification for one run."""
        executable += self.executable_suffix or ""
        if self.executable_dir:
            executable = os.path.join(self.executable_dir, executable)

        mpi = MpiSpec.from_value(self.mpi) if mpi_supported else MpiSpec()
        if mpi_supported:
            mpi = replace(mpi, warning=self.mpi_warning)
        mapping = FileMapping(
            local_root=self.local_root,
            remote_root=self.remote_root,
            filesystem_id=self.filesystem_id,
            shared_filesystem=self.shared_filesystem,
        )
        argv = [executable]
        mpi_argv = None
        input_file = as_file_spec(input_file)
        stdin = input_file

        if mpi.requested:
            input_name = os.fspath(input_file) if isinstance(input_file, (str, os.PathLike)) else input_file.name
            # Keep paths inside the calculation directory target-independent;
            # remote staging preserves their relative names. Never discard an
            # input subdirectory merely because the caller passed a Path.
            if os.path.isabs(input_name):
                relative = os.path.relpath(input_name, directory)
                if (relative != os.pardir and not relative.startswith(os.pardir + os.sep)
                        or len(input_name) > 80):
                    input_name = relative
            mpi_argv = [executable + "MPI", input_name]
            if gdb:
                # Let the executor prepend whichever MPI launcher it uses.
                # Each rank gets its own interactive GDB terminal.
                mpi_argv = ["xterm", "-e", "gdb", "--args", *mpi_argv]

        if gdb:
            # This is also the serial command used by ``mpi='auto'`` when MPI
            # autodetection falls back to non-MPI execution.
            stdin = None
            input_name = os.fspath(input_file) if isinstance(input_file, (str, os.PathLike)) else input_file.name
            print(f"run <{input_name}")
            argv = ["gdb", executable]

        return ExecutionSpec.from_declarations(
            argv=tuple(argv),
            input_file=input_file,
            output_file=output_file,
            error_file=error_file,
            directory=directory,
            stdin=stdin,
            input_files=tuple(map(as_file_spec, input_files)),
            output_files=tuple(map(as_file_spec, output_files)),
            cache_files=tuple(map(as_file_spec, cache_files)),
            mpi_argv=None if mpi_argv is None else tuple(mpi_argv),
            mpi=mpi,
            mapping=mapping,
            input_sync=self.input_sync,
            output_sync=self.output_sync,
            mpi_uses_stdin=False if mpi_argv is not None else True,
        )


def _shell_argv(value):
    if value is None:
        return ()
    if isinstance(value, str):
        return tuple(shlex.split(value))
    return tuple(value)


def _normalize_mpi(value):
    if isinstance(value, MpiSpec):
        return value
    if isinstance(value, str):
        return value if value == "auto" else _shell_argv(value)
    if value is None or isinstance(value, (bool, int)):
        return value
    try:
        return tuple(value)
    except TypeError:
        return value


def profile_from_ase_command(command):
    return SPRKKRProfile(**ase_command_profile_values(command))


def _configured_profile(profile, configuration):
    resolved_name = None
    if profile is None or isinstance(profile, str):
        # Resolve the name before converting the configuration to an immutable
        # runtime snapshot. Otherwise the selected profile identity is lost.
        resolved_name = configuration.profiles.resolve_name(profile)
        profile = (
            None if resolved_name is None
            else configuration.profiles[resolved_name]
        )

    if profile is None:
        return SPRKKRProfile(
            executable_suffix=os.environ.get("SPRKKR_EXECUTABLE_SUFFIX", ""),
        )

    if isinstance(profile, SPRKKRProfile):
        changes = {}
        if profile.executable_dir is None:
            changes["executable_dir"] = False
        if profile.executable_suffix is None:
            changes["executable_suffix"] = ""
        mpi = "auto" if profile.mpi is None else _normalize_mpi(profile.mpi)
        if type(mpi) is not type(profile.mpi) or mpi != profile.mpi:
            changes["mpi"] = mpi
        if profile.mpi_warning is None:
            changes["mpi_warning"] = True
        if not profile.executor:
            changes["executor"] = "local"
        remote_python = _shell_argv(profile.remote_python) or ("python3",)
        if remote_python != profile.remote_python:
            changes["remote_python"] = remote_python
        ssh_options = _shell_argv(profile.ssh_options)
        if type(ssh_options) is not type(profile.ssh_options) or ssh_options != profile.ssh_options:
            changes["ssh_options"] = ssh_options
        remote_command = _shell_argv(profile.remote_command)
        if type(remote_command) is not type(profile.remote_command) or remote_command != profile.remote_command:
            changes["remote_command"] = remote_command
        if not profile.input_sync:
            changes["input_sync"] = "changed"
        if not profile.output_sync:
            changes["output_sync"] = "changed"
        return replace(profile, **changes) if changes else profile

    if isinstance(profile, ASEProfile):
        profile = profile.configuration_profile()
    if isinstance(profile, LegacyProfile):
        suffix = profile.executable_suffix()
        directory = profile.executable_dir()
        mpi = profile.mpi()
        warning = profile.mpi_warning()
        return SPRKKRProfile(
            name=resolved_name,
            executable_dir=False if directory is None else directory,
            executable_suffix=(
                os.environ.get("SPRKKR_EXECUTABLE_SUFFIX", "")
                if suffix is None else suffix
            ),
            mpi="auto" if mpi is None else _normalize_mpi(mpi),
            mpi_warning=True if warning is None else warning,
        )
    if not isinstance(profile, ExecutionProfile):
        raise TypeError("Expected a profile name, SPRKKRProfile or configuration profile")

    suffix = profile.executable_suffix()
    if suffix is None:
        suffix = os.environ.get("SPRKKR_EXECUTABLE_SUFFIX", "")
    executable_dir = profile.executable_dir()
    if executable_dir is None:
        executable_dir = False
    mpi = profile.mpi()
    if mpi is None:
        mpi = "auto"
    else:
        mpi = _normalize_mpi(mpi)
    mpi_warning = profile.mpi_warning()
    if mpi_warning is None:
        mpi_warning = True

    return SPRKKRProfile(
        name=resolved_name,
        executable_dir=executable_dir,
        executable_suffix=suffix,
        mpi=mpi,
        executor=profile.executor() or "local",
        backend=profile.backend(),
        host=profile.host(),
        local_root=profile.local_root(),
        remote_root=profile.remote_root(),
        ssh_options=_shell_argv(profile.ssh_options()),
        ssh_zstd=bool(profile.ssh_zstd()),
        remote_command=_shell_argv(profile.remote_command()),
        remote_python=_shell_argv(profile.remote_python()) or ("python3",),
        input_sync=profile.input_sync() or "changed",
        output_sync=profile.output_sync() or "changed",
        psij_backend=profile.psij_backend(),
        psij_url=profile.psij_url(),
        filesystem_id=profile.filesystem_id(),
        shared_filesystem=bool(profile.shared_filesystem()),
        mpi_warning=mpi_warning,
        detached=bool(profile.detached()),
    )


def resolve_sprkkr_profile(profile=None, *, configuration=None):
    configuration = configuration or config
    return _configured_profile(profile, configuration)
