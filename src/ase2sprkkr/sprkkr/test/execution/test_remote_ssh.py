"""Run real SPR-KKR-compatible stdout over SSH with direct and PSI/J Slurm backends."""
import json
import os
import posixpath
import shutil
import subprocess
import time
from pathlib import Path
from threading import Event
from uuid import uuid4

import pytest
from kkrunner.backends.contracts import SubmissionNotStarted

pytestmark = pytest.mark.skipif(os.environ.get("ASE2SPRKKR_RUN_DOCKER_TESTS") != "1",
                               reason="set ASE2SPRKKR_RUN_DOCKER_TESTS=1 to run Docker integration tests")


def _wait_for_ssh(ssh, attempts=80):
    for _ in range(attempts):
        if subprocess.run(ssh + ['true'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0:
            return
        time.sleep(0.1)
    pytest.fail('SSH server did not become ready')


def _remote_error(exc):
    stderr = exc.stderr
    if isinstance(stderr, bytes):
        stderr = stderr.decode('utf8', errors='replace')
    pytest.fail(f"{exc}\n\nRemote stderr:\n{stderr or '<empty>'}")


def _wait_for_live_output(runner, output_seen, output, timeout=30):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if output_seen.wait(0.1):
            return
        state = runner.state
        if state.value in {'finished', 'failed', 'cancelled'}:
            try:
                result = runner.wait()
            except Exception as exc:
                pytest.fail(f'remote run ended before live output: state={state.value}, exception={exc!r}, output={output!r}')
            pytest.fail(f'remote run ended before live output: state={state.value}, return_code={result.return_code}, output={output!r}')
    pytest.fail(f'no live SPR-KKR output arrived over SSH; state={runner.state.value}, output={output!r}')


def _ssh_capture(ssh, *command):
    return subprocess.run(ssh + list(command), text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)


def _diagnostic_command(ssh, title, *command):
    result = _ssh_capture(ssh, *command)
    parts = [f'{title} (exit {result.returncode}):']
    if result.stdout:
        parts.append(result.stdout.rstrip())
    if result.stderr:
        parts.append('stderr:\n' + result.stderr.rstrip())
    if len(parts) == 1:
        parts.append('<empty>')
    return '\n'.join(parts)


def _remote_run_diagnostics(ssh, runner):
    """Return diagnostics available through the stateless target service."""
    status = _ssh_capture(ssh, '/opt/venv/bin/kkrunner', 'status', '--remote-id', runner.backend_id)
    if status.returncode:
        return f"Remote status command failed with exit {status.returncode}.\nstdout:\n{status.stdout or '<empty>'}\nstderr:\n{status.stderr or '<empty>'}"
    try:
        state = json.loads(status.stdout)
    except json.JSONDecodeError as exc:
        return f"Could not parse remote state: {exc}\nstdout:\n{status.stdout or '<empty>'}\nstderr:\n{status.stderr or '<empty>'}"
    sections = ['Remote state:\n' + json.dumps(state, indent=2, sort_keys=True)]
    error_file = state.get('error_file')
    if error_file:
        sections.append(_diagnostic_command(ssh, 'Scheduler stderr', 'cat', '--', error_file))
    sections.append(_diagnostic_command(ssh, 'Slurm queue', 'squeue', '-a', '-o', '%i %T %j'))
    return '\n\n'.join(sections)


@pytest.fixture
def ssh_target(docker_execution_image, tmp_path, slurm):
    docker = docker_execution_image.docker
    repository = docker_execution_image.repository
    image = docker_execution_image.image
    ssh_keygen = shutil.which("ssh-keygen")
    if not ssh_keygen:
        pytest.fail("ssh-keygen is required")
    key = tmp_path / "id_ed25519"
    subprocess.run([ssh_keygen, "-q", "-t", "ed25519", "-N", "", "-f", str(key)], check=True)
    container = f"ase2sprkkr-ssh-test-{uuid4().hex[:12]}"
    flags = ["--privileged", "--cgroupns=private", "--hostname", "node1"] if slurm else []
    services = "ssh,slurm" if slurm else "ssh"
    try:
        subprocess.run([
            docker, "run", "--rm", "-d", "--name", container, *flags,
            "-p", "127.0.0.1::22",
            "--mount", f"type=bind,src={repository},dst=/workspace/ase2sprkkr,readonly",
            "--mount", f"type=bind,src={key}.pub,dst=/authorized_keys,readonly",
            "-e", f"ASE2SPRKKR_TEST_SERVICES={services}", image,
        ], check=True, stdout=subprocess.DEVNULL)
        port = subprocess.check_output([docker, "port", container, "22/tcp"], text=True).strip().splitlines()[0].rsplit(":", 1)[1]
        options = ("-i", str(key), "-p", port, "-o", "StrictHostKeyChecking=no", "-o", "UserKnownHostsFile=/dev/null")
        ssh = ["ssh", *options, "tester@127.0.0.1"]
        _wait_for_ssh(ssh)
        yield ssh, options
    finally:
        subprocess.run([docker, "rm", "-f", container], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


@pytest.mark.parametrize("slurm", [False, True], ids=["direct", "psij-slurm"])
def test_remote_executor_over_ssh(tmp_path, ssh_target, slurm):
    from ase.build import bulk
    from kkrunner.client import EndpointClient
    from kkrunner.client.pool import ClientPool
    from kkrunner.transports import SshTransport
    from kkrunner.projects import ProjectRunManager, ProjectRepository

    from ase2sprkkr.outputs.project_results import load_project_result
    from ase2sprkkr.sprkkr.calculator import SPRKKR
    from ase2sprkkr.sprkkr.profile import SPRKKRProfile

    ssh, ssh_options = ssh_target
    host = "tester@127.0.0.1"
    python = ("/opt/venv/bin/python3",)
    remote_root = "/home/tester/ase2sprkkr-runs"
    profile_options = dict(executable_dir="/opt/sprkkr", executable_suffix="", mpi=False,
                           local_root=str(tmp_path), remote_root=remote_root)
    run_options = {}
    if slurm:
        profile_options.update(executor="ssh", host=host, ssh_options=ssh_options,
                               remote_python=python, backend="psij", psij_backend="slurm")
    else:
        executor = EndpointClient("kkrunner", transport=SshTransport(host, options=ssh_options, python_command=python))
        projects = ProjectRepository(tmp_path / "projects")
        project = projects.create("SSH integration")
        manager = ProjectRunManager(client_pool=ClientPool(), project_repository=projects).for_project(project)
        run_options.update(executor=executor, project=manager)

    output_seen = Event()
    output, first_output_at = [], []

    def read_output(text, kind):
        output.append((kind, text))
        if kind == "out" and text and not first_output_at:
            first_output_at.append(time.monotonic())
            output_seen.set()

    workdir = tmp_path / "calculation"
    workdir.mkdir()
    calculator = SPRKKR(atoms=bulk("Al"), directory=workdir, profile=SPRKKRProfile(**profile_options),
                        empty_spheres=False, print_output=False, **run_options)
    runner = calculator.create_run(options={"NITER": 2, "NKTAB": 5, "NE": 5},
                                   **({} if slurm else {"read_callback": read_output}))
    if slurm:
        assert runner.client.backend.name == "psij"
        assert runner.client.backend.options == {"executor_name": "slurm", "url": None}
    try:
        runner.submit()
    except SubmissionNotStarted as exc:
        if isinstance(exc.__cause__, subprocess.CalledProcessError):
            _remote_error(exc.__cause__)
        raise
    assert runner.backend_id is not None
    assert runner.execution.transport.host == host
    assert runner.execution.directory.target == remote_root + "/calculation"
    if slurm:
        assert dict(runner.execution.backend.options)["executor_name"] == "slurm"
    else:
        _wait_for_live_output(runner, output_seen, output)

    try:
        result = runner.wait()
    except Exception as exc:
        if slurm:
            raise RuntimeError(f"Remote PSI/J/Slurm run failed: {exc}\n\n{_remote_run_diagnostics(ssh, runner)}") from exc
        raise
    assert runner.state.value == "finished"
    assert result.return_code == 0
    assert len(result.iterations) > 0
    if slurm:
        assert len(result.iterations) == 2
        return

    assert any(kind == "out" and text for kind, text in output)
    assert first_output_at and time.monotonic() - first_output_at[0] >= 0.5
    potfil = result.input_parameters.CONTROL.POTFIL()
    remote_potential = posixpath.join(runner.execution.directory.target, Path(potfil).name)
    remote_pot_new = remote_potential + "_new"
    subprocess.run(ssh + ["test", "-s", remote_pot_new], check=True)
    subprocess.run(ssh + ["cmp", "--", remote_potential, remote_pot_new], check=True)
    restarted = ProjectRunManager(client_pool=ClientPool(), project_repository=projects).for_project(project)
    record = restarted.store.get(runner.id)
    restarted_executor = restarted.client_for(record)
    replayed = load_project_result(restarted, runner.id)
    assert restarted_executor is not executor
    assert restarted_executor.transport.host == host
    assert restarted_executor.transport.options == ssh_options
    assert replayed.return_code == 0
    assert len(replayed.iterations) > 0
