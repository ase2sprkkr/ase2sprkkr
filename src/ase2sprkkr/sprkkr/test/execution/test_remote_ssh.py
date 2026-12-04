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


def _wait_for_live_output(runner, observation, output_seen, output, timeout=30):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if output_seen.wait(0.1):
            return
        state = runner.state
        if observation.done():
            try:
                result = observation.result()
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
    from concurrent.futures import ThreadPoolExecutor
    from kkrunner import RunManager
    from kkrunner.projects import ProjectRepository

    from ase2sprkkr.outputs.project_results import ProjectResultUnavailableError, load_project_result
    from ase2sprkkr.outputs.task_result import TaskResult
    from ase2sprkkr.sprkkr.calculator import SPRKKR
    from ase2sprkkr.sprkkr.profile import SPRKKRProfile

    ssh, options = ssh_target
    host = "tester@127.0.0.1"
    remote_root = "/home/tester/ase2sprkkr-runs"
    profile = SPRKKRProfile(
        executable_dir="/opt/sprkkr", executable_suffix="", mpi=False,
        executor="ssh", host=host, ssh_options=options,
        remote_python=("/opt/venv/bin/python3",), local_root=tmp_path,
        remote_root=remote_root,
        **({"backend": "psij", "psij_backend": "slurm"} if slurm else {}),
    )
    run_options = {}
    if not slurm:
        projects = ProjectRepository(tmp_path / "projects")
        run_options = dict(project=projects.create("SSH integration"),
                           execution_manager=RunManager(project_repository=projects))
    workdir = tmp_path / "calculation"
    workdir.mkdir()
    calculator = SPRKKR(atoms=bulk("Al"), directory=workdir, profile=profile,
                        empty_spheres=False, print_output=False, **run_options)

    output_seen, output, first_output_at = Event(), [], []

    def read_output(text, kind):
        output.append((kind, text))
        if kind == "out" and text and not first_output_at:
            first_output_at.append(time.monotonic())
            output_seen.set()

    runner = calculator.create_run(options={"NITER": 2, "NKTAB": 5, "NE": 5},
                                   **({} if slurm else {"read_callback": read_output}))
    if slurm:
        assert runner.record.execution.backend.name == "psij"
        assert dict(runner.record.execution.backend.options) == {"executor_name": "slurm", "url": None}
    try:
        if slurm:
            runner.submit()
            try:
                result = runner.wait()
            except Exception as exc:
                raise RuntimeError(f"Remote PSI/J/Slurm run failed: {exc}\n\n{_remote_run_diagnostics(ssh, runner)}") from exc
        else:
            with ThreadPoolExecutor(max_workers=1) as pool:
                observation = pool.submit(runner.run)
                try:
                    _wait_for_live_output(runner, observation, output_seen, output)
                    result = observation.result(timeout=60)
                finally:
                    if not observation.done():
                        runner.cancel()
    except SubmissionNotStarted as exc:
        if isinstance(exc.__cause__, subprocess.CalledProcessError):
            _remote_error(exc.__cause__)
        raise

    assert runner.backend_id is not None
    assert runner.record.execution.target.host == host
    assert runner.record.execution.directory.target == remote_root + "/calculation"
    assert runner.state.value == "finished"
    assert result.return_code == runner.record.return_code
    # PSI/J can report COMPLETED without an exit code after attachment.
    # Preserve missing native evidence; do not accept a known nonzero code.
    assert result.return_code in ((0, None) if slurm else (0,))
    assert len(result.iterations) > 0
    if slurm:
        assert len(result.iterations) == 2
        return

    assert any(kind == "out" and text for kind, text in output)
    assert first_output_at and time.monotonic() - first_output_at[0] >= 0.5
    potfil = result.input_parameters.CONTROL.POTFIL()
    remote_potential = posixpath.join(runner.record.execution.directory.target, Path(potfil).name)
    remote_pot_new = remote_potential + "_new"
    subprocess.run(ssh + ["test", "-s", remote_pot_new], check=True)
    subprocess.run(ssh + ["cmp", "--", remote_potential, remote_pot_new], check=True)
    restarted = RunManager(project_repository=projects)
    record = restarted.store.get(runner.id)
    stdout = record.files.outputs.stdout
    path = Path(stdout.local_path)
    original = path.read_bytes()
    assert stdout.version.digest is not None
    path.unlink()
    assert runner.id in {entry.id for entry in restarted.store.runs()}
    with pytest.raises(ProjectResultUnavailableError, match='unavailable'):
        load_project_result(restarted, runner.id)
    assert not path.exists()
    replayed = TaskResult.from_run(runner.id, restarted)
    assert path.read_bytes() == original
    assert replayed.run_record.files.outputs.stdout.version == stdout.version
    assert replayed.run_record.files.outputs.stdout.availability_state == 'available'
    assert record.execution.target.host == host
    assert record.execution.target.options == options
    assert replayed.return_code == 0
    assert len(replayed.iterations) > 0
