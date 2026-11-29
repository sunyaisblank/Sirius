"""Child execution and operator interruption for the launchers."""

from __future__ import annotations

from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
import os
from pathlib import Path
import signal
import subprocess
import time


class OperatorInterrupted(KeyboardInterrupt):
    def __init__(self, signum: int):
        super().__init__(signal.Signals(signum).name)
        self.returncode = 128 + signum


def stop_process_group(child: subprocess.Popen) -> None:
    try:
        os.killpg(child.pid, signal.SIGTERM)
        deadline = time.monotonic() + 1
        while time.monotonic() < deadline:
            child.poll()
            os.killpg(child.pid, 0)
            time.sleep(.02)
        os.killpg(child.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    child.wait()


def run_command(command: list[str], *, cwd: Path, stdout=None, stderr=None, check: bool = True,
                env: dict[str, str] | None = None,
                output_callback: Callable[[bytes], None] | None = None,
                stderr_callback: Callable[[bytes], None] | None = None
                ) -> subprocess.CompletedProcess[bytes]:
    if output_callback is not None and stderr_callback is not None:
        raise ValueError("choose one child diagnostic stream")
    if os.name != "posix" and output_callback is None and stderr_callback is None:
        return subprocess.run(command, cwd=cwd, env=env, stdout=stdout, stderr=stderr,
                              check=check)
    if output_callback is not None:
        stdout, stderr = subprocess.PIPE, subprocess.STDOUT
    if stderr_callback is not None:
        stdout, stderr = subprocess.PIPE, subprocess.PIPE
    # An operator interruption retires the command and its workers before
    # the caller removes their staged files.
    with subprocess.Popen(command, cwd=cwd, env=env, stdout=stdout, stderr=stderr,
                          start_new_session=os.name == "posix") as child, ExitStack() as readers:
        try:
            if stderr_callback is not None:
                assert child.stdout is not None and child.stderr is not None
                # Keep machine output separate. Drain its pipe concurrently
                # so a child's JSON write cannot hold up diagnostic delivery.
                reader = readers.enter_context(ThreadPoolExecutor(max_workers=1))
                captured = reader.submit(child.stdout.read)
                while data := child.stderr.read1(4096):
                    stderr_callback(data)
                output, errors = captured.result(), None
                child.wait()
            elif output_callback is None:
                output, errors = child.communicate()
            else:
                output, errors = None, None
                assert child.stdout is not None
                while data := child.stdout.read1(4096):
                    output_callback(data)
                child.wait()
        except (KeyboardInterrupt, OSError, ValueError):
            if os.name == "posix":
                stop_process_group(child)
            else:
                child.kill()
                child.wait()
            raise
        result = subprocess.CompletedProcess(command, child.returncode, stdout=output, stderr=errors)
        if check:
            result.check_returncode()
        return result


@contextmanager
def operator_interrupts():
    previous_handlers = {}
    interrupted = False

    def interrupt(signum, _frame):
        nonlocal interrupted
        if not interrupted:
            interrupted = True
            raise OperatorInterrupted(signum)

    try:
        if os.name == "posix":
            for signum in (signal.SIGINT, signal.SIGTERM):
                previous_handlers[signum] = signal.signal(signum, interrupt)
        yield
    finally:
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)
