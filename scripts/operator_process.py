"""Child execution and operator interruption for the launchers."""

from __future__ import annotations

from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor, wait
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


if os.name == "nt":
    import ctypes
    from ctypes import wintypes

    class _BasicLimits(ctypes.Structure):
        _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64),
                    ("PerJobUserTimeLimit", ctypes.c_int64), ("LimitFlags", wintypes.DWORD),
                    ("MinimumWorkingSetSize", ctypes.c_size_t),
                    ("MaximumWorkingSetSize", ctypes.c_size_t),
                    ("ActiveProcessLimit", wintypes.DWORD), ("Affinity", ctypes.c_size_t),
                    ("PriorityClass", wintypes.DWORD), ("SchedulingClass", wintypes.DWORD)]

    class _ExtendedLimits(ctypes.Structure):
        _fields_ = [("BasicLimitInformation", _BasicLimits), ("IoInfo", ctypes.c_uint64 * 6),
                    ("ProcessMemoryLimit", ctypes.c_size_t), ("JobMemoryLimit", ctypes.c_size_t),
                    ("PeakProcessMemoryUsed", ctypes.c_size_t),
                    ("PeakJobMemoryUsed", ctypes.c_size_t)]

    class _Accounting(ctypes.Structure):
        _fields_ = [("Times", ctypes.c_int64 * 4), ("TotalPageFaultCount", wintypes.DWORD),
                    ("TotalProcesses", wintypes.DWORD), ("ActiveProcesses", wintypes.DWORD),
                    ("TotalTerminatedProcesses", wintypes.DWORD)]

    _kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    _kernel32.CreateJobObjectW.restype = wintypes.HANDLE
    _kernel32.CreateJobObjectW.argtypes = (ctypes.c_void_p, wintypes.LPCWSTR)
    _kernel32.SetInformationJobObject.argtypes = (wintypes.HANDLE, ctypes.c_int,
                                                  ctypes.c_void_p, wintypes.DWORD)
    _kernel32.QueryInformationJobObject.argtypes = (wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p,
                                                    wintypes.DWORD, ctypes.c_void_p)
    _kernel32.AssignProcessToJobObject.argtypes = (wintypes.HANDLE, wintypes.HANDLE)
    _kernel32.TerminateJobObject.argtypes = (wintypes.HANDLE, wintypes.UINT)
    _kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
    _kernel32.OpenProcess.restype = wintypes.HANDLE
    _kernel32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    _kernel32.IsProcessInJob.argtypes = (wintypes.HANDLE, wintypes.HANDLE, ctypes.c_void_p)
    _kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    _kernel32.SetPriorityClass.argtypes = (wintypes.HANDLE, wintypes.DWORD)
    _ntdll = ctypes.WinDLL("ntdll")
    _ntdll.NtResumeProcess.argtypes = (wintypes.HANDLE,)


class ProcessTree:
    """A kill-on-close Windows Job Object for one child and all its descendants.

    It is anonymous, so the renderer's own named budget job nests inside it.
    Closing the handle, including by launcher death, ends the whole tree.
    """

    CREATE_SUSPENDED = 0x4

    def __init__(self):
        self.job = _kernel32.CreateJobObjectW(None, None)
        limits = _ExtendedLimits()
        limits.BasicLimitInformation.LimitFlags = 0x2000  # KILL_ON_JOB_CLOSE
        if not self.job or not _kernel32.SetInformationJobObject(
                self.job, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
            error = ctypes.WinError(ctypes.get_last_error())
            self.close()
            raise error

    def adopt(self, child: subprocess.Popen) -> None:
        """Join a suspended child before it can start anything, then run it."""
        if not _kernel32.AssignProcessToJobObject(self.job, int(child._handle)):
            raise ctypes.WinError(ctypes.get_last_error())
        if _ntdll.NtResumeProcess(int(child._handle)):
            raise OSError("cannot resume the child process")

    def peak_bytes(self) -> int:
        """Peak committed memory of the whole tree, nested jobs included."""
        limits = _ExtendedLimits()
        if not _kernel32.QueryInformationJobObject(
                self.job, 9, ctypes.byref(limits), ctypes.sizeof(limits), None):
            raise ctypes.WinError(ctypes.get_last_error())
        return int(limits.PeakJobMemoryUsed)

    def contains(self, pid: int) -> bool:
        process = _kernel32.OpenProcess(0x1000, False, pid)  # QUERY_LIMITED_INFORMATION
        if not process:
            return False
        try:
            member = wintypes.BOOL()
            return bool(_kernel32.IsProcessInJob(process, self.job, ctypes.byref(member))
                        and member.value)
        finally:
            _kernel32.CloseHandle(process)

    def stop(self) -> None:
        """Terminate the tree and wait for it to release its files."""
        _kernel32.TerminateJobObject(self.job, 1)
        usage = _Accounting()
        deadline = time.monotonic() + 10
        while (_kernel32.QueryInformationJobObject(
                self.job, 1, ctypes.byref(usage), ctypes.sizeof(usage), None)
               and usage.ActiveProcesses and time.monotonic() < deadline):
            time.sleep(.02)

    def close(self) -> None:
        if self.job:
            _kernel32.CloseHandle(self.job)
            self.job = None


def lower_priority() -> None:
    """Idle priority for this launcher; Windows children inherit it."""
    if os.name == "nt":
        _kernel32.SetPriorityClass(_kernel32.GetCurrentProcess(), 0x40)
        os.environ.setdefault("CMAKE_BUILD_PARALLEL_LEVEL", "4")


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
    if output_callback is not None:
        stdout, stderr = subprocess.PIPE, subprocess.STDOUT
    if stderr_callback is not None:
        stdout, stderr = subprocess.PIPE, subprocess.PIPE
    # An operator interruption retires the command and its workers before
    # the caller removes their staged files.
    with ExitStack() as resources:
        tree = None
        if os.name == "nt":
            tree = ProcessTree()
            resources.callback(tree.close)
        child = resources.enter_context(subprocess.Popen(
            command, cwd=cwd, env=env, stdout=stdout, stderr=stderr,
            start_new_session=os.name == "posix",
            creationflags=tree.CREATE_SUSPENDED if tree else 0))
        readers = resources.enter_context(ThreadPoolExecutor(max_workers=2))

        def collect():
            if stderr_callback is not None:
                assert child.stdout is not None and child.stderr is not None
                # Keep machine output separate. Drain its pipe concurrently
                # so a child's JSON write cannot hold up diagnostic delivery.
                captured = readers.submit(child.stdout.read)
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
            return output, errors

        collecting = None
        try:
            if tree is None:
                output, errors = collect()
            else:
                # Windows cannot interrupt a blocked pipe read or process wait.
                # Block in a worker and let this thread take the signal.
                tree.adopt(child)
                collecting = readers.submit(collect)
                while not collecting.done():
                    wait([collecting], timeout=.1)
                output, errors = collecting.result()
                # Ctrl+C reaches the child too, and it can exit before this
                # process has run its own handler.
                if child.returncode:
                    time.sleep(.1)
        except (KeyboardInterrupt, OSError, ValueError):
            if os.name == "posix":
                stop_process_group(child)
            else:
                if tree:
                    tree.stop()
                child.kill()
                child.wait()
                if collecting:
                    wait([collecting])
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
        # Windows has no deliverable SIGTERM. A terminated launcher closes its
        # job handles, which ends the child trees.
        for signum in (signal.SIGINT, signal.SIGBREAK if os.name == "nt" else signal.SIGTERM):
            previous_handlers[signum] = signal.signal(signum, interrupt)
        yield
    finally:
        for signum, handler in previous_handlers.items():
            signal.signal(signum, handler)
