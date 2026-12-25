"""Deliver native Windows keyboard, drag and wheel input to the Sirius viewer.

Events go through SendInput, so the viewer receives them from the Windows input
queue as it would from a person. Nothing is sent unless the viewer window owns
the foreground.
"""

from __future__ import annotations

import ctypes
import sys
import time
from ctypes import wintypes

if sys.platform != "win32":
    raise ImportError("viewer_win32 requires Windows")

KEYS = {"w": 0x57, "escape": 0x1B}
WINDOW_CLASS = "GLFW30"
TITLE_PREFIX = "Sirius -"


class _MouseInput(ctypes.Structure):
    _fields_ = [("dx", wintypes.LONG), ("dy", wintypes.LONG), ("mouseData", wintypes.DWORD),
                ("dwFlags", wintypes.DWORD), ("time", wintypes.DWORD),
                ("dwExtraInfo", ctypes.c_size_t)]


class _KeyboardInput(ctypes.Structure):
    _fields_ = [("wVk", wintypes.WORD), ("wScan", wintypes.WORD), ("dwFlags", wintypes.DWORD),
                ("time", wintypes.DWORD), ("dwExtraInfo", ctypes.c_size_t)]


class _InputUnion(ctypes.Union):
    _fields_ = [("mi", _MouseInput), ("ki", _KeyboardInput)]


class _Input(ctypes.Structure):
    _fields_ = [("type", wintypes.DWORD), ("u", _InputUnion)]


_user32 = ctypes.WinDLL("user32", use_last_error=True)
_enum_proc = ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)
_user32.EnumWindows.argtypes = (_enum_proc, wintypes.LPARAM)
_user32.GetWindowThreadProcessId.argtypes = (wintypes.HWND, ctypes.POINTER(wintypes.DWORD))
_user32.IsWindowVisible.argtypes = (wintypes.HWND,)
_user32.GetWindowTextW.argtypes = (wintypes.HWND, wintypes.LPWSTR, ctypes.c_int)
_user32.GetClassNameW.argtypes = (wintypes.HWND, wintypes.LPWSTR, ctypes.c_int)
_user32.GetClientRect.argtypes = (wintypes.HWND, ctypes.POINTER(wintypes.RECT))
_user32.ClientToScreen.argtypes = (wintypes.HWND, ctypes.POINTER(wintypes.POINT))
_user32.WindowFromPoint.restype = wintypes.HWND
_user32.WindowFromPoint.argtypes = (wintypes.POINT,)
_user32.GetForegroundWindow.restype = wintypes.HWND
_user32.SetForegroundWindow.argtypes = (wintypes.HWND,)
_user32.ShowWindow.argtypes = (wintypes.HWND, ctypes.c_int)
_user32.SetWindowPos.argtypes = (wintypes.HWND, wintypes.HWND, ctypes.c_int, ctypes.c_int,
                                 ctypes.c_int, ctypes.c_int, wintypes.UINT)
_user32.OpenInputDesktop.restype = wintypes.HANDLE
_user32.OpenInputDesktop.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
_user32.CloseDesktop.argtypes = (wintypes.HANDLE,)
_user32.SendInput.argtypes = (wintypes.UINT, ctypes.POINTER(_Input), ctypes.c_int)
_user32.MapVirtualKeyW.argtypes = (wintypes.UINT, wintypes.UINT)


def input_desktop_available() -> bool:
    """False on a locked screen or in a service session."""
    desktop = _user32.OpenInputDesktop(0, False, 0x0001)  # DESKTOP_READOBJECTS
    if not desktop:
        return False
    _user32.CloseDesktop(desktop)
    return True


def _send(event: _Input) -> None:
    if _user32.SendInput(1, ctypes.byref(event), ctypes.sizeof(event)) != 1:
        raise OSError(f"Windows refused the input event (code {ctypes.get_last_error()})")
    time.sleep(.05)  # Let the viewer poll between events.


def _mouse(flags: int, x: int = 0, y: int = 0, data: int = 0) -> None:
    _send(_Input(0, _InputUnion(mi=_MouseInput(x, y, data & 0xFFFFFFFF, flags, 0, 0))))


def _move(x: int, y: int) -> None:
    left, top, width, height = (_user32.GetSystemMetrics(index) for index in (76, 77, 78, 79))
    # MOVE | ABSOLUTE | VIRTUALDESK
    _mouse(0x0001 | 0x8000 | 0x4000,
           round((x - left) * 65535 / max(width - 1, 1)),
           round((y - top) * 65535 / max(height - 1, 1)))


class Desktop:
    def __init__(self):
        if not input_desktop_available():
            raise ValueError("native viewer input requires an unlocked interactive desktop")
        # Client coordinates must be physical pixels on a scaled display.
        _user32.SetProcessDpiAwarenessContext(ctypes.c_void_p(-4))

    def find_window(self, tree):
        """The visible viewer window owned by a process of this job, or None."""
        found = []

        @_enum_proc
        def visit(window, _):
            pid = wintypes.DWORD()
            _user32.GetWindowThreadProcessId(window, ctypes.byref(pid))
            title, kind = ctypes.create_unicode_buffer(256), ctypes.create_unicode_buffer(64)
            _user32.GetWindowTextW(window, title, 256)
            _user32.GetClassNameW(window, kind, 64)
            if (_user32.IsWindowVisible(window) and kind.value == WINDOW_CLASS
                    and title.value.startswith(TITLE_PREFIX) and tree.contains(pid.value)):
                found.append(window)
            return True

        _user32.EnumWindows(visit, 0)
        return found[0] if len(found) == 1 else None

    def _client_centre(self, window):
        rect, origin = wintypes.RECT(), wintypes.POINT()
        if not (_user32.GetClientRect(window, ctypes.byref(rect))
                and _user32.ClientToScreen(window, ctypes.byref(origin))):
            raise ValueError("the viewer window has no readable client area")
        if rect.right < 64 or rect.bottom < 64:
            raise ValueError("the viewer window has no usable client area")
        centre = wintypes.POINT(origin.x + rect.right // 2, origin.y + rect.bottom // 2)
        if _user32.WindowFromPoint(centre) != window:
            raise ValueError("the viewer window is covered or off screen")
        return centre.x, centre.y, rect.right, rect.bottom

    def focus(self, window) -> None:
        _user32.ShowWindow(window, 9)  # SW_RESTORE
        _user32.SetWindowPos(window, wintypes.HWND(-1), 0, 0, 0, 0, 0x0001 | 0x0002)  # topmost
        _user32.SetForegroundWindow(window)
        time.sleep(.2)
        x, y, _, _ = self._client_centre(window)
        if _user32.GetForegroundWindow() != window:
            _move(x, y)
            _mouse(0x0002)
            _mouse(0x0004)
            time.sleep(.2)
        self._require_focus(window)

    def _require_focus(self, window) -> None:
        if _user32.GetForegroundWindow() != window:
            raise ValueError("the viewer window does not own keyboard focus")

    def key(self, window, name: str) -> None:
        code = KEYS[name]
        scan = _user32.MapVirtualKeyW(code, 0)
        self._require_focus(window)
        _send(_Input(1, _InputUnion(ki=_KeyboardInput(code, scan, 0, 0, 0))))
        try:
            time.sleep(.2)
        finally:
            _send(_Input(1, _InputUnion(ki=_KeyboardInput(code, scan, 0x0002, 0, 0))))

    def drag(self, window) -> None:
        self._require_focus(window)
        x, y, width, height = self._client_centre(window)
        _move(x, y)
        _mouse(0x0002)  # left down
        try:
            for step in range(1, 9):
                self._require_focus(window)
                _move(x + width * step // 64, y + height * step // 64)
        finally:
            _mouse(0x0004)  # left up

    def scroll(self, window) -> None:
        self._require_focus(window)
        x, y, _, _ = self._client_centre(window)
        _move(x, y)
        _mouse(0x0800, data=120)  # one wheel notch
