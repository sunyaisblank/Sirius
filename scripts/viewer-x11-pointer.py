#!/usr/bin/env python3
"""Deliver the native X11 drag and scroll for the Sirius viewer check."""

import ctypes as c
import os
from pathlib import Path
import re
import sys
import time


class XWindowAttributes(c.Structure):
    # Xlib.h layout, including the fields after map_state that Xlib writes.
    _fields_ = [
        ("x", c.c_int), ("y", c.c_int), ("width", c.c_int), ("height", c.c_int),
        ("border_width", c.c_int), ("depth", c.c_int), ("visual", c.c_void_p),
        ("root", c.c_ulong), ("window_class", c.c_int), ("bit_gravity", c.c_int),
        ("win_gravity", c.c_int), ("backing_store", c.c_int), ("backing_planes", c.c_ulong),
        ("backing_pixel", c.c_ulong), ("save_under", c.c_int), ("colormap", c.c_ulong),
        ("map_installed", c.c_int), ("map_state", c.c_int), ("all_event_masks", c.c_long),
        ("your_event_mask", c.c_long), ("do_not_propagate_mask", c.c_long),
        ("override_redirect", c.c_int), ("screen", c.c_void_p),
    ]


X11_VIEWABLE = 2


def open_wslg_log():
    display = re.fullmatch(r"(?:unix)?:([0-9]+)(?:\.[0-9]+)?", os.environ.get("DISPLAY", ""))
    if not display:
        return None
    socket = f"X{display[1]}"
    try:
        if not Path("/tmp/.X11-unix", socket).samefile(Path("/mnt/wslg/.X11-unix", socket)):
            return None
        log = Path("/mnt/wslg/weston.log").open("rb")
    except OSError:
        return None
    try:
        log.seek(0, os.SEEK_END)
    except OSError:
        log.close()
        return None
    return log


def wslg_peer_error(log):
    if log is None:
        return False
    try:
        # Ignore messages from previous runs and keep the read bounded.
        return re.search(rb"rdp_peer is not (?:initalized|initialized)\b", log.read(8192)) is not None
    except OSError:
        return False


def deliver(window=None, *, locate_only=False):
    x11 = c.CDLL("libX11.so.6")
    xtest = c.CDLL("libXtst.so.6")
    display_type, window_type = c.c_void_p, c.c_ulong
    integer, pointer = c.c_int, c.POINTER(c.c_int)
    window_pointer = c.POINTER(window_type)
    x11.XOpenDisplay.argtypes = (c.c_char_p,)
    x11.XOpenDisplay.restype = display_type
    x11.XDefaultRootWindow.argtypes = (display_type,)
    x11.XDefaultRootWindow.restype = window_type
    x11.XDefaultScreen.argtypes = (display_type,)
    x11.XGetWindowAttributes.argtypes = (display_type, window_type, c.POINTER(XWindowAttributes))
    x11.XCreateSimpleWindow.argtypes = (
        display_type, window_type, integer, integer, c.c_uint, c.c_uint, c.c_uint,
        c.c_ulong, c.c_ulong,
    )
    x11.XCreateSimpleWindow.restype = window_type
    x11.XStoreName.argtypes = (display_type, window_type, c.c_char_p)
    x11.XMapWindow.argtypes = (display_type, window_type)
    for dimension in (x11.XDisplayWidth, x11.XDisplayHeight):
        dimension.argtypes = (display_type, integer)
    x11.XTranslateCoordinates.argtypes = (
        display_type, window_type, window_type, integer, integer, pointer, pointer, window_pointer,
    )
    x11.XQueryPointer.argtypes = (
        display_type, window_type, window_pointer, window_pointer,
        pointer, pointer, pointer, pointer, c.POINTER(c.c_uint),
    )
    x11.XSync.argtypes = (display_type, integer)
    x11.XCloseDisplay.argtypes = (display_type,)
    xtest.XTestQueryExtension.argtypes = (display_type, pointer, pointer, pointer, pointer)
    xtest.XTestFakeMotionEvent.argtypes = (display_type, integer, integer, integer, c.c_ulong)
    xtest.XTestFakeButtonEvent.argtypes = (display_type, c.c_uint, integer, c.c_ulong)

    display = x11.XOpenDisplay(None)
    if not display:
        raise RuntimeError("could not open the viewer's X11 display")
    wslg_log = None
    try:
        if not xtest.XTestQueryExtension(display, *(c.byref(integer()) for _ in range(4))):
            raise RuntimeError("the viewer's X11 display lacks XTEST")
        root = x11.XDefaultRootWindow(display)
        screen = x11.XDefaultScreen(display)
        width, height = (x11.XDisplayWidth(display, screen), x11.XDisplayHeight(display, screen))
        probe_only = window is None
        if probe_only:
            wslg_log = open_wslg_log()
            window = x11.XCreateSimpleWindow(display, root, 40, 40, 160, 100, 0, 0, 0)
            if not window:
                raise RuntimeError("could not create the X11 desktop probe")
            x11.XStoreName(display, window, b"Sirius viewer desktop check")
            x11.XMapWindow(display, window)
            x11.XSync(display, 0)
            locate_only = True

        child = window_type()
        origin_x, origin_y = integer(), integer()
        attributes = XWindowAttributes()
        subject = "desktop probe" if probe_only else "viewer client"
        # After mapping, give the window manager time to place the client.
        deadline = time.monotonic() + (2 if locate_only else 0)
        visible_since = None
        while True:
            has_attributes = x11.XGetWindowAttributes(display, window, c.byref(attributes))
            if not has_attributes or not x11.XTranslateCoordinates(
                display, window, root, 0, 0, c.byref(origin_x), c.byref(origin_y), c.byref(child),
            ):
                raise RuntimeError(f"could not locate the {subject}")
            left, top = max(0, origin_x.value), max(0, origin_y.value)
            right = min(width, origin_x.value + attributes.width)
            bottom = min(height, origin_y.value + attributes.height)
            visible_width, visible_height = right - left, bottom - top
            now = time.monotonic()
            visible = attributes.map_state == X11_VIEWABLE and visible_width >= 3 and visible_height >= 3
            if visible:
                if not probe_only:
                    break
                if visible_since is None:
                    visible_since = now
                # Allow the window manager to replace the initial placement.
                if now - visible_since >= 0.25:
                    break
            else:
                visible_since = None
            if now >= deadline:
                if attributes.map_state != X11_VIEWABLE:
                    reason = f"the {subject} was not mapped on the X11 desktop"
                elif visible:
                    reason = f"the {subject} did not settle in a visible X11 position"
                else:
                    reason = (
                        f"{subject} {attributes.width}x{attributes.height} at "
                        f"({origin_x.value}, {origin_y.value}) has no usable drag area "
                        f"on the {width}x{height} X11 screen"
                    )
                if wslg_peer_error(wslg_log):
                    reason += (
                        ". During the probe, WSLg Weston also reported that its RDP peer "
                        "was uninitialized. Check the Windows desktop session"
                    )
                raise RuntimeError(reason)
            time.sleep(0.1)
        if probe_only:
            print(f"Native viewer XTEST and mapped client are ready on a {width}x{height} X11 screen",
                  flush=True)
            return
        print(f"Native viewer input area [{left},{right}) x [{top},{bottom})", flush=True)
        if locate_only:
            return
        start = left + visible_width // 3, top + visible_height // 3
        end = left + 2 * visible_width // 3, top + 2 * visible_height // 3

        def move(target):
            if not xtest.XTestFakeMotionEvent(display, screen, *target, 0):
                raise RuntimeError("XTEST could not move the pointer")
            x11.XSync(display, 0)
            # Walk the visible window tree at the actual pointer. A covered
            # or unmapped viewer must never send clicks to another window.
            child = root
            while child and child != window:
                actual_root, below = window_type(), window_type()
                coordinates = [integer() for _ in range(4)]
                mask = c.c_uint()
                if not x11.XQueryPointer(
                    display, child, c.byref(actual_root), c.byref(below),
                    *(c.byref(value) for value in coordinates), c.byref(mask),
                ):
                    raise RuntimeError("could not locate the pointer after XTEST motion")
                child = below.value
            if child != window:
                raise RuntimeError("the viewer is covered or has no visible input surface")
            time.sleep(0.1)

        def button(index, pressed):
            if not xtest.XTestFakeButtonEvent(display, index, pressed, 0):
                raise RuntimeError("XTEST could not deliver a pointer button")
            x11.XSync(display, 0)
            time.sleep(0.1)

        move(start)
        button(1, True)
        try:
            move(end)
        finally:
            button(1, False)
        button(4, True)
        button(4, False)
    finally:
        x11.XCloseDisplay(display)
        if wslg_log is not None:
            wslg_log.close()


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--check"]:
            deliver()
        elif len(sys.argv) == 3 and sys.argv[1] == "--locate":
            deliver(int(sys.argv[2]), locate_only=True)
        else:
            deliver(int(sys.argv[1]))
    except (IndexError, ValueError, OSError, RuntimeError) as error:
        raise SystemExit(f"Native viewer pointer input failed: {error}") from None
