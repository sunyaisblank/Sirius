"""Read Sirius edit lists and merge the union of their absolute source ranges."""

from bisect import bisect_right
from fractions import Fraction
import json
import os
from pathlib import Path
from typing import NamedTuple


def move_new(source, target):
    """Publish a complete file without ever replacing one; source may be consumed."""
    try:
        os.link(source, target)
    except FileExistsError:
        raise
    except OSError:
        # exFAT and FAT32 have no hard links. A Windows rename also refuses an
        # existing target; a POSIX one would replace it, so fail there instead.
        if os.name != "nt":
            raise
        os.rename(source, target)


class Transition(NamedTuple):
    frames: int
    kind: str = "dissolve"
    curve: str = "linear"
    feather: float = 0


class Clip(NamedTuple):
    source: Path
    first: int
    end: int
    reverse: bool
    repeat: int
    transition: Transition = Transition(0)

    @property
    def duration(self):
        return (self.end - self.first) * self.repeat


def read_transition(value):
    if not isinstance(value, dict) or set(value) - {"frames", "type", "curve", "feather"}:
        raise ValueError("expected a transition with frames and optional type, curve and feather")
    frames = value.get("frames")
    if type(frames) is not int or not 1 <= frames <= 100_000_000:
        raise ValueError("transition requires a positive integer frame count")
    kind = value.get("type", "dissolve")
    if kind not in ("dissolve", "wipe-left", "wipe-right", "wipe-up", "wipe-down"):
        raise ValueError("unknown transition type")
    curve = value.get("curve", "linear")
    if curve not in ("linear", "smooth"):
        raise ValueError("transition curve must be linear or smooth")
    feather = value.get("feather", 0)
    if (type(feather) not in (int, float) or not 0 <= feather <= 1
            or ("feather" in value and kind == "dissolve")):
        raise ValueError("feather requires a wipe and a width in [0, 1]")
    return Transition(frames, kind, curve, feather)


def unique_fields(pairs):
    result = {}
    for name, value in pairs:
        if name in result:
            raise ValueError(f"duplicate field {name}")
        result[name] = value
    return result


def read_edit(path):
    document = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
    if not isinstance(document, dict) or set(document) != {"fps", "clips"}:
        raise ValueError("edit requires fps and clips")
    if type(document["fps"]) not in (int, str):
        raise ValueError("use integer fps or a rational string")
    try:
        rate = Fraction(document["fps"])
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError("expected numeric fps") from error
    if rate <= 0 or max(rate.numerator, rate.denominator) > 65535:
        raise ValueError("frame rate must have a positive 16-bit numerator and denominator")
    if not isinstance(document["clips"], list) or not document["clips"]:
        raise ValueError("expected a nonempty clips array")
    clips = []
    total = 0
    for i, clip in enumerate(document["clips"]):
        if not isinstance(clip, dict) or set(clip) - {"source", "frames", "reverse", "repeat", "transition"}:
            raise ValueError(f"clip {i}: expected source, frames and optional reverse, repeat and transition")
        name, frames = clip.get("source"), clip.get("frames")
        reverse, repeat = clip.get("reverse", False), clip.get("repeat", 1)
        if not isinstance(name, str) or not name:
            raise ValueError(f"clip {i}: missing source filename")
        source = path.parent / name
        if not source.name or source.name == "..":
            raise ValueError(f"clip {i}: missing source filename")
        source = source.parent.resolve() / source.name
        if "{frame}" in str(source.parent) or source.name.count("{frame}") > 1:
            raise ValueError(f"clip {i}: use one {{frame}} in the filename")
        if (not isinstance(frames, list) or len(frames) != 2 or
                any(type(n) is not int for n in frames) or not 0 <= frames[0] < frames[1] <= 100_000_000):
            raise ValueError(f"clip {i}: expected frames [first, end] excluding end")
        if type(reverse) is not bool or type(repeat) is not int or repeat < 1:
            raise ValueError(f"clip {i}: expected boolean reverse and positive integer repeat")
        first, end = frames
        transition = read_transition(clip["transition"]) if "transition" in clip else Transition(0)
        current = Clip(source, first, end, reverse, repeat, transition)
        if transition.frames:
            if not clips:
                raise ValueError("first clip cannot have an incoming transition")
            previous = clips[-1]
            if (transition.frames > current.duration or
                    previous.transition.frames + transition.frames > previous.duration):
                raise ValueError(f"clip {i}: overlapping transitions or insufficient frames")
        total += current.duration - transition.frames
        if total > 100_000_000:
            raise ValueError("edited duration exceeds 100000000 frames")
        clips.append(current)
    return rate, clips


class ClipWindow(NamedTuple):
    index: int
    clip: Clip
    start: int  # absolute timeline origin of the untrimmed clip
    first: int  # local playback indices, including repeats
    end: int

    @property
    def incoming(self):
        return max(0, min(self.end, self.clip.transition.frames) - self.first)

    def source_index(self, position):
        offset = position % (self.clip.end - self.clip.first)
        return self.clip.end - 1 - offset if self.clip.reverse else self.clip.first + offset

    def ranges(self):
        # A partial cycle can wrap once. A whole cycle needs every exposure.
        period = self.clip.end - self.clip.first
        if self.end - self.first >= period:
            yield self.clip.first, self.clip.end
            return
        split = min(self.end, (self.first // period + 1) * period)
        for low, high in ((self.first, split), (split, self.end)):
            if low < high:
                a, b = self.source_index(low), self.source_index(high - 1)
                yield min(a, b), max(a, b) + 1


def edit_windows(clips, timeline=None):
    total = sum(clip.duration - clip.transition.frames for clip in clips)
    low, high = (0, total) if timeline is None else timeline
    if not 0 <= low < high <= total:
        raise ValueError(f"expected --timeline FIRST END within [0, {total})")
    windows = []
    end = 0
    for index, clip in enumerate(clips):
        start = end - clip.transition.frames
        end = start + clip.duration
        if low < end and start < high:
            windows.append(ClipWindow(index, clip, start, max(low - start, 0),
                                      min(high, end) - start))
    return windows


class EditRanges:
    """Map between a compact selection and absolute source frame numbers."""

    def __init__(self, intervals):
        self.starts = [0]
        self.offsets = []
        self.absolute = []
        for first, end in intervals:
            self.offsets.append(first - self.starts[-1])
            self.absolute.append(first)
            self.starts.append(self.starts[-1] + end - first)

    def expand(self, chunks):
        for low, high in chunks:
            index = bisect_right(self.starts, low) - 1
            while low < high:
                stop = min(high, self.starts[index + 1])
                offset = self.offsets[index]
                yield low + offset, stop + offset
                low = stop
                index += 1

    def offset(self, frame):
        return self.offsets[bisect_right(self.absolute, frame) - 1]

    def compact(self, frame):
        index = bisect_right(self.absolute, frame) - 1
        if index >= 0:
            position = frame - self.offsets[index]
            if position < self.starts[index + 1]:
                return position
        return None


def source_ranges(windows):
    # Merge intervals without expanding repeats or allocating per output frame.
    ranges = {}
    for window in windows:
        ranges.setdefault(window.clip.source, []).extend(window.ranges())
    for source, intervals in ranges.items():
        merged = []
        for first, end in sorted(intervals):
            if merged and first <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([first, end])
        ranges[source] = merged
    return ranges


def edit_plan(rate, clips, timeline=None):
    windows = edit_windows(clips, timeline)
    ranges = {str(source): spans for source, spans in source_ranges(windows).items()}
    distinct = sum(end - first for spans in ranges.values() for first, end in spans)
    transitions = []
    total = 0
    for window in windows:
        if window.incoming:
            begin = window.start + window.first
            transitions.append({"clip": window.index, "type": window.clip.transition.kind,
                                "frames": [begin, begin + window.incoming]})
        total += window.end - window.first - window.incoming
    plan = {"fps": str(rate), "frames": total, "source_frames": distinct, "ranges": ranges}
    if timeline is not None:
        plan["timeline"] = list(timeline)
    if transitions:
        plan["transitions"] = transitions
    return plan
