"""Read Sirius edit lists and merge the union of their absolute source ranges."""

from fractions import Fraction
import json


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
        if not isinstance(clip, dict) or set(clip) - {"source", "frames", "reverse", "repeat"}:
            raise ValueError(f"clip {i}: expected source, frames and optional reverse and repeat")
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
        total += (end - first) * repeat
        if total > 100_000_000:
            raise ValueError("edited duration exceeds 100000000 frames")
        clips.append((source, first, end, reverse, repeat))
    return rate, clips


def edit_plan(rate, clips):
    # Merge intervals without expanding repeats or allocating per output frame.
    ranges = {}
    total = 0
    for source, first, end, _, repeat in clips:
        ranges.setdefault(str(source), []).append((first, end))
        total += (end - first) * repeat
    distinct = 0
    for source, intervals in ranges.items():
        merged = []
        for first, end in sorted(intervals):
            if merged and first <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([first, end])
        ranges[source] = merged
        distinct += sum(end - first for first, end in merged)
    return {"fps": str(rate), "frames": total, "source_frames": distinct, "ranges": ranges}
