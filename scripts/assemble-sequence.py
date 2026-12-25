#!/usr/bin/env python3
"""Assemble Sirius frames or looping APNG shots into APNG, PNG-in-MOV or H.264 MP4."""

import argparse
from array import array
from contextlib import closing, nullcontext
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import zlib

from spherical_video import spherical_metadata, tag_video
from sequence_edit import EditRanges, edit_plan, edit_windows, move_new, read_edit, source_ranges
from sequence_transition import native_processor, transition_image


PNG = b"\x89PNG\r\n\x1a\n"
SRGB = b"\0"  # sRGB chunk payload: perceptual rendering intent.


def chunk(output, tag, payload):
    output.write(struct.pack(">I", len(payload)))
    output.write(tag)
    output.write(payload)
    output.write(struct.pack(">I", zlib.crc32(payload, zlib.crc32(tag))))


def read_chunk(stream, tag, length=None):
    prefix = stream.read(8)
    size = int.from_bytes(prefix[:4], "big")
    if prefix[4:] != tag or (length is not None and size != length) or size > 0x7fffffff:
        raise ValueError(f"{stream.name}: expected {tag.decode()}")
    data = stream.read(size)
    crc = zlib.crc32(data, zlib.crc32(tag))
    if len(data) != size or stream.read(4) != struct.pack(">I", crc):
        raise ValueError(f"{stream.name}: corrupt {tag.decode()}")
    return data


def read_images(path, fps, record=None):
    # Accept the exact single-IDAT Sirius layout and full-frame APNGs we write.
    with path.open("rb") as stream:
        if stream.read(8) != PNG:
            raise ValueError(f"{path}: invalid PNG signature")
        header = read_chunk(stream, b"IHDR", 13)
        width, height = struct.unpack(">II", header[:8])
        if not width or not height or header[8:] != bytes((8, 6, 0, 0, 0)):
            raise ValueError(f"{path}: expected Sirius RGBA8")
        # Older Sirius images carry no colour declaration.
        position = stream.tell()
        tag = stream.read(8)[4:]
        stream.seek(position)
        if tag == b"sRGB" and read_chunk(stream, b"sRGB", 1) != SRGB:
            raise ValueError(f"{path}: unexpected sRGB rendering intent")
        animated = fps is None
        count = 1
        if animated:
            count, plays = struct.unpack(">II", read_chunk(stream, b"acTL", 8))
            if not count or plays:
                raise ValueError(f"{path}: expected looping Sirius animation")
        for index in range(count):
            if animated:
                control = struct.unpack(">IIIIIHHBB", read_chunk(stream, b"fcTL", 26))
                delay, scale = control[5:7]
                expected = (max(0, 2 * index - 1), width, height, 0, 0, delay, scale, 0, 0)
                if not delay or not scale or control != expected:
                    raise ValueError(f"{path}: invalid frame control at {index}")
                fps = Fraction(scale, delay)
            if record is not None:
                record(index, stream.tell())
            yield header, fps, read_pixels(stream, index)
        read_chunk(stream, b"IEND", 0)
        if stream.read(1):
            raise ValueError(f"{path}: unexpected trailing data")


def read_pixels(stream, index):
    if index:
        data = read_chunk(stream, b"fdAT")
        if data[:4] != struct.pack(">I", 2 * index):
            raise ValueError(f"{stream.name}: invalid frame sequence at {index}")
        pixels = data[4:]
    else:
        pixels = read_chunk(stream, b"IDAT")
    if not pixels:
        raise ValueError(f"{stream.name}: empty image")
    return pixels


def index_animation(source, rate, ranges):
    # Validate all frame controls, CRCs and IEND, but retain seek offsets
    # only for the union of frames used across the selected clips.
    layout = EditRanges(ranges)
    offsets = array("Q")

    def record(index, position):
        if layout.compact(index) is not None:
            offsets.append(position)

    for count, (header, fps, _) in enumerate(read_images(source, None, record), 1):
        if fps != rate:
            raise ValueError(f"{source}: frame rate changed")
    return header, count, layout, offsets


def clip_images(rate, window, animations, ranges):
    source = window.clip.source
    previous = None
    numbered = "{frame}" in source.name
    if not numbered:
        if source not in animations:
            animations[source] = index_animation(source, rate, ranges[source])
        header, count, layout, offsets = animations[source]
        if window.clip.end > count:
            raise ValueError(f"{source}: edit exceeds animation length")
    with nullcontext() if numbered else source.open("rb") as stream:
        for position in range(window.first, window.end):
            index = window.source_index(position)
            if previous != index:
                if numbered:
                    # Exhaust the reader so the final CRC and trailing data are checked.
                    image, = sources(source, (index, index + 1), rate, [])
                else:
                    stream.seek(offsets[layout.compact(index)])
                    image = header, rate, read_pixels(stream, index)
                previous = index
            yield image


def overlap_images(previous, current, window, processor, workers):
    # Bound both queued inputs and completed outputs. Emitting the oldest
    # future first preserves timeline order even when later frames finish early.
    transition = window.clip.transition
    steps = range(window.first + 1, window.first + 1 + window.incoming)
    if workers == 1 or len(steps) <= 1:
        for step in steps:
            yield transition_image(next(previous), next(current), transition, step, processor)
        return

    from collections import deque
    from concurrent.futures import ThreadPoolExecutor

    pending = deque()
    with ThreadPoolExecutor(max_workers=min(workers, len(steps))) as pool:
        for step in steps:
            pending.append(pool.submit(transition_image, next(previous), next(current),
                                       transition, step, processor))
            if len(pending) == workers:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def edited_images(rate, clips, timeline=None, processor=None, workers=1):
    # Stop at the start of each outgoing overlap. The next clip consumes
    # that tail alongside its own head, without buffering the overlap.
    animations = {}
    current = None
    try:
        windows = edit_windows(clips, timeline)
        ranges = source_ranges(windows)
        for i, window in enumerate(windows):
            previous, current = current, clip_images(rate, window, animations, ranges)
            outgoing = windows[i + 1].incoming if i + 1 < len(windows) else 0
            if previous is not None:
                with closing(previous):
                    yield from overlap_images(previous, current, window, processor, workers)
            for _ in range(window.end - window.first - window.incoming - outgoing):
                yield next(current)
    finally:
        if current is not None:
            current.close()


def sources(pattern, frames, fps, append):
    if "{frame}" not in str(pattern):
        if frames or fps is not None:
            raise ValueError("animations supply their own frame count and rate")
        for path in [pattern, *append]:
            yield from read_images(path, None)
        return
    if pattern.name.count("{frame}") != 1 or "{frame}" in str(pattern.parent):
        raise ValueError("input filename needs one {frame}")
    if not frames or fps is None or append:
        raise ValueError("numbered inputs require --frames and --fps and cannot use --append")
    first, end = frames
    if not 0 <= first < end <= 100_000_000:
        raise ValueError("expected 0 <= first < end <= 100000000")
    if fps <= 0 or max(fps.numerator, fps.denominator) > 65535:
        raise ValueError("frame rate must have a positive 16-bit numerator and denominator")
    for index in range(first, end):
        yield from read_images(pattern.with_name(pattern.name.replace("{frame}", f"{index:08}")), fps)


def write_animation(path, header, fps, images):
    width, height = struct.unpack(">II", header[:8])
    with path.open("xb") as stream:
        stream.write(PNG)
        chunk(stream, b"IHDR", header)
        chunk(stream, b"sRGB", SRGB)
        position = stream.tell()
        chunk(stream, b"acTL", bytes(8))
        for index, pixels in enumerate(images):
            if index > 0x7fffffff:
                raise ValueError("too many animation frames")
            control = struct.pack(">IIIIIHHBB", max(0, 2 * index - 1), width, height,
                                  0, 0, fps.denominator, fps.numerator, 0, 0)
            chunk(stream, b"fcTL", control)
            if index:
                chunk(stream, b"fdAT", struct.pack(">I", 2 * index) + pixels)
            else:
                chunk(stream, b"IDAT", pixels)
        chunk(stream, b"IEND", b"")
        stream.seek(position)
        chunk(stream, b"acTL", struct.pack(">II", index + 1, 0))


class PngStream:
    """Hash exactly the concatenated PNG packets sent to the MOV muxer."""

    def __init__(self, stream):
        self.stream = stream
        self.digest = hashlib.sha256()

    def write(self, data):
        self.stream.write(data)
        self.digest.update(data)

    def verify(self, executable, path):
        # Stream copy may omit frame= entirely in FFmpeg's progress report.
        # Demux without decoding. Each packet includes PNG framing and CRCs.
        command = [executable, "-hide_banner", "-loglevel", "error", "-nostdin", "-xerror",
                   "-i", str(path), "-map", "0:v:0", "-c:v", "copy",
                   "-f", "hash", "-hash", "sha256", "pipe:1"]
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        expected = b"SHA256=" + self.digest.hexdigest().encode("ascii")
        if result.returncode or result.stdout.strip() != expected:
            raise ValueError("incomplete FFmpeg export: MOV packet digest mismatch " +
                             result.stderr[:2048].decode(errors="replace"))


def write_video(path, header, fps, images, threads, crf):
    codec = ["-c:v", "copy"]
    if path.suffix == ".mp4":
        if any(n % 2 for n in struct.unpack(">II", header[:8])):
            raise ValueError("MP4 requires even width and height")
        codec = ["-vf", "scale=in_range=full:out_range=limited:out_color_matrix=bt709:"
                 "flags=accurate_rnd+full_chroma_int,format=yuv420p", "-colorspace", "bt709",
                 "-color_range", "tv", "-color_primaries", "bt709", "-color_trc", "iec61966-2-1",
                 "-c:v", "libx264", "-crf", str(crf), "-threads", str(threads)]
    executable = shutil.which("ffmpeg")
    if not executable:
        try:
            import imageio_ffmpeg
            executable = imageio_ffmpeg.get_ffmpeg_exe()
        except (ImportError, RuntimeError) as error:
            raise ValueError("video requires FFmpeg on PATH or imageio-ffmpeg") from error
    command = [executable, "-hide_banner", "-loglevel", "error", "-nostdin", "-xerror",
               "-nostats", "-progress", "pipe:1", "-filter_threads", str(threads),
               "-threads", "1", "-f", "image2pipe", "-framerate", str(fps), "-c:v", "png",
               "-i", "pipe:0", "-map", "0:v:0", *codec, "-video_track_timescale",
               str(fps.numerator), "-movie_timescale", str(fps.numerator),
               "-movflags", "+faststart", "-n", str(path)]
    # File-backed diagnostics keep a long encode from blocking on a full pipe.
    with tempfile.TemporaryFile(dir=path.parent) as log, tempfile.TemporaryFile(dir=path.parent) as report:
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=report, stderr=log) as process:
            try:
                with process.stdin as pipe:
                    stream = PngStream(pipe) if path.suffix == ".mov" else pipe
                    for count, pixels in enumerate(images, 1):
                        stream.write(PNG)
                        chunk(stream, b"IHDR", header)
                        chunk(stream, b"sRGB", SRGB)
                        chunk(stream, b"IDAT", pixels)
                        chunk(stream, b"IEND", b"")
            except BrokenPipeError:
                process.wait()
                log.seek(0)
                raise ValueError("FFmpeg closed input: " + log.read(2048).decode(errors="replace")) from None
            except BaseException:
                process.kill()
                raise
        log.seek(0)
        report.seek(0)
        progress = dict(line.strip().split(b"=", 1) for line in report if b"=" in line)
        copied = isinstance(stream, PngStream)
        if (process.returncode or progress.get(b"progress") != b"end" or
                ((not copied or b"frame" in progress) and int(progress.get(b"frame", -1)) != count)):
            raise ValueError("incomplete FFmpeg export: " + log.read(2048).decode(errors="replace"))
        if copied:
            stream.verify(executable, path)


def assemble(pattern, output, frames, fps, append, threads, crf, edit=None, spherical=False,
             pose=None, latitude_fov=None, timeline=None, blend_library=None, blend_workers=1):
    if (blend_library or blend_workers != 1) and not edit:
        raise ValueError("blend options require --edit")
    if blend_workers < 1:
        raise ValueError("--blend-workers must be positive")
    if timeline is not None and not edit:
        raise ValueError("--timeline requires --edit")
    suffix = output.suffix.lower()
    if suffix not in (".png", ".apng", ".mov", ".mp4"):
        raise ValueError("use a .png, .apng, .mov or .mp4 destination")
    if os.path.lexists(output):
        raise FileExistsError(f"destination already exists: {output}")
    if suffix != ".mp4" and (threads is not None or crf is not None):
        raise ValueError("--threads and --crf apply only to MP4")
    if threads is not None and threads < 1 or crf is not None and not 0 <= crf <= 51:
        raise ValueError("expected positive threads and CRF in [0, 51]")
    if not spherical and (pose is not None or latitude_fov is not None):
        raise ValueError("sphere pose and latitude FOV require --spherical")
    if spherical and suffix != ".mp4":
        raise ValueError("--spherical requires MP4 output")
    if spherical:
        metadata = spherical_metadata(pose or (0, 0, 0), 180 if latitude_fov is None else latitude_fov)
        if pattern and pattern.suffix.lower() == ".mp4":
            if frames or fps is not None or append or edit or threads is not None or crf is not None:
                raise ValueError("tagging an existing MP4 excludes editing and encoding options")
            with tempfile.TemporaryDirectory(dir=output.parent, prefix=".sirius-") as directory:
                pending = Path(directory) / "spherical.mp4"
                tag_video(pattern, pending, metadata)
                move_new(pending, output)
            return
    if edit:
        processor = native_processor(blend_library) if blend_library else None
        inputs = edited_images(*edit, timeline, processor, blend_workers)
    else:
        inputs = sources(pattern, frames, fps, append)
    header, rate, first = next(inputs)

    def images():
        yield first
        for other, cadence, pixels in inputs:
            if (other, cadence) != (header, rate):
                raise ValueError("frame dimensions or rate changed")
            yield pixels

    with closing(inputs), tempfile.TemporaryDirectory(dir=output.parent, prefix=".sirius-") as directory:
        pending = Path(directory) / ("animation" + suffix)
        if suffix in (".png", ".apng"):
            write_animation(pending, header, rate, images())
        else:
            write_video(pending, header, rate, images(), threads or 4, 16 if crf is None else crf)
        if spherical:
            tagged = pending.with_name("spherical.mp4")
            tag_video(pending, tagged, metadata)
            pending = tagged
        move_new(pending, output)


def frame_rate(value):
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError("expected a numeric frame rate") from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pattern", nargs="?", type=Path, help="Sirius APNG, MP4 for spherical tagging, or input pattern containing {frame}")
    parser.add_argument("--edit", type=Path, help="JSON edit list of numbered frames and/or APNG shots")
    parser.add_argument("--timeline", type=int, nargs=2, metavar=("FIRST", "END"),
                        help="select output frames of --edit, excluding END")
    parser.add_argument("--blend-library", type=Path,
                        help="use a trusted local sirius_blend shared library for transitions")
    parser.add_argument("--blend-workers", type=int, default=1,
                        help="maximum simultaneous transition frames (default 1)")
    parser.add_argument("--plan", action="store_true", help="list required source ranges without reading images")
    parser.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "END"),
                        help="absolute frame range, excluding END")
    parser.add_argument("--fps", type=frame_rate, help="playback rate, e.g. 24 or 24000/1001")
    parser.add_argument("-o", "--output", type=Path)
    parser.add_argument("--append", action="append", type=Path, default=[], help="add another Sirius APNG")
    parser.add_argument("--threads", type=int, help="MP4 encoder and filter threads per pool (default 4)")
    parser.add_argument("--crf", type=int, help="MP4 quality, lower is better (default 16)")
    parser.add_argument("--spherical", action="store_true",
                        help="tag equirectangular MP4 output or copy an existing Sirius MP4 with tags")
    parser.add_argument("--sphere-pose", type=float, nargs=3, metavar=("YAW", "PITCH", "ROLL"),
                        help="Spherical Video V2 pose in degrees")
    parser.add_argument("--latitude-fov", type=float, help="vertical coverage in degrees (default 180)")
    args = parser.parse_args()
    try:
        if args.timeline and not args.edit:
            parser.error("--timeline requires --edit")
        if args.edit and (args.pattern or args.frames or args.fps is not None or args.append):
            parser.error("--edit supplies its own sources, frames and fps")
        edit = read_edit(args.edit) if args.edit else None
        if args.plan:
            if (not edit or args.output or args.blend_library or args.blend_workers != 1
                    or args.threads is not None or args.crf is not None
                    or args.spherical or args.sphere_pose or args.latitude_fov is not None):
                parser.error("--plan requires --edit without output options")
            print(json.dumps(edit_plan(*edit, args.timeline), indent=2))
            return
        if not args.output or not (args.pattern or edit):
            parser.error("supply input or --edit and -o OUTPUT")
        assemble(args.pattern, args.output, args.frames, args.fps, args.append, args.threads, args.crf, edit,
                 args.spherical, args.sphere_pose, args.latitude_fov, args.timeline,
                 args.blend_library, args.blend_workers)
    except (OSError, ValueError, argparse.ArgumentTypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
