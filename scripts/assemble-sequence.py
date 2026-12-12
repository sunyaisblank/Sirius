#!/usr/bin/env python3
"""Assemble Sirius RGBA frames into a looping APNG without re-encoding pixels."""

import argparse
from fractions import Fraction
import os
from pathlib import Path
import struct
import tempfile
import zlib


PNG = b"\x89PNG\r\n\x1a\n"


def chunk(output, tag, payload):
    output.write(struct.pack(">I", len(payload)))
    output.write(tag)
    output.write(payload)
    output.write(struct.pack(">I", zlib.crc32(payload, zlib.crc32(tag))))


def read_frame(path):
    # Sirius writes non-interlaced RGBA8 with a single IDAT. Accept only this
    # layout so no colour, orientation or animation metadata gets discarded.
    with path.open("rb") as stream:
        if stream.read(8) != PNG:
            raise ValueError(f"{path}: invalid PNG signature")
        for tag in (b"IHDR", b"IDAT", b"IEND"):
            prefix = stream.read(8)
            if prefix[4:] != tag:
                raise ValueError(f"{path}: expected {tag.decode()}")
            size = int.from_bytes(prefix[:4], "big")
            data = stream.read(size)
            crc = zlib.crc32(data, zlib.crc32(tag))
            if len(data) != size or stream.read(4) != struct.pack(">I", crc):
                raise ValueError(f"{path}: corrupt {tag.decode()}")
            if tag == b"IHDR":
                if len(data) != 13 or data[8:] != bytes((8, 6, 0, 0, 0)):
                    raise ValueError(f"{path}: expected Sirius RGBA8")
                header = data
            elif tag == b"IDAT":
                if not data:
                    raise ValueError(f"{path}: empty image")
                pixels = data
            elif data or stream.read(1):
                raise ValueError(f"{path}: unexpected data at end of image")
    return header, pixels


def assemble(pattern, output, first, end, fps):
    if pattern.name.count("{frame}") != 1 or "{frame}" in str(pattern.parent):
        raise ValueError("input filename needs one {frame}")
    if not 0 <= first < end <= 100_000_000:
        raise ValueError("expected 0 <= first < end <= 100000000")
    if fps <= 0 or max(fps.numerator, fps.denominator) > 65535:
        raise ValueError("frame rate must have a positive 16-bit numerator and denominator")
    if output.suffix.lower() not in (".png", ".apng"):
        raise ValueError("use a .png or .apng destination")
    if os.path.lexists(output):
        raise FileExistsError(f"destination already exists: {output}")

    # Final publication must not overwrite another assembler's completed file.
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".sirius-") as directory:
        pending = Path(directory) / "animation"
        with pending.open("xb") as stream:
            sequence = 0
            for index in range(first, end):
                path = pattern.with_name(pattern.name.replace("{frame}", f"{index:08}"))
                header, pixels = read_frame(path)
                if index == first:
                    original = header
                    width, height = struct.unpack(">II", header[:8])
                    if not width or not height:
                        raise ValueError(f"{path}: invalid image dimensions")
                    stream.write(PNG)
                    chunk(stream, b"IHDR", header)
                    chunk(stream, b"acTL", struct.pack(">II", end - first, 0))
                elif header != original:
                    raise ValueError(f"{path}: frame dimensions changed")
                control = struct.pack(">IIIIIHHBB", sequence, width, height, 0, 0,
                                      fps.denominator, fps.numerator, 0, 0)
                chunk(stream, b"fcTL", control)
                sequence += 1
                if index == first:
                    chunk(stream, b"IDAT", pixels)
                else:
                    chunk(stream, b"fdAT", struct.pack(">I", sequence) + pixels)
                    sequence += 1
            chunk(stream, b"IEND", b"")
        os.link(pending, output)


def frame_rate(value):
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError("expected a numeric frame rate") from error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pattern", type=Path, help="Sirius input pattern containing {frame}")
    parser.add_argument("--frames", type=int, nargs=2, required=True, metavar=("FIRST", "END"),
                        help="absolute frame range, excluding END")
    parser.add_argument("--fps", type=frame_rate, required=True, help="playback rate, e.g. 24 or 24000/1001")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        assemble(args.pattern, args.output, *args.frames, args.fps)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
