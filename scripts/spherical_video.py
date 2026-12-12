"""Tag a single-track, nonfragmented Sirius H.264 export without transcoding."""

from dataclasses import dataclass
import struct


def box(kind, payload):
    return struct.pack(">I4s", len(payload) + 8, kind) + payload


def spherical_metadata(pose, fov):
    """Google Spherical Video V2, monoscopic with a symmetric latitude crop."""
    if len(pose) != 3 or any(not abs(v) <= bound for v, bound in zip(pose, (180, 90, 180))):
        raise ValueError("sphere pose limits are ±180 yaw, ±90 pitch and ±180 roll")
    if not 1 <= fov <= 180:
        raise ValueError("latitude FOV must be in [1, 180]")
    angles = struct.pack(">iii", *(round(v * 65536) for v in pose))
    crop = round((180 - fov) / 360 * 2**32)
    version = bytes(4)
    header = box(b"svhd", version + b"Sirius\0")
    projection = box(b"prhd", version + angles)
    projection += box(b"equi", version + struct.pack(">IIII", crop, crop, 0, 0))
    return box(b"st3d", version + b"\0") + box(b"sv3d", header + box(b"proj", projection))


@dataclass(frozen=True)
class Atom:
    kind: bytes
    start: int
    data: int
    end: int


def read_at(stream, position, size):
    stream.seek(position)
    data = stream.read(size)
    if len(data) != size:
        raise ValueError("truncated MP4")
    return data


def atoms(stream, start, end):
    while start < end:
        if end - start < 8:
            raise ValueError("incomplete MP4 box")
        size, kind = struct.unpack(">I4s", read_at(stream, start, 8))
        data = start + 8
        if size == 1:
            size, = struct.unpack(">Q", read_at(stream, data, 8))
            data += 8
        if size < data - start or size > end - start:
            raise ValueError("invalid MP4 box size")
        yield Atom(kind, start, data, start + size)
        start += size


def select(stream, start, end, wanted, forbidden=()):
    found = None
    for item in atoms(stream, start, end):
        if item.kind in forbidden:
            raise ValueError(f"unsupported or already tagged MP4 box {item.kind!r}")
        if item.kind in wanted:
            if found is not None:
                raise ValueError("expected a single Sirius video track and sample description")
            found = item
    if found is None:
        raise ValueError(f"missing MP4 box {wanted!r}")
    return found


def copy_span(stream, dest, end):
    while stream.tell() < end:
        data = stream.read(min(1024 * 1024, end - stream.tell()))
        if not data:
            raise ValueError("truncated MP4 during copy")
        dest.write(data)


def tag_video(source, destination, metadata):
    """Expand the visual sample entry and relocate chunk offsets in bounded memory."""
    with source.open("rb") as stream:
        length = stream.seek(0, 2)
        movie = select(stream, 0, length, (b"moov",), (b"moof", b"sidx", b"mfra"))
        media = select(stream, 0, length, (b"mdat",))
        parents = [movie]
        for kind in (b"trak", b"mdia", b"minf", b"stbl"):
            parent = parents[-1]
            parents.append(select(stream, parent.data, parent.end, (kind,), (b"mvex", b"uuid")))
        table = parents[-1]
        offsets = select(stream, table.data, table.end, (b"stco", b"co64"), (b"saio",))
        descriptions = select(stream, table.data, table.end, (b"stsd",))
        if read_at(stream, descriptions.data, 8) != struct.pack(">II", 0, 1):
            raise ValueError("expected one MP4 sample description")
        video = select(stream, descriptions.data + 8, descriptions.end, (b"avc1",))
        if video.start != descriptions.data + 8 or video.end != descriptions.end:
            raise ValueError("unexpected MP4 sample description layout")
        # The fixed VisualSampleEntry fields precede codec configuration.
        codec = select(stream, video.data + 78, video.end, (b"avcC",),
                       (b"sv3d", b"st3d", b"uuid", b"sinf"))
        flags, count = struct.unpack(">II", read_at(stream, offsets.data, 8))
        stride = 4 if offsets.kind == b"stco" else 8
        if flags or not count or offsets.end - offsets.data != 8 + count * stride:
            raise ValueError("invalid MP4 chunk table")

        # Grow stco to co64 if any relocated byte in mdat could exceed 32 bits.
        faststart = movie.end <= media.start
        promote = faststart and stride == 4 and media.end + len(metadata) > 2**32
        extra = count * 4 if promote else 0
        shift = len(metadata) + extra if faststart else 0
        changes = []
        for item in parents + [descriptions, video, offsets]:
            growth = extra if item == offsets else len(metadata) + (extra if item in parents else 0)
            size = item.end - item.start + growth
            kind = b"co64" if item == offsets and promote else item.kind
            if item.data - item.start == 16:
                header = struct.pack(">I4sQ", 1, kind, size)
            elif size < 2**32:
                header = struct.pack(">I4s", size, kind)
            else:
                raise ValueError("MP4 metadata exceeds its box size field")
            changes.append((item.start, item.data, header))
        changes.append((codec.end, codec.end, metadata))
        changes.append((offsets.data + 8, offsets.end, None))
        with destination.open("xb") as dest:
            stream.seek(0)
            for start, end, replacement in sorted(changes):
                copy_span(stream, dest, start)
                if replacement is not None:
                    dest.write(replacement)
                    stream.seek(end)
                    continue
                while stream.tell() < end:
                    block = read_at(stream, stream.tell(), min(65536, end - stream.tell()))
                    code = "I" if stride == 4 else "Q"
                    values = struct.unpack(f">{len(block) // stride}{code}", block)
                    if any(not media.data <= n < media.end for n in values):
                        raise ValueError("MP4 chunk lies outside media data")
                    code = "Q" if promote or stride == 8 else "I"
                    dest.write(struct.pack(f">{len(values)}{code}", *(n + shift for n in values)))
            copy_span(stream, dest, length)
            if dest.tell() != length + len(metadata) + extra:
                raise ValueError("incomplete spherical MP4")
