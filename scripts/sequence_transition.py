"""Blend completed Sirius RGBA8 exposures in linear display light."""

from bisect import bisect_right
from functools import lru_cache
import struct
import zlib


def linear(code):
    value = code / 255
    return value / 12.92 if value <= 0.04045 else ((value + 0.055) / 1.055) ** 2.4


# Invert the sRGB half-code boundaries for nearest-code quantisation.
LIGHT = tuple(linear(i) for i in range(256))
THRESHOLDS = tuple(linear(i + 0.5) for i in range(255))


def mask(transition, step, width, height):
    progress = step / (transition.frames + 1)
    if transition.curve == "smooth":
        progress = progress * progress * (3 - 2 * progress)
    if transition.kind == "dissolve":
        return [progress], False
    vertical = transition.kind in ("wipe-up", "wipe-down")
    size = height if vertical else width
    feather = transition.feather
    edge = progress * (1 + feather)

    def coverage(i):
        distance = edge - (i + 0.5) / size
        if not feather:
            return float(distance >= 0)
        return min(1., max(0., distance / feather))

    values = [coverage(i) for i in range(size)]
    if transition.kind in ("wipe-left", "wipe-up"):
        values.reverse()
    return values, vertical


def strips(pixels, stride, height, rows):
    """Inflate bounded strips. Reject short, oversized and concatenated streams."""
    decoder = zlib.decompressobj()
    position = 0
    try:
        for y in range(0, height, rows):
            size = stride * min(rows, height - y)
            raw = bytearray()
            while len(raw) < size:
                data = decoder.unconsumed_tail
                if not data:
                    data = pixels[position:position + 65536]
                    position += len(data)
                if not data or decoder.eof:
                    raise ValueError("incomplete transition scanlines")
                raw.extend(decoder.decompress(data, size - len(raw)))
            yield raw
        extra = decoder.decompress(decoder.unconsumed_tail + pixels[position:], 1)
        if extra or not decoder.eof or decoder.unused_data:
            raise ValueError("invalid transition image length")
    except zlib.error as error:
        raise ValueError("invalid compressed transition image") from error


def unfilter(raw, stride):
    for row in range(0, len(raw), stride):
        predictor = raw[row]
        if predictor == 1:
            for j in range(row + 5, row + stride):
                raw[j] = (raw[j] + raw[j - 4]) & 255
        elif predictor:
            raise ValueError("transitions require Sirius PNG None or Sub rows")
        raw[row] = 0


def scalar_strip(left, right, stride, weights, vertical, y):
    unfilter(left, stride)
    unfilter(right, stride)
    for row in range(0, len(left), stride):
        for x, i in enumerate(range(row + 1, row + stride, 4)):
            t = weights[0] if len(weights) == 1 else weights[y if vertical else x]
            if t == 0:
                continue
            if t == 1:
                left[i:i + 4] = right[i:i + 4]
                continue
            a = left[i + 3] * (1 - t)
            b = right[i + 3] * t
            alpha = a + b
            for j in range(i, i + 3):
                light = (LIGHT[left[j]] * a + LIGHT[right[j]] * b) / alpha if alpha else 0
                left[j] = bisect_right(THRESHOLDS, light)
            left[i + 3] = int(alpha + 0.5)
        y += 1
    return left


@lru_cache(maxsize=1)
def strip_processor():
    # Optional vector arithmetic. Both paths share masks, thresholds, strip
    # boundaries and arithmetic order. Plain cuts never import NumPy.
    try:
        import numpy as np
    except ImportError:
        return scalar_strip
    light, thresholds = np.asarray(LIGHT), np.asarray(THRESHOLDS)

    def decode(raw, stride):
        rows = np.frombuffer(raw, dtype=np.uint8).reshape(-1, stride)
        if np.any(rows[:, 0] > 1):
            raise ValueError("transitions require Sirius PNG None or Sub rows")
        sub = rows[:, 0] == 1
        values = rows[:, 1:].reshape(len(rows), -1, 4)
        values[sub] = np.cumsum(values[sub], axis=1, dtype=np.uint8)
        rows[:, 0] = 0
        return values

    def vector_strip(left, right, stride, weights, vertical, y):
        old = decode(left, stride)
        new = decode(right, stride)
        t = np.asarray(weights[y:y + len(old)])[:, None] if vertical else np.asarray(weights)
        a = old[:, :, 3] * (1 - t)
        b = new[:, :, 3] * t
        alpha = a + b
        denominator = np.where(alpha == 0, 1., alpha)
        for c in range(3):
            value = (light[old[:, :, c]] * a + light[new[:, :, c]] * b) / denominator
            code = np.searchsorted(thresholds, value, side="right")
            old[:, :, c] = np.where(t == 0, old[:, :, c], np.where(t == 1, new[:, :, c], code))
        old[:, :, 3] = alpha + .5
        return left

    return vector_strip


def native_processor(path):
    """Load the versioned CPU strip processor from an explicitly chosen build."""
    import ctypes as ct

    library = ct.CDLL(str(path.resolve(strict=True)))
    try:
        blend = library.sirius_blend_rgba8_v1
    except AttributeError as error:
        raise ValueError("expected a Sirius RGBA8 v1 blend library") from error
    byte, real, size = ct.c_ubyte, ct.c_double, ct.c_size_t
    blend.argtypes = (ct.POINTER(byte), ct.POINTER(byte), size, size, ct.POINTER(real),
                      size, ct.c_int, ct.POINTER(real), ct.POINTER(real), ct.POINTER(byte))
    blend.restype = ct.c_int
    light = (real * 256)(*LIGHT)
    thresholds = (real * 255)(*THRESHOLDS)
    # Each bin must require at most one comparison in the native quantizer.
    if any(b - a <= 1 / 4096 for a, b in zip(THRESHOLDS, THRESHOLDS[1:])):
        raise ValueError("blend thresholds are too close for RGBA8 v1")
    lower = (byte * 4097)(*(bisect_right(THRESHOLDS, i / 4096) for i in range(4097)))

    def process(left, right, stride, weights, vertical, y):
        if len(left) != len(right) or stride < 5:
            raise ValueError("invalid blend strip dimensions")
        if vertical:
            weights = weights[y:y + len(left) // stride]
        mask = (real * len(weights))(*weights)
        buffer = byte * len(left)
        status = blend(buffer.from_buffer(left), buffer.from_buffer(right), len(left), stride,
                       mask, len(mask), vertical, light, thresholds, lower)
        if status == 2:
            raise ValueError("transitions require Sirius PNG None or Sub rows")
        if status:
            raise ValueError("invalid blend strip dimensions or weights")
        return left

    return process


def transition_image(outgoing, incoming, transition, step, processor=None):
    header, rate, old = outgoing
    if incoming[:2] != (header, rate):
        raise ValueError("frame dimensions or rate changed during transition")
    width, height = struct.unpack(">II", header[:8])
    if max(width, height) > 8192:
        raise ValueError("transition exceeds Sirius frame dimensions")
    stride = width * 4 + 1
    rows = max(1, 65536 // width)
    weights, vertical = mask(transition, step, width, height)
    if processor is None:
        processor = strip_processor()
    encoder = zlib.compressobj(1)
    output = bytearray()
    pairs = zip(strips(old, stride, height, rows), strips(incoming[2], stride, height, rows), strict=True)
    for i, (left, right) in enumerate(pairs):
        output.extend(encoder.compress(processor(left, right, stride, weights, vertical, i * rows)))
    output.extend(encoder.flush())
    return header, rate, bytes(output)
