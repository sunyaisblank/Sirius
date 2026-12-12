"""Compare a built sirius_blend library against the portable assembler."""

import importlib.util
from pathlib import Path
import random
import struct
import sys
import tempfile
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from sequence_edit import Clip, Transition
from sequence_transition import native_processor, scalar_strip, transition_image

SPEC = importlib.util.spec_from_file_location("movie", ROOT / "scripts/assemble-sequence.py")
movie = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(movie)


class NativeBlendTest(unittest.TestCase):
    def compare(self, left, right, stride, weights, vertical=False, y=0):
        expected = scalar_strip(bytearray(left), bytearray(right), stride, weights, vertical, y)
        actual = self.process(bytearray(left), bytearray(right), stride, weights, vertical, y)
        self.assertEqual(actual, expected)

    def test_all_code_pairs_and_alpha_pairs(self):
        # Each 256x256 strip enumerates all pairs, including zero alpha.
        left, right = bytearray(), bytearray()
        for i in range(256):
            left.append(0)
            right.append(0)
            for j in range(256):
                left.extend((i, 255-i, j, 255))
                right.extend((j, i, 255-j, 255))
        self.compare(left, right, 1025, [.5])
        self.compare(left, right, 1025, [1/17])
        for row in range(256):
            for col in range(256):
                index = row * 1025 + 4 * col + 4
                left[index], right[index] = row, col
        self.compare(left, right, 1025, [.5])
        self.compare(left, right, 1025, [i / 255 for i in range(256)])
        self.compare(left, right, 1025, [0, 1] + [i / 255 for i in range(256)], True, 2)

    def test_strips_and_transition_masks(self):
        rng = random.Random(45281)
        width, height = 519, 141
        header = struct.pack(">II5B", width, height, 8, 6, 0, 0, 0)

        def image():
            rows = [bytes([i % 2]) + rng.randbytes(4 * width) for i in range(height)]
            return header, 24, zlib.compress(b"".join(rows))

        a, b = image(), image()
        for kind in ("dissolve", "wipe-down", "wipe-left", "wipe-up", "wipe-right"):
            transition = Transition(5, kind, "smooth", 0 if kind == "dissolve" else .625)
            for step in (1, 3, 5):
                expected = transition_image(a, b, transition, step, scalar_strip)
                self.assertEqual(transition_image(a, b, transition, step, self.process), expected)

    def test_rejects_malformed_input(self):
        for left, right, stride, mask in [(bytes(4), bytes(5), 5, [0]),
                                           (bytes(6), bytes(6), 6, [.5]),
                                           (bytes(5), bytes(5), 5, [0, 1]),
                                           (bytes(5), bytes(5), 5, [float("nan")]),
                                           (bytes(5), bytes([2, 0, 0, 0, 0]), 5, [0])]:
            with self.assertRaises(ValueError):
                self.process(bytearray(left), bytearray(right), stride, mask, False, 0)

    def test_threaded_partial_export(self):
        (ROOT / "out").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=ROOT / "out") as directory:
            root = Path(directory)
            path = root / "shot.png"
            header = struct.pack(">II5B", 8, 1, 8, 6, 0, 0, 0)
            frames = [zlib.compress(bytes([0] + [i, 255-i, 13, 97]*8)) for i in range(12)]
            movie.write_animation(path, header, movie.frame_rate("24"), frames)
            clips = [Clip(path, 0, 12, False, 1),
                     Clip(path, 0, 12, True, 1, Transition(10, "wipe-left", "smooth", .5))]
            expected = list(movie.edited_images(24, clips, processor=scalar_strip))
            output = root / "cut.png"
            movie.assemble(None, output, None, None, [], None, None, (24, clips),
                           timeline=(3, 11), blend_library=self.library, blend_workers=3)
            self.assertEqual(list(movie.read_images(output, None)), expected[3:11])


if __name__ == "__main__":
    NativeBlendTest.library = Path(sys.argv.pop(1))
    NativeBlendTest.process = staticmethod(native_processor(NativeBlendTest.library))
    unittest.main()
