#!/usr/bin/env python3
"""Exercise the operator workflow with child processes that never render."""

import argparse
import contextlib
import errno
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile
import zlib
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
SCRIPT = ROOT / "scripts" / "render.py"
SPEC = importlib.util.spec_from_file_location("render_workflow", SCRIPT)
workflow = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(workflow)
PROVISION = importlib.util.spec_from_file_location("provision_release", ROOT / "scripts/provision-release.py")
provision = importlib.util.module_from_spec(PROVISION)
PROVISION.loader.exec_module(provision)
RUN = subprocess.run
# A grandchild which keeps one file open, so Windows cannot delete it.
HOLD_FILE = ("import sys, time; from pathlib import Path; held = open(sys.argv[1], 'ab'); "
             "Path(sys.argv[2]).touch(); time.sleep(20)")


def interrupting_launcher(ready):
    """Deliver Ctrl+Break inside the launcher, with or without a console."""
    return ("import _thread, signal, sys, threading, time\nfrom pathlib import Path\n"
            f"sys.path.insert(0, {str(ROOT / 'scripts')!r})\n"
            "def interrupt():\n"
            f"    while not Path({str(ready)!r}).exists():\n"
            "        time.sleep(.01)\n"
            "    _thread.interrupt_main(signal.SIGBREAK)\n"
            "threading.Thread(target=interrupt, daemon=True).start()\n")


class RenderWorkflowTest(unittest.TestCase):
    def setUp(self):
        (ROOT / "out").mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(prefix="render-workflow-", dir=ROOT / "out")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name) / "checkout with spaces"
        self.root.mkdir()
        (self.root / "CMakePresets.json").write_bytes((ROOT / "CMakePresets.json").read_bytes())
        self.addCleanup(patch.stopall)
        patch.object(workflow, "ROOT", self.root).start()
        self.args = argparse.Namespace(binary=Path(sys.executable), preset="linux-gcc",
                                      config="Release", scene=["kerr", "wormhole"], all=False,
                                      width=128, height=128, samples=1, backend="cpu", format="png")
        self.output = io.StringIO()
        self.stack = contextlib.ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(contextlib.redirect_stdout(self.output))
        self.stack.enter_context(contextlib.redirect_stderr(self.output))

    def sequence_fixture(self):
        spec = importlib.util.spec_from_file_location("sequence_job", ROOT / "scripts/render-sequence.py")
        job = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(job)
        binary = self.root / "sirius"
        binary.write_bytes(b"renderer")
        sky = self.root / "resources/assets/Starfield.png"
        sky.parent.mkdir(parents=True)
        sky.write_bytes(b"texture")
        program = self.root / "scene.json"
        program.write_text("{}")
        output = self.root / "render"
        args = argparse.Namespace(binary=binary, output=output, sequence=program, backend="cpu",
                                  chunk_size=3, worker=(1, 2), worker_weights=None, balance=False, frames=(5, 13), options=["--", "-w", "128"],
                                  format="exr", settings=None, orbit_map_in=None, shared_map_mib=None,
                                  adaptive_orbit_mib=None, trace_weight=None, plan_only=False, verify_only=False)
        return job, args

    def sequence_renderer(self):
        calls = []

        def render(command, env):
            if "--plan-sequence" in command:
                return {"state": "Planned", "first": 5, "end": 13, "fps": 24}
            offset = command.index("--frames")
            first, end = map(int, command[offset + 1:offset + 3])
            calls.append((first, end))
            pattern = command[command.index("-o") + 1]
            for index in range(first, end):
                Path(pattern.replace("{frame}", f"{index:08}")).write_bytes(bytes([index]))
            return {"sequence": {"first": first, "end": end, "completed": end - first}}

        return calls, render

    def development_fixture(self):
        job, args = self.sequence_fixture()
        _, render = self.sequence_renderer()
        args.worker = (0, 1)
        with patch.object(job, "invoke", render):
            raw = job.run(args)
        args.develop, args.output = args.output, self.root / "grade"
        args.frames, args.format, args.options = None, "png", ["--", "--film"]
        calls = []

        def develop(command, env):
            self.assertNotIn("--backend", command)
            self.assertEqual(command[command.index("render") + 1], "--develop")
            offset = command.index("--frames")
            low, high = map(int, command[offset + 1:offset + 3])
            planning = "--plan-sequence" in command
            if not planning:
                calls.append((low, high))
                render(command, env)
            return dict(state="Planned" if planning else "Complete", first=low, end=high,
                        frames=high-low, width=384, height=192, fps=24)

        return job, args, raw["job"], calls, develop

    def test_development_binds_radiance_and_repartitions_resumed_work(self):
        job, args, raw, calls, develop = self.development_fixture()
        args.sequence = None
        args.worker, args.worker_weights = (1, 2), [1, 3]
        with patch.object(job, "invoke", develop):
            args.plan_only = True
            plan = job.run(args)
            self.assertEqual(plan["source_job"], raw)
            self.assertEqual(plan["primary"], {"first": 7, "end": 13, "frames": 6})
            self.assertFalse((args.output / "job.json").exists())
            self.assertFalse(calls)
            args.plan_only = False
            self.assertEqual(job.run(args)["rendered"], 6)
            self.assertEqual(calls, [(7, 10), (10, 13)])
            args.worker, args.worker_weights = (0, 1), None
            self.assertEqual(job.run(args)["verified"], 6)
            self.assertEqual(calls[-1], (5, 7))
            image, stamp = job.frame_paths(args.output, 7, "png")
            image.unlink()
            self.assertEqual(job.run(args)["rendered"], 1)
            self.assertEqual(calls[-1], (7, 8))
            args.verify_only = True
            self.assertEqual(job.run(args)["verified"], 8)
            src, receipt = job.frame_paths(args.develop, 7, "exr")
            self.assertEqual(json.loads(stamp.read_bytes())["source_sha256"], job.digest(src))
            src.write_bytes(b"replacement")
            with self.assertRaisesRegex(ValueError, "source checksum mismatch"):
                job.run(args)
            receipt.write_bytes(job.encode(job.receipt(raw, 7, job.digest(src))))
            with self.assertRaisesRegex(ValueError, "checksum mismatch at .*grade"):
                job.run(args)
            self.assertEqual(len(calls), 4)

    def test_development_edit_skips_unused_sources_and_reuses_frames(self):
        job, args, _, calls, develop = self.development_fixture()
        args.edit = self.root / "edit.json"
        args.worker, args.worker_weights, args.balance = (0, 2), [1, 1], True
        clips = [{"source": "grade/frame-{frame}.png", "frames": span}
                 for span in ([10, 12], [5, 7])]
        args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
        job.frame_paths(args.develop, 8, "exr")[0].unlink()
        with patch.object(job, "invoke", develop):
            result = job.run(args)
            self.assertEqual(result["primary"], {"ranges": [(5, 7)], "frames": 2})
            self.assertEqual(result["assisted"], 2)
            self.assertEqual(sorted(calls), [(5, 7), (10, 12)])
            clips[0]["frames"] = [10, 13]
            args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
            args.worker, args.worker_weights, args.balance = (0, 1), None, False
            self.assertEqual(job.run(args)["verified"], 4)
            self.assertEqual(calls[-1], (12, 13))
            args.edit = None
            args.frames = [4, 8]
            with self.assertRaisesRegex(ValueError, "outside EXR"):
                job.run(args)

    def test_development_never_publishes_a_changed_or_incomplete_chunk(self):
        job, args, _, calls, develop = self.development_fixture()
        src, _ = job.frame_paths(args.develop, 7, "exr")

        def inconsistent(command, env):
            result = develop(command, env)
            if "--plan-sequence" not in command:
                if len(calls) == 1:
                    result["frames"] -= 1
                else:
                    src.write_bytes(b"concurrent change")
            return result

        with patch.object(job, "invoke", inconsistent):
            with self.assertRaisesRegex(ValueError, "inconsistent EXR"):
                job.run(args)
            with self.assertRaisesRegex(ValueError, "changed during development"):
                job.run(args)
            self.assertFalse(list(args.output.glob("*.png")))
            self.assertFalse(list((args.output / "checksums").glob("*.json")))
            args.adaptive_orbit_mib = 16
            with self.assertRaisesRegex(ValueError, "without tracing"):
                job.run(args)

    def test_edit_workers_lock_absolute_frames_and_reuse_changed_selections(self):
        job, args = self.sequence_fixture()
        args.frames, args.format = None, "png"
        args.edit = self.root / "edit.json"
        args.worker_weights, args.balance = [1, 1], True
        args.chunk_size = 8
        pattern = "render/frame-{frame}.png"
        clips = [{"source": pattern, "frames": [10, 14], "reverse": True},
                 {"source": pattern, "frames": [5, 7], "repeat": 3,
                  "transition": {"frames": 3, "curve": "smooth"}},
                 {"source": pattern, "frames": [11, 13]},
                 {"source": "different.png", "frames": [20, 25]}]
        args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
        calls, render = self.sequence_renderer()
        plans = []

        def invoke(command, env):
            if "--plan-sequence" not in command:
                return render(command, env)
            i = command.index("--frames")
            low, high = map(int, command[i + 1:i + 3])
            plans.append((low, high))
            return dict(state="Planned", first=low, end=high, fps=24, camera_poses=high-low,
                        total_samples_per_pixel=high-low, pose_runs=[[high-low, 1]],
                        spatial_runs=[[high-low, 1]])

        with patch.object(job, "invoke", invoke):
            with patch.object(job, "lock_frames", return_value=True) as locks:
                result = job.run(args)
                self.assertEqual(plans, [(5, 7), (10, 14)])
                self.assertEqual(result["primary"], {"ranges": [(11, 14)], "poses": 3})
                self.assertEqual(result["assisted"], 3)
                self.assertEqual(result["rendered"], 6)
                self.assertEqual([c.args[1:3] for c in locks.call_args_list], calls)
                self.assertEqual(sorted(calls), [(5, 7), (10, 11), (11, 14)])
            args.worker, args.worker_weights, args.balance = (0, 1), None, False
            args.timeline = [2, 3]
            args.worker, args.worker_weights = (0, 2), [1, 1]
            args.plan_only = True
            subset = job.run(args)
            self.assertEqual(plans[-2:], [(6, 7), (11, 12)])
            self.assertEqual(subset["job"], result["job"])
            self.assertEqual(subset["frames"], 2)
            self.assertEqual([a["ranges"] for a in subset["allocations"]], [[(6, 7)], [(11, 12)]])
            args.timeline, args.plan_only = None, False
            args.worker, args.worker_weights = (0, 1), None
            # Changing only the overlap preserves the original frame receipts.
            clips[1]["transition"] = {"frames": 2, "type": "wipe-down"}
            args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
            recut = job.run(args)
            self.assertEqual((recut["job"], recut["verified"]), (result["job"], 6))
            clips.append({"source": pattern, "frames": [6, 9]})
            args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
            changed = job.run(args)
            self.assertEqual(changed["job"], result["job"])
            self.assertEqual((changed["rendered"], changed["verified"]), (2, 6))
            self.assertEqual(calls[-1], (7, 9))
            self.assertFalse(job.frame_paths(args.output, 9, "png")[0].exists())
            args.verify_only = True
            self.assertEqual(job.run(args)["verified"], 8)
            args.edit.write_text(json.dumps({"fps": 25, "clips": clips}))
            with self.assertRaisesRegex(ValueError, "rate"):
                job.run(args)
            args.edit.write_text(json.dumps({"fps": 24, "clips": [clips[3]]}))
            with self.assertRaisesRegex(ValueError, "does not reference"):
                job.run(args)

    def test_edit_list_mixes_indexed_animations_and_numbered_exposures(self):
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        assembler = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(assembler)
        header = struct.pack(">II5B", 2, 2, 8, 6, 0, 0, 0)
        pixels = [zlib.compress(bytes([0] + [n, 0, 0, 255]*2)*2) for n in range(6)]
        rate = assembler.frame_rate("24000/1001")
        source = self.root / "take.png"
        assembler.write_animation(source, header, rate, pixels)
        with (self.root / "still-00000009.png").open("wb") as stream:
            stream.write(assembler.PNG)
            for tag, data in [(b"IHDR", header), (b"IDAT", pixels[5]), (b"IEND", b"")]:
                assembler.chunk(stream, tag, data)
        edit = self.root / "cut.json"
        output = self.root / "final.apng"
        clips = [{"source": "take.png", "frames": [1, 4], "reverse": True, "repeat": 2},
                 {"source": "still-{frame}.png", "frames": [9, 10], "repeat": 2},
                 {"source": "take.png", "frames": [0, 2]}]
        edit.write_text(json.dumps({"fps": str(rate), "clips": clips}))
        command = [sys.executable, str(ROOT / "scripts/assemble-sequence.py"), "--edit", edit]
        plan = json.loads(RUN(command + ["--plan"], capture_output=True, check=True).stdout)
        self.assertEqual((plan["source_frames"], plan["frames"]), (5, 10))
        self.assertEqual(plan["ranges"][str(source.resolve())], [[0, 4]])
        RUN(command + ["-o", output], check=True)
        expected = [3, 2, 1, 3, 2, 1, 5, 5, 0, 1]
        self.assertEqual(list(assembler.read_images(output, None)), [(header, rate, pixels[i]) for i in expected])
        output.unlink()
        for invalid in ({"reverse": 1}, {"repeat": False}, {"repeat": 100000001},
                        {"frames": [0, 7]}, {"frames": [-1, 1]}, {"frames": [1, 1]},
                        {"frames": [True, 2]}, {"source": "missing"}, {"speed": 0}):
            edit.write_text(json.dumps({"fps": str(rate), "clips": clips + [{**clips[0], **invalid}]}))
            self.assertNotEqual(RUN(command + ["-o", output], capture_output=True).returncode, 0)
            self.assertFalse(output.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))
        edit.write_text(json.dumps({"fps": str(rate), "clips": clips}))
        source.write_bytes(source.read_bytes()[:-1])
        self.assertNotEqual(RUN(command + ["-o", output], capture_output=True).returncode, 0)
        self.assertFalse(output.exists())

    def test_transition_plan_and_reverse_repeats_preserve_unblended_payloads(self):
        from sequence_edit import read_edit, edit_plan
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        rate = movie.frame_rate("24000/1001")
        header = struct.pack(">II5B", 2, 1, 8, 6, 0, 0, 0)
        # Sub filtering on the animation and None on the numbered still.
        dark = zlib.compress(bytes([1, 0, 0, 0, 255, 255, 0, 0, 1]))
        light = zlib.compress(bytes([0, 255, 255, 255, 255, 0, 0, 255, 255]))
        movie.write_animation(self.root / "take.png", header, rate, [dark, light])
        with (self.root / "frame-00000009.png").open("wb") as stream:
            stream.write(movie.PNG)
            for tag, data in [(b"IHDR", header), (b"IDAT", light), (b"IEND", b"")]:
                movie.chunk(stream, tag, data)
        edit = self.root / "cut.json"
        clips = [{"source": "take.png", "frames": [0, 2], "reverse": True, "repeat": 2},
                 {"source": "frame-{frame}.png", "frames": [9, 10], "repeat": 2,
                  "transition": {"frames": 1}},
                 {"source": "take.png", "frames": [0, 2],
                  "transition": {"frames": 1, "type": "wipe-right"}}]
        edit.write_text(json.dumps({"fps": str(rate), "clips": clips}))
        program = read_edit(edit)
        plan = edit_plan(*program)
        self.assertEqual((plan["source_frames"], plan["frames"]), (3, 6))
        self.assertEqual([t["frames"] for t in plan["transitions"]], [[3, 4], [4, 5]])
        result = self.root / "edit.apng"
        movie.assemble(None, result, None, None, [], None, None, program)
        frames = list(movie.read_images(result, None))
        self.assertEqual(len(frames), 6)
        self.assertTrue(all(f[:2] == (header, rate) for f in frames))
        self.assertEqual([frames[i][2] for i in (0, 1, 2, 5)], [light, dark, light, light])
        # Half of white in linear light encodes to 188. Transparent red
        # contributes no colour to the half-opaque blue.
        self.assertEqual(zlib.decompress(frames[3][2]), bytes([0, 188, 188, 188, 255, 0, 0, 255, 128]))
        self.assertEqual(zlib.decompress(frames[4][2]), bytes([0, 0, 0, 0, 255, 0, 0, 255, 255]))

    def test_timeline_planning_tracks_repeated_reverse_clips_and_both_overlaps(self):
        from sequence_edit import Clip, Transition, edit_plan

        paths = [self.root / name for name in ("left", "middle", "right")]
        clips = [Clip(paths[0], 7, 12, True, 3),
                 Clip(paths[1], 10, 14, False, 2, Transition(5)),
                 Clip(paths[2], 2, 6, True, 2, Transition(3))]
        # The middle clip is completely covered by the two transitions.
        exposures = [[] for _ in range(23)]
        for source, start, sequence in zip(paths, [0, 10, 15],
                                            [[11, 10, 9, 8, 7]*3, [10, 11, 12, 13]*2, [5, 4, 3, 2]*2]):
            for i, index in enumerate(sequence, start):
                exposures[i].append((str(source), index))
        for low in range(len(exposures)):
            for high in range(low + 1, len(exposures) + 1):
                plan = edit_plan(24, clips, [low, high])
                expected = {entry for frame in exposures[low:high] for entry in frame}
                actual = {(name, i) for name, ranges in plan["ranges"].items()
                          for a, b in ranges for i in range(a, b)}
                self.assertEqual(actual, expected)
                self.assertEqual(plan["source_frames"], len(expected))
                self.assertEqual(plan["frames"], high - low)
                self.assertEqual(plan["timeline"], [low, high])
        for invalid in [(-1, 1), (0, 24), (2, 2), (3, 1)]:
            with self.assertRaisesRegex(ValueError, "timeline"):
                edit_plan(24, clips, invalid)
        long = Clip(paths[0], 0, 10, True, 10_000_000)
        late = edit_plan(24, [long], (99_999_989, 99_999_992))
        self.assertEqual(late["ranges"], {str(paths[0]): [[0, 1], [8, 10]]})

    def test_timeline_assembly_preserves_absolute_transition_phase_and_skips_other_sources(self):
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        header = struct.pack(">II5B", 2, 1, 8, 6, 0, 0, 0)
        pixels = [zlib.compress(bytes([0] + [20*n, 0, 0, 255]*2)) for n in range(8)]
        rate = movie.frame_rate("24000/1001")
        movie.write_animation(self.root / "shot.png", header, rate, pixels)
        shot = self.root / "shot.png"
        _, count, layout, offsets = movie.index_animation(shot, rate, [(1, 3), (6, 7)])
        self.assertEqual((count, len(offsets)), (8, 3))
        self.assertEqual([layout.compact(i) for i in range(count)],
                         [None, 0, 1, None, None, None, 2, None])
        with shot.open("rb") as stream:
            for i in [6, 1, 2]:
                stream.seek(offsets[layout.compact(i)])
                self.assertEqual(movie.read_pixels(stream, i), pixels[i])
        clips = [{"source": "shot.png", "frames": [0, 5], "reverse": True, "repeat": 2},
                 {"source": "shot.png", "frames": [2, 6], "repeat": 2,
                  "transition": {"frames": 5, "curve": "smooth"}},
                 {"source": "shot.png", "frames": [3, 8],
                  "transition": {"frames": 3, "type": "wipe-left", "feather": 0.6}}]
        edit = self.root / "edit.json"
        edit.write_text(json.dumps({"fps": str(rate), "clips": clips}))
        program = movie.read_edit(edit)
        full = list(movie.edited_images(*program))
        self.assertEqual(len(full), 15)
        for low in range(len(full)):
            for high in range(low + 1, len(full) + 1):
                self.assertEqual(list(movie.edited_images(*program, (low, high))), full[low:high])
        clips.append({"source": "absent.png", "frames": [0, 1]})
        edit.write_text(json.dumps({"fps": str(rate), "clips": clips}))
        command = [sys.executable, str(ROOT / "scripts/assemble-sequence.py"), "--edit", edit]
        selection = ["--timeline", "7", "12"]
        plan = json.loads(RUN(command + selection + ["--plan"], capture_output=True, check=True).stdout)
        self.assertEqual([t["frames"] for t in plan["transitions"]], [[7, 10], [10, 12]])
        output = self.root / "partial.png"
        RUN(command + selection + ["-o", output], check=True)
        self.assertEqual(list(movie.read_images(output, None)), full[7:12])
        output.unlink()
        for bad in [command + ["--timeline", "0", "17"], command[:2] + selection,
                    command + ["--timeline", "15", "16"]]:
            self.assertNotEqual(RUN(bad + ["-o", output], capture_output=True).returncode, 0)
            self.assertFalse(output.exists())

        # Unused frames in a selected APNG must still pass validation.
        data = bytearray(shot.read_bytes())
        data[data.rindex(b"fdAT") + 8] ^= 1
        shot.write_bytes(data)
        with self.assertRaisesRegex(ValueError, "corrupt fdAT"):
            list(movie.edited_images(*program, (0, 1)))

    def test_timeline_workers_reuse_verified_exposures_across_preview_and_full_grade(self):
        job, args, _, calls, develop = self.development_fixture()
        args.edit = self.root / "edit.json"
        args.timeline = [2, 3]
        pattern = "grade/frame-{frame}.png"
        clips = [{"source": pattern, "frames": [9, 13], "reverse": True},
                 {"source": pattern, "frames": [5, 9], "transition": {"frames": 3}}]
        args.edit.write_text(json.dumps({"fps": 24, "clips": clips}))
        with patch.object(job, "invoke", develop):
            preview = job.run(args)
            self.assertEqual(preview["timeline"], args.timeline)
            self.assertEqual(calls, [(6, 7), (10, 11)])
            args.verify_only = True
            self.assertEqual(job.run(args)["verified"], 2)
            args.verify_only = False
            args.timeline = None
            result = job.run(args)
            self.assertEqual(result["job"], preview["job"])
            self.assertEqual((result["verified"], result["rendered"]), (2, 6))
            args.timeline = [0, 1]
            args.edit = None
            with self.assertRaisesRegex(ValueError, "requires --edit"):
                job.run(args)

    def test_transition_directions_easing_and_strip_boundaries(self):
        from sequence_edit import Transition
        import sequence_transition as blend
        for kind, expected in (("wipe-left", [0, 1]), ("wipe-right", [1, 0]),
                               ("wipe-down", [1, 0]), ("wipe-up", [0, 1])):
            values, vertical = blend.mask(Transition(1, kind), 1, 2, 2)
            self.assertEqual(values, expected)
            self.assertEqual(vertical, kind in ("wipe-down", "wipe-up"))
        self.assertEqual(blend.mask(Transition(3, "dissolve", "smooth"), 1, 2, 2)[0], [0.15625])
        self.assertEqual(blend.mask(Transition(1, "wipe-down", "linear", 1), 1, 2, 2)[0], [.75, .25])
        w, h = 513, 129
        header = struct.pack(">II5B", w, h, 8, 6, 0, 0, 0)
        a = bytes([1, 10, 20, 255, 255]) + bytes([3, 7, 64, 0]) * (w - 1)
        b = bytes([0]) + bytes([255, 215, 10, 95]) * w
        before, after = [(header, 24, zlib.compress(row * h)) for row in (a, b)]
        transition = Transition(3, "wipe-up", "smooth", .4)
        result = blend.transition_image(before, after, transition, 2)
        with patch.object(blend, "strip_processor", return_value=blend.scalar_strip):
            self.assertEqual(result, blend.transition_image(before, after, transition, 2))
        raw = zlib.decompress(result[2])
        self.assertEqual(raw[:9], bytes([0, 10, 20, 255, 255, 13, 27, 63, 255]))
        self.assertEqual(raw[-len(b):], b)

    def test_threaded_blending_limits_read_ahead_and_keeps_frame_order(self):
        from sequence_edit import Clip, ClipWindow, Transition
        from threading import Event

        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        clip = Clip(self.root / "source", 0, 12, False, 1, Transition(10))
        window = ClipWindow(1, clip, 0, 2, 10)
        seen = []
        second = Event()

        def inputs():
            for i in range(2, 10):
                seen.append(i)
                yield i

        def delayed(old, new, transition, step, processor):
            if step == 3:
                self.assertTrue(second.wait(5))
            if step == 4:
                second.set()
            return old, new, step

        with patch.object(movie, "transition_image", delayed):
            frames = movie.overlap_images(inputs(), iter(range(2, 10)), window, None, 2)
            self.assertEqual(next(frames), (2, 2, 3))
            self.assertEqual(seen, [2, 3])
            self.assertEqual(list(frames), [(i, i, i + 1) for i in range(3, 10)])

    def test_failed_parallel_transition_does_not_publish_a_partial_film(self):
        from sequence_edit import Clip, Transition
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        source, output = self.root / "take.png", self.root / "cut.png"
        header = struct.pack(">II5B", 1, 1, 8, 6, 0, 0, 0)
        good = zlib.compress(bytes([0, 200, 10, 5, 255]))
        bad = zlib.compress(bytes([4, 200, 10, 5, 255]))
        movie.write_animation(source, header, movie.frame_rate("24"), [good]*5 + [bad, good])
        edit = (24, [Clip(source, 0, 4, False, 1),
                     Clip(source, 4, 7, False, 1, Transition(3))])
        for options, error in [({"blend_workers": 0}, ValueError),
                               ({"blend_library": self.root / "absent.so"}, OSError),
                               ({"blend_workers": 3}, ValueError)]:
            with self.assertRaises(error):
                movie.assemble(None, output, None, None, [], None, None, edit, **options)
            self.assertFalse(output.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))

    def test_transition_validation_and_atomic_output(self):
        from sequence_edit import read_edit
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        edit, output = self.root / "cut.json", self.root / "cut.apng"
        clip = {"source": "a.png", "frames": [0, 2]}
        overlap = dict(clip, transition={"frames": 2})
        for clips in [[overlap], [clip, overlap, overlap],
                      [clip, dict(overlap, frames=[0, 1])], [dict(clip, frames=[0, 1]), overlap]]:
            edit.write_text(json.dumps({"fps": 24, "clips": clips}))
            with self.assertRaises(ValueError):
                read_edit(edit)
        for invalid in (None, {}, {"frames": True}, {"frames": 0}, {"frames": 1.5},
                        {"frames": 1, "curve": "unknown"}, {"frames": 1, "feather": 0.5},
                        {"frames": 1, "type": "wipe-down", "feather": 1.1},
                        {"frames": 1, "type": "wipe-up", "feather": False},
                        {"frames": 1, "type": "cross"}, {"frames": 1, "unknown": 1}):
            edit.write_text(json.dumps({"fps": 24, "clips": [clip, dict(clip, transition=invalid)]}))
            with self.assertRaises(ValueError):
                read_edit(edit)
        edit.write_text(json.dumps({"fps": 24, "clips": [clip, dict(clip, transition={"frames": 1})]}))
        header = struct.pack(">II5B", 1, 1, 8, 6, 0, 0, 0)
        valid = zlib.compress(bytes([0, 1, 2, 3, 255]))
        for bad in (zlib.compress(bytes(4)), zlib.compress(bytes(6)), zlib.compress(bytes([2]*5)),
                    valid[:-1], valid + valid, b"corrupt"):
            source = self.root / "a.png"
            source.unlink(missing_ok=True)
            movie.write_animation(source, header, 24, [valid, bad])
            with self.assertRaises(ValueError):
                movie.assemble(None, output, None, None, [], None, None, read_edit(edit))
            self.assertFalse(output.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))

    def test_restartable_sequence_workers_verify_and_repartition(self):
        job, args = self.sequence_fixture()
        output = args.output
        calls, render = self.sequence_renderer()
        with patch.object(job, "invoke", render):
            self.assertEqual(job.run(args)["rendered"], 3)
            self.assertEqual(calls, [(8, 11)])
            args.worker = (0, 1)
            args.verify_only = True
            with self.assertRaisesRegex(ValueError, "missing frame 5"):
                job.run(args)
            args.verify_only = False
            args.chunk_size = 8
            self.assertEqual(job.run(args)["verified"], 3)
            self.assertEqual(calls[1:], [(5, 8), (11, 13)])
            # A receipt may survive a crash between the two hard links.
            image, stamp = job.frame_paths(output, 6, "exr")
            image.unlink()
            self.assertEqual(job.run(args)["rendered"], 1)
            self.assertEqual(calls[-1], (6, 7))
            args.verify_only = True
            self.assertEqual(job.run(args)["verified"], 8)
            args.verify_only = False
            image.write_bytes(b"damaged")
            with self.assertRaisesRegex(ValueError, "checksum mismatch"):
                job.run(args)
            self.assertEqual(image.read_bytes(), b"damaged")
            image.write_bytes(bytes([6]))
            stamp.unlink()
            with self.assertRaisesRegex(ValueError, "unverified output"):
                job.run(args)
            (self.root / "resources/assets/Starfield.png").write_bytes(b"other")
            with self.assertRaisesRegex(ValueError, "conflicting output"):
                job.run(args)
            self.assertEqual(len(calls), 4)
            self.assertFalse(list(output.glob(".sirius-*")))

    def test_adaptive_trace_partition_resumes_and_keeps_unshared_maps_private(self):
        job, args = self.sequence_fixture()
        args.adaptive_orbit_mib, args.trace_weight, args.chunk_size = 16, 9, 8
        key = "f" * 64
        plan = dict(state="Planned", first=5, end=13, fps=24, camera_poses=48,
                    pose_runs=[[8, 6]], row_pose_runs=[[8, 2]], spatial_runs=[[8, 2]],
                    total_samples_per_pixel=32, map_runs=[[2, key, 4], [2, "", 0], [4, key, 4]])
        calls, render = self.sequence_renderer()
        cached = []

        def renderer(command, env):
            if "--plan-sequence" in command:
                self.assertIn("--pose-runs", command)
                self.assertIn("--map-runs", command)
                self.assertEqual(command[command.index("--adaptive-orbit-mib") + 1], str(args.adaptive_orbit_mib))
                return plan
            cached.append("--adaptive-orbit-mib" in command)
            return render(command, env)

        with patch.object(job, "invoke", renderer):
            args.plan_only = True
            preview = job.run(args)
            self.assertEqual(preview["adaptive"], {"direct_frames": 2, "cached_frames": 6})
            self.assertEqual(preview["primary"], dict(first=8, end=13, poses=30))
            self.assertEqual(preview["allocations"], [
                dict(first=5, end=8, poses=18, worker=0, weight=1, work=60),
                dict(first=8, end=13, poses=30, worker=1, weight=1, work=52)])
            self.assertFalse(list(args.output.iterdir()))
            self.assertFalse(calls)
            args.plan_only = False
            result = job.run(args)
            self.assertEqual(result["job"], preview["job"])
            self.assertEqual(calls, [(8, 13)])
            self.assertEqual(cached, [True])
            self.assertFalse((args.output / "maps").exists())
            args.trace_weight, args.worker = 1, (0, 2)
            remaining = job.run(args)
            self.assertEqual(remaining["primary"], dict(first=5, end=9, poses=24))
            self.assertEqual(remaining["job"], preview["job"])
            self.assertEqual(calls[1:], [(5, 8)])
            self.assertEqual(cached[1:], [True])
            args.worker, args.verify_only = (0, 1), True
            self.assertEqual(job.run(args)["verified"], 8)
            args.adaptive_orbit_mib = 8
            with self.assertRaisesRegex(ValueError, "job settings"):
                job.run(args)

    def test_adaptive_shared_views_and_direct_bands_agree_across_edit_gaps(self):
        job, args = self.sequence_fixture()
        args.adaptive_orbit_mib, args.shared_map_mib, args.trace_weight = 16, 1, 5
        args.frames, args.worker, args.format = None, (0, 1), "png"
        args.edit = self.root / "mix.json"
        args.edit.write_text(json.dumps({"fps": 24, "clips": [
            {"source": "render/frame-{frame}.png", "frames": [5, 7]},
            {"source": "render/frame-{frame}.png", "frames": [9, 12], "reverse": True}]}))
        key = "a" * 64
        calls, render = self.sequence_renderer()

        def renderer(command, env):
            if "--plan-sequence" in command:
                offset = command.index("--frames")
                first, end = map(int, command[offset + 1:offset + 3])
                n = end - first
                if first == 9:
                    return dict(state="Planned", first=first, end=end, fps=24, camera_poses=4,
                                pose_runs=[[1, 2], [2, 1]], spatial_runs=[[3, 1]],
                                total_samples_per_pixel=4, trace_pose_runs=[[3, 1]],
                                orbit_cache={"streamed_frames": 1, "grouped_frames": 1},
                                map_runs=[[1, "", 0], [2, key, 4]])
                return dict(state="Planned", first=first, end=end, fps=24, camera_poses=n,
                            pose_runs=[[n, 1]], spatial_runs=[[n, 1]], total_samples_per_pixel=n,
                            map_runs=[[n, key, 4]])
            if "--orbit-map-out" in command:
                Path(command[command.index("--orbit-map-out") + 1]).write_bytes(b"data")
            if "--orbit-map-in" in command or "--orbit-map-out" in command:
                self.assertIn("--orbit-cache-mib", command)
                self.assertNotIn("--adaptive-orbit-mib", command)
            else:
                self.assertIn("--adaptive-orbit-mib", command)
                self.assertNotIn("--orbit-cache-mib", command)
            return render(command, env)

        with patch.object(job, "invoke", renderer):
            args.plan_only = True
            self.assertEqual(job.run(args)["allocations"][0]["work"], 14)
            args.plan_only = False
            result = job.run(args)
            self.assertEqual(calls, [(5, 7), (9, 10), (10, 12)])
            self.assertEqual(result["shared_maps"], dict(selected=1, bytes=4, built=1, loaded=1))
            self.assertEqual(result["primary"]["ranges"], [(5, 7), (9, 12)])
            self.assertEqual(result["adaptive"], dict(cached_frames=4, direct_frames=1,
                                                      streamed_frames=1, grouped_frames=1))

    def test_trace_cost_runs_preserve_integer_precision_and_count_shared_revisits_once(self):
        job, _ = self.sequence_fixture()
        key = "b" * 64
        plan = dict(first=0, end=8, camera_poses=16, pose_runs=[[8, 2]],
                    spatial_runs=[[4, 3], [4, 2]], total_samples_per_pixel=40,
                    map_runs=[[2, key, 4], [3, "", 0], [3, key, 4]])
        priced = list(job.sample_runs(plan, trace_weight=6, shared_keys={key}))
        self.assertEqual(priced, [(1, 2, 21), (1, 2, 6), (2, 2, 36), (1, 2, 24), (3, 2, 4)])
        self.assertEqual(list(job.sample_runs(plan, trace_weight=6)), priced)
        streamed = dict(plan, trace_pose_runs=[[2, 2], [3, 1], [3, 2]])
        self.assertEqual(list(job.sample_runs(streamed, trace_weight=6)),
                         [(1, 2, 21), (1, 2, 6), (2, 2, 21), (1, 2, 14), (3, 2, 4)])
        with self.assertRaises(ValueError):
            list(job.sample_runs(dict(plan, trace_pose_runs=[[8, 3]])))
        # A different private map can evict the old one. Price the return cold.
        other = "c" * 64
        changed = dict(plan, map_runs=[[2, key, 4], [3, other, 4], [3, key, 4]])
        self.assertEqual(list(job.sample_runs(changed, trace_weight=6))[-2:], [(1, 2, 14), (2, 2, 4)])
        size = 100000000
        huge = dict(first=0, end=size, camera_poses=size, pose_runs=[[size, 1]],
                    spatial_runs=[[size, 1]], total_samples_per_pixel=size,
                    map_runs=[[size, key, 4]])
        self.assertEqual(job.pose_boundaries(huge, [1, 1], trace_weight=2**60)[1], (1, 1))

    def test_expensive_chunks_first_accounts_for_restarts_and_resumes_under_new_weights(self):
        job, args = self.sequence_fixture()
        args.schedule_chunks, args.plan_only, args.chunk_size = True, True, 2
        args.adaptive_orbit_mib, args.trace_weight, args.worker_weights = 1, 10, [1, 2]
        key = "a" * 64
        plan = dict(state="Planned", first=5, end=13, fps=24, camera_poses=16,
                    pose_runs=[[8, 2]], row_pose_runs=[[8, 1]], spatial_runs=[[8, 1]],
                    total_samples_per_pixel=8, map_runs=[[2, "", 0], [4, key, 4], [2, "", 0]])
        calls, render = self.sequence_renderer()

        def renderer(command, env):
            if "--plan-sequence" in command:
                self.assertIn("--pose-runs", command)
                return plan
            return render(command, env)

        with patch.object(job, "invoke", renderer):
            preview = job.run(args)
            self.assertEqual(preview["allocations"], [
                dict(worker=0, weight=1, ranges=[(11, 13)], work=20, poses=4),
                dict(worker=1, weight=2, ranges=[(5, 7), (7, 9), (9, 11)], work=42, poses=12)])
            self.assertEqual(preview["primary"], preview["allocations"][1])
            self.assertFalse(calls)
            args.plan_only = False
            result = job.run(args)
            self.assertEqual(calls, preview["primary"]["ranges"])
            self.assertEqual(result["rendered"], 6)
            args.worker, args.worker_weights, args.balance = (0, 2), [1, 1], True
            resumed = job.run(args)
            self.assertEqual(resumed["job"], preview["job"])
            self.assertEqual((resumed["assisted"], resumed["rendered"]), (2, 2))
            self.assertEqual(calls[-1], (11, 13))
            args.worker, args.worker_weights = (0, 1), None
            args.verify_only, args.balance, args.schedule_chunks = True, False, False
            self.assertEqual(job.run(args)["verified"], 8)

    def test_chunk_costs_split_at_edit_gaps_and_preserve_shared_reuse(self):
        job, _ = self.sequence_fixture()
        key = "c" * 64
        layout = job.EditRanges([(10, 12), (20, 25)])
        plan = dict(first=0, end=7, camera_poses=7, pose_runs=[[7, 1]],
                    spatial_runs=[[7, 2]], total_samples_per_pixel=14,
                    map_runs=[[2, key, 4], [1, "", 0], [4, key, 4]])
        private = job.schedule_chunks(plan, [1], 3, layout, 5, ())[0]
        self.assertEqual(private["ranges"], [(20, 23), (10, 12), (23, 25)])
        self.assertEqual(private["work"], 22 + 12 + 12)
        shared = job.schedule_chunks(plan, [1], 3, layout, 5, {key})[0]
        self.assertEqual(shared["work"], 14 + 12 + 4)
        self.assertEqual(shared["poses"], 7)
        # Differences below double precision still assign the first task to the faster host.
        workers = job.schedule_chunks(plan, [2**60, 2**60 + 1], 7, None, 1, ())
        self.assertEqual(workers[1]["ranges"], [(0, 7)])
        self.assertEqual(workers[0]["ranges"], [])

    def test_adaptive_planning_rejects_conflicts_before_publication(self):
        job, args = self.sequence_fixture()
        for values in [dict(adaptive_orbit_mib=-1), dict(trace_weight=2),
                       dict(options=["--", "--adaptive-orbit-mib", "4"]),
                       dict(adaptive_orbit_mib=4, orbit_map_in=Path("map")),
                       dict(adaptive_orbit_mib=4, options=["--", "--orbit-cache-mib", "4"]),
                       dict(adaptive_orbit_mib=4, trace_weight=0),
                       dict(plan_only=True, verify_only=True)]:
            with patch.object(job, "invoke") as invoke, self.assertRaises(ValueError):
                job.run(argparse.Namespace(**{**vars(args), **values}))
            invoke.assert_not_called()
        args.adaptive_orbit_mib = 4
        with patch.object(job, "invoke", return_value=dict(first=5, end=13, fps=24, state="Planned")):
            with self.assertRaisesRegex(ValueError, "missing orbit map runs"):
                job.run(args)
        self.assertFalse((args.output / "job.json").exists())

    def test_shared_maps_bounded_selection_and_frame_splits(self):
        job, _ = self.sequence_fixture()
        a, b, c = "a" * 64, "b" * 64, "c" * 64
        plan = dict(first=7, end=19, map_runs=[[2, a, 100], [2, b, 20], [1, c, 10],
                                             [1, "", 0], [3, a, 100], [3, b, 20]])
        maps = job.SharedMaps(self.root, plan, 100)
        self.assertEqual(maps.files, {b: 20})
        self.assertEqual(list(maps.segments(8, 18)),
                         [(8, 9, None), (9, 11, b), (11, 16, None), (16, 18, b)])
        maps = job.SharedMaps(self.root, plan, 130)
        self.assertEqual(maps.files, {a: 100, b: 20})
        self.assertEqual(list(maps.segments(9, 13)), [(9, 11, b), (11, 13, None)])
        for runs in (None, [], [[12, "../bad", 10]], [[12, "", 1]], [[12, a, True]],
                     [[12, a, 0]], [[11, a, 10]], [[11, a, 10], [1, a, 11]]):
            with self.assertRaises(ValueError):
                job.SharedMaps(self.root, dict(plan, map_runs=runs), 100)

    def test_shared_map_export_replay_interruption_and_resume(self):
        job, args = self.sequence_fixture()
        args.shared_map_mib = 1
        key = "c" * 64
        calls, render = self.sequence_renderer()
        exports, imports = [], []

        def renderer(command, env):
            result = render(command, env)
            if "--plan-sequence" in command:
                self.assertIn("--map-runs", command)
                result["map_runs"] = [[8, key, 4]]
            elif "--orbit-map-out" in command:
                path = Path(command[command.index("--orbit-map-out") + 1])
                exports.append(path)
                path.write_bytes(b"data")
                if len(exports) == 1:
                    raise ValueError("interrupted")
            else:
                path = Path(command[command.index("--orbit-map-in") + 1])
                imports.append(path)
                self.assertEqual(path.read_bytes(), b"data")
            return result

        target = args.output / "maps" / (key + ".map")
        with patch.object(job, "invoke", renderer):
            with self.assertRaisesRegex(ValueError, "interrupted"):
                job.run(args)
            self.assertFalse(target.exists())
            self.assertFalse(list(args.output.glob("*.exr")))
            first = job.run(args)
            self.assertEqual(first["shared_maps"], dict(selected=1, bytes=4, built=1, loaded=1))
            self.assertEqual(calls, [(8, 9), (8, 9), (9, 11)])
            args.worker = (0, 2)
            second = job.run(args)
            self.assertEqual(second["shared_maps"]["loaded"], 2)
            self.assertEqual(imports, [target] * 3)
            self.assertEqual(first["job"], second["job"])
            args.worker = (0, 1)
            args.verify_only = True
            self.assertEqual(job.run(args)["verified"], 8)
            args.verify_only = False
            job.frame_paths(args.output, 8, args.format)[0].unlink()
            target.write_bytes(b"x")
            with self.assertRaisesRegex(ValueError, "invalid shared orbit map size"):
                job.run(args)
            target.unlink()
            self.assertEqual(job.run(args)["rendered"], 1)
            self.assertEqual(len(exports), 3)

    def test_shared_map_waits_only_after_independent_work(self):
        job, args = self.sequence_fixture()
        args.shared_map_mib = 1
        args.worker = (0, 1)
        args.chunk_size = 4
        calls, render = self.sequence_renderer()
        blocked = "a" * 64
        ready = "b" * 64
        waits = []

        def lock(stream, low, high, wait):
            if Path(stream.name).stem == blocked:
                waits.append(wait)
                return wait
            return True

        def renderer(command, env):
            result = render(command, env)
            if "--plan-sequence" in command:
                result["map_runs"] = [[4, blocked, 4], [4, ready, 4]]
            else:
                Path(command[command.index("--orbit-map-out") + 1]).write_bytes(b"data")
            return result

        with patch.object(job, "invoke", renderer), patch.object(job, "lock_frames", lock):
            for balance in (False, True):
                args.balance = balance
                args.output = self.root / str(balance)
                calls.clear()
                waits.clear()
                result = job.run(args)
                self.assertEqual(waits, [False, True])
                self.assertEqual(calls, [(9, 13), (5, 9)])
                self.assertEqual((result["assigned"], result["rendered"]), (8, 8))

    def test_shared_maps_require_explicit_budget_and_native_plan(self):
        job, args = self.sequence_fixture()
        args.shared_map_mib = 0
        with self.assertRaisesRegex(ValueError, "positive"):
            job.run(args)
        args.shared_map_mib = 1
        args.orbit_map_in = self.root / "external.map"
        with self.assertRaisesRegex(ValueError, "excludes"):
            job.run(args)
        args.orbit_map_in = None
        _, render = self.sequence_renderer()
        with patch.object(job, "invoke", render):
            with self.assertRaisesRegex(ValueError, "missing orbit map runs"):
                job.run(args)
        self.assertFalse((args.output / "job.json").exists())

    def test_pose_partitions_match_exhaustive_nearest_cuts(self):
        job, _ = self.sequence_fixture()
        runs = [[3, 1], [5, 24], [2, 16], [1, 4096], [4, 1]]
        prefix = [0]
        for length, cost in runs:
            for _ in range(length):
                prefix.append(prefix[-1] + cost)
        plan = dict(first=53, end=53 + len(prefix) - 1, pose_runs=runs, camera_poses=prefix[-1])
        for weights in ([1, 1], [1, 4, 2], [1] * 41, [2**60, 1, 2**60]):
            cuts = job.pose_boundaries(plan, weights)
            for i, cut in enumerate(cuts):
                target = sum(weights[:i]) * prefix[-1]
                best = min(range(len(prefix)), key=lambda j: (abs(prefix[j] * sum(weights) - target), -j))
                self.assertEqual(cut, (53 + best, prefix[best]))
        huge = dict(first=0, end=100000000, pose_runs=[[100000000, 4096]], camera_poses=409600000000)
        self.assertEqual(job.pose_boundaries(huge, [1, 3])[1], (25000000, 102400000000))
        tie = dict(first=5, end=8, pose_runs=[[3, 1]], camera_poses=3)
        self.assertEqual(job.pose_boundaries(tie, [1, 1])[1], (7, 2))

    def test_partition_intersects_spatial_and_pose_runs(self):
        job, _ = self.sequence_fixture()
        plan = dict(first=8, end=15, pose_runs=[[3, 1], [4, 3]], camera_poses=15,
                    spatial_runs=[[1, 16], [3, 2], [3, 1]], total_samples_per_pixel=35)
        scan = dict(plan, row_pose_runs=[[5, 1], [2, 2]], total_samples_per_pixel=27)
        self.assertEqual(list(job.sample_runs(scan)), [(1, 1, 16), (2, 1, 2), (1, 3, 2),
                                                       (1, 3, 1), (2, 3, 2)])
        self.assertEqual(job.pose_boundaries(scan, [1, 1])[1], (9, 1))
        for invalid in (None, [[7, True]], [[7, 2]], [[6, 1]]):
            with self.assertRaisesRegex(ValueError, "row pose"):
                list(job.sample_runs(dict(plan, row_pose_runs=invalid)))
        poses = [0, 1, 2, 3, 6, 9, 12, 15]
        samples = [0, 16, 18, 20, 26, 29, 32, 35]
        for weights in ([1, 1], [1, 2, 3], [1] * 51, [2**59, 1, 2**60]):
            for i, cut in enumerate(job.pose_boundaries(plan, weights)):
                target = sum(weights[:i]) * samples[-1]
                best = min(range(len(samples)), key=lambda j: (abs(samples[j] * sum(weights) - target), -j))
                self.assertEqual(cut, (8 + best, poses[best]))
        for invalid in (None, [], [[6, 1]], [[7, 4097]], [[7, True]], [[7, 1]]):
            with self.assertRaisesRegex(ValueError, "spatial"):
                job.pose_boundaries(dict(plan, spatial_runs=invalid), [1, 1])
        del plan["total_samples_per_pixel"]
        with self.assertRaisesRegex(ValueError, "spatial"):
            job.pose_boundaries(plan, [1, 1])

    def test_pose_workers_resume_with_different_weights_and_assist(self):
        job, args = self.sequence_fixture()
        calls, render = self.sequence_renderer()

        def renderer(command, env):
            result = render(command, env)
            if "--plan-sequence" in command:
                if "--pose-runs" in command:
                    result.update(pose_runs=[[4, 1], [4, 4]], camera_poses=20)
            else:
                self.assertNotIn("--pose-runs", command)
            return result

        args.worker_weights = [1, 4]
        with patch.object(job, "invoke", renderer):
            first = job.run(args)
            self.assertEqual(first["primary"], {"first": 9, "end": 13, "poses": 16})
            self.assertEqual(calls, [(9, 12), (12, 13)])
            args.worker_weights = [4, 1]
            args.balance = True
            second = job.run(args)
            self.assertEqual(second["primary"], {"first": 12, "end": 13, "poses": 4})
            self.assertEqual(second["assisted"], 4)
            self.assertEqual(calls[2:], [(8, 9), (5, 8)])
            args.worker, args.worker_weights = (0, 1), None
            args.balance, args.verify_only = False, True
            final = job.run(args)
            self.assertEqual(final["verified"], 8)
            self.assertEqual(final["job"], first["job"])

    def test_invalid_capacity_or_pose_plan_never_publishes(self):
        job, args = self.sequence_fixture()
        for weights in ([1], [1, 0], [1, -1]):
            args.worker_weights = weights
            with self.assertRaisesRegex(ValueError, "worker weights"):
                job.run(args)
        args.worker_weights = [1, 1]
        for runs in (None, [], [[8]], [[8, 2]], [[7, 1]], [[8, True]], [[9, 1], [-1, 1]]):
            plan = dict(state="Planned", first=5, end=13, fps=24, camera_poses=8, pose_runs=runs)
            with patch.object(job, "invoke", return_value=plan) as invoke:
                with self.assertRaisesRegex(ValueError, "pose runs"):
                    job.run(args)
                self.assertEqual(invoke.call_count, 1)
                self.assertFalse((args.output / "job.json").exists())

    def test_balance_finishes_absent_workers_and_respects_published_frames(self):
        job, args = self.sequence_fixture()
        args.balance = True
        calls, render = self.sequence_renderer()
        with patch.object(job, "invoke", render):
            result = job.run(args)
            self.assertEqual(calls, [(8, 11), (11, 13), (5, 8)])
            self.assertEqual((result["assisted"], result["rendered"]), (5, 8))
            args.worker = (0, 2)
            result = job.run(args)
            self.assertEqual((result["verified"], result["rendered"]), (5, 0))
            self.assertEqual(len(calls), 3)
            args.verify_only = True
            with self.assertRaisesRegex(ValueError, "balance"):
                job.run(args)

    def test_range_lock_skips_busy_frames_and_recovers_after_process_exit(self):
        job, args = self.sequence_fixture()
        args.balance = True
        args.worker = (0, 1)
        checksums = args.output / "checksums"
        checksums.mkdir(parents=True)
        lock = checksums / "schedule.lock"
        source = """
import importlib.util, sys, time
sys.path.insert(0, sys.argv[1])
spec = importlib.util.spec_from_file_location('job', sys.argv[2])
job = importlib.util.module_from_spec(spec)
spec.loader.exec_module(job)
with open(sys.argv[3], 'a+b', buffering=0) as stream:
    assert job.lock_frames(stream, 6, 8, False)
    print('ready', flush=True)
    time.sleep(30)
"""
        scripts = ROOT / "scripts"
        command = [sys.executable, "-c", source, str(scripts),
                   str(scripts / "render-sequence.py"), str(lock)]
        with subprocess.Popen(command, stdout=subprocess.PIPE) as holder:
            try:
                self.assertEqual(holder.stdout.readline(), b"ready" + os.linesep.encode("ascii"))
                calls = []

                def process(first, end, wait):
                    calls.append((first, end))
                    if len(calls) == 1:
                        self.assertEqual((first, end), (8, 11))
                        holder.kill()
                        holder.wait(timeout=10)
                    return end - first

                job.schedule(args.output, 5, 13, args, process)
                self.assertEqual(calls, [(8, 11), (11, 13), (5, 8)])
            finally:
                if holder.poll() is None:
                    holder.kill()

    def test_sequence_worker_failure_never_promotes_partial_results(self):
        job, args = self.sequence_fixture()
        output = args.output
        args.worker, args.frames, args.format = (0, 1), None, "png"

        def interrupt(command, env):
            if "--plan-sequence" in command:
                return {"state": "Planned", "first": 0, "end": 2, "fps": 24}
            pattern = command[command.index("-o") + 1]
            Path(pattern.replace("{frame}", "00000000")).write_bytes(b"partial")
            raise KeyboardInterrupt

        with patch.object(job, "invoke", interrupt), self.assertRaises(KeyboardInterrupt):
            job.run(args)
        self.assertFalse(list(output.glob("frame-*")))
        self.assertFalse(list(output.glob(".sirius-*")))
        self.assertFalse(list((output / "checksums").iterdir()))

    def test_sequence_worker_rejects_moving_inputs_and_conflicting_publication(self):
        job, args = self.sequence_fixture()

        def mutate(command, env):
            if "--plan-sequence" in command:
                return {"state": "Planned", "first": 5, "end": 13, "fps": 24}
            args.sequence.write_bytes(b"changed during rendering")
            return {"sequence": {"first": 8, "end": 11, "completed": 3}}

        with patch.object(job, "invoke", mutate), self.assertRaisesRegex(ValueError, "inputs changed"):
            job.run(args)
        self.assertFalse(list(args.output.glob("frame-*")))
        a, b = self.root / "first", self.root / "second"
        target = args.output / "published"
        a.write_bytes(b"first")
        b.write_bytes(b"first")
        job.publish(a, target, job.digest(a))
        job.publish(b, target, job.digest(b))
        b.write_bytes(b"second")
        with self.assertRaisesRegex(ValueError, "conflicting output"):
            job.publish(b, target, job.digest(b))
        self.assertEqual(target.read_bytes(), b"first")

    def test_animation_preserves_compressed_frames_and_fractional_timing(self):
        def chunk(tag, payload):
            return (struct.pack(">I", len(payload)) + tag + payload +
                    struct.pack(">I", zlib.crc32(tag + payload)))

        def png(width, value):
            header = struct.pack(">II5B", width, 1, 8, 6, 0, 0, 0)
            pixels = zlib.compress(bytes([0] + [value, 0, 0, 255] * width))
            return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", header) +
                    chunk(b"IDAT", pixels) + chunk(b"IEND", b"")), pixels

        first = self.root / "frame-00000012.png"
        last = self.root / "frame-00000013.png"
        output = self.root / "result.apng"
        command = [sys.executable, str(ROOT / "scripts/assemble-sequence.py"),
                   str(self.root / "frame-{frame}.png"), "--frames", "12", "14",
                   "--fps", "24000/1001", "-o", str(output)]
        image, red = png(1, 255)
        first.write_bytes(image)
        other, black = png(1, 0)
        for damaged in (None, other[:-2], png(2, 0)[0], other.replace(black, red)):
            if damaged is not None:
                last.write_bytes(damaged)
            self.assertNotEqual(RUN(command, capture_output=True).returncode, 0)
            self.assertFalse(output.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))
        last.write_bytes(other)
        RUN(command, capture_output=True, check=True)
        data = output.read_bytes()
        self.assertIn(chunk(b"acTL", struct.pack(">II", 2, 0)), data)
        for n in range(2):
            control = struct.pack(">IIIIIHHBB", n, 1, 1, 0, 0, 1001, 24000, 0, 0)
            self.assertIn(chunk(b"fcTL", control), data)
        # Inputs without the colour declaration are accepted; outputs carry it.
        self.assertIn(chunk(b"IHDR", struct.pack(">II5B", 1, 1, 8, 6, 0, 0, 0)) +
                      chunk(b"sRGB", bytes(1)), data)
        self.assertIn(chunk(b"IDAT", red), data)
        self.assertIn(chunk(b"fdAT", struct.pack(">I", 2) + black), data)
        self.assertTrue(data.endswith(chunk(b"IEND", b"")))
        self.assertNotEqual(RUN(command, capture_output=True).returncode, 0)
        self.assertEqual(output.read_bytes(), data)

        joined = self.root / "joined.png"
        second = self.root / "second.png"
        merge = [*command[:2], output, "--append", second, "-o", joined]
        changed = struct.pack(">IIIIIHHBB", 1, 1, 1, 0, 0, 1, 24, 0, 0)
        for invalid in (data[:-1], data + b"x", data.replace(black, red),
                        data.replace(chunk(b"fcTL", control), chunk(b"fcTL", changed)),
                        data.replace(chunk(b"fdAT", struct.pack(">I", 2) + black),
                                     chunk(b"fdAT", struct.pack(">I", 3) + black))):
            second.write_bytes(invalid)
            self.assertNotEqual(RUN(merge, capture_output=True).returncode, 0)
            self.assertFalse(joined.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))
        second.write_bytes(data)
        RUN(merge, check=True)
        result = joined.read_bytes()
        self.assertIn(chunk(b"acTL", struct.pack(">II", 4, 0)), result)
        self.assertIn(chunk(b"fdAT", struct.pack(">I", 4) + red), result)
        self.assertIn(chunk(b"fdAT", struct.pack(">I", 6) + black), result)
        again = self.root / "again.png"
        RUN([*command[:2], joined, "-o", again], check=True)
        self.assertEqual(again.read_bytes(), result)
        mp4 = self.root / "odd.mp4"
        failure = RUN([*command[:2], joined, "-o", mp4], capture_output=True)
        self.assertIn(b"even width and height", failure.stderr)
        self.assertFalse(mp4.exists())

    @staticmethod
    def spherical_fixture(faststart, wide, *, invalid=False):
        # Independent two-chunk media layout with optional boxes after avcC.
        def atom(kind, body):
            return struct.pack(">I4s", len(body) + 8, kind) + body
        prefix = atom(b"ftyp", b"isom" + bytes(4))
        data = atom(b"mdat", b"abcdEFGH")
        codec = atom(b"avcC", b"avc") + atom(b"pasp", struct.pack(">II", 1, 1))
        desc = atom(b"stsd", struct.pack(">II", 0, 1) + atom(b"avc1", bytes(78) + codec))

        def movie(first):
            offsets = struct.pack(">II" + ("QQ" if wide else "II"), 0, 2, first, first+4)
            table = atom(b"stbl", desc + atom(b"co64" if wide else b"stco", offsets))
            return atom(b"moov", atom(b"trak", atom(b"mdia", atom(b"minf", table))))

        first = len(prefix) + 8 + (len(movie(0)) if faststart else 0)
        index = movie(0 if invalid else first)
        return prefix + (index + data if faststart else data + index)

    def test_spherical_copy_keeps_chunk_locations_pose_and_crop(self):
        from spherical_video import spherical_metadata, tag_video
        metadata = spherical_metadata((22.5, -45, 3), 90)
        for faststart in (False, True):
            for wide in (False, True):
                with self.subTest(faststart=faststart, wide=wide):
                    path = self.root / "before.mp4"
                    target = self.root / f"after-{faststart}-{wide}.mp4"
                    old = self.spherical_fixture(faststart, wide)
                    path.write_bytes(old)
                    tag_video(path, target, metadata)
                    new = target.read_bytes()
                    self.assertEqual(path.read_bytes(), old)
                    self.assertEqual(len(new), len(old) + len(metadata))
                    for name in (b"moov", b"trak", b"mdia", b"minf", b"stbl", b"stsd", b"avc1"):
                        self.assertEqual(struct.unpack_from(">I", new, new.index(name)-4)[0],
                                         struct.unpack_from(">I", old, old.index(name)-4)[0] + len(metadata))
                    self.assertTrue(new.index(b"avcC") < new.index(b"st3d") < new.index(b"sv3d") < new.index(b"pasp"))
                    self.assertIn(b"svhd" + bytes(4) + b"Sirius\0", new)
                    self.assertIn(b"prhd" + struct.pack(">Iiii", 0, 1474560, -2949120, 196608), new)
                    self.assertIn(b"equi" + struct.pack(">IIIII", 0, 2**30, 2**30, 0, 0), new)
                    start = new.index(b"co64" if wide else b"stco") + 12
                    a, b = struct.unpack_from(">QQ" if wide else ">II", new, start)
                    self.assertEqual((new[a:a+4], new[b:b+4]), (b"abcd", b"EFGH"))

    def test_spherical_offsets_crossing_four_gib_use_co64(self):
        from unittest.mock import patch
        import spherical_video as sv

        # Simulate the extent of a long movie without copying four GiB.
        select = sv.select

        def virtual_media(*args):
            item = select(*args)
            if item.kind == b"mdat":
                return sv.Atom(item.kind, item.start, item.data, 2**32)
            return item

        data = bytearray(self.spherical_fixture(True, False))
        offsets = (2**32 - 8, 2**32 - 4)
        struct.pack_into(">II", data, data.index(b"stco") + 12, *offsets)
        source, target = self.root / "long.mp4", self.root / "wide.mp4"
        source.write_bytes(data)
        metadata = sv.spherical_metadata((0, 0, 0), 180)
        with patch.object(sv, "select", virtual_media):
            sv.tag_video(source, target, metadata)
        tagged = target.read_bytes()
        growth = len(metadata) + 8
        self.assertEqual(len(tagged), len(data) + growth)
        self.assertEqual(struct.unpack_from(">QQ", tagged, tagged.index(b"co64") + 12),
                         tuple(n + growth for n in offsets))
        self.assertTrue(tagged.endswith(b"abcdEFGH"))

    def test_spherical_publication_rejects_partial_conflicting_or_invalid_movies(self):
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        movie = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(movie)
        source = self.root / "first.mp4"
        target = self.root / "second.mp4"
        valid = self.spherical_fixture(True, False)

        def publish(**kwargs):
            movie.assemble(source, target, None, None, [], None, None, spherical=True, **kwargs)

        for data in (valid[:-1], valid.replace(b"avc1", b"hvc1"), valid.replace(b"pasp", b"sv3d"),
                     self.spherical_fixture(True, False, invalid=True), valid + valid):
            source.write_bytes(data)
            with self.assertRaises(ValueError):
                publish()
            self.assertFalse(target.exists())
            self.assertFalse(list(self.root.glob(".sirius-*")))
        source.write_bytes(valid)
        for options in (dict(pose=[181, 0, 0]), dict(pose=[0, -91, 0]), dict(pose=[0, 0, float("nan")]),
                        dict(latitude_fov=0), dict(latitude_fov=181)):
            with self.assertRaises(ValueError):
                publish(**options)
        with self.assertRaises(ValueError):
            movie.assemble(source, target, None, None, [], None, 12, spherical=True)
        with self.assertRaises(ValueError):
            movie.assemble(source, target, None, None, [], None, None, latitude_fov=45)
        publish()
        self.assertIn(b"equi" + bytes(20), target.read_bytes())
        with self.assertRaises(FileExistsError):
            publish()
        with self.assertRaisesRegex(ValueError, "already tagged"):
            movie.assemble(target, self.root / "third.mp4", None, None, [], None, None, spherical=True)

    def test_video_requires_complete_encoder_report(self):
        spec = importlib.util.spec_from_file_location("assembler", ROOT / "scripts/assemble-sequence.py")
        assembler = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(assembler)
        fake = self.root / "encoder.py"
        source = self.root / "shot.png"
        header = struct.pack(">II5B", 2, 2, 8, 6, 0, 0, 0)
        pixels = zlib.compress(bytes(18))
        assembler.write_animation(source, header, assembler.frame_rate("24000/1001"), [pixels, pixels])
        target = self.root / "shot.mov"
        popen = subprocess.Popen

        def encoder(command, **kwargs):
            self.assertIn("copy", command)
            if "sha256" in command:
                path = command[command.index("-i") + 1]
                return popen([sys.executable, "-c",
                              "import hashlib, pathlib, sys; print('SHA256=' + "
                              "hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest())",
                              path], **kwargs)
            self.assertEqual(command[command.index("-framerate") + 1], "24000/1001")
            return popen([sys.executable, str(fake), command[-1]], **kwargs)

        with patch.object(assembler.shutil, "which", return_value="ffmpeg"), patch.object(
                assembler.subprocess, "Popen", side_effect=encoder):
            for count, damage in [(1, False), (2, True), (None, True), (None, False), (2, False)]:
                report = "progress=end" if count is None else f"frame={count}\nprogress=end"
                fake.write_text("import pathlib, sys\n"
                                "data = sys.stdin.buffer.read()\n"
                                f"pathlib.Path(sys.argv[1]).write_bytes(data[:-1] if {damage} else data)\n"
                                f"print({report!r})\n", encoding="utf-8")
                if count == 1 or damage:
                    with self.assertRaisesRegex(ValueError, "incomplete"):
                        assembler.assemble(source, target, None, None, [], None, None)
                    self.assertFalse(target.exists())
                else:
                    assembler.assemble(source, target, None, None, [], None, None)
                    self.assertEqual(target.read_bytes().count(assembler.PNG), 2)
                    target.unlink()
                self.assertFalse(list(self.root.glob(".sirius-*")))

    def run_fake(self, body):
        fake = self.root / "fake renderer.py"
        fake.write_text("import pathlib, sys\n" + body, encoding="utf-8")
        document = workflow.plan(self.args, "example")
        # Real child exit codes and bytes exercise the workflow without needing
        # an executable shell script (which would exclude native Windows).
        def child(command, **kwargs):
            return RUN([sys.executable, str(fake), *command[1:]], **kwargs)
        with patch.object(workflow, "run_command", side_effect=child) as calls:
            result = workflow.execute(document)
        manifest = json.loads((self.root / "out/render/example/run.json").read_text(encoding="utf-8"))
        return result, manifest, calls.call_count

    def test_success_records_commands_and_keeps_logs_out_of_images(self):
        result, manifest, count = self.run_fake(
            "pathlib.Path(sys.argv[sys.argv.index('--output') + 1]).write_bytes(b'image')\n"
            "print('renderer log')\n")
        self.assertEqual((result, manifest["status"], count), (0, "complete", 2))
        self.assertEqual(sorted(p.name for p in (self.root / "renders/example").iterdir()),
                         ["kerr.png", "wormhole.png"])
        for case in manifest["cases"]:
            self.assertEqual(case["returncode"], 0)
            self.assertEqual(Path(case["log"]).read_text().strip(), "renderer log")
            self.assertIn(str(Path(case["output"])), case["command"])

    def test_renderer_failure_removes_partial_output_and_stops_batch(self):
        result, manifest, count = self.run_fake(
            "pathlib.Path(sys.argv[sys.argv.index('--output') + 1]).write_bytes(b'partial')\n"
            "print('failure detail')\n"
            "sys.exit(19)\n")
        self.assertEqual((result, manifest["status"], count), (1, "failed", 1))
        self.assertEqual(manifest["cases"][0]["returncode"], 19)
        self.assertFalse((self.root / "renders/example").exists())
        self.assertIn("failure detail", Path(manifest["cases"][0]["log"]).read_text())

    def test_exit_zero_without_an_image_is_failure(self):
        result, manifest, count = self.run_fake("sys.exit(0)\n")
        self.assertEqual((result, manifest["status"], count), (1, "failed", 1))

    def test_exit_zero_with_an_empty_image_is_failure(self):
        result, manifest, count = self.run_fake(
            "pathlib.Path(sys.argv[sys.argv.index('--output') + 1]).touch()\n")
        self.assertEqual((result, manifest["status"], count), (1, "failed", 1))

    def test_existing_images_cannot_satisfy_a_new_run(self):
        document = workflow.plan(self.args, "example")
        output = Path(document["cases"][0]["output"])
        output.parent.mkdir(parents=True)
        output.write_bytes(b'old image')
        with patch.object(workflow, "run_command") as child:
            with self.assertRaises(FileExistsError):
                workflow.execute(document)
            child.assert_not_called()
        self.assertEqual(output.read_bytes(), b'old image')

    def test_interruption_removes_partial_image_but_retains_record(self):
        document = workflow.plan(self.args, "example")
        def interrupt(*args, **kwargs):
            Path(document["cases"][0]["output"]).write_bytes(b'partial')
            raise KeyboardInterrupt
        with patch.object(workflow, "run_command", side_effect=interrupt):
            with self.assertRaises(KeyboardInterrupt):
                workflow.execute(document)
        manifest = json.loads((self.root / "out/render/example/run.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["status"], "interrupted")
        self.assertFalse(Path(document["cases"][0]["output"]).exists())

    @unittest.skipUnless(os.name == "posix", "POSIX diagnostic pipe")
    def test_provisioning_retains_bounded_diagnostics_after_reader_disconnects(self):
        cmake = self.root / "cmake"
        cmake.write_text(
            "#!/usr/bin/env python3\nimport sys\n"
            "sys.stdout.buffer.write(b'first message\\n' + b'x' * 8192)\n"
            "sys.stdout.buffer.flush()\n"
            "sys.stderr.buffer.write(b'\\nmissing physical-radeon-780m authority\\n')\n"
            "raise SystemExit(27)\n", encoding="utf-8")
        cmake.chmod(0o700)
        output = self.root / "provisioned"
        command = [sys.executable, str(ROOT / "scripts/provision-release.py"),
                   "--preset", "linux-ci", "--attestations", str(self.root),
                   "--output", str(output), "--json"]
        env = dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ["PATH"])
        read_end, write_end = os.pipe()
        os.close(read_end)
        with os.fdopen(write_end, "wb") as disconnected:
            process = subprocess.run(command, env=env, stdout=subprocess.PIPE,
                                     stderr=disconnected, text=True, timeout=10, check=False)
        self.assertEqual(process.returncode, 1)
        journal = (output / "events.jsonl").read_text()
        self.assertEqual(journal, process.stdout)
        events = [json.loads(line) for line in journal.splitlines()]
        step = events[-2]
        self.assertEqual((step["phase"], step["exit_code"]), ("configure", 27))
        terminal = events[-1]
        self.assertEqual((terminal["phase"], terminal["status"], terminal["exit_code"]),
                         ("configure", "failed", 1))
        diagnostics = terminal["diagnostic_tail"]
        self.assertEqual(len(diagnostics.encode("utf-8")), provision.DIAGNOSTIC_TAIL_BYTES)
        self.assertTrue(diagnostics.endswith("missing physical-radeon-780m authority\n"))
        self.assertNotIn("first message", diagnostics)
        self.assertFalse((output / ".staging").exists())

    @unittest.skipUnless(os.name == "posix", "POSIX service termination")
    def test_sigterm_stops_render_before_removing_partial_output(self):
        ready, stopped = self.root / "renderer-ready", self.root / "renderer-stopped"
        fake = self.root / "renderer"
        fake.write_text("#!/usr/bin/env python3\n"
                        "from pathlib import Path\nimport signal, sys, time\n"
                        f"signal.signal(signal.SIGTERM, lambda *_: "
                        f"(Path({str(stopped)!r}).touch(), sys.exit(0)))\n"
                        "Path(sys.argv[sys.argv.index('--output') + 1]).write_bytes(b'partial')\n"
                        f"Path({str(ready)!r}).touch()\n"
                        "time.sleep(10)\n", encoding="utf-8")
        fake.chmod(0o700)
        launcher = self.root / "launch-render.py"
        launcher.write_text("from pathlib import Path\nimport sys\n"
                            f"sys.path.insert(0, {str(ROOT / 'scripts')!r})\n"
                            f"import render\nrender.ROOT = Path({str(self.root)!r})\n"
                            "raise SystemExit(render.main())\n", encoding="utf-8")
        command = [sys.executable, "-B", str(launcher), "--binary", str(fake), "--scene", "kerr"]
        with subprocess.Popen(command, start_new_session=True, stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL) as parent:
            try:
                deadline = time.monotonic() + 5
                while not ready.exists() and parent.poll() is None and time.monotonic() < deadline:
                    time.sleep(.01)
                self.assertTrue(ready.exists(), "render command did not start")
                parent.terminate()
                self.assertEqual(parent.wait(timeout=6), 128 + signal.SIGTERM)
            finally:
                with contextlib.suppress(ProcessLookupError):
                    os.killpg(parent.pid, signal.SIGKILL)
        self.assertTrue(stopped.exists(), "render command did not receive SIGTERM")
        manifest, = (self.root / "out/render").glob("*/run.json")
        record = json.loads(manifest.read_text(encoding="utf-8"))
        self.assertEqual((record["status"], record["cases"][0]["status"]),
                         ("interrupted", "interrupted"))
        self.assertEqual(list((self.root / "renders").iterdir()), [])

    @unittest.skipUnless(os.name == "nt", "Windows Job Object")
    def test_windows_interruption_stops_process_tree_before_removing_partial_output(self):
        ready, fake = self.root / "renderer-ready", self.root / "renderer.py"
        fake.write_text("import subprocess, sys, time\n"
                        "output = sys.argv[sys.argv.index('--output') + 1]\n"
                        "open(output, 'wb').close()\n"
                        f"subprocess.Popen([sys.executable, '-c', {HOLD_FILE!r}, output, "
                        f"{str(ready)!r}])\n"
                        "time.sleep(20)\n", encoding="utf-8")
        launcher = self.root / "launch-render.py"
        launcher.write_text(
            interrupting_launcher(ready) +
            f"import render\nrender.ROOT = Path({str(self.root)!r})\n"
            "real = render.run_command\n"
            "render.run_command = lambda command, **options: real("
            "[sys.executable, *command], **options)\n"
            "raise SystemExit(render.main())\n", encoding="utf-8")
        command = [sys.executable, "-B", str(launcher), "--binary", str(fake), "--scene", "kerr"]
        result = RUN(command, capture_output=True, timeout=15, check=False)
        self.assertEqual(result.returncode, 128 + signal.SIGBREAK, result.stderr)
        manifest, = (self.root / "out/render").glob("*/run.json")
        record = json.loads(manifest.read_text(encoding="utf-8"))
        self.assertEqual((record["status"], record["cases"][0]["status"]),
                         ("interrupted", "interrupted"))
        # A surviving grandchild would still hold the image and prevent removal.
        self.assertEqual(list((self.root / "renders").iterdir()), [])

    def test_missing_binary_is_reported_without_creating_outputs(self):
        self.args.binary = self.root / "missing"
        with self.assertRaisesRegex(ValueError, "not executable"):
            workflow.execute(workflow.plan(self.args, "example"))
        self.assertFalse((self.root / "renders").exists())
        self.assertFalse((self.root / "out").exists())

    def test_preset_resolution_uses_exact_configuration(self):
        name = "sirius.exe" if sys.platform == "win32" else "sirius"
        self.assertEqual(workflow.preset_binary("linux-gcc", "Debug"),
                         self.root / "bin/linux-gcc/src/sirius/app" / name)
        self.assertEqual(workflow.preset_binary("windows-msvc", "Debug"),
                         self.root / "bin/windows-msvc/src/sirius/app/Debug/sirius.exe")
        for preset in ("base", "unknown", "../linux-gcc"):
            with self.assertRaises(ValueError):
                workflow.preset_binary(preset, "Release")

    def test_selection_and_dry_run_never_start_the_renderer(self):
        with patch.object(sys, "argv", [str(SCRIPT)]), patch.object(workflow, "execute") as execute:
            self.assertEqual(workflow.main(), 0)
            execute.assert_not_called()
        self.assertIn("Select --scene", self.output.getvalue())
        self.output.seek(0)
        self.output.truncate()
        with patch.object(sys, "argv", [str(SCRIPT), "--all", "--dry-run"]), \
                patch.object(workflow, "execute") as execute:
            self.assertEqual(workflow.main(), 0)
            execute.assert_not_called()
        document = json.loads(self.output.getvalue())
        self.assertEqual(len(document["cases"]), 18)
        self.assertFalse((self.root / "renders").exists())
        self.assertFalse((self.root / "out").exists())


class PublishTest(unittest.TestCase):
    """Volumes without hard links must neither lose nor replace a finished file."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="sirius-publish-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        spec = importlib.util.spec_from_file_location("edit_module", ROOT / "scripts/sequence_edit.py")
        self.module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.module)

    def test_missing_hard_links_fall_back_without_replacement(self):
        source, target = self.root / "pending", self.root / "video"
        source.write_bytes(b"first")
        refused = OSError(errno.EPERM, "hard links are unsupported")
        with patch.object(self.module.os, "link", side_effect=refused):
            if os.name != "nt":
                with self.assertRaises(OSError):
                    self.module.move_new(source, target)
                return
            self.module.move_new(source, target)
            self.assertEqual(target.read_bytes(), b"first")
            self.assertFalse(source.exists())
            source.write_bytes(b"second")
            with self.assertRaises(FileExistsError):
                self.module.move_new(source, target)
        self.assertEqual(target.read_bytes(), b"first")
        self.assertEqual(source.read_bytes(), b"second")


class RelocatedRenderTest(unittest.TestCase):
    def test_provisioning_keeps_the_journal_and_preserves_unowned_release(self):
        for error in (BrokenPipeError("stdout reader closed"),
                      OSError(errno.EINVAL, "stdout reader closed")):
            with self.subTest(error=type(error).__name__):
                self.check_journal_after_reader_loss(error)

    def check_journal_after_reader_loss(self, error):
        class ClosedReader(io.StringIO):
            def write(self, _):
                raise error

        (ROOT / "out").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="provision-journal-", dir=ROOT / "out") as base:
            root = Path(base)
            output = root / "run"
            release = output / "release"
            marker = release / "external.txt"

            def fail_configure(*args, **kwargs):
                release.mkdir()
                marker.write_text("external output", encoding="utf-8")
                raise ValueError("fixture configuration refusal")

            with patch.object(provision, "source_revision", return_value="fixture"), \
                    patch.object(provision, "run_command", side_effect=fail_configure), \
                    contextlib.redirect_stdout(ClosedReader()):
                with self.assertRaisesRegex(ValueError, "fixture configuration refusal"):
                    provision.provision("linux-ci", root, output, None, json_logs=True)
            events = [json.loads(line) for line in (output / "events.jsonl").read_text().splitlines()]
            self.assertEqual([row["event"] for row in events],
                             ["provision.started", "step.started", "step.finished",
                              "provision.finished"])
            self.assertEqual((events[-1]["phase"], events[-1]["status"]), ("configure", "failed"))
            self.assertEqual(marker.read_text(encoding="utf-8"), "external output")
            self.assertFalse((output / ".staging").exists())

    def test_provisioning_rejects_an_inherited_git_checkout_and_reports_the_failure(self):
        (ROOT / "out").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="provision-source-", dir=ROOT / "out") as base:
            source = Path(base).resolve()
            output = source / "run"
            (source / "CMakePresets.json").write_bytes((ROOT / "CMakePresets.json").read_bytes())
            command = ["provision-release.py", "--preset", "linux-ci", "--attestations", str(source),
                       "--output", str(output), "--json"]
            stdout, stderr = io.StringIO(), io.StringIO()
            with patch.object(provision, "ROOT", source), patch.object(sys, "argv", command), \
                    contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                self.assertEqual(provision.main(), 1)
            self.assertEqual(stdout.getvalue(), (output / "events.jsonl").read_text())
            started, finished = [json.loads(line) for line in stdout.getvalue().splitlines()]
            self.assertEqual((started["event"], finished["event"]),
                             ("provision.started", "provision.finished"))
            self.assertIsNone(started["revision"])
            self.assertIsNone(finished["revision"])
            self.assertEqual(finished["run_id"], started["run_id"])
            self.assertEqual((finished["phase"], finished["status"], finished["exit_code"]),
                             ("prepare-source", "failed", 1))
            self.assertIn("Sirius Git checkout", finished["detail"])
            self.assertEqual([path.name for path in output.iterdir()], ["events.jsonl"])

    @unittest.skipUnless(os.name == "posix", "POSIX service termination")
    def test_provisioning_sigterm_stops_child_group_and_reports_terminal_event(self):
        (ROOT / "out").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="provision-sigterm-", dir=ROOT / "out") as base:
            root = Path(base)
            ready, stopped = root / "ready", root / "stopped"
            child = root / "child.py"
            child.write_text(
                "from pathlib import Path\nimport signal, sys, time\n"
                f"signal.signal(signal.SIGTERM, lambda *_: "
                f"(Path({str(stopped)!r}).touch(), sys.exit(0)))\n"
                f"Path({str(ready)!r}).touch()\n"
                "time.sleep(10)\n", encoding="utf-8")
            cmake = root / "cmake"
            cmake.write_text(
                "#!/usr/bin/env python3\nimport subprocess, sys\n"
                f"sys.exit(subprocess.call([sys.executable, {str(child)!r}]))\n",
                encoding="utf-8")
            cmake.chmod(0o700)
            output = root / "run"
            command = [sys.executable, str(ROOT / "scripts/provision-release.py"),
                       "--preset", "linux-ci", "--attestations", str(root),
                       "--output", str(output), "--json"]
            env = dict(os.environ, PATH=str(root) + os.pathsep + os.environ["PATH"])
            with (root / "stdout").open("w+") as stdout, (root / "stderr").open("w") as stderr:
                with subprocess.Popen(command, env=env, stdout=stdout, stderr=stderr,
                                      start_new_session=True) as process:
                    try:
                        deadline = time.monotonic() + 5
                        while (not ready.exists() and process.poll() is None
                               and time.monotonic() < deadline):
                            time.sleep(.01)
                        self.assertTrue(ready.exists(), "fake CMake descendant did not start")
                        process.terminate()
                        self.assertEqual(process.wait(timeout=6), 128 + signal.SIGTERM)
                    finally:
                        with contextlib.suppress(ProcessLookupError):
                            os.killpg(process.pid, signal.SIGKILL)
                stdout.seek(0)
                self.assertEqual(stdout.read(), (output / "events.jsonl").read_text())
            self.assertTrue(stopped.exists(), "CMake descendant did not receive SIGTERM")
            events = [json.loads(line) for line in (output / "events.jsonl").read_text().splitlines()]
            self.assertEqual([row["event"] for row in events],
                             ["provision.started", "step.started", "step.finished",
                              "provision.finished"])
            self.assertEqual((events[-1]["phase"], events[-1]["status"]),
                             ("configure", "interrupted"))
            self.assertEqual(events[-1]["exit_code"], 128 + signal.SIGTERM)
            self.assertFalse((output / ".staging").exists())
            self.assertFalse((output / "release").exists())

    @unittest.skipUnless(os.name == "nt", "Windows Job Object")
    def test_windows_provisioning_interruption_stops_tree_and_reports_terminal_event(self):
        (ROOT / "out").mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="provision-break-", dir=ROOT / "out") as base:
            root = Path(base)
            output, ready = root / "run", root / "ready"
            cmake = root / "cmake.py"
            cmake.write_text(
                "import subprocess, sys, time\n"
                f"subprocess.Popen([sys.executable, '-c', {HOLD_FILE!r}, "
                f"{str(output / '.staging' / 'held')!r}, {str(ready)!r}])\n"
                "time.sleep(20)\n", encoding="utf-8")
            launcher = root / "launch.py"
            launcher.write_text(
                interrupting_launcher(ready) +
                "import importlib.util\n"
                "spec = importlib.util.spec_from_file_location('provision', "
                f"{str(ROOT / 'scripts/provision-release.py')!r})\n"
                "provision = importlib.util.module_from_spec(spec)\n"
                "spec.loader.exec_module(provision)\n"
                "real = provision.run_command\n"
                "provision.run_command = lambda command, **options: real("
                f"[sys.executable, {str(cmake)!r}, *command[1:]], **options)\n"
                "raise SystemExit(provision.main())\n", encoding="utf-8")
            command = [sys.executable, "-B", str(launcher), "--preset", "windows-msvc",
                       "--attestations", str(root), "--output", str(output), "--json"]
            result = RUN(command, capture_output=True, timeout=15, check=False)
            self.assertEqual(result.returncode, 128 + signal.SIGBREAK, result.stderr)
            events = [json.loads(line) for line in (output / "events.jsonl").read_text().splitlines()]
            self.assertEqual((events[-1]["phase"], events[-1]["status"], events[-1]["exit_code"]),
                             ("configure", "interrupted", 128 + signal.SIGBREAK))
            self.assertFalse((output / ".staging").exists())
            self.assertFalse((output / "release").exists())

    def test_provisioning_uses_the_child_failure_reason(self):
        reason = "io: the relocated starfield is missing"
        failure = subprocess.CalledProcessError(19, ["sirius"], output=json.dumps({
            "success": False, "state": "Failed", "phase": "session", "error": reason
        }).encode())
        self.assertEqual(provision.failure_fields(failure), {"detail": reason})
        unrelated = subprocess.CalledProcessError(19, ["sirius"], output=b"not JSON")
        self.assertEqual(provision.failure_fields(unrelated), {"detail": str(unrelated)})

    def test_provisioning_journals_relocated_cli_diagnostics(self):
        (ROOT / "out").mkdir(exist_ok=True)
        reason = "missing relocated runtime resource"
        failure = {"domain": "io", "operation": "load starfield", "detail": reason}
        actual_run = provision.run_command
        for phase in ("relocated-readiness", "relocated-render"):
            with self.subTest(phase=phase), tempfile.TemporaryDirectory(
                    prefix="provision-relocated-diagnostics-", dir=ROOT / "out") as base:
                root = Path(base)
                output, diagnostics = io.StringIO(), io.StringIO()
                destination = root / "release-run"

                def execute(command, **kwargs):
                    if command[0] == "cmake":
                        if command[1] == "--install":
                            (Path(command[-1]) / "bin").mkdir(parents=True)
                        return subprocess.CompletedProcess(command, 0)
                    readiness = "info" in command
                    if phase == "relocated-render" and readiness:
                        result = {"release_ready": True, "ultimate_ideal": {
                            "source_revision": "fixture"}}
                        return actual_run([sys.executable, "-c",
                                           f"print({json.dumps(result)!r})"], **kwargs)
                    report = {"success": False, "error": reason}
                    if phase == "relocated-render":
                        report["failure"] = failure
                    program = ("import json, sys\n"
                               f"print(json.dumps(dict(**{report!r}, "
                               "padding='p' * 131072)), flush=True)\n"
                               "sys.stderr.buffer.write(b'first diagnostic\\n' + b'x' * 8192 + "
                               "b'\\nlast diagnostic\\n')\n"
                               "raise SystemExit(19)\n")
                    return actual_run([sys.executable, "-c", program], **kwargs)

                with patch.object(provision, "source_revision", return_value="fixture"), \
                        patch.object(provision, "run_command", side_effect=execute), \
                        contextlib.redirect_stdout(output), contextlib.redirect_stderr(diagnostics):
                    with self.assertRaises(subprocess.CalledProcessError):
                        provision.provision("linux-ci", root, destination, None, json_logs=True)
                journal = (destination / "events.jsonl").read_text()
                self.assertEqual(output.getvalue(), journal)
                records = [json.loads(line) for line in journal.splitlines()]
                self.assertEqual(records[-2]["exit_code"], 19)
                terminal = records[-1]
                self.assertEqual((terminal["phase"], terminal["status"], terminal["exit_code"]),
                                 (phase, "failed", 1))
                self.assertEqual(terminal["detail"], reason)
                for event in records[-2:]:
                    if phase == "relocated-render":
                        self.assertEqual(event["failure"], failure)
                    else:
                        self.assertNotIn("failure", event)
                self.assertEqual(len(terminal["diagnostic_tail"]), provision.DIAGNOSTIC_TAIL_BYTES)
                self.assertTrue(terminal["diagnostic_tail"].endswith("last diagnostic\n"))
                self.assertTrue(diagnostics.getvalue().startswith("first diagnostic\n"))
                self.assertFalse((destination / ".staging").exists())

    def test_provisioning_checks_staging_before_publishing_the_release(self):
        (ROOT / "out").mkdir(exist_ok=True)
        binary = "sirius.exe" if os.name == "nt" else "sirius"
        raster = b"P6\n128 128\n255\n" + bytes(128 * 128 * 3 - 1) + b"\xff"
        actual_verify = provision.verify_package
        for leftover in (False, True):
            with self.subTest(leftover=leftover), tempfile.TemporaryDirectory(
                    prefix="provision-publication-", dir=ROOT / "out") as base:
                root = Path(base)
                destination = root / "run"
                install_executable = None

                def execute(command, **kwargs):
                    nonlocal install_executable, relocated_executable
                    result = b""
                    if command[0] == "cmake" and command[1] == "--install":
                        install_executable = Path(command[-1]) / "bin" / binary
                        install_executable.parent.mkdir(parents=True)
                        install_executable.write_bytes(b"executable fixture")
                        install_executable.chmod(0o700)
                    elif command[:2] == ["cmake", "--preset"]:
                        self.assertIn("-DSIRIUS_PREVIEW_PACKAGE=OFF", command)
                    elif command[0] == "cpack":
                        package_stage = Path(command[-1])
                        package_stage.mkdir()
                        with zipfile.ZipFile(package_stage / "Sirius.zip", "w") as archive:
                            archive.write(relocated_executable, f"bin/{binary}")
                    elif "info" in command:
                        self.assertFalse(install_executable.exists())
                        self.assertTrue(Path(command[0]).is_file())
                        result = json.dumps({"release_ready": True, "ultimate_ideal": {
                            "source_revision": "fixture"}}).encode()
                    elif "render" in command:
                        relocated_executable = Path(command[0])
                        output = Path(command[command.index("--output") + 1])
                        output.write_bytes(raster)
                        result = json.dumps({"success": True, "state": "Complete",
                                             "output": str(output)}).encode()
                    return subprocess.CompletedProcess(command, 0, stdout=result)

                def verify(*args):
                    files = actual_verify(*args)
                    if leftover:
                        (destination / ".staging" / "unexpected.txt").write_text("fixture")
                    return files

                relocated_executable = None
                with patch.object(provision, "source_revision", return_value="fixture"), \
                        patch.object(provision, "run_command", side_effect=execute), \
                        patch.object(provision, "verify_package", side_effect=verify), \
                        contextlib.redirect_stdout(io.StringIO()):
                    if leftover:
                        with self.assertRaises((OSError, ValueError)):
                            provision.provision("linux-ci", root, destination, None, json_logs=True)
                    else:
                        provision.provision("linux-ci", root, destination, None, json_logs=True)

                events = [json.loads(line) for line in (destination / "events.jsonl").read_text().splitlines()]
                self.assertEqual((events[-2]["phase"], events[-2]["event"]), ("publish", "step.finished"))
                self.assertFalse((destination / ".staging").exists())
                release = destination / "release"
                if leftover:
                    self.assertFalse(release.exists())
                    self.assertEqual((events[-1]["phase"], events[-1]["status"]), ("publish", "failed"))
                    self.assertIn("unexpected", events[-1]["detail"])
                else:
                    self.assertEqual(events[-1]["status"], "passed")
                    manifest = json.loads((release / "manifest.json").read_text())
                    self.assertEqual(manifest["run_id"], events[-1]["run_id"])
                    self.assertEqual({item["path"] for item in manifest["artifacts"]},
                                     {"release/Sirius.zip", "release/readiness.json", f"release/installed/bin/{binary}"})
                    self.assertEqual([item["path"] for item in manifest["installed_files"]],
                                     [f"release/installed/bin/{binary}"])

    def test_requires_matching_status_and_complete_structured_ppm(self):
        (ROOT / "out").mkdir(exist_ok=True)
        header = b"P6\n128 128\n255\n"
        flat = b"\0" * (128 * 128 * 3)
        valid = header + flat[:-1] + b"\xff"
        cases = {
            "valid": (valid, "Complete", False, None),
            "truncated": (valid[:-1], "Complete", False, "complete 128x128"),
            "extra byte": (valid + b"\0", "Complete", False, "complete 128x128"),
            "wrong dimensions": (valid.replace(b"128 128", b"127 128", 1), "Complete", False,
                                 "complete 128x128"),
            "flat": (header + flat, "Complete", False, "spatially uniform"),
            "missing": (None, "Complete", False, "regular PPM"),
            "cancelled": (valid, "Cancelled", False, "completed render"),
            "different path": (valid, "Complete", True, "expected path"),
        }
        with tempfile.TemporaryDirectory(prefix="provision-render-", dir=ROOT / "out") as base:
            executable = Path(base) / "relocated install/bin/sirius"
            for index, (name, (contents, state, wrong_path, error)) in enumerate(cases.items()):
                with self.subTest(name=name):
                    scratch = Path(base) / f"probe-{index}"

                    def render(command, *, cwd, env, stderr_callback):
                        self.assertEqual(command[0], str(executable))
                        self.assertEqual(cwd, scratch)
                        self.assertNotIn("SIRIUS_RESOURCE_DIR", env)
                        self.assertTrue(callable(stderr_callback))
                        self.assertEqual(command[command.index("--backend") + 1], "cpu")
                        output = Path(command[command.index("--output") + 1])
                        if contents is not None:
                            output.write_bytes(contents)
                        if wrong_path:
                            output = output.with_name("unexpected.ppm")
                        return subprocess.CompletedProcess(command, 0, stdout=json.dumps({
                            "success": True, "state": state, "output": str(output)
                        }).encode())

                    with patch.dict(os.environ, {"SIRIUS_RESOURCE_DIR": "unrelated-tree"}), \
                            patch.object(provision, "run_command", side_effect=render):
                        if error is None:
                            report = provision.verify_relocated_render(executable, scratch,
                                                                        lambda _: None)
                            self.assertEqual(report["image_bytes"], len(valid))
                            self.assertEqual(report["state"], "Complete")
                        else:
                            with self.assertRaisesRegex(ValueError, error):
                                provision.verify_relocated_render(executable, scratch, lambda _: None)


class PreviewPackageTest(unittest.TestCase):
    """Run the configured preview gate with stand-ins for git and the product."""

    REVISION = "0123456789abcdef0123456789abcdef01234567"

    def setUp(self):
        (ROOT / "out").mkdir(exist_ok=True)
        temporary = tempfile.TemporaryDirectory(prefix="preview-package-", dir=ROOT / "out")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.volume = self.root / "volume"

    def stub(self, name, lines):
        path = self.root / (name + (".cmd" if os.name == "nt" else ".sh"))
        program = self.root / (name + ".py")
        program.write_text("import sys\n" + lines, encoding="utf-8")
        launcher = (f'@"{sys.executable}" "{program}" %*\n' if os.name == "nt"
                    else f'#!/bin/sh\nexec "{sys.executable}" "{program}" "$@"\n')
        path.write_text(launcher, encoding="utf-8")
        path.chmod(0o700)
        return path

    def gate(self, *, mode="development", config="Release", dirty="", extra=(), missing=None,
             version="Sirius v2.0.0 (preview, not fully qualified)", release_ready=False):
        shutil.rmtree(self.volume, ignore_errors=True)
        suffix = ".cmd" if os.name == "nt" else ".sh"
        (self.volume / "bin").mkdir(parents=True)
        readiness = json.dumps({"release_ready": release_ready,
                                "ultimate_ideal": {"source_revision": self.REVISION}})
        product = self.stub("product", f"print({version!r} if '--version' in sys.argv "
                                       f"else {readiness!r})\n")
        shutil.copy2(product, self.volume / "bin" / f"sirius{suffix}")
        git = self.stub("git", f"print({self.REVISION!r} if 'rev-parse' in sys.argv "
                               f"else {dirty!r}, end='')\n")
        for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", "README.txt",
                     "share/sirius/assets/Starfield.CREDIT.md", *extra):
            if name != missing:
                (self.volume / name).parent.mkdir(parents=True, exist_ok=True)
                (self.volume / name).write_text("fixture", encoding="utf-8")
        script = (ROOT / "cmake/verify_sirius_preview.cmake.in").read_text(encoding="utf-8")
        for key, value in {"SIRIUS_ALIGNMENT_MODE": mode, "CMAKE_BUILD_TYPE": "",
                           "SIRIUS_SOURCE_REVISION": self.REVISION,
                           "CMAKE_SOURCE_DIR": self.root.as_posix(),
                           "GIT_EXECUTABLE": git.as_posix(),
                           "CMAKE_EXECUTABLE_SUFFIX": suffix}.items():
            script = script.replace(f"@{key}@", value)
        path = self.root / "gate.cmake"
        path.write_text(script, encoding="utf-8")
        cmake = os.environ.get("SIRIUS_CMAKE") or shutil.which("cmake")
        self.assertIsNotNone(cmake, "cmake is required")
        return RUN([cmake, f"-DCMAKE_INSTALL_PREFIX={self.volume.as_posix()}",
                    f"-DCMAKE_INSTALL_CONFIG_NAME={config}", "-P", str(path)],
                   capture_output=True, text=True, timeout=20)

    def test_preview_is_labelled_and_needs_no_release_evidence(self):
        result = self.gate()
        self.assertEqual(result.returncode, 0, result.stderr)
        install = (ROOT / "cmake/sirius_install.cmake").read_text(encoding="utf-8")
        self.assertIn("-preview-not-fully-qualified-windows-x64-", install)
        readme = (ROOT / "cmake/preview_readme.txt.in").read_text(encoding="utf-8")
        for required in ("preview, not fully qualified", "ESO/S. Brunier", "GPL-3.0-or-later",
                         "archive/@SIRIUS_SOURCE_REVISION@.zip"):
            self.assertIn(required, readme)

    def test_preview_gate_refuses_anything_resembling_a_release(self):
        for change, reason in (
                ({"mode": "release"}, "development alignment"),
                ({"mode": "qualification"}, "development alignment"),
                ({"release_ready": True}, "release readiness"),
                ({"extra": ("share/sirius/model/mandatory_gate.json",)}, "Mandatory gate"),
                ({"version": "Sirius v2.0.0"}, "version output"),
                ({"config": "Debug"}, "Release configuration"),
                ({"dirty": " M file"}, "uncommitted"),
                ({"missing": "LICENSE"}, "missing LICENSE"),
                ({"extra": ("bin/vcruntime140.dll",)}, "Microsoft runtime")):
            with self.subTest(change=change):
                result = self.gate(**change)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(reason, " ".join(result.stderr.split()))


# A viewer stand-in: writes the transcript lines the real window would, then
# exits when the fake desktop delivers Escape.
FAKE_VIEWER = """
import os, sys, time
from pathlib import Path
with open(os.environ['SIRIUS_VIEWER_INPUT_TRANSCRIPT'], 'a', encoding='utf-8') as log:
    log.write('window-created opengl-version=3.3\\n'
              'tile-preview-published generation=1 width=32 height=24\\n'
              'frame-published backend=Vulkan width=32 height=24\\n')
deadline = time.monotonic() + 30
while not Path(sys.argv[1]).exists() and time.monotonic() < deadline:
    time.sleep(.02)
raise SystemExit(0 if Path(sys.argv[1]).exists() else 3)
"""


class FakeDesktop:
    def __init__(self, transcript, escape, *, drags=True):
        self.transcript, self.escape, self.drags = transcript, escape, drags

    def emit(self, line):
        with self.transcript.open("a", encoding="utf-8") as log:
            log.write(line + "\n")

    def find_window(self, tree):
        return 1

    def focus(self, window):
        pass

    def key(self, window, name):
        if name == "escape":
            self.escape.touch()
            return
        self.emit("keyboard-callback key=87 action=press")
        self.emit("keyboard-callback key=87 action=release")

    def drag(self, window):
        if self.drags:
            self.emit("pointer-callback kind=cursor x=1 y=1 dragging=true")

    def scroll(self, window):
        self.emit("pointer-callback kind=scroll yoffset=1")
        self.emit("tile-preview-published generation=2 width=32 height=24")


@unittest.skipUnless(os.name == "nt", "physical producers are native Windows")
class PhysicalQualificationTest(unittest.TestCase):
    def setUp(self):
        spec = importlib.util.spec_from_file_location(
            "validate_physical", ROOT / "scripts/validate-physical.py")
        self.physical = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.physical)
        (ROOT / "out").mkdir(exist_ok=True)
        temporary = tempfile.TemporaryDirectory(prefix="physical-", dir=ROOT / "out")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        output = contextlib.redirect_stdout(io.StringIO())
        output.__enter__()
        self.addCleanup(output.__exit__, None, None, None)

    def stage(self, code, *, binding=None, image="frame.png", may_decline=False):
        command = [sys.executable, "-c", code, str(self.root / image)]
        return self.physical.run_stage(
            self.root, "render-1080p", binding or {"revision": "a"}, command,
            os.environ.copy(), image, may_decline=may_decline)

    def test_stage_is_measured_at_idle_priority_and_resumed_only_unaltered(self):
        code = ("import ctypes, sys; from ctypes import wintypes; from pathlib import Path\n"
                "k = ctypes.windll.kernel32; k.GetCurrentProcess.restype = wintypes.HANDLE\n"
                "k.GetPriorityClass.argtypes = (wintypes.HANDLE,)\n"
                "held = bytearray(32 * 1024 * 1024)\n"
                "print(k.GetPriorityClass(k.GetCurrentProcess()))\n"
                "Path(sys.argv[1]).write_bytes(b'image')\n")
        record = self.stage(code)
        self.assertEqual((self.root / "render-1080p.log").read_text().strip(), str(0x40))
        self.assertGreater(record["peak_job_bytes"], 32 * 1024 * 1024)
        self.assertGreater(record["wall_seconds"], 0)
        with patch.object(self.physical, "Measured", side_effect=AssertionError("ran again")):
            self.assertEqual(self.stage(code), record)
            with self.assertRaisesRegex(ValueError, "different revision"):
                self.stage(code, binding={"revision": "b"})
            (self.root / "frame.png").write_bytes(b"other")
            with self.assertRaisesRegex(ValueError, "altered"):
                self.stage(code)

    def test_failed_or_imageless_stage_records_nothing(self):
        for code in ("raise SystemExit(7)", "pass",
                     "import sys; open(sys.argv[1], 'wb').write(b'x'); raise SystemExit(1)"):
            with self.assertRaisesRegex(ValueError, "failed with exit code"):
                self.stage(code)
            self.assertFalse((self.root / "stage-render-1080p.state").exists())
        self.assertTrue(self.stage("raise SystemExit(1)", may_decline=True,
                                   image="absent.png")["declined"])

    def session(self, *, drags):
        transcript, escape = self.root / "viewer-input.log", self.root / "escape"
        return self.physical.viewer_session(
            [sys.executable, "-c", FAKE_VIEWER, str(escape)], os.environ.copy(), transcript,
            self.root / "viewer-session.log", FakeDesktop(transcript, escape, drags=drags),
            window_seconds=10, frame_seconds=20)

    def test_viewer_protocol_records_native_input_and_a_replacement_frame(self):
        run = self.session(drags=True)
        self.assertGreater(run.peak_job_bytes, 0)
        self.assertEqual(run.child.returncode, 0)

    def test_viewer_protocol_rejects_a_missing_drag(self):
        with self.assertRaisesRegex(ValueError, "cursor drag"):
            self.session(drags=False)

    def test_seal_claims_only_completed_stages(self):
        upstream = {"source_revision": "a" * 40, "claims": {}, "artifacts": {},
                    "device": {"supports_fp64": True}, "domains": ["windows-native-vulkan"]}
        stage = {"files": {}, "wall_seconds": 2.0, "peak_job_bytes": 1}
        with self.assertRaisesRegex(ValueError, "nothing to seal"):
            self.physical.build_document(upstream, {"render-imax": stage}, self.root)
        document = self.physical.build_document(
            upstream, {name: stage for name, *_ in self.physical.RENDERS}, self.root)
        self.assertEqual(document["domains"], ["windows-native-vulkan", "physical-radeon-780m",
                                               "physical-imax-5616x4096"])
        self.assertNotIn("viewer", document["claims"])

    def test_no_stage_starts_without_an_explicit_command_and_a_prepared_bundle(self):
        with contextlib.redirect_stderr(io.StringIO()):
            with patch.object(self.physical, "Measured", side_effect=AssertionError("ran")):
                for argv in ([], ["render", "--output", str(self.root)]):
                    with self.assertRaises(SystemExit):
                        self.physical.main(argv)


if __name__ == "__main__":
    unittest.main()
