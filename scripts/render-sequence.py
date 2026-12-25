#!/usr/bin/env python3
"""Render restartable Sirius sequences in disjoint chunks on a shared filesystem."""

from __future__ import annotations

import argparse
from bisect import bisect_right
import errno
import hashlib
import heapq
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

from operator_process import operator_interrupts, run_command
from sequence_edit import EditRanges, edit_plan, move_new, read_edit


ROOT = Path(__file__).resolve().parents[1]


def default_binary(preset, config):
    """The packaged executable beside these scripts, else the checkout's preset build."""
    if Path(__file__).resolve().parts[-4:-1] == ("share", "sirius", "scripts"):
        return ROOT.parents[1] / "bin" / ("sirius.exe" if os.name == "nt" else "sirius")
    from render import preset_binary  # The checkout's runner is not packaged.

    return preset_binary(preset, config)


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            result.update(block)
    return result.hexdigest()


def encode(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=True) + "\n").encode()


def publish(source, target, expected):
    """An interruption or simultaneous worker may have published the same file."""
    try:
        move_new(source, target)
    except FileExistsError:
        if target.is_symlink() or not target.is_file() or digest(target) != expected:
            raise ValueError(f"conflicting output at {target}") from None


def record(directory, path, data):
    pending = directory / "pending.json"
    payload = encode(data)
    with pending.open("xb") as stream:
        stream.write(payload)
    publish(pending, path, hashlib.sha256(payload).hexdigest())
    pending.unlink(missing_ok=True)


def frame_paths(root, index, fmt):
    name = f"frame-{index:08}"
    return root / f"{name}.{fmt}", root / "checksums" / f"{name}.json"


def receipt(job, index, checksum, source=None):
    data = {"job": job, "frame": index, "sha256": checksum}
    if source is not None:
        data["source_sha256"] = source
    return data


def complete(root, job, index, fmt, source=None):
    image, stamp = frame_paths(root, index, fmt)
    if image.is_symlink() or stamp.is_symlink():
        raise ValueError(f"unexpected link for frame {index}")
    if not image.exists():
        return False
    if not image.is_file() or not stamp.is_file():
        raise ValueError(f"unverified output at {image}")
    if stamp.read_bytes() != encode(receipt(job, index, digest(image), source)):
        raise ValueError(f"checksum mismatch at {image}")
    return True


class ExrJob:
    """Validate the producer manifest once and check radiance only on assigned chunks."""

    def __init__(self, directory):
        self.root = directory.resolve(strict=True)
        self.manifest = self.root / "job.json"
        if self.manifest.is_symlink() or (self.root / "checksums").is_symlink():
            raise ValueError("unexpected link in EXR job")
        payload = self.manifest.read_bytes()
        spec = json.loads(payload)
        if (not isinstance(spec, dict) or spec.get("version") != 1 or spec.get("format") != "exr"
                or type(spec.get("first")) is not int or type(spec.get("end")) is not int
                or not 0 <= spec["first"] < spec["end"] <= 100000000
                or type(spec.get("fps")) not in (int, float) or not 0 < spec["fps"] < math.inf
                or payload != encode(spec)):
            raise ValueError("expected a Sirius EXR job")
        self.job = hashlib.sha256(payload).hexdigest()
        self.first, self.end, self.fps = spec["first"], spec["end"], spec["fps"]
        self.shape = None

    def bounds(self, interval):
        first, end = interval or (self.first, self.end)
        if not self.first <= first < end <= self.end:
            raise ValueError("range outside EXR job")
        return first, end

    def check(self, response, first, end, state):
        shape = response.get("width"), response.get("height")
        if (response.get("state") != state or response.get("fps") != self.fps
                or (response.get("first"), response.get("end"), response.get("frames"))
                != (first, end, end - first)
                or any(type(n) is not int or not 0 < n <= 8192 for n in shape)
                or (self.shape and self.shape != shape)):
            raise ValueError("inconsistent EXR development result")
        self.shape = shape

    def snapshot(self, i):
        paths = frame_paths(self.root, i, "exr")
        if any(path.is_symlink() or not path.is_file() for path in paths):
            raise ValueError(f"missing or unverified source frame {i}")
        return tuple((st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino)
                     for st in (path.stat() for path in paths))

    def verify(self, i):
        before = self.snapshot(i)
        image, stamp = frame_paths(self.root, i, "exr")
        checksum = digest(image)
        if (stamp.read_bytes() != encode(receipt(self.job, i, checksum))
                or before != self.snapshot(i)):
            raise ValueError(f"source checksum mismatch at {image}")
        return checksum, before


def ranges(first, end, size, worker):
    index, count = worker
    for start in range(first + size * index, end, size * count):
        yield start, min(start + size, end)


def sample_runs(plan, *, trace_weight=1, shared_keys=(), chunk_lengths=None):
    """Intersect independent spatial and temporal runs without expanding frames."""
    frames = plan["end"] - plan["first"]
    poses = plan.get("pose_runs")
    # Older plans had constant spatial sampling and reported only pose counts.
    legacy = "spatial_runs" not in plan and "total_samples_per_pixel" not in plan
    spatial = [[frames, 1]] if legacy else plan.get("spatial_runs")
    rows = plan.get("row_pose_runs", poses)
    traces = plan.get("trace_pose_runs", rows)
    for label, runs in (("pose", poses), ("spatial", spatial), ("row pose", rows),
                        ("trace pose", traces)):
        if (not isinstance(runs, list) or not runs
                or any(not isinstance(run, list) or len(run) != 2
                       or any(type(n) is not int or n <= 0 for n in run)
                       or run[1] > 4096 for run in runs)
                or sum(n for n, _ in runs) != frames):
            raise ValueError(f"invalid {label} runs in sequence plan")
    if (type(plan.get("camera_poses")) is not int
            or sum(n * count for n, count in poses) != plan["camera_poses"]):
        raise ValueError("invalid pose runs in sequence plan")

    # A streamed band traces one spatial set per pixel and replays the
    # remaining phases. A resident map can also replay on later frames.
    # Charge a persistent map once even when the edit revisits the view.
    chunks = iter(chunk_lengths) if chunk_lengths is not None else iter((frames,))
    chunk_remaining = 0
    geometry = iter(plan["map_runs"]) if trace_weight != 1 else None
    seen = set()
    private = None
    remaining = row_remaining = trace_remaining = map_remaining = 0
    trace_stream = iter(traces)
    row_stream = iter(rows)
    stream = iter(spatial)
    for length, count in poses:
        while length:
            if not remaining:
                remaining, spp = next(stream)
            if not row_remaining:
                row_remaining, per_row = next(row_stream)
            if not trace_remaining:
                trace_remaining, traced = next(trace_stream)
            if traced > per_row:
                raise ValueError("trace pose count exceeds row pose count")
            if per_row > count:
                raise ValueError("row pose count exceeds frame pose count")
            restart = not chunk_remaining
            if restart:
                chunk_remaining = next(chunks)
                private = None
            overlap = min(length, remaining, row_remaining, trace_remaining, chunk_remaining)
            cost = per_row * spp
            if geometry is not None:
                new_map = not map_remaining
                if new_map:
                    map_remaining, key, _ = next(geometry)
                if restart or new_map:
                    # A direct interval leaves the last private view resident.
                    # A shared file needs a separate process, so reset there.
                    cold = bool(key) and key != private and key not in seen
                    if key in shared_keys:
                        seen.add(key)
                        private = None
                    elif key:
                        private = key
                overlap = min(overlap, map_remaining)
                if not key:
                    cost += (trace_weight - 1) * traced * spp
                elif cold:
                    overlap = 1
                    cost += (trace_weight - 1) * spp
                    cold = False
                map_remaining -= overlap
            yield overlap, count, cost
            chunk_remaining -= overlap
            trace_remaining -= overlap
            row_remaining -= overlap
            length -= overlap
            remaining -= overlap


def sample_total(plan):
    total = plan.get("total_samples_per_pixel", plan.get("camera_poses"))
    planned = sum(length * cost for length, _, cost in sample_runs(plan))
    if type(total) is not int or total != planned or (
            "spatial_runs" in plan and "total_samples_per_pixel" not in plan):
        raise ValueError("invalid spatial sample total in sequence plan")

    return total


def work_boundaries(plan, weights, *, trace_weight=1, shared_keys=()):
    """Return cumulative frame, pose and work counts nearest each capacity target."""
    total = sample_total(plan)

    def work():
        return sample_runs(plan, trace_weight=trace_weight, shared_keys=shared_keys)

    if trace_weight != 1:
        total = sum(length * cost for length, _, cost in work())
    frame, poses, samples, capacity = plan["first"], 0, 0, 0
    cuts = [(frame, poses, samples)]
    scale = sum(weights)
    stream = work()
    length, count, cost = next(stream)
    for weight in weights[:-1]:
        capacity += weight
        target = total * capacity
        # Accumulate complete runs, then round only the offset in this run.
        # Integer comparisons give every host the same cuts, including ties.
        while (samples + length * cost) * scale < target:
            samples += length * cost
            poses += length * count
            frame += length
            length, count, cost = next(stream)
        offset, remainder = divmod(target - samples * scale, cost * scale)
        if 2 * remainder >= cost * scale:
            offset += 1
        cuts.append((frame + offset, poses + offset * count, samples + offset * cost))
    cuts.append((plan["end"], plan["camera_poses"], total))
    return cuts


def schedule_chunks(plan, weights, size, layout, trace_weight, shared_keys):
    """Place expensive chunks first, predicting finish times in integer work units."""
    # Validate totals before forming tasks. No task crosses an edit gap.
    sample_total(plan)

    def intervals():
        spans = [(plan["first"], plan["end"])]
        for first, end in (layout.expand(spans) if layout else spans):
            yield from ranges(first, end, size, (0, 1))

    stream = sample_runs(plan, trace_weight=trace_weight, shared_keys=shared_keys,
                         chunk_lengths=(high - low for low, high in intervals()))
    tasks = []
    for low, high in intervals():
        position, poses, work = low, 0, 0
        while position < high:
            length, count, cost = next(stream)
            position += length
            poses += length * count
            work += length * cost
        tasks.append((work, low, high, poses))

    # Only the least loaded worker of each speed can win. Compare fractions by
    # cross multiplication so all hosts agree even beyond double precision.
    pools = {}
    assignments = []
    for worker, speed in enumerate(weights):
        heapq.heappush(pools.setdefault(speed, []), (0, worker))
        assignments.append(dict(worker=worker, weight=speed, work=0, poses=0, ranges=[]))
    tasks.sort(key=lambda task: task[0], reverse=True)
    for work, low, high, poses in tasks:
        best = None
        for speed, pool in pools.items():
            load, worker = pool[0]
            finish = load + work
            if (best is None or finish * best_speed < best * speed
                    or (finish * best_speed == best * speed and worker < chosen)):
                best, best_speed, chosen = finish, speed, worker
        heapq.heapreplace(pools[best_speed], (best, chosen))
        item = assignments[chosen]
        item["ranges"].append((low, high))
        item["work"] = best
        item["poses"] += poses
    return assignments


def pose_boundaries(plan, weights, **options):
    return [(frame, poses) for frame, poses, _ in work_boundaries(plan, weights, **options)]


def allocation(cuts, index, layout, unit="poses"):
    start, before, _ = cuts[index]
    stop, after, _ = cuts[index + 1]
    if layout:
        return {"ranges": list(layout.expand([(start, stop)])), unit: after - before}
    return {"first": start, "end": stop, unit: after - before}


def peer_ranges(first, end, size, worker, cuts):
    index, count = worker
    if cuts is None:
        for low in reversed(range(first, end, size)):
            if ((low - first) // size) % count != index:
                yield low, min(low + size, end)
    else:
        for peer in reversed(range(count)):
            if peer != index:
                stop = cuts[peer + 1][0]
                for low in reversed(range(cuts[peer][0], stop, size)):
                    yield low, min(low + size, stop)


def lock_frames(stream, low, high, wait):
    """Reserve one byte per frame, including when chunk boundaries overlap."""
    if os.name == "nt":
        import msvcrt
        import time

        stream.seek(low)
        while True:
            try:
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, high - low)
                return True
            except OSError as error:
                if error.errno not in (errno.EACCES, errno.EAGAIN, errno.EDEADLK):
                    raise
                if not wait:
                    return False
                time.sleep(0.1)
    else:
        import fcntl

        mode = fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB
        try:
            fcntl.lockf(stream, mode, high - low, low)
            return True
        except OSError as error:
            if wait or error.errno not in (errno.EACCES, errno.EAGAIN):
                raise
            return False


class MapBusy(Exception):
    """Another worker owns this map and the current chunk has not started."""


class SharedMaps:
    """Plan one bounded set of files, independent of worker order and chunking."""

    def __init__(self, root, plan, budget, *, adaptive=False):
        runs = plan.get("map_runs")
        if not isinstance(runs, list) or not runs:
            raise ValueError("missing orbit map runs")
        counts, sizes = {}, {}
        frames = 0
        for run in runs:
            if not isinstance(run, list) or len(run) != 3:
                raise ValueError("invalid orbit map run")
            length, key, size = run
            if (type(length) is not int or length < 1 or type(size) is not int
                    or not isinstance(key, str)
                    or (key == "" and size != 0)
                    or (key and (not re.fullmatch("[0-9a-f]{64}", key) or size <= 0
                                 or sizes.setdefault(key, size) != size))):
                raise ValueError("invalid orbit map identity or size")
            frames += length
            if key:
                counts[key] = counts.get(key, 0) + length
        if frames != plan["end"] - plan["first"]:
            raise ValueError("incomplete orbit map runs")

        # Prefer the most frequently requested views. Never reserve a file
        # for a one-off view or for a frame spanning multiple geometries.
        self.files = {}
        for key in sorted(counts, key=lambda k: (-counts[k], sizes[k], k)):
            if counts[key] > 1 and sizes[key] <= budget:
                self.files[key] = sizes[key]
                budget -= sizes[key]
        self.directory = root / "maps"
        self.built = self.loaded = self.direct_frames = 0
        self.starts, self.keys = [], []
        frame = plan["first"]
        for length, key, _ in runs:
            # The native adaptive renderer retains private maps across direct
            # intervals. Only shared files require separate invocations.
            selected = key if key in self.files else None
            if adaptive and not key:
                self.direct_frames += length
            if not self.keys or selected != self.keys[-1]:
                self.starts.append(frame)
                self.keys.append(selected)
            frame += length
        self.starts.append(frame)

    def segments(self, first, end):
        index = bisect_right(self.starts, first) - 1
        while first < end:
            stop = min(end, self.starts[index + 1])
            yield first, stop, self.keys[index]
            first = stop
            index += 1

    def render(self, key, stage, execute, start, stop, workers, wait):
        target = self.directory / (key + ".map")
        lock = target.with_suffix(".lock")
        if self.directory.is_symlink():
            raise ValueError("unexpected link at maps")
        self.directory.mkdir(exist_ok=True)
        if lock.is_symlink():
            raise ValueError("unexpected link at orbit map lock")
        with lock.open("a+b", buffering=0) as stream:
            if not lock_frames(stream, 0, 1, wait or len(self.keys) == 1):
                raise MapBusy
            if target.is_symlink():
                raise ValueError("unexpected link at shared orbit map")
            if not target.exists():
                pending = stage / target.name
                # Release waiting peers as soon as the first frame is ready.
                # A lone worker can keep its in-memory cache for this segment.
                end = start + 1 if workers > 1 else stop
                execute(start, end, ["--orbit-map-out", str(pending)])
                if (pending.is_symlink() or not pending.is_file()
                        or pending.stat().st_size != self.files[key]):
                    raise ValueError("missing or incomplete shared orbit map")
                # Both directories are on the job filesystem, so this
                # publishes a complete native map without replacement.
                move_new(pending, target)
                pending.unlink(missing_ok=True)
                self.built += 1
                start = end
                if start == stop:
                    return
            if not target.is_file() or target.stat().st_size != self.files[key]:
                raise ValueError("invalid shared orbit map size")
        # Readers do not hold the producer lock. The renderer validates the
        # exact backend, scene header, records and checksum on every import.
        execute(start, stop, ["--orbit-map-in", str(target)])
        self.loaded += 1


def plan_edit(path, root, request, weights, shared, timeline=None):
    rate, clips = read_edit(path)
    selected = edit_plan(rate, clips, timeline)["ranges"].get(str(root / "frame-{frame}.png"))
    if not selected:
        raise ValueError("edit does not reference frame-{frame}.png in this job directory")
    # Preflight every requested span before publishing even the job manifest.
    layout = EditRanges(selected)
    plan = {"first": 0, "end": layout.starts[-1], "state": "Planned"}
    for first, end in selected:
        part = request((first, end))
        if (part.get("state") != "Planned" or type(part.get("first")) is not int
                or type(part.get("end")) is not int or (part["first"], part["end"]) != (first, end)
                or type(part.get("fps")) not in (int, float) or part["fps"] != float(rate)):
            raise ValueError("edit frame range or rate disagrees with the sequence plan")
        plan["fps"] = part["fps"]
        if weights:
            # Validate each response independently before combining run lengths.
            if "spatial_runs" not in part or "total_samples_per_pixel" not in part:
                raise ValueError("edit allocation requires spatial sample runs")
            pose_boundaries(part, [1])
            rows = part.get("row_pose_runs", part["pose_runs"])
            plan.setdefault("row_pose_runs", []).extend(rows)
            plan.setdefault("trace_pose_runs", []).extend(part.get("trace_pose_runs", rows))
            for name in ("pose_runs", "spatial_runs"):
                plan.setdefault(name, []).extend(part[name])
            for name in ("camera_poses", "total_samples_per_pixel"):
                plan[name] = plan.get(name, 0) + part[name]
        if shared:
            cache = plan.setdefault("orbit_cache", {})
            for field in ("streamed_frames", "grouped_frames"):
                cache[field] = cache.get(field, 0) + part.get("orbit_cache", {}).get(field, 0)
            SharedMaps(root, part, 0)
            plan.setdefault("map_runs", []).extend(part["map_runs"])
    return plan, layout


def schedule(root, first, end, args, process, cuts=None, layout=None, assignments=None):
    """Try independent work before waiting on any busy range."""
    size = args.chunk_size
    index, _ = args.worker
    primary = (ranges(first, end, size, args.worker) if cuts is None else
               ranges(cuts[index][0], cuts[index + 1][0], size, (0, 1)))
    if assignments:
        primary = assignments[index]["ranges"]
    elif layout:
        primary = layout.expand(primary)
    busy = []
    if not args.balance:
        for low, high in primary:
            try:
                process(low, high, False)
            except MapBusy:
                busy.append((low, high))
        for low, high in busy:
            process(low, high, True)
        return 0

    lock = root / "checksums" / "schedule.lock"
    if lock.is_symlink():
        raise ValueError("unexpected link at schedule.lock")
    assisted = 0

    def attempt(low, high, other, wait=False):
        nonlocal assisted
        # The primary worker verifies published files. Peers need only
        # look for gaps, avoiding a full reread of every EXR on every host.
        if other and all(frame_paths(root, i, args.format)[0].is_file()
                         for i in range(low, high)):
            return
        # Close releases the lock even on exceptions. Never hold a second
        # range while waiting, or remove the shared lock file between runs.
        with lock.open("a+b", buffering=0) as stream:
            if not lock_frames(stream, low, high, wait):
                busy.append((low, high, other))
                return
            # Recheck under the lock. The previous owner may have finished.
            try:
                made = process(low, high, wait)
            except MapBusy:
                busy.append((low, high, other))
                return
            if other:
                assisted += made

    for low, high in primary:
        attempt(low, high, False)
    # Work backwards to stay ahead of peers traversing their own ranges.
    peers = peer_ranges(first, end, size, args.worker, cuts)
    if assignments:
        peers = (interval for item in reversed(assignments) if item["worker"] != index
                 for interval in reversed(item["ranges"]))
    elif layout:
        peers = layout.expand(peers)
    for low, high in peers:
        attempt(low, high, True)
    for low, high, other in busy:
        attempt(low, high, other, wait=True)
    return assisted


def missing(first, end, ready):
    start = first
    for index in range(first, end):
        if ready(index):
            if start < index:
                yield start, index
            start = index + 1
    if start < end:
        yield start, end


def invoke(command, env):
    result = run_command(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                         stderr_callback=lambda data: sys.stderr.buffer.write(data), check=False)
    if result.returncode:
        raise ValueError(f"Sirius exited with {result.returncode}: {result.stdout.decode(errors='replace')}")
    response = json.loads(result.stdout)
    if not isinstance(response, dict) or response.get("success") is not True:
        raise ValueError("Sirius did not report success")
    return response


def run(args):
    binary = (args.binary or default_binary(args.preset, args.config)).resolve(strict=True)
    root = args.output.resolve()
    index, count = args.worker
    edit = getattr(args, "edit", None)
    timeline = getattr(args, "timeline", None)
    if timeline and not edit:
        raise ValueError("--timeline requires --edit")
    source = ExrJob(args.develop) if getattr(args, "develop", None) else None
    if source:
        if (args.format != "png" or args.backend != "cpu" or args.orbit_map_in
                or args.adaptive_orbit_mib is not None or args.shared_map_mib is not None
                or args.trace_weight is not None or source.root == root):
            raise ValueError("development requires a separate PNG job without tracing options")
    elif not args.sequence:
        raise ValueError("rendering requires --sequence")
    if edit and (args.frames or args.format != "png"):
        raise ValueError("--edit selects PNG ranges and excludes --frames")
    if args.balance and args.verify_only:
        raise ValueError("balance is for rendering, omit it when verifying")
    if args.chunk_size < 1 or not 0 <= index < count:
        raise ValueError("require positive chunk size and 0 <= worker index < worker count")
    adaptive = args.adaptive_orbit_mib
    if adaptive is not None and (adaptive <= 0 or args.orbit_map_in):
        raise ValueError("adaptive orbit budget must be positive and excludes --orbit-map-in")
    if args.trace_weight is not None and (not adaptive or args.trace_weight < 1):
        raise ValueError("trace weight must be positive and requires --adaptive-orbit-mib")
    if args.plan_only and args.verify_only:
        raise ValueError("choose planning or verification")
    map_plan = adaptive or args.shared_map_mib
    weights = args.worker_weights
    by_cost = getattr(args, "schedule_chunks", False)
    if by_cost and source:
        raise ValueError("--schedule-chunks requires a tracing job")
    if (by_cost or args.trace_weight is not None) and weights is None:
        weights = [1] * count
    if weights is not None and (len(weights) != count or any(w <= 0 for w in weights)):
        raise ValueError("worker weights require one positive integer per worker")
    if args.shared_map_mib is not None and (args.shared_map_mib <= 0 or args.orbit_map_in):
        raise ValueError("shared map budget must be positive and excludes --orbit-map-in")
    flags = args.options
    if flags and flags[0] == "--":
        flags = flags[1:]
    reserved = {"--adaptive-orbit-mib", "--develop", "--frames", "--shot", "--plan-sequence", "--pose-runs", "--map-runs", "--sequence", "--output", "-o",
                "--config", "--orbit-map-out", "--orbit-map-in", "--cpu", "--gpu", "--backend"}
    if adaptive and "--orbit-cache-mib" in flags:
        raise ValueError("use --adaptive-orbit-mib without --orbit-cache-mib")
    if reserved.intersection(flags):
        raise ValueError("specify sequence, backend, map, range and output through the launcher")
    if not args.verify_only:
        root.mkdir(parents=True, exist_ok=True)
    resources = binary.parent / "resources"
    if not resources.is_dir():
        resources = binary.parent.parent / "share" / "sirius"
    inputs = {"binary": binary}
    if args.sequence:
        inputs["sequence"] = args.sequence.resolve(strict=True)
    if source:
        inputs["exr_job"] = source.manifest
    else:
        inputs["sky"] = resources / "assets/Starfield.png"
    if args.settings:
        inputs["settings"] = args.settings.resolve(strict=True)
    if args.orbit_map_in:
        inputs["map"] = args.orbit_map_in.resolve(strict=True)
    if args.backend == "vulkan":
        for file in sorted((resources / "kernels").rglob("*")):
            if file.is_file():
                inputs[file.relative_to(resources).as_posix()] = file
    # Ignore ambient user configuration. Hardware and worker budgets remain local.
    env = {k: v for k, v in os.environ.items() if not k.startswith("SIRIUS_") or
           k in ("SIRIUS_THREADS", "SIRIUS_MEMORY_BUDGET_MB", "SIRIUS_VULKAN_DEVICE")}
    with tempfile.TemporaryDirectory(dir=root, prefix=".sirius-") as temp:
        stage = Path(temp)
        settings = inputs.get("settings", stage / "defaults.json")
        if not args.settings:
            settings.write_bytes(b"{}")
        mode = (["--develop", str(source.root / "frame-{frame}.exr")] if source
                else ["--backend", args.backend])
        sequence = ["--sequence", str(inputs["sequence"])] if args.sequence else []
        command = [str(binary), "--config", str(settings), "--json", "render",
                   *mode, *flags, *sequence, "-o", str(stage / ("frame-{frame}." + args.format))]
        if "map" in inputs:
            command += ["--orbit-map-in", str(inputs["map"])]

        watched = dict(inputs)
        if edit:
            watched["edit"] = edit

        def snapshot():
            stats = {}
            for name, path in watched.items():
                info = path.stat()
                stats[name] = (info.st_size, info.st_mtime_ns, info.st_ino)
            return stats

        before = snapshot()
        hashes = {name: digest(path) for name, path in inputs.items()}

        if source and hashes["exr_job"] != source.job:
            raise ValueError("EXR manifest changed during planning")

        cache_flags = ["--adaptive-orbit-mib", str(adaptive)] if adaptive else []

        def request(interval):
            if source:
                low, high = source.bounds(interval)
                result = invoke([*command, "--plan-sequence", "--frames", str(low), str(high)], env)
                source.check(result, low, high, "Planned")
                return result
            selection = ["--frames", *map(str, interval)] if interval else []
            if weights:
                selection.append("--pose-runs")
            if map_plan:
                selection.extend([*cache_flags, "--map-runs"])
            return invoke([*command, "--plan-sequence", *selection], env)

        layout = None
        if edit:
            plan, layout = plan_edit(edit, root, request, weights if not source else None,
                                     map_plan, timeline)
        else:
            plan = request(args.frames)
        if (plan.get("state") != "Planned" or not isinstance(plan.get("first"), int)
                or not isinstance(plan.get("end"), int) or not 0 <= plan["first"] < plan["end"]
                or "fps" not in plan or (args.frames and list(args.frames) != [plan["first"], plan["end"]])):
            raise ValueError("missing sequence plan")
        first, end = plan["first"], plan["end"]
        spec = {"version": 1, "inputs": hashes, "backend": args.backend, "options": flags,
                "format": args.format, "first": first, "end": end, "fps": plan["fps"]}
        if source:
            spec.update(version=3, width=source.shape[0], height=source.shape[1])
        if layout:
            # Absolute frame receipts remain valid when a later edit changes the selection.
            del spec["first"], spec["end"]
            spec["version"] = 4 if source else 2
        shared = None
        if map_plan:
            shared = SharedMaps(root, plan, (args.shared_map_mib or 0) * 1024 * 1024,
                                adaptive=bool(adaptive))
        if adaptive:
            spec["adaptive_orbit_mib"] = adaptive
        if args.shared_map_mib:
            spec["shared_maps"] = {"mib": args.shared_map_mib,
                                   "identity": hashlib.sha256(encode(shared.files)).hexdigest()}
        cuts = assignments = None
        if by_cost:
            assignments = schedule_chunks(plan, weights, args.chunk_size, layout,
                                          args.trace_weight or 1, shared.files if shared else ())
        elif weights and source:
            # The same number of pixels per frame, independent of tracing cost.
            total, scale = end - first, sum(weights)
            cuts = [(first, 0, 0)]
            capacity = 0
            for weight in weights:
                capacity += weight
                offset = (2 * total * capacity + scale) // (2 * scale)
                cuts.append((first + offset, offset, offset))
        elif weights:
            cuts = work_boundaries(plan, weights, trace_weight=args.trace_weight or 1,
                                   shared_keys=shared.files if shared else ())
        job = hashlib.sha256(encode(spec)).hexdigest()
        manifest = root / "job.json"
        if snapshot() != before:
            raise ValueError("inputs changed during planning")
        result = {"job": job, "worker": index, "workers": count}
        if timeline:
            result["timeline"] = list(timeline)
        if adaptive:
            direct = shared.direct_frames
            result["adaptive"] = {"direct_frames": direct, "cached_frames": end - first - direct}
            for field in ("streamed_frames", "grouped_frames"):
                frames = plan.get("orbit_cache", {}).get(field, 0)
                if frames:
                    result["adaptive"][field] = frames
        if args.trace_weight is not None:
            result["trace_weight"] = args.trace_weight
        if args.shared_map_mib:
            result["shared_maps"] = {"selected": len(shared.files), "bytes": sum(shared.files.values()),
                                     "built": shared.built, "loaded": shared.loaded}
        unit = "frames" if source else "poses"
        if source:
            result.update(source_job=source.job, width=source.shape[0], height=source.shape[1])
        if assignments:
            result["primary"] = assignments[index]
        elif cuts:
            result["primary"] = allocation(cuts, index, layout, unit)
        if args.plan_only:
            result.update(state="Planned", frames=end - first, fps=plan["fps"])
            if assignments:
                result.update(allocations=assignments, chunk_size=args.chunk_size)
            elif cuts:
                result["allocations"] = [
                    dict(allocation(cuts, i, layout, unit), worker=i, weight=weight,
                         work=cuts[i + 1][2] - cuts[i][2])
                    for i, weight in enumerate(weights)]
            else:
                result["chunk_size"] = args.chunk_size
            return result
        if args.verify_only:
            if manifest.is_symlink() or manifest.read_bytes() != encode(spec):
                raise ValueError("job settings do not match")
        else:
            record(stage, manifest, spec)
            (root / "checksums").mkdir(exist_ok=True)
        if (root / "checksums").is_symlink():
            raise ValueError("unexpected link at checksums")

        originals = {}

        def ready(i):
            return complete(root, job, i, args.format, originals[i][0] if source else None)

        rendered = assigned = 0

        def render_range(start, stop, key, wait):
            nonlocal rendered

            def execute(low, high, map_args):
                # Persistent map I/O requires the strict single-map path.
                cache = ["--orbit-cache-mib", str(adaptive)] if adaptive and key else cache_flags
                response = invoke([*command, *cache, "--frames", str(low), str(high), *map_args], env)
                if source:
                    source.check(response, low, high, "Complete")
                    for i in range(low, high):
                        if source.snapshot(i) != originals[i][1]:
                            raise ValueError(f"source frame {i} changed during development")
                else:
                    seq = response.get("sequence", {})
                    if not isinstance(seq, dict) or (seq.get("first"), seq.get("end"),
                                                     seq.get("completed")) != (low, high, high - low):
                        raise ValueError("incomplete frame range")
                if snapshot() != before:
                    raise ValueError("inputs changed during rendering")

            if not key:
                execute(start, stop, [])
            else:
                shared.render(key, stage, execute, start, stop, count, wait)
            for i in range(start, stop):
                image, stamp = frame_paths(root, i, args.format)
                pending = stage / image.name
                if pending.is_symlink() or not pending.is_file() or not pending.stat().st_size:
                    raise ValueError(f"missing or empty rendered frame {i}")
                checksum = digest(pending)
                # Publish the receipt first. After a crash, regeneration must
                # match that receipt before exposing the missing image.
                record(stage, stamp, receipt(job, i, checksum, originals[i][0] if source else None))
                publish(pending, image, checksum)
                pending.unlink(missing_ok=True)
                rendered += 1

        def process(low, high, wait):
            nonlocal assigned
            initial = rendered
            if source:
                originals.clear()
                for i in range(low, high):
                    originals[i] = source.verify(i)
            for start, stop in missing(low, high, ready):
                if args.verify_only:
                    raise ValueError(f"missing frame {start}")
                if shared:
                    offset = layout.offset(start) if layout else 0
                    for a, b, key in shared.segments(start - offset, stop - offset):
                        # Only defer before this chunk publishes any work.
                        # Replaying a partial chunk would double count it.
                        render_range(a + offset, b + offset, key, wait or rendered != initial)
                else:
                    render_range(start, stop, None, wait)
            assigned += high - low
            return rendered - initial

        assisted = schedule(root, first, end, args, process, cuts, layout, assignments)
        if snapshot() != before:
            raise ValueError("inputs changed during the job")
        result.update(assigned=assigned, rendered=rendered, verified=assigned - rendered)
        if args.shared_map_mib:
            result["shared_maps"].update(built=shared.built, loaded=shared.loaded)
        if args.balance:
            result["assisted"] = assisted
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    default_preset = {"win32": "windows-msvc", "darwin": "macos"}.get(sys.platform, "linux-gcc")
    parser.add_argument("--preset", default=default_preset)
    parser.add_argument("--config", default="Release", help="multi-configuration build type")
    parser.add_argument("--settings", type=Path, help="explicit Sirius JSON configuration")
    parser.add_argument("--sequence", type=Path, help="camera program or optional display tracks with --develop")
    parser.add_argument("--develop", type=Path, help="develop a verified EXR job into a separate PNG job")
    parser.add_argument("--output", "-o", type=Path, required=True, help="shared job directory")
    parser.add_argument("--backend", choices=["cpu", "vulkan"], default="cpu")
    parser.add_argument("--format", choices=["png", "exr"], default="png")
    parser.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "END"))
    parser.add_argument("--edit", type=Path, help="render just this job's PNG ranges used by an edit list")
    parser.add_argument("--timeline", type=int, nargs=2, metavar=("FIRST", "END"),
                        help="select output frames of --edit, excluding END")
    parser.add_argument("--orbit-map-in", type=Path)
    parser.add_argument("--adaptive-orbit-mib", type=int, metavar="MIB",
                        help="reuse maps within this MiB budget and stream compatible oversized shutters")
    parser.add_argument("--trace-weight", type=int, metavar="N",
                        help="cost of tracing a sample relative to replay with --adaptive-orbit-mib")
    parser.add_argument("--plan-only", action="store_true",
                        help="inspect the job and worker allocation without publishing or rendering")
    parser.add_argument("--shared-map-mib", type=int,
                        help="disk budget for sharing reusable orbit maps between chunks and workers")
    parser.add_argument("--chunk-size", type=int, default=24, help="frames per invocation (default 24)")
    parser.add_argument("--worker", type=int, nargs=2, default=(0, 1), metavar=("INDEX", "COUNT"))
    parser.add_argument("--worker-weights", type=int, nargs="+", metavar="WEIGHT",
                        help="partition planned samples by relative worker speeds, one integer per worker")
    parser.add_argument("--schedule-chunks", action="store_true",
                        help="assign expensive chunks first using planned samples and worker speeds")
    parser.add_argument("--balance", action="store_true",
                        help="claim missing peer chunks using shared byte-range locks")
    parser.add_argument("--verify-only", action="store_true", help="check all assigned frame hashes without rendering")
    parser.add_argument("options", nargs=argparse.REMAINDER, help="-- followed by render flags")
    try:
        with operator_interrupts():
            print(json.dumps(run(parser.parse_args()), sort_keys=True))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    except KeyboardInterrupt as error:
        return getattr(error, "returncode", 130)


if __name__ == "__main__":
    sys.exit(main())
