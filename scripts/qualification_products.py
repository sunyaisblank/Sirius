"""Stage the runtime resources consumed by qualification attestation verifiers."""

import argparse
import errno
import shutil
from pathlib import Path


QUALIFICATION_PRODUCTS = {
    "operating_model": "model/operating_model.json",
    "starfield": "assets/Starfield.png",
    "trace_fp32comp_spv": "kernels/trace_fp32comp.spv",
    "trace_fp64_spv": "kernels/trace_fp64.spv",
    "trace_spv": "kernels/trace.spv",
    "viewer_rdsd003a_fragment": "shaders/RDSD003A.frag",
    "viewer_rdsd003a_vertex": "shaders/RDSD003A.vert",
}


def stage_qualification_products(resource_root: Path, output: Path) -> list[Path]:
    staged = []
    try:
        for name, relative_path in QUALIFICATION_PRODUCTS.items():
            source = resource_root / relative_path
            if not source.is_file() or source.stat().st_size == 0:
                raise ValueError(f"qualification product is missing or empty: {source}")
            destination = output / f"qualification-product-{name}"
            if name == "starfield":
                # CMake replaces this immutable runtime asset by rename.
                try:
                    destination.hardlink_to(source.resolve(strict=True))
                except OSError as error:
                    if error.errno == errno.EXDEV:
                        raise ValueError(
                            "qualification output must share a filesystem with the runtime starfield"
                        ) from error
                    raise
                staged.append(destination)
                continue
            with source.open("rb") as input_file, destination.open("xb") as output_file:
                staged.append(destination)
                shutil.copyfileobj(input_file, output_file)
            shutil.copystat(source, destination)
    except (OSError, ValueError):
        for destination in staged:
            destination.unlink()
        raise
    return staged


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("resource_root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        stage_qualification_products(args.resource_root, args.output)
    except (OSError, ValueError) as error:
        raise SystemExit(f"Sirius qualification resource staging failed: {error}") from None
