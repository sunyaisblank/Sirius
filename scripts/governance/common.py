"""Shared checkout paths and source-token parsing for repository governance."""

from __future__ import annotations

import functools
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE_ROOT = ROOT / "src" / "sirius"
OPERATING_MODEL = ROOT / "tests" / "operating_model.json"


class _CachedSubstitution:
    """The policies and their mutation controls strip the same sources repeatedly."""

    def __init__(self, pattern: re.Pattern[str]) -> None:
        # A pure function of its arguments, so a changed document is stripped again.
        self.sub = functools.lru_cache(maxsize=2048)(pattern.sub)


CPP_NON_CODE = _CachedSubstitution(re.compile(
    r'"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'|//[^\n]*|/\*.*?\*/',
    re.MULTILINE | re.DOTALL,
))


def relative(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()
