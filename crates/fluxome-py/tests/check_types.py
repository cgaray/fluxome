"""Run with mypy against the installed wheel in CI."""
from typing import assert_type

from fluxome import FvaResult, Gene, Medium, Solution, View


def check_get(view: View[Gene], solution: Solution, ranges: FvaResult, medium: Medium, fallback: str) -> None:
    assert_type(view.get("key"), Gene | None)
    assert_type(view.get("key", fallback), Gene | str)
    assert_type(solution.get("key", fallback), float | str)
    assert_type(ranges.get("key", fallback), tuple[float, float] | str)
    assert_type(medium.get("key", fallback), float | str)
