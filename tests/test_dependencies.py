"""Reminders to drop dependency workarounds once upstream fixes land.

Each test here fails on purpose when a workaround in the Makefile or in
pyproject.toml is no longer needed. A failure means "remove the workaround",
not "the analysis is broken".
"""

from importlib.metadata import version

import pytest


def _parts(spec: str) -> tuple[int, ...]:
    return tuple(int(p) for p in spec.split(".")[:3])


def test_pillow_cve_ignore_is_still_needed():
    """`make check` ignores CVE-2026-137940 because no fixed pillow exists.

    pillow arrives transitively through lifelines. The fix is merged upstream for
    13.1.0. When the lock resolves to 13.1.0 or later, drop
    `--ignore-vuln CVE-2026-137940` from the Makefile and delete this test.
    """
    assert _parts(version("pillow")) < (13, 1, 0), (
        "pillow is now 13.1.0 or later, which carries the fix for "
        "CVE-2026-137940: remove --ignore-vuln from the Makefile's check "
        "target and delete this test."
    )


def test_lifelines_still_caps_pandas_below_3():
    """The lifelines floor is held low so the resolver can pick pandas 3.

    lifelines 0.30.3 requires pandas<3.0, so a higher floor makes this project's
    pandas>=3.1.2 unsatisfiable. When a lifelines release allows pandas 3, raise
    the floor in pyproject.toml and delete this test.
    """
    pytest.importorskip("lifelines")
    assert _parts(version("lifelines")) <= (0, 30, 0), (
        "lifelines is newer than 0.30.0, so it may now allow pandas 3: check "
        "its pandas requirement, raise the floor in pyproject.toml if it does, "
        "and delete this test."
    )
