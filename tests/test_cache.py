"""Check cache persistence and the controls available on decorated functions."""

from pathlib import Path
from typing import assert_type

import pytest

from hgvs.dataproviders.uta import connect
from hgvs.decorators.lru_cache import CacheInfo, lru_cache
from hgvs.utils.PersistentDict import PersistentDict


def test_create_cache(tmp_path: Path) -> None:
    """A new writable cache persists entries when its context closes."""
    path = tmp_path / "cache"

    with PersistentDict(path, flag="c") as cache:
        cache["key"] = "value"

    with PersistentDict(path, flag="r") as saved:
        assert saved == {"key": "value"}


def test_missing_readonly_cache(tmp_path: Path) -> None:
    """Opening a missing read-only cache preserves the original file error."""
    path = tmp_path / "missing"

    with pytest.raises(OSError, match="Cannot open file") as error:
        PersistentDict(path, flag="r")

    assert isinstance(error.value.__cause__, FileNotFoundError)
    assert not path.exists()


def test_run_requires_cache_path() -> None:
    """A cache-only provider needs a path before opening the cache."""
    with pytest.raises(TypeError, match="cache path is required"):
        connect(mode="run")


def test_cache_controls() -> None:
    """The wrapper preserves keyword arguments, cache controls, and the original function."""

    @lru_cache(maxsize=2)
    def label(value: int, *, prefix: str) -> str:
        """Format a value with the caller's prefix."""
        return f"{prefix}{value}"

    assert assert_type(label(1, prefix="v"), str) == "v1"
    assert label(1, prefix="v") == label.__wrapped__(1, prefix="v")
    assert assert_type(label.cache_info(), CacheInfo) == CacheInfo(1, 1, 2, 1)

    label.cache_clear()

    assert label.cache_info() == CacheInfo(0, 0, 2, 0)
