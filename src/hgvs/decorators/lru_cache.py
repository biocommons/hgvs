"""Full-featured O(1) LRU cache backported from Python3.3. The full
Py3.3 API is supported (thread safety, maxsize, keyword args, type
checking, __wrapped__, and cache_info). Includes Py3.3 optimizations
for better memory utilization, fewer dependencies, and fewer dict
lookups.

http://code.activestate.com/recipes/578078-py26-and-py30-backport-of-python-33s-lru-cache/

Added persistence capability

"""

from __future__ import annotations

from collections.abc import Callable, Hashable, MutableMapping
from functools import update_wrapper
from threading import RLock
from typing import Any, Concatenate, NamedTuple, ParamSpec, Protocol, TypeVar, cast, overload

from hgvs.utils.PersistentDict import PersistentDict

from ..exceptions import HGVSDataNotAvailableError, HGVSVerifyFailedError

P = ParamSpec("P")
R = TypeVar("R")


class CacheInfo(NamedTuple):
    """Cache statistics and the configured size limit."""

    hits: int
    misses: int
    maxsize: int | None
    currsize: int


R_co = TypeVar("R_co", covariant=True)
T = TypeVar("T")
Q = ParamSpec("Q")


class CachedCallable(Protocol[P, R_co]):
    """A cached function with the signature and controls of its wrapper."""

    @property
    def __wrapped__(self) -> Callable[P, R_co]:
        """Return the original function."""

    def __call__(self, *args: P.args, **kwargs: P.kwargs) -> R_co:
        """Call the function or return a cached result."""

    def cache_info(self) -> CacheInfo:
        """Return hit counts, miss counts, capacity, and current size."""

    def cache_clear(self) -> None:
        """Clear the cached results and reset hit and miss counts."""

    @overload
    def __get__(self, instance: None, owner: type) -> CachedCallable[P, R_co]:
        """Access the wrapper through the class."""

    @overload
    def __get__(
        self: CachedCallable[Concatenate[T, Q], R_co], instance: T, owner: type
    ) -> CachedCallable[Q, R_co]:
        """Bind the first argument to an instance."""


class _HashedSeq(list):
    __slots__ = ["hashvalue"]

    def __init__(self, tup: tuple[object, ...], hash: Callable[[object], int] = hash) -> None:
        self[:] = tup
        self.hashvalue = hash(tup)

    def __hash__(self) -> int:  # type: ignore[override]  # List keys cache their tuple hash.
        return self.hashvalue

    def __getstate__(self) -> bool:
        return True  # needs to be truthy for __setstate__ to be called

    def __setstate__(self, _: object) -> None:
        self.hashvalue = hash(tuple(self))

    def __repr__(self) -> str:
        return f"_HashedSeq({tuple(self)!r})"


def _make_key(
    func: str,
    args: tuple[Any, ...],
    kwds: dict[str, Any],
    typed: bool,
    kwd_mark: tuple[object, ...] = (object(),),
    fasttypes: set[type] = {int, str, frozenset, type(None)},
    sorted: Callable[..., list[tuple[str, Any]]] = sorted,
    tuple: type[tuple] = tuple,
    type: type[type] = type,
    len: Callable[..., int] = len,
) -> Hashable:
    "Make a cache key from optionally typed positional and keyword arguments"
    key = args
    key += kwd_mark
    key += ("__func__", func)
    if kwds:
        sorted_items = sorted(kwds.items())
        for item in sorted_items:
            key += item
    if typed:
        key += tuple(type(v) for v in args)
        if kwds:
            key += tuple(type(v) for k, v in sorted_items)
    elif len(key) == 1 and type(key[0]) in fasttypes:
        return key[0]
    return _HashedSeq(key)


LEARN = 1
RUN = 2
VERIFY = 3


def lru_cache(
    maxsize: int | None = 100,
    typed: bool = False,
    mode: int | None = None,
    cache: MutableMapping[Any, Any] | None = None,
) -> Callable[[Callable[P, R]], CachedCallable[P, R]]:
    """Least-recently-used cache decorator.

    If *maxsize* is set to None, the LRU features are disabled and the cache
    can grow without bound.

    If *typed* is True, arguments of different types will be cached separately.
    For example, f(3.0) and f(3) will be treated as distinct calls with
    distinct results.

    Arguments to the cached function must be hashable.

    View the cache statistics named tuple (hits, misses, maxsize, currsize) with
    f.cache_info().  Clear the cache and statistics with f.cache_clear().
    Access the underlying function with f.__wrapped__.

    See:  http://en.wikipedia.org/wiki/Cache_algorithms#Least_Recently_Used


    :param mode: cache run mode
        None:   the default lru cache behaver
        LEARN:  queries are executed against persistent cache from file "filename";
                in the event of a miss, the novel query and results would be written to cache, then returned.
        RUN:    queries are executed against caches; misses result in DataNotLocallyAvailableError
        VERIFY: always execute the function; if persistent cache value and returned value are different, raise VerifyFailedError
    :param cache: PersistentDict object or None;

    """

    # Users should only access the lru_cache through its public API:
    #       cache_info, cache_clear, and f.__wrapped__
    # The internals of the lru_cache are encapsulated for thread safety and
    # to allow the implementation to change (including a possible C version).

    def decorating_function(user_function: Callable[P, R]) -> CachedCallable[P, R]:
        lock = RLock()  # because linkedlist updates aren't threadsafe

        _cache = cache
        _maxsize = maxsize

        if _cache is None:
            _cache = {}
        elif mode is not None:
            _maxsize = None

        stats = [0, 0]  # make statistics updateable non-locally
        HITS, MISSES = 0, 1  # names for the stats fields
        make_key = _make_key
        cache_get = _cache.get  # bound method to lookup key or return None
        _len = len  # localize the global len() function

        root: list[Any] = []  # root of the circular doubly linked list
        root[:] = [root, root, None, None]  # initialize by pointing to self
        nonlocal_root = [root]  # make updateable non-locally
        PREV, NEXT, KEY, RESULT = 0, 1, 2, 3  # names for the link fields

        if _maxsize == 0:

            def wrapper(*args: P.args, **kwds: P.kwargs) -> R:
                # no caching, just do a statistics update after a successful call
                result = user_function(*args, **kwds)
                stats[MISSES] += 1
                return result

        elif _maxsize is None:

            def wrapper(*args: P.args, **kwds: P.kwargs) -> R:
                # simple caching without ordering or size limit
                key = make_key(user_function.__name__, args, kwds, typed, ())
                result = cache_get(key, root)  # root used here as a unique not-found sentinel
                if result is not root:
                    stats[HITS] += 1
                    if mode == VERIFY:
                        latestres = user_function(*args, **kwds)
                        if latestres != result:
                            raise HGVSVerifyFailedError(
                                "The cached result is not consistent with latest result when calling "
                                + user_function.__name__
                                + " with args "
                                + str(args)
                                + " and keywords "
                                + str(kwds)
                            )
                    return result
                if mode == RUN:
                    raise HGVSDataNotAvailableError(
                        "Data not available in local cache when calling "
                        + user_function.__name__
                        + " with args "
                        + str(args)
                        + " and keywords "
                        + str(kwds)
                    )
                result = user_function(*args, **kwds)
                _cache[key] = result
                if mode == LEARN:
                    cast(PersistentDict, _cache).sync()
                stats[MISSES] += 1
                return result

        else:

            def wrapper(*args: P.args, **kwds: P.kwargs) -> R:
                # size limited caching that tracks accesses by recency
                key = make_key(user_function.__name__, args, kwds, typed, ())
                with lock:
                    link = cache_get(key)
                    if link is not None:
                        # record recent use of the key by moving it to the front of the list
                        (root,) = nonlocal_root
                        link_prev, link_next, key, result = link
                        link_prev[NEXT] = link_next
                        link_next[PREV] = link_prev
                        last = root[PREV]
                        last[NEXT] = root[PREV] = link
                        link[PREV] = last
                        link[NEXT] = root
                        stats[HITS] += 1
                        return result
                result = user_function(*args, **kwds)
                with lock:
                    (root,) = nonlocal_root
                    if key in _cache:
                        # getting here means that this same key was added to the
                        # cache while the lock was released.  since the link
                        # update is already done, we need only return the
                        # computed result and update the count of misses.
                        pass
                    elif _len(_cache) >= _maxsize:
                        # use the old root to store the new key and result
                        oldroot = root
                        oldroot[KEY] = key
                        oldroot[RESULT] = result
                        # empty the oldest link and make it the new root
                        root = nonlocal_root[0] = oldroot[NEXT]
                        oldkey = root[KEY]
                        root[KEY] = root[RESULT] = None
                        # now update the cache dictionary for the new links
                        del _cache[oldkey]
                        _cache[key] = oldroot
                    else:
                        # put result in a new link at the front of the list
                        last = root[PREV]
                        link = [last, root, key, result]
                        last[NEXT] = root[PREV] = _cache[key] = link
                    stats[MISSES] += 1
                return result

        def cache_info() -> CacheInfo:
            """Report cache statistics"""
            with lock:
                return CacheInfo(stats[HITS], stats[MISSES], _maxsize, len(_cache))

        def cache_clear() -> None:
            """Clear the cache and cache statistics"""
            with lock:
                _cache.clear()
                root = nonlocal_root[0]
                root[:] = [root, root, None, None]
                stats[:] = [0, 0]

        vars(wrapper).update(cache_info=cache_info, cache_clear=cache_clear)
        return cast("CachedCallable[P, R]", update_wrapper(wrapper, user_function))

    return decorating_function
