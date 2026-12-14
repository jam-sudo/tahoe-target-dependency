from collections import Counter
from collections.abc import Iterator
from itertools import product
from math import factorial, prod

import numpy as np

SEED = 20261204
MAX_EXACT = 10000


def distinct_orders(values):
    order = sorted(values)
    yield order.copy()
    while True:
        i = len(order) - 2
        while i >= 0 and order[i] >= order[i + 1]:
            i -= 1
        if i < 0:
            return
        j = len(order) - 1
        while order[i] >= order[j]:
            j -= 1
        order[i], order[j] = order[j], order[i]
        order[i + 1 :] = reversed(order[i + 1 :])
        yield order.copy()


def random_orders(values: np.ndarray, strata: np.ndarray, size: int, seed: int) -> Iterator[np.ndarray]:
    rng = np.random.Generator(np.random.PCG64(seed))
    blocks = [np.flatnonzero(strata == key) for key in sorted(set(strata))]
    for _ in range(size):
        perm = values.copy()
        for b in blocks:
            perm[b] = rng.permutation(values[b])
        yield perm


def permutations(values: np.ndarray, strata: np.ndarray) -> tuple[bool, Iterator[np.ndarray]]:
    """Enumerate distinct label assignments up to the registered cutoff, then sample."""
    blocks = [np.flatnonzero(strata == key) for key in sorted(set(strata))]
    n = prod(factorial(len(b)) // prod(factorial(k) for k in Counter(values[b]).values()) for b in blocks)
    exact = n <= MAX_EXACT

    def draws():
        if exact:
            for orders in product(*(distinct_orders(values[b]) for b in blocks)):
                perm = values.copy()
                for b, order in zip(blocks, orders, strict=True):
                    perm[b] = order
                yield perm
        else:
            yield from random_orders(values, strata, MAX_EXACT - 1, SEED)

    return exact, draws()


def permutation_result(observed: float, null: list[float | None] | np.ndarray, exact: bool) -> dict:
    """Count ties in the upper tail and apply the plus-one correction only to sampled draws."""
    valid = np.array([v for v in null if v is not None], dtype=float)
    hits = int(np.count_nonzero(valid >= observed - 1e-12))
    offset = int(not exact)
    p = (hits + offset) / (len(valid) + offset) if len(valid) + offset else None
    if len(valid) < (20 if exact else 999):
        reason = "insufficient_permutations"
    elif np.ptp(np.append(valid, observed)) <= 1e-12:
        reason = "constant_null"
    else:
        reason = ""
    return {
        "permutation": "exact" if exact else "sampled",
        "attempted": len(null),
        "valid": len(valid),
        "exceedances": hits,
        "p": p,
        "reason": reason,
    }
