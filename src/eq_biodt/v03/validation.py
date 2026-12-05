"""Held-out evaluation splits shared by mixed and layered weather analyses."""
from __future__ import annotations

import numpy as np


def storm_date_split(window_indices, seed=20261113, library=None):
    """Split calendar storm dates in half; all sites on a date stay together.

    Return a per-row training mask and an auditable date inventory. Window indices
    refer to the event table of the weather library, never to row order.
    """
    if library is None:
        from .weather import load_library
        library = load_library()
    indices = np.asarray(window_indices, dtype=int)
    dates = np.asarray(library["dates"])[np.asarray(library["event"])[indices, 1]]
    unique = np.unique(dates)
    if len(unique) < 2:
        raise ValueError("Held-out evaluation requires at least two storm dates")
    train_dates = np.random.default_rng(seed).permutation(unique)[:len(unique) // 2]
    train = np.isin(dates, train_dates)
    a, b = set(map(str, dates[train])), set(map(str, dates[~train]))
    assert a and b and not a.intersection(b)
    return train, {"group": "calendar storm date", "seed": seed,
                   "training_dates": sorted(a), "test_dates": sorted(b), "overlap_dates": 0}
