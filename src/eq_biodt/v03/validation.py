"""Held-out evaluation splits shared by mixed and layered weather analyses."""
from __future__ import annotations

import numpy as np


def storm_episodes(library):
    """Assign all event dates to episodes separated by more than 14 days.

    Use the complete library so omitted or refused rows cannot break an episode.
    Connected chains of nearby dates stay together across all sites.
    """
    dates = np.asarray(library["dates"])[np.asarray(library["event"])[:, 1]]
    unique = np.unique(dates.astype("datetime64[D]"))
    groups = np.r_[0, np.cumsum(np.diff(unique).astype(int) > 14)]
    return dates, unique, groups


def storm_date_split(window_indices, seed=20261113, library=None):
    """Split whole synoptic episodes in half; their 14-day windows stay disjoint."""
    if library is None:
        from .weather import load_library
        library = load_library()
    all_dates, unique, groups = storm_episodes(library)
    indices = np.asarray(window_indices, dtype=int)
    dates = all_dates[indices].astype("datetime64[D]")
    row_groups = groups[np.searchsorted(unique, dates)]
    episodes = np.unique(groups)
    if len(episodes) < 2:
        raise ValueError("Held-out evaluation requires at least two storm episodes")
    train_groups = np.random.default_rng(seed).permutation(episodes)[:len(episodes) // 2]
    train = np.isin(row_groups, train_groups)
    a, b = np.unique(dates[train]), np.unique(dates[~train])
    if not len(a) or not len(b):
        raise ValueError("Both episode partitions require eligible rows")
    separation = int(np.min(np.abs(a[:, None] - b[None, :])).astype(int))
    assert separation > 14
    inventory = [{"episode": int(g), "start": str(unique[groups == g][0]),
                  "end": str(unique[groups == g][-1]), "training": bool(g in train_groups)}
                 for g in episodes]
    return train, {"group": "synoptic rain episode", "seed": seed,
                   "episode_gap_days": 14, "episodes": inventory,
                   "training_episodes": sorted(map(int, train_groups)),
                   "test_episodes": sorted(map(int, set(episodes) - set(train_groups))),
                   "training_dates": list(map(str, a)), "test_dates": list(map(str, b)),
                   "overlap_dates": 0, "minimum_separation_days": separation}


def episode_cv_splits(window_indices, seed=20261113, library=None, folds=4):
    """Four-fold episode validation using the complete event library."""
    if library is None:
        from .weather import load_library
        library = load_library()
    all_dates, unique, groups = storm_episodes(library)
    dates = all_dates[np.asarray(window_indices, dtype=int)].astype('datetime64[D]')
    row_groups = groups[np.searchsorted(unique, dates)]
    order = np.random.default_rng(seed).permutation(np.unique(groups))
    if len(order) < folds:
        raise ValueError('Fewer storm episodes than validation folds')
    for test_groups in np.array_split(order, folds):
        test = np.isin(row_groups, test_groups)
        if not test.any() or test.all():
            raise ValueError('Empty episode validation partition')
        yield ~test, test, list(map(int, test_groups))
