import numpy as np
import pytest
from eq_biodt.v03.validation import storm_date_split


def library(dates):
    return {'dates': np.array(dates), 'event': np.array([[s, i] for i in range(len(dates)) for s in (0, 1)])}


def test_episodes_hold_nearby_dates_and_sites_together():
    lib = library(['2024-01-01', '2024-01-10', '2024-01-24', '2024-02-20', '2024-03-20', '2024-04-20'])
    tr, audit = storm_date_split(np.arange(12), library=lib)
    assert len(set(tr[:6])) == 1
    assert all(tr[i] == tr[i+1] for i in range(0, 12, 2))
    assert audit['minimum_separation_days'] > 14
    # Removing a bridge date from eligible rows leaves the full-library episode intact.
    keep = np.array([0, 1, 4, 5, 6, 7, 8, 9, 10, 11])
    sparse, _ = storm_date_split(keep, library=lib)
    np.testing.assert_array_equal(sparse, tr[keep])


def test_single_episode_is_refused():
    with pytest.raises(ValueError, match='two storm episodes'):
        storm_date_split([0, 1], library=library(['2024-01-01', '2024-01-02']))
