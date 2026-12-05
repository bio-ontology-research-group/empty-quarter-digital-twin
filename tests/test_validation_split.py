import numpy as np
from eq_biodt.v03.validation import storm_date_split


def test_storm_dates_remain_disjoint_across_sites():
    library = {"dates": np.array(["2024-01-01", "2024-01-02", "2024-02-01", "2024-03-01"]),
               "event": np.array([[s, d] for s in range(3) for d in range(4)])}
    train, audit = storm_date_split(np.tile(np.arange(12), 2), library=library)
    assert not set(audit["training_dates"]) & set(audit["test_dates"])
    assert np.array_equal(train[:4], train[4:8])
    assert np.array_equal(train[:12], train[12:])
