from utilities.diversity_index import inverse_simpson_index


def test_inverse_simpson_returns_zero_for_empty_or_zero_counts():
    assert inverse_simpson_index([]) == 0
    assert inverse_simpson_index([0, 0]) == 0


def test_inverse_simpson_uses_observed_count_distribution():
    assert inverse_simpson_index([1, 1]) == 2
