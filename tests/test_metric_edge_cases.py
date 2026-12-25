"""Undefined correlations must produce the documented neutral sentinel without a warning."""
import warnings

import pytest

from validation.metrics import compute_pearson_correlation, compute_spearman_correlation


@pytest.mark.parametrize("metric", [compute_spearman_correlation, compute_pearson_correlation])
def test_constant_inputs_are_undefined(metric):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert metric([2, 2, 2], [1, 2, 3]) == (0.0, 1.0)
        assert metric([1, 2, 3], [2, 2, 2]) == (0.0, 1.0)
    assert metric([1, 2, 3], [2, 4, 6])[0] == pytest.approx(1.0)
