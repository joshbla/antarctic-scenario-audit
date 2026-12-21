from types import SimpleNamespace

import numpy as np

from antarctic_drift import windows as w


def test_common_schedule():
    ages = dict(a=9.8, b=13, c=19, d=.7, e=20.6, f=13.3)
    other = {k: None for k in 'acdf'}
    assert w.dates([ages, other], ages) == ('a', 'f', 'c', 'd')
    del other['d']
    assert w.dates([ages, other], ages) is None


def test_cross_survey_errors():
    ages = dict(i=10, s=13, l=20, t=0)
    groups = [dict(zip(ages, (SimpleNamespace(km=x) for x in row)))
              for row in ((10, 13, 30, -4), (10, 16, 25, -2))]
    pred, saving, gap = w.compare(groups, tuple(ages), ages)
    np.testing.assert_allclose(pred, [[0, -10], [-10, -5]])
    np.testing.assert_allclose(saving, [-6, 5])
    np.testing.assert_allclose(gap, [10, 5, 2])


def test_development_margin():
    for pair in ('Sm', 'Lw'):
        groups = w.estimates(pair)
        keys = w.dates(groups, w.GTS20)
        assert keys == ('5n.1', '5An.2', '6no', '1n')
        _, saving, gaps = w.compare(groups, keys, w.GTS20)
        assert 0 < min(saving) < max(gaps)
