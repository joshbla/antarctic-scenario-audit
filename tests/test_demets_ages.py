from collections import Counter

import numpy as np
import pytest

from antarctic_drift import demets_ages as d
from antarctic_drift.marine_overlap import records


@pytest.mark.parametrize('pair', ['Nb', 'Lw', 'Sm'])
def test_keys_match_mgds_labels_in_code_order(pair):
    picks = [p for p in records(pair) if p[1] == 'MagRev']
    codes = {p[9]: int(p[0]) for p in picks}
    assert all(codes[p[9]] == int(p[0]) for p in picks)
    assert list(d.GTS20) == sorted(codes, key=codes.get)
    assert len(Counter(codes.values())) == 44


def test_ages_increase_and_window():
    for ages in (d.GTS20, d.GTS12):
        values = list(ages.values())
        assert values == sorted(values) and len(set(values)) == len(values)
    young = [k for k, v in d.GTS20.items() if v <= 20]
    assert list(d.GTS12) == list(d.TABLE8) == young
    assert all(abs(d.GTS12[k] - d.GTS20[k]) < 0.2 for k in young)


def test_table8_closes_with_outward_gap():
    gaps = [np.median(d.closure(k)) for k in d.TABLE8]
    assert 0 < min(gaps) and max(gaps) < 4 and 1 < np.median(gaps) < 3
    assert np.median(d.closure('1n', -1)) > 15
