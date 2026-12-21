"""Three versus ten Myr at a single exposed origin (docs/models/windows.md)."""

import numpy as np

from .spreading import GTS20, estimates


def dates(groups, ages):
    common = groups[0].keys() & groups[1].keys()
    if not common:
        return None

    def closest(age):
        return min(common, key=lambda k: (abs(ages[k] - age), -ages[k]))

    issue = closest(10)
    wanted = [10, ages[issue] + 3, ages[issue] + 10, ages[issue] - 10]
    keys = tuple(map(closest, wanted))
    if all(abs(ages[k] - a) <= 1 for k, a in zip(keys, wanted)):
        return keys


def compare(groups, keys, ages):
    """Rows train A then B. Columns short then long. Positive saving favours long."""
    issue, short, long, target = keys
    values = np.array([[group[k].km for k in keys] for group in groups])
    start = values[:, :1]
    times = ages[issue], ages[short], ages[long], ages[target]
    lead = times[0] - times[3]
    prediction = start + (start - values[:, 1:3]) * lead / (np.array(times[1:3]) - times[0])
    errors = abs(prediction - values[::-1, 3:])
    saving = errors[:, 0] - errors[:, 1]
    disagreement = abs(np.r_[prediction[0] - prediction[1], values[0, 3] - values[1, 3]])
    return prediction, saving, disagreement


def main():
    for pair in ('Sm', 'Lw'):
        for offset, screen in ((0, False), (0, True), (-10, False), (10, False)):
            groups = estimates(pair, offset, screen)
            keys = dates(groups, GTS20)
            print(pair, offset, screen, keys)
            if keys:
                pred, saving, gap = compare(groups, keys, GTS20)
                print('km forecasts, long savings, gaps', pred.round(2).ravel(),
                      saving.round(2), gap.round(2))


if __name__ == '__main__':
    main()
