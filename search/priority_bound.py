"""Conditional overlap limit from the published distance moments of association 2."""
import numpy as np
import pandas as pd
from priority_check import ROOT, save


def bound(distances, tolerance=0.):
    # Table A1 has whole parsecs. Inflate both the allowed dispersion and
    # the range of possible means. The stored distance table rounds to .001 pc.
    delta = np.maximum(abs(np.asarray(distances)-3145.) - .501 - tolerance, 0.)
    budget = 312 * 75.5**2
    return np.cumsum(np.sort(delta)**2) / budget


if __name__ == '__main__':
    t = pd.read_csv(ROOT/'priority_ward.csv')
    assert len(t) == t.dr2_id.nunique() == 22
    rows = []
    for tolerance in [0, 25, 50, 100, 200]:
        ratio = bound(t.r_est, tolerance)
        limit = int(sum(ratio<=1))
        rows.append(dict(shift_pc=tolerance, maximum_possible=limit,
                         minimum_excluded=len(t)-limit, fraction_at_limit=ratio[limit-1],
                         fraction_at_next=ratio[limit] if limit<len(t) else None))
    print(save(rows,'overlap').to_string(index=False))
