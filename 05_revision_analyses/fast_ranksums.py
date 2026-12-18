"""Vectorised, tie-exact equivalent of scipy.stats.ranksums(mega, v) for a FIXED mega.

scipy ranks the pooled sample with average ranks for ties and sums the ranks of the
first sample. Writing L/E for counts in mega and l/e for counts in v:
    S = sum_i [ (#pooled < m_i) + (#pooled == m_i + 1)/2 ]
      = sum_i [ L(m_i) + (E(m_i)+1)/2 ]  +  sum_i l(m_i)  +  sum_i e(m_i)/2
The first term is mega's average-rank sum among itself, which is n1(n1+1)/2 whatever
the ties; the other two reduce to two searchsorted passes over v.
"""
import numpy as np
from scipy.stats import norm

class RankSums:
    def __init__(self, mega):
        self.m = np.sort(np.asarray(mega, dtype=np.float64))
        self.n1 = self.m.size
    def p(self, v):
        v = np.asarray(v, dtype=np.float64)
        n1, n2 = self.n1, v.size
        right = np.searchsorted(self.m, v, side='right')
        left  = np.searchsorted(self.m, v, side='left')
        sum_l = n1 * n2 - right.sum()          # sum_i #{v_j <  m_i}
        sum_e = (right - left).sum()           # sum_i #{v_j == m_i}
        S = n1 * (n1 + 1) / 2.0 + sum_l + sum_e / 2.0
        expected = n1 * (n1 + n2 + 1) / 2.0
        sd = np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
        return 2.0 * norm.sf(abs((S - expected) / sd))

if __name__ == "__main__":
    import sys; sys.stdout.reconfigure(encoding='utf-8')
    from scipy.stats import ranksums
    rng = np.random.default_rng(0)
    worst = 0.0
    # continuous case
    mega = rng.normal(size=100_000); rs = RankSums(mega)
    for n2 in (3, 10, 57, 200, 1500):
        for _ in range(30):
            v = rng.normal(loc=rng.normal(0, .05), size=n2)
            worst = max(worst, abs(rs.p(v) - ranksums(mega, v).pvalue))
    print(f"continuous: max |dp| = {worst:.3e}")
    # heavy-tie case: v drawn FROM mega, as in the real data
    worst = 0.0
    for n2 in (3, 57, 500, 2000):
        for _ in range(30):
            v = rng.choice(mega, size=n2, replace=True)
            worst = max(worst, abs(rs.p(v) - ranksums(mega, v).pvalue))
    print(f"heavy ties : max |dp| = {worst:.3e}")
    print("EQUIVALENT" if worst < 1e-12 else "NOT EQUIVALENT")
