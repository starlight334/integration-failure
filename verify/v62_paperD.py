"""Checks for the integration-failure paper (paper 03).

Two statements are checked here, both for general K:

(A) Given only the single-member failure probabilities q(1..K), the sharp
    interval for the probability that all K members fail is the
    Frechet-Bonferroni interval
        max(0, sum q - (K-1))  <=  p_[K]  <=  min q.
    Checked by solving the linear program over the 2^K atoms and comparing
    with the closed form, for random q.

(B) Marginals of order K-1 do not identify p_[K].  Checked by an explicit
    pair of distributions with identical (K-1)-order marginals and different
    all-fail mass, for K = 3 and K = 4.
"""

import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "verify_20261128"))

from common import Report                      # noqa: E402
from simplex import linprog_min, linprog_max   # noqa: E402


def atoms(K):
    """Rows are failure patterns for K members; bit i of the index is member i."""
    out = np.zeros((2 ** K, K))
    for idx in range(2 ** K):
        for i in range(K):
            out[idx, i] = (idx >> i) & 1
    return out


def single_marginal_matrix(K):
    """Row i is the indicator that member i fails."""
    a = atoms(K)
    return a.T.copy()


def all_fail_vector(K):
    a = atoms(K)
    return (a.sum(axis=1) == K).astype(float)


def sharp_interval(K, q):
    """LP optimum for p_[K] given only the single-member marginals q."""
    A = single_marginal_matrix(K)
    c = all_fail_vector(K)
    ones = np.ones((1, 2 ** K))
    A_eq = np.vstack([A, ones])
    b_eq = np.concatenate([q, [1.0]])
    lo = linprog_min(c, A_eq=A_eq, b_eq=b_eq)
    hi = linprog_max(c, A_eq=A_eq, b_eq=b_eq)
    return lo, hi


def closed_form(K, q):
    lo = max(0.0, float(q.sum()) - (K - 1))
    hi = float(q.min())
    return lo, hi


def parity_pair(K):
    """Two distributions on the K-cube with equal (K-1)-order marginals.

    Even parity carries mass 1/2^K on each pattern with an even number of
    failures, odd parity on the odd ones.  Every (K-1)-order marginal of
    either distribution is uniform, because fixing K-1 coordinates leaves two
    completions, one even and one odd, and each is picked with the same
    weight.
    """
    a = atoms(K)
    parity = ((-1.0) ** a.sum(axis=1))
    n = 2 ** K
    p_even = (parity > 0) / float(n)
    p_odd = (parity < 0) / float(n)
    return p_even, p_odd


def marginals(p, K):
    """All marginals of order 1..K-1, as a dictionary keyed by the subset."""
    a = atoms(K)
    out = {}
    for order in range(1, K):
        for S in itertools.combinations(range(K), order):
            idx = [i for i in range(2 ** K) if all(a[i, j] == 1 for j in S)]
            out[S] = float(p[idx].sum())
    return out


def main():
    rep = Report("v62_paperD")

    # ---- (A) closed form against the linear program --------------------
    rng = np.random.default_rng(20261202)
    worst_lo = 0.0
    worst_hi = 0.0
    n_cases = 0
    for K in (2, 3, 4, 5):
        for _ in range(30):
            q = rng.uniform(0.02, 0.98, size=K)
            wl, wh = closed_form(K, q)
            lo, hi = sharp_interval(K, q)
            if lo["status"] != "optimal" or hi["status"] != "optimal":
                rep.check("lp_%d_feasible" % K, False, "infeasible at %s" % q)
                continue
            worst_lo = max(worst_lo, abs(lo["obj"] - wl))
            worst_hi = max(worst_hi, abs(hi["obj"] - wh))
            n_cases += 1
    rep.close("A_cases", float(n_cases))
    rep.close("A_worst_lower_gap", worst_lo, nd=12)
    rep.close("A_worst_upper_gap", worst_hi, nd=12)
    rep.check("A_lower_matches", worst_lo < 1e-9)
    rep.check("A_upper_matches", worst_hi < 1e-9)

    # the upper end is attained: let m be an index with q(m) = min q, put
    # q(m) on the all-fail atom, q(i) - q(m) on the atom where only i fails,
    # and the rest on the atom where nobody fails
    for K in (3, 4):
        q = np.array([0.7] * K)
        wl, wh = closed_form(K, q)
        a = atoms(K)
        p_up = np.zeros(2 ** K)
        m = int(np.argmin(q))
        idx_all = int(np.argmax(a.sum(axis=1)))
        p_up[idx_all] = q[m]
        for i in range(K):
            if i == m:
                continue
            idx_only = [j for j in range(2 ** K)
                        if a[j, i] == 1 and a[j, m] == 0 and a[j].sum() == 1]
            if idx_only:
                p_up[idx_only[0]] = q[i] - q[m]
        idx_none = [j for j in range(2 ** K) if a[j].sum() == 0]
        p_up[idx_none[0]] = 1.0 - p_up.sum()
        rep.close("A_upper_witness_mass_%d" % K, float(p_up.sum()), nd=12)
        rep.close("A_upper_witness_allfail_%d" % K, float(all_fail_vector(K) @ p_up))
        rep.check("A_upper_witness_is_distribution_%d" % K,
                  p_up.min() > -1e-12 and abs(p_up.sum() - 1.0) < 1e-12)
        rep.check("A_upper_witness_marginals_%d" % K,
                  float(np.abs(single_marginal_matrix(K) @ p_up - q).max()) < 1e-12)
        rep.check("A_upper_is_attained_%d" % K,
                  abs(float(all_fail_vector(K) @ p_up) - wh) < 1e-12)

    # ---- (B) order K-1 does not identify p_[K] -------------------------
    for K in (3, 4):
        p_even, p_odd = parity_pair(K)
        m_even = marginals(p_even, K)
        m_odd = marginals(p_odd, K)
        gap = max(abs(m_even[S] - m_odd[S]) for S in m_even)
        c = all_fail_vector(K)
        rep.close("B_marginal_gap_%d" % K, float(gap), nd=12)
        rep.close("B_allfail_even_%d" % K, float(c @ p_even))
        rep.close("B_allfail_odd_%d" % K, float(c @ p_odd))
        rep.check("B_marginals_equal_%d" % K, gap < 1e-12)
        rep.check("B_allfail_differs_%d" % K,
                  abs(float(c @ (p_even - p_odd))) > 1.0 / 2 ** (K + 1))

    out = os.path.join(HERE, "out", "v62.json")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rep.write(out)
    bad = sum(1 for x in rep.checks if not x["pass_"])
    print("v62: %d checks, %d failed" % (len(rep.checks), bad))
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
