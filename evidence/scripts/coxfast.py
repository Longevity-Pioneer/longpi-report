"""A small Cox regression (Efron ties, right censoring) for the many refits of a bootstrap or a cross-validation.

Same estimates as lifelines' CoxPHFitter; `python3 coxfast.py` checks that on made-up data.
"""
from __future__ import annotations

import numpy as np


class Risk:
    """The risk sets of one sample: sorted once, reused for every model fitted on it."""

    def __init__(self, t, e):
        t, e = np.asarray(t, float), np.asarray(e).astype(bool)
        self.order = np.argsort(-t, kind="stable")                      # latest first, so a running sum is a risk set
        ts, es = t[self.order], e[self.order]
        last = np.append(np.flatnonzero(np.diff(ts)), len(ts) - 1)      # end of each block of equal times
        block = np.searchsorted(last, np.arange(len(ts)))
        self.ev = np.flatnonzero(es)                                    # the deaths, in that order
        g = block[self.ev]
        self.end = last[g]
        self.first = np.append(True, np.diff(g) != 0) if len(g) else np.zeros(0, bool)
        self.start = np.flatnonzero(self.first)                         # first death of each tied group
        self.group = np.cumsum(self.first) - 1
        size = np.diff(np.append(self.start, len(g)))
        self.frac = (np.arange(len(g)) - self.start[self.group]) / size[self.group] if len(g) else np.zeros(0)

    def _sums(self, a):
        """Per death: the sum of `a` over its risk set, less Efron's share of the tied deaths."""
        shape = (-1,) + (1,) * (a.ndim - 1)
        tied = np.add.reduceat(a[self.ev], self.start, axis=0)[self.group]
        return np.cumsum(a, axis=0)[self.end] - self.frac.reshape(shape) * tied

    def loglik(self, eta):
        x = np.asarray(eta, float)[self.order]
        x = x - x.max()
        return float(x[self.ev].sum() - np.log(self._sums(np.exp(x))).sum())

    def fit(self, X, offset=None, tol=1e-9, steps=30):
        """(coef, covariance, log likelihood) of the linear predictor X b + offset."""
        X = np.asarray(X, float)[self.order]
        X = X - X.mean(axis=0)
        off = np.zeros(len(X)) if offset is None else np.asarray(offset, float)[self.order]
        b, ll = np.zeros(X.shape[1]), -np.inf
        XX = X[:, :, None] * X[:, None, :]
        step = np.zeros_like(b)
        for _ in range(steps):
            eta = X @ b + off
            eta = eta - eta.max()
            r = np.exp(eta)
            s0, s1 = self._sums(r), self._sums(r[:, None] * X)
            new = float(eta[self.ev].sum() - np.log(s0).sum())
            if new < ll - 1e-9:                                         # overshot: go back half way
                step /= 2
                b = b - step
                continue
            m = s1 / s0[:, None]
            H = (self._sums(r[:, None, None] * XX) / s0[:, None, None]).sum(axis=0) - m.T @ m
            step = np.linalg.solve(H, (X[self.ev] - m).sum(axis=0))
            b, done, ll = b + step, abs(new - ll) < tol, new
            if done:
                break
        return b, np.linalg.inv(H), ll


def concordance(eta, t, e):
    """Harrell's C: of the pairs whose order of death is known, the share in which the higher predictor dies first."""
    eta, t, e = np.asarray(eta, float), np.asarray(t, float), np.asarray(e).astype(bool)
    good = pairs = 0.0
    for i in np.flatnonzero(e):
        k = (t > t[i]) | ((t == t[i]) & ~e)
        pairs += k.sum()
        good += (eta[k] < eta[i]).sum() + 0.5 * (eta[k] == eta[i]).sum()
    return good / pairs


if __name__ == "__main__":
    import pandas as pd
    from lifelines import CoxPHFitter
    from lifelines.utils import concordance_index
    r = np.random.default_rng(3)
    X = r.normal(size=(3000, 4))
    X[:, 3] = X[:, 0] * 0.6 + X[:, 3]
    T = np.ceil(12 * r.exponential(1, 3000) / np.exp(X @ [0.5, -0.3, 0.0, 0.2]) * 5) / 12      # months, so many ties
    C = np.ceil(r.uniform(1, 200, 3000)) / 12
    t, e = np.minimum(T, C), T <= C
    b, V, ll = Risk(t, e).fit(X)
    c = CoxPHFitter().fit(pd.DataFrame(X, columns=list("abcd")).assign(t=t, e=e), "t", "e")
    assert np.allclose(b, c.params_, atol=1e-6) and np.allclose(np.sqrt(np.diag(V)), c.standard_errors_, atol=1e-6)
    assert abs(ll - c.log_likelihood_) < 1e-6 and abs(Risk(t, e).loglik(X @ b) - ll) < 1e-8
    assert abs(concordance(X @ b, t, e) - concordance_index(t, -(X @ b), e)) < 1e-9
    print("ok: coefficients, standard errors, log likelihood and C agree with lifelines")
