"""Age distributions with analytic cumulative distribution functions (exact tails)."""

import numpy as np
from scipy.stats import norm

from .cosmology import FIRST_STARS


class Split:
    """Median-preserving two-piece normal defined by 16/50/84th percentiles, truncated to [a, b]."""

    def __init__(self, med, lo, hi, a=0.02, b=None):
        self.m, self.sl, self.su = med, max(med - lo, 1e-3), max(hi - med, 1e-3)
        self.a, self.b = a, FIRST_STARS if b is None else b
        self.Fa, self.Fb = self._F(self.a), self._F(self.b)

    def _F(self, t):
        t = np.asarray(t, float)
        return np.where(t < self.m, norm.cdf((t - self.m) / self.sl), norm.cdf((t - self.m) / self.su))

    def cdf(self, t):
        return np.clip((self._F(np.clip(t, self.a, self.b)) - self.Fa) / (self.Fb - self.Fa), 0, 1)

    def q(self, p):
        g = np.linspace(self.a, self.b, 20001)
        return np.interp(p, self.cdf(g), g)


class Quant:
    """Piecewise-linear CDF through quoted quantiles; tails extended linearly to (0, 0) and (FIRST_STARS, 1)."""

    def __init__(self, levels, values):
        self.t = np.concatenate([[0.0], values, [FIRST_STARS]])
        self.p = np.concatenate([[0.0], levels, [1.0]])

    def cdf(self, t):
        return np.interp(t, self.t, self.p)

    def q(self, p):
        return np.interp(p, self.p, self.t)
