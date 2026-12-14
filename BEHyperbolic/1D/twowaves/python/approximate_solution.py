"""Port of GetApproximateSolution.m (initial guesses for the two-wave problem)."""
import numpy as np


def approximate_solution(kind, x, t, k, a1, a2, a12):
    """kind = 'pq' (characteristic coordinates p = x, q = t) or 'xt' / 'xte'."""
    if kind == "pq":
        p, q = x, t
        num = -2 * k**2 * a12 * (-1 + k**2) * (
            4 * a1**2 * a2 * k**2 * np.exp(p - q) - a1**2 * a2 * np.exp(p - q)
            - a2 * a12**2 * np.exp(p + q) + a2 * a12**2 * k**2 * np.exp(p + q)
            - 4 * a1 * a2 * a12 * np.exp(p) + 4 * a1 * a2 * a12 * k**2 * np.exp(p)
            - a1 * a12**2 * np.exp(2 * p) + a1 * a12**2 * k**2 * np.exp(2 * p)
            + 4 * a1 * a2**2 * k**2 - a1 * a2**2) * np.exp(p)
        den = (4 * a1 * a2 * k**2 * np.exp(p / 2 - q / 2) - a1 * a2 * np.exp(p / 2 - q / 2)
               - a2 * a12 * np.exp(p / 2 + q / 2) + a2 * a12 * k**2 * np.exp(p / 2 + q / 2)
               - a1 * a12 * np.exp(1.5 * p - q / 2) + a1 * a12 * k**2 * np.exp(1.5 * p - q / 2)
               - a12**2 * np.exp(1.5 * p + q / 2) + a12**2 * k**2 * np.exp(1.5 * p + q / 2)) ** 2
        return num / den
    if kind in ("xt", "xte"):
        # f = C + a1 e^eta1 + a2 e^eta2 + a12 e^(eta1+eta2); e^(2b) = C/a12 centres the
        # collision at t = 0 (u even in t). b = 0.5171304410 for c = 0.2862, a1 = a2 = 0.5, a12 = 0.25.
        C = (4 * a1 * a2 * k**2 - a1 * a2) / (-a12 + a12 * k**2)
        if C / a12 <= 0:
            raise ValueError(f"C/a12 = {C / a12:g} <= 0, no symmetric phase shift b")
        b = 0.5 * np.log(C / a12)
        w = np.sqrt(k**2 * (1 - k**2))
        e1 = np.exp(k * x + w * t + b)
        e2 = np.exp(-k * x + w * t + b)
        d = C + a1 * e1 + a2 * e2 + a12 * np.exp(2 * w * t + 2 * b)
        return -2 * (a1 * k**2 * e1 + a2 * k**2 * e2) / d + 2 * (a1 * k * e1 - a2 * k * e2) ** 2 / d**2
    raise ValueError("unknown type")
