"""Taylor v3, O(tau^4 + h^4): port of BE1D_tv3.m + calc_der_sub.m.

Equation WITHOUT u_xxtt (u = 0 outside the domain):
    u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2.
Explicit Taylor series in time of order tau_order (2 or 4); second difference of order h_order
(2: 3-point; 4: 5-point with zero ghost values, corner -30/12, as BE1D_tv3.m).

Explicit, so tau must scale like h^2: stable for tau <= tau_max(h) ~ 0.53 h^2 (5-point); the solver
warns before it starts when tau is above it.

derivatives="exact" (default): u_t^(m+2) = D[ beta u^(m) - D u^(m) + alpha beta (u^2)^(m) ].
derivatives="matlab": the formulas of calc_der_sub.m, which keep beta u - D u (of u, not of u_t,
u_tt, u_ttt) in the linear part of u_ttt, u_tttt, u_ttttt and add (beta-1) u_ttt to u_ttttt. The
tau^3 term is then wrong and the method only first order in tau (see README).
"""
import warnings

import numpy as np

from base import TaylorSolver
from utils import delta2, delta4


def taylor_v3_tau_max(h, beta=1.0, h_order=4, tau_order=4):
    """Largest stable tau of Taylor v3 (linear analysis). The fastest grid mode of
    u_tt = D(beta u - D u) has omega = sqrt(lam^2 + beta lam), lam = 16/(3 h^2) (5-point) or 4/h^2
    (3-point) the largest eigenvalue of -D; the Taylor step of order 4 is stable for tau omega <= 2 sqrt(2):
    tau <= about 0.53 h^2 (5-point), 0.71 h^2 (3-point). (The order-2 step amplifies every mode by
    sqrt(1 + (tau omega)^4/4) per step, i.e. it is never strictly stable; for it this bound only says
    where the growth becomes violent.)"""
    lam = (16.0 / 3.0 if h_order == 4 else 4.0) / h**2
    omega = np.sqrt(lam * lam + max(beta, 0.0) * lam)
    return 2.0 * np.sqrt(2.0) / omega


class TaylorV3Solver(TaylorSolver):
    name = "Taylor v3"

    def __init__(self, *args, h_order=4, tau_order=4, derivatives="exact", **kw):
        if derivatives not in ("exact", "matlab"):
            raise ValueError("derivatives must be 'exact' or 'matlab'")
        super().__init__(*args, **kw)
        self.h_order, self.tau_order, self.mode = h_order, tau_order, derivatives
        n, h = self.n, self.h
        self.D = ((delta4(n, corner=-30.0) if h_order == 4 else delta2(n)) / h**2).tocsr()
        tau_max = taylor_v3_tau_max(h, self.beta, h_order, tau_order)
        if self.tau > tau_max:
            warnings.warn(f"Taylor v3 is explicit: tau = {self.tau:g} exceeds the stability limit "
                          f"{tau_max:.3g} (about {tau_max / h**2:.2f} h^2) for h = {h:g}; the solution "
                          f"will diverge. Use tau <= {tau_max:.3g}.", stacklevel=3)

    def _rhs(self, w, nl):
        """D [beta w - D w + nl]."""
        D = self.D
        return D @ (self.beta * w - D @ w + nl)

    def derivatives(self, v, v1):
        ab, rhs = self.alpha * self.beta, self._rhs
        if self.mode == "exact":
            v2 = rhs(v, ab * v * v)
            v3 = rhs(v1, 2 * ab * v1 * v)
            v4 = rhs(v2, 2 * ab * (v1 * v1 + v * v2))
            v5 = rhs(v3, 2 * ab * (3 * v1 * v2 + v * v3))
        else:
            v2 = rhs(v, ab * v * v)
            v3 = rhs(v, 2 * ab * v1 * v)
            v4 = rhs(v, 2 * ab * (v1 * v1 + v * v2))
            v5 = rhs(v, 2 * ab * (3 * v1 * v2 + v * v3) + (self.beta - 1.0) * v3)
        return v2, v3, v4, v5

    # mass: h*sum(v) (BE1D_tv3.m's hOrder-4 formula weights the interior nodes with 3h, i.e. gives
    # 3 times the integral)

    def label(self):
        return (f"Taylor v3 (h order {self.h_order}, tau order {self.tau_order}, "
                f"{self.mode} derivatives)")


def taylor_v3(start_x, end_x, h, tau, t_end, beta1, beta2, alpha, u_t0, dudt_t0, h_order=4,
              tau_order=4, derivatives="exact", estep=None, verbose=True, **unused):
    """BE1D_tv3.m + calc_der_sub.m (see the module docstring). Returns a BE1DResult."""
    return TaylorV3Solver(start_x, end_x, h, tau, t_end, alpha, beta1, beta2, estep=estep,
                          verbose=verbose, h_order=h_order, tau_order=tau_order,
                          derivatives=derivatives).run(u_t0, dudt_t0)
