"""Taylor v2, O(tau^4 + h^4): port of BE1D_tv2.m + calc_der.m.

Equation (full BPE, u = 0 outside the domain):
    (I - d2/dx2) u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2.
Explicit one-step Taylor series of order 4 in time; u_tt ... u_ttttt from the equation and its time
derivatives, with the 5-point O(h^4) second difference (deltaOh4.m).

Difference from MATLAB: calc_der.m builds u_ttttt with M(1,1) = sdh(3) + 1 instead of sdh11 in the
first and last rows; here the same matrix is used for every derivative (only the two end nodes differ).
"""
import numpy as np
import scipy.sparse as sp

from base import TaylorSolver
from utils import delta2, delta4, factorize


def taylor_v2_tau_max(h, beta=1.0):
    """Largest stable tau of Taylor v2 (linear analysis). The fastest grid mode of
    (I - D) u_tt = D(beta u - D u) has omega^2 = (beta lam + lam^2)/(1 + lam), lam = 16/(3 h^2) the
    largest eigenvalue of the 5-point -D, i.e. omega is about 2.3/h; the Taylor step of order 4 is
    stable for tau omega <= 2 sqrt(2): tau <= about 1.22 h."""
    lam = 16.0 / 3.0 / h**2
    omega = np.sqrt((max(beta, 0.0) * lam + lam * lam) / (1.0 + lam))
    return 2.0 * np.sqrt(2.0) / omega


class FullBPEDerivatives:
    """calc_der.m: u_tt ... u_ttttt of the full BPE from (u, u_t). Also used by the conservative
    scheme for its second time layer."""

    def __init__(self, n, h, alpha, beta, order=4):
        self.Dl = (delta4(n) if order == 4 else delta2(n)).tocsr()
        self.solve = factorize(h**2 * sp.identity(n, format="csc") - self.Dl)
        self.h2, self.ab, self.bm1 = h**2, alpha * beta, beta - 1.0

    def _op(self, b, w):
        # (h^2 I - Delta)^{-1} Delta b + Delta w / h^2
        return self.solve(self.Dl @ b) + self.Dl @ w / self.h2

    def __call__(self, v, v1):
        ab, bm1 = self.ab, self.bm1
        v2 = self._op(ab * v * v + bm1 * v, v)
        v3 = self._op(2 * ab * v1 * v + bm1 * v1, v1)
        v4 = self._op(2 * ab * (v1 * v1 + v * v2) + bm1 * v2, v2)
        v5 = self._op(2 * ab * (3 * v1 * v2 + v * v3) + bm1 * v3, v3)
        return v2, v3, v4, v5


class TaylorV2Solver(TaylorSolver):
    name = "Taylor v2"

    def __init__(self, *args, **kw):
        super().__init__(*args, **kw)
        self._derivatives = FullBPEDerivatives(self.n, self.h, self.alpha, self.beta, order=4)

    def derivatives(self, u, ut):
        return self._derivatives(u, ut)


def taylor_v2(start_x, end_x, h, tau, t_end, beta1, beta2, alpha, u_t0, dudt_t0, estep=None,
              verbose=True):
    """BE1D_tv2.m: Taylor series in time, O(tau^4 + h^4). Returns a BE1DResult."""
    return TaylorV2Solver(start_x, end_x, h, tau, t_end, alpha, beta1, beta2, estep=estep,
                          verbose=verbose).run(u_t0, dudt_t0)
