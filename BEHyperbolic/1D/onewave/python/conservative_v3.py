"""Conservative scheme, O(tau^2 + h^2): port of BE1D_v3.m + SIT_v3.m (+ LE.m, NLE.m for the energy).

Equation (full BPE, u = 0 outside the domain):
    (I - d2/dx2) u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2.
Three-level implicit scheme with 3-point differences (deltah.m), the linear terms weighted with sigma
(sigma v^{n+1} + (1 - 2 sigma) v^n + sigma v^{n-1}) and the nonlinear term
    g = [G(v^{n+1}) - G(v^{n-1})] / (v^{n+1} - v^{n-1}),   G(v) = alpha beta v^3/3 + (beta-1) v^2/2,
solved by Picard iteration. It conserves the discrete energy (`energy`) and the mass h*sum(v).
BE1D_v4.m computes the same scheme with a rearranged right-hand side. The second layer comes from one
Taylor step of Taylor v2, as in BE1D_v3.m.

Difference from MATLAB: LE.m takes v_t = (v^{n+1} - v^{n-1})/(2 tau) together with v^n + v^{n+1}; the
energy the scheme conserves uses v_t = (v^{n+1} - v^n)/tau, which is used here.
"""
import numpy as np
import scipy.sparse as sp

from base import ThreeLevelSolver
from taylor_v2 import FullBPEDerivatives
from utils import delta2, factorize, picard


class ConservativeV3Solver(ThreeLevelSolver):
    name = "conservative v3"

    def __init__(self, *args, sigma=0.75, picard_tol=1e-13, picard_max=75, **kw):
        super().__init__(*args, **kw)
        self.sigma, self.picard_tol, self.picard_max = sigma, picard_tol, picard_max
        n, h, tau = self.n, self.h, self.tau
        D = delta2(n)
        I = sp.identity(n, format="csc")
        self.D = D.tocsr()
        self.h2 = h**2
        # A = h^2 I/tau^2 - Delta/tau^2 - sigma Delta + sigma Delta^2/h^2   (BE1D_v3.m)
        self.solveA = factorize(I * h**2 / tau**2 - D / tau**2 - sigma * D + sigma * (D @ D) / h**2)
        self.solveK = factorize(-D / h**2)                      # K = -Delta/h^2

    def _initialize(self, u_t0, dudt_t0):
        """Layers 0 and 1: u_t0 and one Taylor step from (u_t0, dudt_t0)."""
        u0 = np.asarray(u_t0, float)
        der = FullBPEDerivatives(self.n, self.h, self.alpha, self.beta, order=4)
        d2, d3, d4, _ = der(u0, np.asarray(dudt_t0, float))
        tau, ut0 = self.tau, np.asarray(dudt_t0, float)
        u1 = u0 + tau * ut0 + tau**2 * d2 / 2 + tau**3 * d3 / 6 + tau**4 * d4 / 24
        return super()._initialize(u0, u1)

    def next_layer(self):
        vmo, vz, D = self.prev, self.cur, self.D
        ab, bm1 = self.alpha * self.beta, self.beta - 1.0
        lin = vz - (D @ vz) / self.h2
        base = 2 * vz - vmo

        def update(vu):
            g = ab * (vu * vu + vu * vmo + vmo * vmo) / 3.0 + bm1 * (vu + vmo) / 2.0
            return base + self.solveA(D @ (lin + g))

        vu, cnt = picard(update, vz, self.picard_tol, self.picard_max, f" at t = {self.t:g}")
        self.iterations.append(cnt)
        return vu

    def energy(self):
        """Energy conserved by the scheme between v^n = self.prev and v^{n+1} = self.cur:
            E = h [ (K^-1 vt, vt) + (vt, vt) + tau^2 (sigma - 1/4) ((I + K) vt, vt)
                    + ((I + K) s, s)/4 + sum(G(v^n) + G(v^{n+1})) ],
        K = -Delta/h^2, vt = (v^{n+1} - v^n)/tau, s = v^n + v^{n+1}  (LE.m + NLE.m)."""
        v_lo, v_hi, tau, sigma = self.prev, self.cur, self.tau, self.sigma
        alpha, beta = self.alpha, self.beta
        vt = (v_hi - v_lo) / tau
        s = v_lo + v_hi
        K = lambda w: -(self.D @ w) / self.h2
        lin = (self.solveK(vt) @ vt + vt @ vt + tau**2 * (sigma - 0.25) * (vt + K(vt)) @ vt
               + (s + K(s)) @ s / 4.0)
        G = lambda w: alpha * beta * np.sum(w**3) / 3.0 + (beta - 1.0) * np.sum(w**2) / 2.0
        return self.h * (lin + G(v_lo) + G(v_hi))


def conservative_v3(start_x, end_x, h, tau, sigma, t_end, beta1, beta2, alpha, u_t0, dudt_t0,
                    estep=None, picard_tol=1e-13, picard_max=75, verbose=True):
    """BE1D_v3.m with SIT_v3.m (see the module docstring). Returns a BE1DResult."""
    return ConservativeV3Solver(start_x, end_x, h, tau, t_end, alpha, beta1, beta2, estep=estep,
                                verbose=verbose, sigma=sigma, picard_tol=picard_tol,
                                picard_max=picard_max).run(u_t0, dudt_t0)
