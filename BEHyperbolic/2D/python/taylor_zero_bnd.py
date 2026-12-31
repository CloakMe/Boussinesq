"""Taylor scheme, O(tau^p + h^p), p = 2, 4, 6: port of BEEngineTaylorZeroBnd.m (+ BEEngineTaylor.m:
BESolver, Calc_der2d).

Equation (u = 0 outside the domain, beta = beta1/beta2; m = beta, or 1 with beta_at_utt=False):
    m (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ].
Explicit one-step Taylor series in time. The time derivatives come from the equation differentiated
m times (Calc_der2d, GetCurrentDer):
    u^(j+2) = [ (I - Delta_h)^-1 Delta_h N_j + Delta_h u^(j) ] / m,
    N_j = alpha beta (u^2)^(j) + (beta - 1) u^(j),      (u^2)^(j) = sum_k C(j,k) u^(k) u^(j-k).
Delta_h has the central stencil of order p inside and one-sided rows at the edges
(BEUtilities.GetFinDiffMatZeroBnd); (I - Delta_h)^-1 is applied through the eigenvectors of the 1D
matrices in x and y (`Laplace2D`), as in the MATLAB class.

The step, as in the MATLAB loop: u gets the terms up to tau^min(p+1, 6), u_t up to tau^p, with the
derivatives up to u^(p+1).

Stability (linear analysis, `stability`). A grid mode with frequency omega is multiplied in one step
by the 2 x 2 matrix of the truncated series; with z = tau omega its spectral radius is
    p = 2:  sqrt(1 + z^4/12) > 1 for every tau (weakly unstable: 1 + z^4/24 per step),
    p = 4:  <= 1 for z <= 2.65,
    p = 6:  1 + O(z^8) > 1 for every tau (1.5e-4 per step at z = 1).
The fastest mode has omega^2 = (beta lam + lam^2) / (m (1 + lam)), lam = the largest eigenvalue of
-Delta_h (about 8/h^2 for p = 2), so omega ~ 2.8/(h sqrt(m)) and z = 1.41/sqrt(m) for tau = h/2.
The solver warns before it starts when the growth of this mode over the whole run exceeds 1000.
"""
from math import comb, factorial
import warnings

import numpy as np

from base import TaylorSolver2D
from utils import Laplace2D, fin_diff_matrix_zero_bnd, integral

GROWTH_LIMIT = 1e3      # accepted growth of the fastest grid mode over the whole run


def taylor_stability(nx, ny, h, tau, t_end, beta, m, order):
    """The linear analysis of the module docstring without building the solver: (z, rho, growth) with
    z = tau omega of the fastest grid mode, rho the spectral radius of one Taylor step for it and
    growth = log(rho) * steps, the logarithm of its growth over the run. The condition the solver
    warns about is growth <= log(GROWTH_LIMIT) (rho <= 1 gives growth <= 0)."""
    lx = np.linalg.eigvals(fin_diff_matrix_zero_bnd(nx, order))
    ly = lx if ny == nx else np.linalg.eigvals(fin_diff_matrix_zero_bnd(ny, order))
    lam = float(np.abs(lx[:, None] + ly[None, :]).max()) / h**2
    z = tau * np.sqrt((beta * lam + lam**2) / (m * (1.0 + lam)))
    rho = step_amplification(z, order)
    return z, rho, int(round(t_end / tau)) * np.log(rho)


def step_amplification(z, order):
    """Spectral radius of one Taylor step for u_tt = -omega^2 u, z = tau omega (state u, tau u_t)."""
    def d(k):                                       # u^(k) in terms of (u, tau u_t), times tau^k
        s = (-z * z)**(k // 2)
        return np.array([s, 0.0]) if k % 2 == 0 else np.array([0.0, s])
    M = np.array([sum(d(k) / factorial(k) for k in range(min(order + 1, 6) + 1)),
                  sum(d(k + 1) / factorial(k) for k in range(order + 1))])
    return float(np.abs(np.linalg.eigvals(M)).max())


class TaylorZeroBndSolver(TaylorSolver2D):
    name = "TaylorZeroBnd"

    def __init__(self, x, y, tau, t_end, alpha, beta1=1.0, beta2=1.0, order=4, **kw):
        super().__init__(x, y, tau, t_end, alpha, beta1, beta2, order=order, **kw)
        self.lap = Laplace2D(self.nx, self.ny, self.h, order, boundary="zero")
        z, rho = self.stability()
        steps = int(round(self.t_end / self.tau))
        growth = steps * np.log(rho)
        if growth > np.log(GROWTH_LIMIT):
            warnings.warn(f"Taylor order {order} is explicit: with tau = {self.tau:g}, h = {self.h:g} the fastest "
                          f"grid mode (tau omega = {z:.2f}) grows by {rho:.4f} per step, by 1e{growth / np.log(10):.0f} "
                          f"over {steps} steps; the solution may diverge. Use a smaller tau"
                          + (" (order 4 is stable for tau omega <= 2.65)." if order != 4 else "."),
                          stacklevel=3)

    def stability(self):
        """(z, rho): z = tau omega of the fastest grid mode of the linear equation and the spectral
        radius of one Taylor step for it (rho <= 1: stable)."""
        lam = float(np.abs(self.lap.lam).max())
        z = self.tau * np.sqrt((self.beta * lam + lam**2) / (self.m * (1.0 + lam)))
        return z, step_amplification(z, self.order)

    def derivatives(self, u, ut):
        """[u, u_t, u_tt, ..., u^(p+1)] (Calc_der2d)."""
        ab, bm1, lap = self.alpha * self.beta, self.beta - 1.0, self.lap
        d = [u, ut]
        for m in range(self.order):
            sq = sum(comb(m, k) * d[k] * d[m - k] for k in range(m + 1))
            nl = ab * sq + bm1 * d[m]
            # (I - D)^-1 D nl = (I - D)^-1 nl - nl  (MATLAB uses this form for beta = 1 only; the
            # other branch, the solve applied to DeltaHZeroBnd(nl), is the same up to round-off)
            d.append((lap.solve(nl, 1.0) - nl + lap.apply(d[m])) / self.m)
        return d

    def taylor_step(self, u, ut):
        tau, p = self.tau, self.order
        d = self.derivatives(u, ut)
        new_u = sum(tau**k / factorial(k) * d[k] for k in range(min(p + 1, 6) + 1))
        new_ut = sum(tau**k / factorial(k) * d[k + 1] for k in range(p + 1))
        return new_u, new_ut

    def energy(self):
        """BEEngineTaylorZeroBnd.GetEnergy(vz, vpo) with vz = the previous and vpo = the newest layer:
            integral of m ((-Delta_h)^-1 vt + vt) vt + (beta vz - Delta_h vz) vz + (2 alpha beta/3) vz^3,
        vt = (vpo - vz)/tau, with the quadrature of the order of the scheme."""
        vz, beta = self.u_prev, self.beta
        vt = (self.u - vz) / self.tau
        term = (self.m * (self.lap.solve(vt, 0.0) + vt) * vt + (beta * vz - self.lap.apply(vz)) * vz
                + (2.0 * self.alpha * beta / 3.0) * vz**3)
        return integral(term, self.h, self.order)

    def label(self):
        return f"TaylorZeroBnd O(h^{self.order} + tau^{self.order})"


def taylor_zero_bnd(x, y, tau, t_end, beta1, beta2, alpha, u_t0, dudt_t0, order=4, estep=0,
                    verbose=True, beta_at_utt=True, **unused):
    """BEEngineTaylorZeroBnd(dscrtParams, eqParams, ic).BESolver(). Returns a BE2DResult."""
    return TaylorZeroBndSolver(x, y, tau, t_end, alpha, beta1, beta2, order=order, estep=estep,
                               verbose=verbose, beta_at_utt=beta_at_utt).run(u_t0, dudt_t0)
