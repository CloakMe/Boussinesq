"""Vesi, O(tau^2 + h^2): port of BE1D_vesi.m + SIT_v4_vesi.m + vesi_create_matrix.m + vesi_deltah.m.

Equation WITHOUT u_xxtt and without beta (the "good" Boussinesq equation):
    u_tt = u_xx - u_xxxx + alpha (u^2)_xx.
Three-level implicit scheme
    (U - 2 u1 + u0)/tau^2 = (D - D^2)(sigma U + (1 - 2 sigma) u1 + sigma u0) + alpha D (u0^2 + u0 U + U^2)/3,
solved by Picard iteration (picard=False: alpha D u1^2, no iteration). The left-side matrix is
pentadiagonal with the same diagonal in every row (vesi_create_matrix.m); the right-side differences
are zero in the first and last rows (vesi_deltah.m). Started from two layers, t_start and t_start + tau.

Differences from MATLAB: BE1D_vesi.m makes (T - T0)/tau steps after the two starting layers, so its
last layer is at T + tau; here it stops at t_end. Its energy uses v_t = (v^{n+1} - v^{n-1})/(2 tau);
here (v^{n+1} - v^n)/tau.
"""
import numpy as np
import scipy.sparse as sp

from base import ThreeLevelSolver
from utils import delta2, delta2_zero_ends, factorize, picard


def vesi_matrix(n, sigma, h, tau):
    """vesi_create_matrix.m: pentadiagonal [a, -4a-b, c, -4a-b, a] with c on the whole diagonal,
    a = sigma tau^2/h^4, b = sigma tau^2/h^2, c = 1 + 2b + 6a."""
    a = sigma * tau**2 / h**4
    b = sigma * tau**2 / h**2
    c = 1 + 2 * b + 6 * a
    return sp.diags([a * np.ones(n - 2), (-4 * a - b) * np.ones(n - 1), c * np.ones(n),
                     (-4 * a - b) * np.ones(n - 1), a * np.ones(n - 2)], [-2, -1, 0, 1, 2], format="csc")


class VesiSolver(ThreeLevelSolver):
    name = "vesi"

    def __init__(self, *args, sigma=0.75, picard=True, picard_tol=1e-13, picard_max=25, **kw):
        super().__init__(*args, **kw)
        self.sigma, self.use_picard = sigma, picard
        self.picard_tol, self.picard_max = picard_tol, picard_max
        n, h = self.n, self.h
        self.Dz = delta2_zero_ends(n, h)
        self.D2z = (self.Dz @ self.Dz).tocsr()
        self.solveA = factorize(vesi_matrix(n, sigma, h, self.tau))
        self.solveK = factorize(-delta2(n) / h**2)
        self.Dk = delta2(n) / h**2                              # for the energy

    def next_layer(self):
        u0, u1, Dz, D2z = self.prev, self.cur, self.Dz, self.D2z
        tau, alpha = self.tau, self.alpha
        s2 = self.sigma * tau**2
        lin = (2 * u1 - u0 - 2 * s2 * (Dz @ u1) + s2 * (Dz @ u0) + 2 * s2 * (D2z @ u1) - s2 * (D2z @ u0)
               + tau**2 * (Dz @ u1 - D2z @ u1))
        if not self.use_picard:
            return self.solveA(lin + tau**2 * alpha * (Dz @ (u1 * u1)))
        update = lambda U: self.solveA(lin + tau**2 * alpha * (Dz @ ((u0**2 + u0 * U + U**2) / 3.0)))
        U, cnt = picard(update, u1, self.picard_tol, self.picard_max, f" at t = {self.t:g}")
        self.iterations.append(cnt)
        return U

    def mass(self, u):
        """Trapezoid, as in BE1D_vesi.m."""
        return self.h * (u[0] + u[-1]) / 2 + self.h * u[1:-1].sum()

    def energy(self):
        """Discrete energy between v^n = self.prev and v^{n+1} = self.cur (the formula in BE1D_vesi.m,
        with vt = (v^{n+1} - v^n)/tau):
            E = 1/2 h [ (K^-1 vt, vt) + tau^2 (sigma - 1/4) ((I + K) vt, vt) + ((I + K) s, s)/4
                        + alpha sum(v^n^3 + v^{n+1}^3)/3 ],   K = -Delta/h^2 (Dirichlet), s = v^n + v^{n+1}."""
        v_lo, v_hi, tau, sigma = self.prev, self.cur, self.tau, self.sigma
        vt = (v_hi - v_lo) / tau
        s = v_lo + v_hi
        K = lambda w: -(self.Dk @ w)
        lin = self.solveK(vt) @ vt + tau**2 * (sigma - 0.25) * (vt + K(vt)) @ vt + (s + K(s)) @ s / 4.0
        return 0.5 * self.h * (lin + self.alpha * (np.sum(v_lo**3) + np.sum(v_hi**3)) / 3.0)


def vesi(start_x, end_x, h, tau, sigma, t_end, alpha, u_t0, u_t1, t_start=0.0, picard=True,
         estep=None, picard_tol=1e-13, picard_max=25, verbose=True, **unused):
    """BE1D_vesi.m: layers u_t0 at t_start and u_t1 at t_start + tau, integrated to t_end (absolute
    time). beta1, beta2 are not used (as in MATLAB). Returns a BE1DResult."""
    return VesiSolver(start_x, end_x, h, tau, t_end, alpha, t_start=t_start, estep=estep,
                      verbose=verbose, sigma=sigma, picard=picard, picard_tol=picard_tol,
                      picard_max=picard_max).run(u_t0, u_t1)
