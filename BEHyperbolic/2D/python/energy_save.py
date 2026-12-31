"""Conservative scheme, O(tau^2 + h^2): port of BEEngineEnergySaveZeroBnd.m (+ BEEngine.GetEnergy).

Equation (u = 0 outside the domain, beta = beta1/beta2; m = beta, or 1 with beta_at_utt=False):
    m (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ].
Three-level implicit scheme with the 3-point second difference (GetVuPicardi):
    m (I - D)(v+ - 2 v + v-)/tau^2    = D [ v - D v + (beta - 1)(v+ + v-)/2
                                            + alpha beta (v+^2 + v+ v- + v-^2)/3 ],     D = Delta_h,
v- = v^{n-1}, v = v^n, v+ = v^{n+1}; solved for v+ by Picard iteration, each iteration one application
of (I - D)^-1 (fast solver, `Laplace2D`). The second layer is u0 + tau u_t0 + tau^2 u_tt/2 with u_tt
from the equation (the MATLAB class sets order = 2, so Calc_der2d returns u_tt only).

Energy. Multiplying the scheme by (-D)^-1 (v+ - v-) shows that it conserves
    E = h^2 sum [ m ((-D)^-1 vt + vt) vt + (beta - 1)(v^2 + v+^2)/2 + (v+ - D v+) v
                  + alpha beta (v^3 + v+^3)/3 ],        vt = (v+ - v)/tau.
This is BEEngine.GetEnergy as it was until 2019 (with m = 1). The present BEEngine.GetEnergy
(sigma = 0) is E - (beta - 1) tau^2 h^2 sum(vt^2)/2: it has beta (v+, v) where E has
(beta - 1)(|v|^2 + |v+|^2)/2 + (v+, v), so for beta != 1 it is not constant to round-off. `energy`
returns E, `energy_matlab` the present MATLAB expression.
"""
import numpy as np

from base import ThreeLevelSolver2D
from utils import Laplace2D, picard


def energy_save_tau_max(h, beta=1.0, m=1.0):
    """Largest stable tau of the scheme (linear analysis). D v - D^2 v is taken at the middle layer
    (explicit), (beta - 1) D v as the mean of the outer layers; a mode with eigenvalue lam of -D obeys
        (1 + b)(v+ + v-) = (2 - a) v,   a = tau^2 lam/m,   b = tau^2 (beta - 1) lam / (2 m (1 + lam)),
    bounded for a - 2 b <= 4:  tau^2 lam (lam + 2 - beta) / (m (1 + lam)) <= 4. With the largest
    lam = 8/h^2 this is about tau <= h sqrt(m/2)."""
    lam = 8.0 / h**2
    if lam + 2.0 - beta <= 0.0:
        return np.inf
    return 2.0 * np.sqrt(m * (1.0 + lam) / (lam * (lam + 2.0 - beta)))


class EnergySaveZeroBndSolver(ThreeLevelSolver2D):
    name = "EnergySave"

    def __init__(self, x, y, tau, t_end, alpha, beta1=1.0, beta2=1.0, picard_tol=1e-13, picard_max=25,
                 **kw):
        kw.pop("order", None)                       # the MATLAB class forces order = 2
        super().__init__(x, y, tau, t_end, alpha, beta1, beta2, order=2, **kw)
        self.picard_tol, self.picard_max = picard_tol, picard_max
        self.lap = Laplace2D(self.nx, self.ny, self.h, 2, boundary="ghost")

    def _second_derivative(self, lin, nl):
        """GetCurrentDer: [ (I - D)^-1 D nl + D lin ] / m."""
        return (self.lap.solve(nl, 1.0) - nl + self.lap.apply(lin)) / self.m

    def _initialize(self, u_t0, dudt_t0):
        """Layers 0 and 1."""
        nl = self.alpha * self.beta * u_t0 * u_t0 + (self.beta - 1.0) * u_t0
        self.prev = u_t0
        self.cur = u_t0 + self.tau * dudt_t0 + 0.5 * self.tau**2 * self._second_derivative(u_t0, nl)
        return 1

    def next_layer(self):
        vmo, vz = self.prev, self.cur
        ab3, bm1h, tau2 = self.alpha * self.beta / 3.0, (self.beta - 1.0) / 2.0, self.tau**2
        base = 2.0 * vz - vmo + tau2 * self.lap.apply(vz) / self.m
        vmo2 = vmo * vmo

        def update(vu):
            nl = ab3 * (vu * vu + vu * vmo + vmo2) + bm1h * (vu + vmo)
            return base + tau2 * (self.lap.solve(nl, 1.0) - nl) / self.m

        vu, cnt = picard(update, vz, self.picard_tol, self.picard_max, f" at t = {self.k * self.tau:g}")
        self.iterations.append(cnt)
        return vu

    def _energy_parts(self):
        v, vp, beta = self.prev, self.cur, self.beta
        vt = (vp - v) / self.tau
        kinetic = self.m * np.sum((self.lap.solve(vt, 0.0) + vt) * vt)
        cross = np.sum((vp - self.lap.apply(vp)) * v)
        cubic = self.alpha * beta / 3.0 * (np.sum(v**3) + np.sum(vp**3))
        return v, vp, vt, kinetic, cross, cubic

    def energy(self):
        """The energy the scheme conserves, between v^n = self.prev and v^{n+1} = self.cur."""
        v, vp, _, kinetic, cross, cubic = self._energy_parts()
        return self.h**2 * (kinetic + (self.beta - 1.0) * (np.sum(v * v) + np.sum(vp * vp)) / 2.0
                            + cross + cubic)

    def energy_matlab(self):
        """BEEngine.GetEnergy(vz, vpo) with sigma = 0 (see the module docstring)."""
        v, vp, _, kinetic, cross, cubic = self._energy_parts()
        return self.h**2 * (kinetic + (self.beta - 1.0) * np.sum(vp * v) + cross + cubic)

    def label(self):
        return "EnergySave O(h^2 + tau^2)"


def energy_save_zero_bnd(x, y, tau, t_end, beta1, beta2, alpha, u_t0, dudt_t0, estep=0,
                         picard_tol=1e-13, picard_max=25, verbose=True, beta_at_utt=True,
                         **unused):
    """BEEngineEnergySaveZeroBnd(dscrtParams, eqParams, ic).BESolver(). Returns a BE2DResult."""
    return EnergySaveZeroBndSolver(x, y, tau, t_end, alpha, beta1, beta2, estep=estep,
                                   picard_tol=picard_tol, picard_max=picard_max,
                                   verbose=verbose, beta_at_utt=beta_at_utt).run(u_t0, dudt_t0)
