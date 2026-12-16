"""Time-stepping check of the two-soliton collision (Fourier pseudospectral + RK4).

The same equation as the Newton solvers, written as an evolution equation:

    (1 - btExt d2/dx2) Utt = d2/dx2 [ U - Uxx/bt + (gamma/bt) U^2 ],   gamma = theta*al*bt,

in Fourier space, with  w^2(k) = k^2 (1 + k^2/bt) / (1 + btExt k^2):

    U^'' = -w^2 U^ - (gamma/bt) k^2 FFT(U^2) / (1 + btExt k^2).

Periodic domain [-X, X); near the ends a damping layer (U_t multiplied by exp(-sigma dt)
each step) absorbs fast radiation before it wraps around.

Starting state: t = 0 is the moment of the collision, U(x, 0) is taken from the pq solution
on its diagonal p = q = x, and U_t(x, 0) = 0 (the solution is even in t). After the waves
have separated, a BPE soliton (speed and centre free) is fitted to each wave; what is left
is radiation, plus any change of the waves.
"""
import numpy as np
from scipy.optimize import least_squares

from pq_solver import bpe_soliton


class BPETimeStepper:
    def __init__(self, X, N, bt, bt_ext, gamma, sponge=50.0, sigma=1.0):
        self.x = -X + 2 * X * np.arange(N) / N
        self.k = 2 * np.pi * np.fft.rfftfreq(N, d=2 * X / N)
        k2 = self.k**2
        self.den = 1.0 + bt_ext * k2
        self.w2 = k2 * (1.0 + k2 / bt) / self.den
        self.cnl = -(gamma / bt) * k2 / self.den
        if sponge > 0:
            d = np.clip((np.abs(self.x) - (X - sponge)) / sponge, 0.0, None)
            self.sigma = sigma * d**2
        else:                                       # no damping layer
            self.sigma = np.zeros(N)
        self.N = N

    def _rhs(self, Uh, Vh):
        U = np.fft.irfft(Uh, self.N)
        return Vh, -self.w2 * Uh + self.cnl * np.fft.rfft(U * U)

    def run(self, U0, V0, T, dt, snapshots=()):
        """RK4 from (U0, V0) at t = 0 to T; returns {t: U} at the requested snapshot times."""
        Uh, Vh = np.fft.rfft(U0), np.fft.rfft(V0)
        damp = np.exp(-self.sigma * dt)
        steps = int(round(T / dt))
        want = {int(round(ts / dt)): ts for ts in snapshots}
        out = {}
        for n in range(1, steps + 1):
            a1, b1 = self._rhs(Uh, Vh)
            a2, b2 = self._rhs(Uh + 0.5 * dt * a1, Vh + 0.5 * dt * b1)
            a3, b3 = self._rhs(Uh + 0.5 * dt * a2, Vh + 0.5 * dt * b2)
            a4, b4 = self._rhs(Uh + dt * a3, Vh + dt * b3)
            Uh = Uh + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            Vh = Vh + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            if self.sigma.any():
                Vh = np.fft.rfft(np.fft.irfft(Vh, self.N) * damp)
            if n in want:
                out[want[n]] = np.fft.irfft(Uh, self.N)
        return out


def fit_soliton(x, U, c0, bt, bt_ext, gamma, window=30.0):
    """Least-squares fit of S_v'(x - c) (BPE soliton of speed v') to U on |x - c0| < window.
    Returns (v', c, max misfit in the window)."""
    m = np.abs(x - c0) < window

    def r(par):
        return bpe_soliton(x[m] - par[1], par[0], bt, bt_ext, gamma) - U[m]

    v_guess = np.sqrt(max(1.0 - 2.0 * gamma * abs(U[m].min()) / (3.0 * bt), 1e-6))
    sol = least_squares(r, [v_guess, c0], bounds=([0.0, c0 - window / 2], [0.999999, c0 + window / 2]),
                        xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return sol.x[0], sol.x[1], np.abs(r(sol.x)).max()
