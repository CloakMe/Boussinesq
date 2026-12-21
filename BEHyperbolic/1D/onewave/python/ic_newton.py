"""Initial condition for the onewave solvers from a Newton two-wave solution.

The file is the .npz written by ../../twowaves/python/run_pq.py --save: U(p, q) on the square
p, q in [-L, L], p = x - v t, q = x + v t, a solution of

    bt U_tt - bt U_xx - btExt bt U_xxtt + U_xxxx - gamma (U^2)_xx = 0,   gamma = theta al bt.     (N)

The onewave solvers integrate (X, T, u are their variables)

    (I - d2/dX2) u_TT = d2/dX2 [ beta u - u_XX + alpha beta u^2 ]      Taylor v2, conservative   (B)
              u_TT = d2/dX2 [ beta u - u_XX + alpha beta u^2 ]         Taylor v3, Vesi (beta = 1) (G)

with coefficient 1 at u_XXTT, so (N) is rescaled. With u(X, T) = U(x, t):

    btExt > 0:  x = sqrt(btExt) X,  t = t0 + btExt sqrt(bt) T,  beta = btExt bt,  alpha = theta al   -> (B)
    btExt = 0:  x = X / sqrt(bt),   t = t0 + T / sqrt(bt),      beta = 1,         alpha = theta al   -> (G)

(put the scaling into (N) and divide by bt/btExt^2, resp. bt^2). u_T = (dt/dT) U_t.

Outside the square the solution is taken as the two single waves that the Newton problem has on
its sides, B = S(p + delta sign q) + S(q + delta sign p), S = the soliton of (N) with speed v; U
equals B on the sides, so the two pieces join continuously. This lets x be wider than the square
and t be any time. Inside, U is a quintic spline in (p, q) and U_t = v (U_q - U_p).
"""
import numpy as np
from scipy.interpolate import RectBivariateSpline

# parameters that run_pq.py files written before they were saved do not have (its defaults)
_DEFAULTS = dict(al=3.0, bt1=1.0, bt2=1.0, theta=1.0)


class NewtonTwoWave:
    """Newton two-wave solution as [u, du/dT] on the onewave variables: `ic(X, T)`.

    t0 is the Newton time of T = 0 (default -L/(2v): the waves are at x = -+L/2, well apart,
    moving towards each other; T = `T_mirror` is then the same distance after the collision).
    Attributes: alpha, beta1, beta2 (to be given to the solver), x_scale = dx/dX,
    t_scale = dt/dT, full_bpe (True: equation (B), False: (G)), L, v, bt_ext, delta, t0."""

    def __init__(self, file, t0=None):
        with np.load(file) as f:
            self.p = np.array(f["p"], dtype=float)
            U = np.array(f["U"], dtype=float)
            self.bt_ext, self.v, self.delta = float(f["bt_ext"]), float(f["v"]), float(f["delta"])
            par = {k: float(f[k]) if k in f else d for k, d in _DEFAULTS.items()}
            self.assumed = [k for k in _DEFAULTS if k not in f]
            self.boundary = str(f["boundary"]) if "boundary" in f else "soliton"
        self.file = file
        self.L = self.p[-1]
        self.bt = par["bt1"] / par["bt2"]
        self.gamma = par["theta"] * par["al"] * self.bt
        self._spline = RectBivariateSpline(self.p, self.p, U, kx=5, ky=5, s=0)
        b = self.bt_ext
        if b < 0:
            raise ValueError(f"btExt = {b} < 0 has no counterpart among the onewave equations")
        self.full_bpe = b > 0
        if self.full_bpe:
            self.x_scale, self.t_scale = np.sqrt(b), b * np.sqrt(self.bt)
            self.beta1, self.beta2 = b * par["bt1"], par["bt2"]
        else:
            self.x_scale, self.t_scale = 1.0 / np.sqrt(self.bt), 1.0 / np.sqrt(self.bt)
            self.beta1, self.beta2 = 1.0, 1.0
        self.alpha = par["theta"] * par["al"]
        self.t0 = -self.L / (2.0 * self.v) if t0 is None else float(t0)
        # soliton of (N) with speed v: A sech^2(s xi)
        self._A = -1.5 * self.bt * (1.0 - self.v**2) / self.gamma
        self._s = np.sqrt(self.bt * (1.0 - self.v**2) / (4.0 * (1.0 - b * self.bt * self.v**2)))

    @property
    def T_mirror(self):
        """T at which the Newton time is -t0."""
        return -2.0 * self.t0 / self.t_scale

    def _soliton(self, xi):
        """S(xi) and S'(xi)."""
        S = self._A / np.cosh(self._s * xi) ** 2
        return S, -2.0 * self._s * np.tanh(self._s * xi) * S

    def newton(self, x, t):
        """[U, U_t] of equation (N) at the points x and the time t (Newton variables)."""
        x = np.asarray(x, dtype=float)
        p, q = x - self.v * t, x + self.v * t
        # outside the square: the two single waves of the sides
        Sp, dSp = self._soliton(p + self.delta * np.sign(q))
        Sq, dSq = self._soliton(q + self.delta * np.sign(p))
        U, Ut = Sp + Sq, self.v * (dSq - dSp)
        m = (np.abs(p) <= self.L) & (np.abs(q) <= self.L)
        if m.any():
            U[m] = self._spline.ev(p[m], q[m])
            Ut[m] = self.v * (self._spline.ev(p[m], q[m], dy=1) - self._spline.ev(p[m], q[m], dx=1))
        return U, Ut

    def __call__(self, X, T):
        """[u, du/dT] at the onewave points X and time T."""
        U, Ut = self.newton(self.x_scale * np.asarray(X, dtype=float), self.t0 + self.t_scale * T)
        return U, self.t_scale * Ut

    def describe(self):
        eq = ("full BPE with u_xxtt: Taylor v2, conservative" if self.full_bpe
              else "equation without u_xxtt: Taylor v3, Vesi")
        lines = [f"Newton solution {self.file}: btExt = {self.bt_ext:g}, v = {self.v:.4f}, delta = {self.delta:.4f}, "
                 f"L = {self.L:g}",
                 f"  x = {self.x_scale:.6g} X, t = {self.t0:.6g} + {self.t_scale:.6g} T, u = U; "
                 f"alpha = {self.alpha:g}, beta1 = {self.beta1:g}, beta2 = {self.beta2:g} ({eq})",
                 f"  at T = 0 the waves are at X = -+{abs(self.v * self.t0) / self.x_scale:.2f} (x = -+"
                 f"{abs(self.v * self.t0):.2f}); the Newton square covers T from "
                 f"{(-self.L / self.v - self.t0) / self.t_scale:.2f} to {(self.L / self.v - self.t0) / self.t_scale:.2f}; "
                 f"T = {self.T_mirror:.2f} is the mirror time t = {-self.t0:.4g}"]
        if self.assumed:
            lines.append(f"  the file does not have {', '.join(self.assumed)}: run_pq.py defaults "
                         f"({', '.join(f'{k} = {_DEFAULTS[k]:g}' for k in self.assumed)}) are assumed")
        if self.boundary != "soliton":
            lines.append(f"  warning: boundary = {self.boundary}; outside the square the waves are placed with "
                         f"the file's delta, which that boundary does not fit")
        return "\n".join(lines)
