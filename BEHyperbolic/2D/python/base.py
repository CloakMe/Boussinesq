"""Common machinery of the 2D solvers (the counterpart of BEEngine.m and of the BESolver loops).

BE2DSolver is an abstract base class with the time loop shared by the schemes (`run`): stepping from
0 to t_end, recording max|u|, the energy and the mass at every step, keeping every estep-th layer,
the divergence check, progress output and timing. Two intermediate classes hold what each family
shares:

* TaylorSolver2D      one-step explicit Taylor series in time; state (u, u_t); a subclass supplies
                      the time derivatives.
* ThreeLevelSolver2D  implicit three-level schemes; state (u^{n-1}, u^n); a subclass supplies u^{n+1}.

Equation (BEEngine*.m), u = 0 outside the domain, beta = beta1/beta2:
    m (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ],
m = beta (beta_at_utt=True, the default: the MATLAB engines since the commit of 2019-06-06) or m = 1
(beta_at_utt=False: the engines before it, and the equation of the 1D Python solvers). The two differ
by the time scale only: u(x, y, t) solves the first iff u(x, y, t sqrt(beta)) solves the second.
Arrays are indexed [ix, iy]. Time layer k is at k tau; the loop makes round(t_end/tau) steps.
"""
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
import time

import numpy as np

from utils import integral


@dataclass
class BE2DResult:
    x: np.ndarray
    y: np.ndarray
    t: np.ndarray                 # times of the layers 1, 2, ... (one per step)
    max_v: np.ndarray             # max|u| of these layers
    energy: np.ndarray            # discrete energy at these layers
    mass: np.ndarray              # integral of u at these layers
    u_end: np.ndarray             # solution at the last time
    t_final: float = 0.0
    ut_end: np.ndarray = None     # u_t at the last time (Taylor), or its difference (three-level)
    t_saved: np.ndarray = None    # times of the kept layers (every estep-th; with layer 0)
    layers: list = field(default_factory=list)      # the kept layers
    picard_iterations: list = field(default_factory=list)
    elapsed: float = 0.0
    message: str = ""


class BE2DSolver(ABC):
    """Abstract solver on the grid x, y (uniform, the same step h in both directions)."""

    name = "BE2D"
    diverge_limit = 1e6           # MATLAB stops on NaN only; here also when max|u| exceeds this

    def __init__(self, x, y, tau, t_end, alpha, beta1=1.0, beta2=1.0, order=2, estep=0, verbose=True,
                 beta_at_utt=True):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.nx, self.ny = self.x.size, self.y.size
        self.h = float(self.x[1] - self.x[0])
        if abs((self.y[1] - self.y[0]) - self.h) > 1e-12 * max(1.0, abs(self.h)):
            raise ValueError("the engines take the same step in x and y")
        self.tau, self.t_end = tau, t_end
        self.alpha, self.beta1, self.beta2 = alpha, beta1, beta2
        self.beta = beta1 / beta2
        # coefficient of (I - Delta) u_tt: beta (the engines since 2019) or 1 (before, and the 1D code)
        self.beta_at_utt = beta_at_utt
        self.m = self.beta if beta_at_utt else 1.0
        self.order = order
        self.estep = estep        # keep every estep-th layer in memory (0: none)
        self.verbose = verbose
        self.iterations = []
        self.k = 0

    # --- to be supplied by the subclasses -------------------------------------------------
    @abstractmethod
    def _initialize(self, u_t0, dudt_t0):
        """Set the state from the initial data; return the index k of the newest layer."""

    @abstractmethod
    def _step(self):
        """Advance the state by one time step."""

    @property
    @abstractmethod
    def current(self):
        """The newest time layer."""

    @abstractmethod
    def energy(self):
        """Discrete energy from the two newest layers."""

    def mass(self, u):
        """BEEngine.GetIntegralOf: quadrature of the order of the scheme."""
        return integral(u, self.h, self.order)

    def label(self):
        return self.name

    def _extra_result(self):
        return {}

    def _check_shape(self, a):
        a = np.asarray(a, float)
        if a.shape != (self.nx, self.ny):
            raise ValueError(f"initial data of shape {a.shape}, grid {(self.nx, self.ny)}")
        return a.copy()

    # --- the common time loop ---------------------------------------------------------------
    def run(self, u_t0, dudt_t0):
        steps = int(round(self.t_end / self.tau))
        u_t0 = self._check_shape(u_t0)
        T, MX, EN, II = [], [], [], []
        TS, LAYERS = [], []
        if self.estep:
            TS.append(0.0)
            LAYERS.append(u_t0.copy())
        tic = time.perf_counter()
        k = self.k = self._initialize(u_t0, self._check_shape(dudt_t0))
        msg = f"reached t = {steps * self.tau:g}"

        def record():
            u = self.current
            T.append(self.k * self.tau)
            MX.append(np.abs(u).max())
            EN.append(self.energy())
            II.append(self.mass(u))
            if self.estep and self.k % self.estep == 0:
                TS.append(self.k * self.tau)
                LAYERS.append(u.copy())
            return MX[-1]

        if k == 1:                # a three-level scheme: layer 1 was built by _initialize
            record()
        while k < steps:
            k += 1
            self.k = k
            self._step()
            mx = record()
            if not np.isfinite(mx) or mx > self.diverge_limit:
                msg = f"solution diverges at t = {k * self.tau:g}"
                if self.verbose:
                    print("warning:", msg)
                break
            if self.verbose and abs(k * self.tau - round(k * self.tau)) < 0.5 * self.tau:
                print(f"time = {k * self.tau:.2f}", end="\r", flush=True)
        res = BE2DResult(x=self.x, y=self.y, t=np.array(T), max_v=np.array(MX), energy=np.array(EN),
                         mass=np.array(II), u_end=self.current, t_final=k * self.tau,
                         t_saved=np.array(TS), layers=LAYERS, picard_iterations=self.iterations,
                         elapsed=time.perf_counter() - tic, message=msg, **self._extra_result())
        if self.verbose:
            its = self.iterations
            extra = (f", Picard iterations {min(its)}..{max(its)} (mean {np.mean(its):.1f})" if its else "")
            print(f"{self.label()}: {msg}, {res.elapsed:.2f}s{extra}")
        return res


class TaylorSolver2D(BE2DSolver):
    """One-step Taylor series in time for u and u_t."""

    @abstractmethod
    def derivatives(self, u, ut):
        """[u, u_t, u_tt, ...]: the time derivatives the step needs."""

    def _initialize(self, u_t0, dudt_t0):
        self.u, self.ut = u_t0, dudt_t0
        self.u_prev = self.u
        return 0

    @abstractmethod
    def taylor_step(self, u, ut):
        """(u, u_t) one step later."""

    def _step(self):
        self.u_prev = self.u
        self.u, self.ut = self.taylor_step(self.u, self.ut)

    @property
    def current(self):
        return self.u

    def _extra_result(self):
        return {"ut_end": self.ut}


class ThreeLevelSolver2D(BE2DSolver):
    """Three-level scheme: u^{n+1} from u^{n-1} (self.prev) and u^n (self.cur)."""

    @abstractmethod
    def next_layer(self):
        """u^{n+1} from self.prev = u^{n-1}, self.cur = u^n."""

    def _step(self):
        new = self.next_layer()
        self.prev, self.cur = self.cur, new

    @property
    def current(self):
        return self.cur

    def _extra_result(self):
        return {"ut_end": (self.cur - self.prev) / self.tau}
