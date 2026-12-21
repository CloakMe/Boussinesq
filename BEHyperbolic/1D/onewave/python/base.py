"""Common machinery of the onewave solvers.

BE1DSolver is an abstract base class with the time loop shared by all schemes (template method
`run`): stepping from t_start to t_end, saving every estep-th layer with its mass (and energy, if
the scheme defines one), the divergence check, progress output and timing. Two intermediate base
classes hold what each family of schemes shares:

* TaylorSolver      one-step explicit Taylor series in time; state (u, u_t); a subclass supplies
                    the time derivatives u_tt ... u_ttttt (Taylor v2, Taylor v3).
* ThreeLevelSolver  implicit three-level schemes; state (u^{n-1}, u^n); a subclass supplies the
                    new layer u^{n+1} (conservative v3, Vesi).

Time layer k is at t_start + k tau; the loop makes round((t_end - t_start)/tau) steps.
"""
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
import time

import numpy as np

from utils import default_estep, grid


@dataclass
class BE1DResult:
    x: np.ndarray
    t: np.ndarray                 # saved times
    v: np.ndarray                 # saved layers, shape (len(x), len(t))
    mass: np.ndarray              # mass at the saved times
    u_end: np.ndarray             # solution at the last time
    t_final: float = 0.0          # time of u_end (the saved times need not include it)
    ut_end: np.ndarray = None     # u_t at the last time (Taylor schemes only)
    energy: np.ndarray = None     # discrete energy at the saved times (schemes that define one)
    picard_iterations: list = field(default_factory=list)
    elapsed: float = 0.0
    message: str = ""


class BE1DSolver(ABC):
    """Abstract solver on x = start_x : h : end_x with u = 0 outside.

    Subclasses implement `_initialize(*layers)`, `_step()` and `current`; optionally `mass`,
    `energy`, `label` and `_extra_result`."""

    name = "BE1D"
    diverge_limit = 50.0          # as BE1D_tv2.m: stop when max|u| exceeds it

    def __init__(self, start_x, end_x, h, tau, t_end, alpha, beta1=1.0, beta2=1.0, t_start=0.0,
                 estep=None, verbose=True):
        self.x = grid(start_x, end_x, h)
        self.n = self.x.size
        self.h, self.tau = h, tau
        self.t_start, self.t_end = t_start, t_end
        self.alpha = alpha
        self.beta1, self.beta2 = beta1, beta2
        self.beta = beta1 / beta2
        self.estep = estep or default_estep(tau)
        self.verbose = verbose
        self.iterations = []      # Picard iterations per step (implicit schemes)
        self.k = 0                # index of the layer being computed / last computed

    @property
    def t(self):
        """Time of layer k."""
        return self.t_start + self.k * self.tau

    # --- to be supplied by the subclasses -------------------------------------------------
    @abstractmethod
    def _initialize(self, *layers):
        """Set the state from the initial data; return the index k of the newest layer."""

    @abstractmethod
    def _step(self):
        """Advance the state by one time step."""

    @property
    @abstractmethod
    def current(self):
        """The newest time layer."""

    def mass(self, u):
        return self.h * u.sum()

    def energy(self):
        """Discrete energy of the newest layer(s), or None if the scheme has none."""
        return None

    def label(self):
        return self.name

    def _extra_result(self):
        return {}

    # --- the common time loop ---------------------------------------------------------------
    def run(self, *layers):
        k = self.k = self._initialize(*layers)
        steps = int(round((self.t_end - self.t_start) / self.tau))
        T, V, M, E = [], [], [], []
        msg = f"reached t = {self.t_start + steps * self.tau:g}"
        tic = time.perf_counter()
        while k < steps:
            k += 1
            self.k = k
            self._step()
            u = self.current
            t = self.t_start + k * self.tau
            if k % self.estep == 0:
                T.append(t)
                V.append(u.copy())
                M.append(self.mass(u))
                E.append(self.energy())
            if np.abs(u).max() > self.diverge_limit:
                msg = f"solution diverges at t = {t:g}"
                if self.verbose:
                    print("warning:", msg)
                break
            if self.verbose and abs(k * self.tau - round(k * self.tau)) < 0.5 * self.tau:
                print(f"time = {t:.2f}", end="\r")
        energy = np.array(E) if E and E[0] is not None else None
        res = BE1DResult(x=self.x, t=np.array(T), v=np.array(V).T, mass=np.array(M), u_end=self.current,
                         t_final=self.t_start + k * self.tau, energy=energy,
                         picard_iterations=self.iterations, elapsed=time.perf_counter() - tic,
                         message=msg, **self._extra_result())
        if self.verbose:
            its = self.iterations
            extra = (f", Picard iterations {min(its)}..{max(its)} (mean {np.mean(its):.1f})" if its else "")
            print(f"{self.label()}: {msg}, {res.elapsed:.2f}s{extra}")
        return res


class TaylorSolver(BE1DSolver):
    """One-step Taylor series in time of order tau_order (2 or 4) for u and u_t."""

    tau_order = 4

    @abstractmethod
    def derivatives(self, u, ut):
        """(u_tt, u_ttt, u_tttt, u_ttttt) from (u, u_t)."""

    def _initialize(self, u_t0, dudt_t0):
        self.u = np.asarray(u_t0, float).copy()
        self.ut = np.asarray(dudt_t0, float).copy()
        return 0

    def taylor_step(self, u, ut):
        """(u, u_t) one step later."""
        tau = self.tau
        c4 = 1.0 if self.tau_order == 4 else 0.0
        d2, d3, d4, d5 = self.derivatives(u, ut)
        return (u + tau * ut + tau**2 * d2 / 2 + c4 * (tau**3 * d3 / 6 + tau**4 * d4 / 24),
                ut + tau * d2 + c4 * (tau**2 * d3 / 2 + tau**3 * d4 / 6 + tau**4 * d5 / 24))

    def _step(self):
        self.u, self.ut = self.taylor_step(self.u, self.ut)

    @property
    def current(self):
        return self.u

    def _extra_result(self):
        return {"ut_end": self.ut}


class ThreeLevelSolver(BE1DSolver):
    """Three-level scheme: u^{n+1} from u^{n-1} (self.prev) and u^n (self.cur)."""

    @abstractmethod
    def next_layer(self):
        """u^{n+1} from self.prev = u^{n-1}, self.cur = u^n."""

    def _initialize(self, u_t0, u_t1):
        self.prev = np.asarray(u_t0, float).copy()
        self.cur = np.asarray(u_t1, float).copy()
        return 1

    def _step(self):
        new = self.next_layer()
        self.prev, self.cur = self.cur, new

    @property
    def current(self):
        return self.cur
