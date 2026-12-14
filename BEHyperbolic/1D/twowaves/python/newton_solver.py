"""Newton's method for the stationary (x, t) two-wave problem.

Python version of sol_ch_1d_v6.m. The discrete problem is

    G(U) = U M' + bt L U + btExt L U M' + L L U + theta*al*bt L (U.^2) = 0,

i.e.  bt*Utt - bt*Uxx - btExt*bt*Uxxtt + Uxxxx - theta*al*bt*(U^2)xx = 0,
with L = -d^2/dx^2, M = bt*d^2/dt^2 and even reflection at all four boundaries.
G is the same operator as GetResidual('xte', ..., coefPhiSquare = al*theta).

Boundaries: by default every side uses mirror (even) reflection, as in sol_ch_1d_v6.m.
Every term of G is d^2/dx^2(..) or d^2/dt^2(..), so then the weighted sum w'G(U) is 0
for every U (w = trapezoid weights). One equation is always redundant, so the Jacobian is
singular and the discrete solution is fixed only up to one degree of freedom. The
equation at the far-field node (x_end, t_0) is then replaced by U[-1, 0] = its value in
the initial guess (anchor).

With `fixed_sides`, U is held at the initial guess on those sides (Dirichlet) and no
anchor is needed. For outgoing waves, a mirror at t_end reflects them back, and Newton
can then converge to a different solution with a reflected wave. Fixing
x_start, x_end and t_end (keeping the t_start mirror, du/dt = 0 at the collision
time) is the recommended setup; run_ch_1d.py uses it by default.

Vectorisation is column-major (x fastest), like MATLAB's U(:), so
vec(U M') = kron(M, Ix) u,  vec(L U) = kron(It, L) u,  vec(L U M') = kron(M, L) u.
"""
from dataclasses import dataclass, field
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from fd_operators import even_band_matrix


@dataclass
class NewtonResult:
    U: np.ndarray                 # solution, shape (sx, st)
    P: np.ndarray                 # auxiliary function from F2 = 0
    converged: bool
    iterations: int
    residual_inf: list = field(default_factory=list)   # ||G||_inf, entry 0 = initial guess
    residual_l2: list = field(default_factory=list)    # sqrt(h*tau)*||G||_2
    step_inf: list = field(default_factory=list)       # ||lambda*dU||_inf per iteration
    step_length: list = field(default_factory=list)    # line-search lambda per iteration
    message: str = ""


class BoussinesqNewtonSolver:
    """Builds the operators once; `solve` can then be called for several guesses."""

    SIDES = ("x_start", "x_end", "t_start", "t_end")

    def __init__(self, sx, st, h, tau_t, bt1, bt2, al, bt_ext, d2x, d2t, theta=1.0, fixed_sides=()):
        """fixed_sides: boundary sides (from SIDES) where U is held at the initial guess
        (Dirichlet) instead of the equation being solved there. With no fixed side,
        a single node (x_end, t_0) is fixed to remove the singular direction (see module doc)."""
        self.sx, self.st = sx, st
        self.h, self.tau_t = h, tau_t
        self.bt = bt1 / bt2
        self.bt_ext = bt_ext
        self.gamma = theta * al * self.bt
        self.N = sx * st

        Dxx = even_band_matrix(d2x, sx)
        Dtt = even_band_matrix(d2t, st)
        self.L = (-Dxx).tocsr()
        self.M = (self.bt * Dtt).tocsr()
        Ix = sp.identity(sx, format="csr")
        It = sp.identity(st, format="csr")

        self.KL = sp.kron(It, self.L, format="csr")
        # A = A_base + btExt * A_mixed, so btExt can change without rebuilding (continuation)
        self._A_base = (sp.kron(self.M, Ix) + self.bt * self.KL + sp.kron(It, self.L @ self.L)).tocsr()
        self._A_mixed = sp.kron(self.M, self.L, format="csr")
        self.set_bt_ext(bt_ext)

        # fixed nodes: their equations are replaced by U = U0 there
        mask = np.zeros((sx, st), dtype=bool)
        for side in fixed_sides:
            if side not in self.SIDES:
                raise ValueError(f"unknown side {side!r}, use {self.SIDES}")
            {"x_start": mask[0, :], "x_end": mask[-1, :],
             "t_start": mask[:, 0], "t_end": mask[:, -1]}[side][...] = True
        if not mask.any():
            mask[-1, 0] = True           # anchor at node (x_end, t_0), vec index sx-1
        self.fixed = np.flatnonzero(mask.ravel(order="F"))
        keep = np.ones(self.N)
        keep[self.fixed] = 0.0
        self._drop_row = sp.diags(keep, format="csr")
        self._fixed_rows = sp.diags(1.0 - keep, format="csr")

    def set_bt_ext(self, bt_ext):
        """Change btExt (the u_ttxx coefficient) in place."""
        self.bt_ext = bt_ext
        self.A = (self._A_base + bt_ext * self._A_mixed).tocsr()

    # --- discrete problem -----------------------------------------------------
    def residual_vec(self, u):
        return self.A @ u + self.gamma * (self.KL @ (u * u))

    def jacobian(self, u):
        return (self.A + 2.0 * self.gamma * (self.KL @ sp.diags(u))).tocsc()

    def residual(self, U):
        """G(U) as an (sx, st) array."""
        return self.residual_vec(self._vec(U)).reshape(self.sx, self.st, order="F")

    def auxiliary_P(self, U):
        """P from F2 = 0:  P = btExt*U*M' + L*U + theta*al*bt*U.^2."""
        return self.bt_ext * (self.M @ U.T).T + self.L @ U + self.gamma * U ** 2

    def _vec(self, U):
        return np.asarray(U, dtype=float).ravel(order="F")

    # --- Newton ---------------------------------------------------------------
    def _free_residual(self, u):
        """G with the rows of the fixed nodes zeroed (those rows hold U = U0 instead)."""
        G = self.residual_vec(u)
        G[self.fixed] = 0.0
        return G

    def solve(self, U0, eps=5e-4, max_iter=30, step_tol=1e-12, verbose=True, U_fixed=None):
        """Newton from the starting guess U0.

        The fixed nodes are set to U_fixed (default: U0) and kept there. Stops when
        ||G||_inf < eps on the free nodes, or when a full Newton step is below
        step_tol*max|U| (round-off level for a tolerance that is too strict)."""
        if U0.shape != (self.sx, self.st):
            raise ValueError(f"U0 must have shape {(self.sx, self.st)}, got {U0.shape}")
        log = print if verbose else (lambda *a, **k: None)

        u = self._vec(U0).copy()
        if U_fixed is not None:
            u[self.fixed] = self._vec(U_fixed)[self.fixed]
        u0_norm = np.abs(u).max()
        G = self._free_residual(u)
        res = np.abs(G).max()
        at_roundoff = False
        out = NewtonResult(U=None, P=None, converged=False, iterations=0)
        out.residual_inf.append(res)
        out.residual_l2.append(np.linalg.norm(G) * np.sqrt(self.h * self.tau_t))
        log(f"Newton it  0: ||G||_inf = {res:.4e}")

        it = 0
        while res >= eps and it < max_iter:
            t0 = time.perf_counter()
            J = (self._drop_row @ self.jacobian(u) + self._fixed_rows).tocsc()
            du = spla.spsolve(J, -G)     # G is 0 on fixed rows, so du = 0 there
            du[self.fixed] = 0.0         # exactly, not just to round-off
            t_solve = time.perf_counter() - t0
            if not np.all(np.isfinite(du)):
                out.message = f"singular Jacobian at iteration {it + 1}"
                break
            if np.abs(du).max() < step_tol * max(np.abs(u).max(), 1e-300):
                at_roundoff = True
                out.message = (f"Newton step at round-off level after {it} iterations "
                               f"(eps = {eps:.1e} not reachable)")
                break

            # backtracking line search (Armijo on ||G||_inf)
            lam = 1.0
            while True:
                u_new = u + lam * du
                G_new = self._free_residual(u_new)
                res_new = np.abs(G_new).max()
                if res_new <= (1.0 - 1e-4 * lam) * res or lam < 1.0 / 64:
                    break
                lam /= 2.0
            if not res_new < res:
                out.message = f"stalled at iteration {it + 1}: line search could not decrease ||G||"
                break

            it += 1
            u, G, res = u_new, G_new, res_new
            out.residual_inf.append(res)
            out.residual_l2.append(np.linalg.norm(G) * np.sqrt(self.h * self.tau_t))
            out.step_inf.append(lam * np.abs(du).max())
            out.step_length.append(lam)
            log(f"Newton it {it:2d}: ||G||_inf = {res:.4e}, ||dU||_inf = {out.step_inf[-1]:.4e}, "
                f"lambda = {lam:g}, solve {t_solve:.2f}s")

        out.iterations = it
        out.converged = res < eps or at_roundoff
        if out.converged and np.abs(u).max() < 1e-6 * u0_norm:
            out.converged = False
            out.message = "converged to the trivial solution U = 0"
        if not out.message:
            out.message = (f"converged in {it} iterations" if out.converged
                           else f"not converged after {it} iterations")
        log(f"Newton: {out.message}, ||G||_inf = {res:.4e} (eps = {eps:.1e})")

        out.U = u.reshape(self.sx, self.st, order="F")
        out.P = self.auxiliary_P(out.U)
        return out
