"""Newton's method for one steady 2D soliton u = U(x, y - c t) (Python counterpart of the elliptic
solver BEEliptic/Boussinesq2D/sol_ch_v8.m, which reaches the same solution by simple iteration).

Putting u = U(x, y - c t) into  beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ]
gives the stationary equation

    G(U) = Delta [ beta U - Delta U + alpha beta U^2 ] - beta c^2 (I - Delta) U_yy = 0,     i.e.

    beta U_xx + beta (1 - c^2) U_yy - U_xxxx - (2 - beta c^2) U_xxyy - (1 - beta c^2) U_yyyy
        + alpha beta (d2/dx2 + d2/dy2) U^2 = 0.

(For the equation without beta at u_tt the same U moves with speed c sqrt(beta).) It is elliptic for
beta c^2 < 1. sol_ch_v8.m writes it as the system P = beta (1 - c^2) U - (1 - beta c^2) U_yy - U_xx
+ alpha beta U^2, Delta P + beta c^2 U_xx = 0, which is the same equation.

Domain. U is even in x and in y, so the unknowns live on the quarter x in [0, x_end], y in [0, y_end]
(mirror at x = 0 and y = 0, which also removes the two translations). Every term is a Kronecker
product of 1D central difference matrices of d2 and d4 applied directly to U or U^2, never composed.

Far field. U does not decay exponentially: far from the wave the equation is U_xx + (1 - c^2) U_yy = 0
and U ~ mu F,
    F(x, y) = ((1 - c^2) x^2 - y^2) / ((1 - c^2) x^2 + y^2)^2            (GetApproximationForBoundary.m),
a 1/r^2 tail that changes sign. boundary =
* 'asymptotic' (default): U = mu F on the outer `border` rows (as many as the widest stencil reaches,
  so no ghost values are needed), mu an extra unknown with the equation
      sum over the ring of F (U - mu F) = 0,
  the least-squares fit of mu F to U on the ring of free nodes next to those rows
  (FindBoundaryConstants.m; the ring is the outer `fit_fraction` of the quarter).
* 'zero': U = 0 on the outer rows.

Newton: unknowns (U at the free nodes, mu), exact sparse Jacobian, direct solve, backtracking line
search on ||G||_inf. U = 0 is also a solution, so the initial guess matters: `best_fit_guess`.
"""
from dataclasses import dataclass, field
from math import factorial
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ic_2d import u_best_fit


def central_coeff(m, order):
    """Central difference of d^m/dx^m (m = 1..4) of accuracy `order` on a unit grid, narrowest stencil."""
    half = (m + 1) // 2 + order // 2 - 1
    nodes = np.arange(-half, half + 1, dtype=float)
    table = np.array([nodes**p / factorial(p) for p in range(nodes.size)])
    rhs = np.zeros(nodes.size)
    rhs[m] = 1.0
    return np.linalg.solve(table, rhs)


def even_matrix(n, h, m, order):
    """d^m/dx^m on the nodes 0, h, ..., (n-1) h of an even function: mirror about node 0. The stencil is
    cut at the far end (those rows are never used: the outer rows hold boundary values)."""
    band = central_coeff(m, order) / h**m
    s = band.size // 2
    rows, cols, vals = [], [], []
    for i in range(n):
        for k in range(-s, s + 1):
            j = abs(i + k)
            if j <= n - 1:
                rows.append(i); cols.append(j); vals.append(band[k + s])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))


def fd_weights(z, nodes, m):
    """Weights of d^m/dx^m at z on arbitrary nodes (Fornberg 1988)."""
    nodes = np.asarray(nodes, float)
    n = nodes.size
    c = np.zeros((n, m + 1))
    c[0, 0] = 1.0
    c1, c4 = 1.0, nodes[0] - z
    for i in range(1, n):
        mn = min(i, m)
        c2, c5, c4 = 1.0, c4, nodes[i] - z
        for j in range(i):
            c3 = nodes[i] - nodes[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, m]


def stretched_grid(x_end, h, x_uniform, ratio):
    """Nodes from 0: step h up to x_uniform, then every step `ratio` times the one before, until x_end
    is reached or passed (the last node is where that happens). ratio = 1: the uniform grid."""
    x = list(h * np.arange(int(round(min(x_uniform, x_end) / h)) + 1))
    step = h
    while x[-1] < x_end - 1e-9:
        step *= ratio
        x.append(x[-1] + step)
    return np.array(x)


def even_matrix_nodes(x, m, order):
    """d^m/dx^m of an even function on the nodes 0 = x[0] < x[1] < ..., which need not be equidistant:
    mirror about x = 0, the same number of nodes in a stencil as even_matrix (it is that matrix on a
    uniform grid), weights by fd_weights. At the far end the stencil is cut to the nodes there are."""
    x = np.asarray(x, float)
    n = x.size
    s = central_coeff(m, order).size // 2
    full = np.concatenate([-x[:0:-1], x])               # node i is full[n - 1 + i]
    M = sp.lil_matrix((n, n))
    for i in range(n):
        lo, hi = n - 1 + i - s, min(n - 1 + i + s, 2 * n - 2)
        w = fd_weights(x[i], full[lo:hi + 1], m)
        for k, wk in zip(range(lo, hi + 1), w):
            M[i, abs(k - (n - 1))] += wk
    return M.tocsr()


def asymptotic_function(X, Y, c):
    """F = ((1 - c^2) x^2 - y^2) / ((1 - c^2) x^2 + y^2)^2, the far field of the soliton up to a factor."""
    c12 = 1.0 - c * c
    r2 = c12 * X**2 + Y**2
    with np.errstate(divide="ignore", invalid="ignore"):
        F = (c12 * X**2 - Y**2) / r2**2
    return np.where(r2 > 0, F, 0.0)


@dataclass
class SolitonResult:
    U: np.ndarray                 # solution on the quarter, shape (nx, ny), U[ix, iy]
    mu: float                     # far-field constant: U ~ mu F
    converged: bool
    iterations: int
    residual_inf: list = field(default_factory=list)
    message: str = ""


class SolitonNewtonSolver:
    """One steady soliton on the quarter [0, x_end] x [0, y_end] with step h."""

    BOUNDARIES = ("asymptotic", "zero")

    def __init__(self, x_end, y_end, h, c, alpha=-1.0, beta1=3.0, beta2=1.0, order=4, boundary="asymptotic",
                 fit_fraction=0.125, hy=None, x=None):
        """h is the step in x and, unless hy is given, in y. x: the x nodes, from 0, if they are not
        equidistant (stretched_grid); x_end is then not used."""
        if boundary not in self.BOUNDARIES:
            raise ValueError(f"boundary must be one of {self.BOUNDARIES}")
        if order not in (2, 4, 6):
            raise ValueError("order must be 2, 4 or 6")
        self.h, self.c, self.alpha, self.order, self.boundary = h, c, alpha, order, boundary
        self.hy = hy = h if hy is None else hy
        self.beta1, self.beta2 = beta1, beta2
        self.beta = beta = beta1 / beta2
        if not beta * c * c < 1.0:
            raise ValueError(f"no soliton: need beta c^2 < 1 (beta = {beta:g}, c = {c:g})")
        self.x = h * np.arange(int(round(x_end / h)) + 1) if x is None else np.asarray(x, float)
        self.y = hy * np.arange(int(round(y_end / hy)) + 1)
        nx, ny = self.nx, self.ny = self.x.size, self.y.size
        self.X, self.Y = np.meshgrid(self.x, self.y, indexing="ij")
        self.border = border = order // 2 + 1                   # half-width of the d4 stencil
        if min(nx, ny) < 4 * border + 4:
            raise ValueError("grid too small")

        if x is None:
            D2x, D4x = even_matrix(nx, h, 2, order), even_matrix(nx, h, 4, order)
        else:
            D2x, D4x = even_matrix_nodes(self.x, 2, order), even_matrix_nodes(self.x, 4, order)
        D2y, D4y = even_matrix(ny, hy, 2, order), even_matrix(ny, hy, 4, order)
        Ix, Iy = sp.identity(nx, format="csr"), sp.identity(ny, format="csr")
        K = lambda a, b: sp.kron(a, b, format="csr")            # row-major vec: index ix * ny + iy
        bc2 = beta * c * c
        self.L2 = (K(D2x, Iy) + K(Ix, D2y)).tocsr()             # d2/dx2 + d2/dy2
        self.A = (beta * K(D2x, Iy) + beta * (1 - c * c) * K(Ix, D2y) - K(D4x, Iy)
                  - (2 - bc2) * K(D2x, D2y) - (1 - bc2) * K(Ix, D4y)).tocsr()

        ix, iy = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        fixed = (ix >= nx - border) | (iy >= ny - border)
        w = max(int(round(fit_fraction * min(nx, ny))), 1)
        ring = ~fixed & ((ix >= nx - border - w) | (iy >= ny - border - w))
        self.fixed = np.flatnonzero(fixed.ravel())
        self.free = np.flatnonzero(~fixed.ravel())
        self.ring = np.flatnonzero(ring.ravel())
        self.F = asymptotic_function(self.X, self.Y, c).ravel()
        self._ring_in_free = np.searchsorted(self.free, self.ring)
        self._FF = float(self.F[self.ring] @ self.F[self.ring])

    # --- the discrete problem --------------------------------------------------------------
    def residual(self, U):
        """G(U) on the quarter (meaningful at the free nodes only)."""
        u = np.asarray(U, float).ravel()
        return (self.A @ u + self.alpha * self.beta * (self.L2 @ (u * u))).reshape(self.nx, self.ny)

    def fit_mu(self, U):
        """Least-squares mu of U ~ mu F on the ring."""
        return float(self.F[self.ring] @ np.asarray(U, float).ravel()[self.ring]) / self._FF

    def best_fit_guess(self):
        """Christov's best-fit formula (u_ex2d_mat_vc.m) on the quarter grid."""
        with np.errstate(over="ignore"):
            return u_best_fit(self.X, self.Y, self.c, self.beta1)

    def _assemble(self, uf, mu):
        u = np.empty(self.nx * self.ny)
        u[self.free] = uf
        u[self.fixed] = mu * self.F[self.fixed] if self.boundary == "asymptotic" else 0.0
        return u

    def _system(self, uf, mu):
        """(u, R): the full vector and the residual of the unknowns (free nodes, then mu)."""
        u = self._assemble(uf, mu)
        G = (self.A @ u + self.alpha * self.beta * (self.L2 @ (u * u)))[self.free]
        if self.boundary == "asymptotic":
            G = np.append(G, self.F[self.ring] @ u[self.ring] - mu * self._FF)
        return u, G

    def _jacobian(self, u):
        J = (self.A + 2.0 * self.alpha * self.beta * (self.L2 @ sp.diags(u))).tocsr()[self.free, :]
        Jff = J[:, self.free]
        if self.boundary != "asymptotic":
            return Jff.tocsc()
        col = sp.csr_matrix(J[:, self.fixed] @ self.F[self.fixed]).T          # dG/dmu
        row = sp.csr_matrix((self.F[self.ring], (np.zeros(self.ring.size, int), self._ring_in_free)),
                            shape=(1, self.free.size))
        return sp.bmat([[Jff, col], [row, sp.csr_matrix([[-self._FF]])]], format="csc")

    # --- Newton ------------------------------------------------------------------------------
    def solve(self, U0=None, eps=1e-10, max_iter=30, verbose=True):
        """Newton from U0 (default: the best-fit formula). Returns a SolitonResult."""
        log = print if verbose else (lambda *a, **k: None)
        U0 = self.best_fit_guess() if U0 is None else np.asarray(U0, float)
        if U0.shape != (self.nx, self.ny):
            raise ValueError(f"U0 must have shape {(self.nx, self.ny)}, got {U0.shape}")
        asym = self.boundary == "asymptotic"
        uf = U0.ravel()[self.free].copy()
        mu = self.fit_mu(U0) if asym else 0.0
        amp0 = np.abs(uf).max()
        u, G = self._system(uf, mu)
        res = np.abs(G).max()
        out = SolitonResult(U=None, mu=mu, converged=False, iterations=0, residual_inf=[res])
        log(f"Newton it  0: ||G||_inf = {res:.4e}, mu = {mu:.6f}")
        it = 0
        while res >= eps and it < max_iter:
            t0 = time.perf_counter()
            dz = spla.spsolve(self._jacobian(u), -G)
            t_solve = time.perf_counter() - t0
            if not np.all(np.isfinite(dz)):
                out.message = f"singular Jacobian at iteration {it + 1}"
                break
            duf, dmu = (dz[:-1], dz[-1]) if asym else (dz, 0.0)
            lam = 1.0
            while True:                     # backtracking line search on ||G||_inf
                u_new, G_new = self._system(uf + lam * duf, mu + lam * dmu)
                res_new = np.abs(G_new).max()
                if res_new <= (1.0 - 1e-4 * lam) * res or lam < 1.0 / 64:
                    break
                lam /= 2.0
            if not res_new < res:
                out.message = f"stalled at iteration {it + 1}: line search could not decrease ||G||"
                break
            it += 1
            uf, mu, u, G, res = uf + lam * duf, mu + lam * dmu, u_new, G_new, res_new
            out.residual_inf.append(res)
            log(f"Newton it {it:2d}: ||G||_inf = {res:.4e}, ||dU||_inf = {lam * np.abs(duf).max():.4e}, "
                f"mu = {mu:.6f}, lambda = {lam:g}, solve {t_solve:.2f}s")
        out.iterations, out.mu = it, mu
        out.converged = bool(res < eps)
        if out.converged and np.abs(uf).max() < 1e-6 * amp0:
            out.converged, out.message = False, "converged to the trivial solution U = 0"
        if not out.message:
            out.message = (f"converged in {it} iterations" if out.converged
                           else f"not converged after {it} iterations")
        log(f"Newton: {out.message}, ||G||_inf = {res:.4e} (eps = {eps:.1e})")
        out.U = u.reshape(self.nx, self.ny)
        return out

    # --- the soliton on the whole plane grid -------------------------------------------------
    def full(self, U):
        """(x, y, U) on [-x_end, x_end] x [-y_end, y_end] by reflection (transf2qD.m)."""
        U = np.asarray(U, float)
        Ux = np.concatenate([U[:0:-1], U], axis=0)
        return (np.concatenate([-self.x[:0:-1], self.x]), np.concatenate([-self.y[:0:-1], self.y]),
                np.concatenate([Ux[:, :0:-1], Ux], axis=1))

    def y_derivative(self, U, mu=0.0):
        """dU/dy on the quarter (odd in y), central differences of the order of the solver; beyond
        y_end the values mu F are used (GetBigSolution.m). u_t = -c dU/dy for the wave moving along +y."""
        band = central_coeff(1, self.order) / self.hy
        s = band.size // 2
        ext_y = self.y[-1] + self.hy * np.arange(1, s + 1)
        Xe, Ye = np.meshgrid(self.x, ext_y, indexing="ij")
        W = np.concatenate([U[:, s:0:-1], U, mu * asymptotic_function(Xe, Ye, self.c)], axis=1)
        return sum(band[k] * W[:, k:k + self.ny] for k in range(2 * s + 1))

    def initial_condition(self, result):
        """(x, y, u, u_t) on the whole grid for the time-stepping solvers: the soliton at t = 0 moving
        along +y with speed c in the equation with beta at u_tt (multiply u_t by sqrt(beta) for the
        equation without it)."""
        x, y, U = self.full(result.U)
        Uy = self.y_derivative(result.U, result.mu)
        Uy = np.concatenate([Uy[:0:-1], Uy], axis=0)                 # even in x
        Uy = np.concatenate([-Uy[:, :0:-1], Uy], axis=1)             # odd in y
        return x, y, U, -self.c * Uy


def solve_soliton(x_end, y_end, h, c, alpha=-1.0, beta1=3.0, beta2=1.0, order=4, boundary="asymptotic",
                  eps=1e-10, verbose=True, c_start=None, dc=None, min_dc=1e-4, hy=None, x=None):
    """The soliton of speed c: Newton from the best-fit formula and, if that fails (it does close to
    beta c^2 = 1, where the formula is poor), continuation in c: from c_start (default
    0.5/sqrt(beta), where the formula is a good guess) in steps dc (default a tenth of the way),
    each solve starting from the previous soliton; a failed step is halved, an easy one (<= 4
    iterations) lengthened by 1.5. Returns (solver, SolitonResult)."""
    log = print if verbose else (lambda *a, **k: None)
    make = lambda cc: SolitonNewtonSolver(x_end, y_end, h, cc, alpha, beta1, beta2, order, boundary, hy=hy, x=x)
    # Newton can also converge to another solution (a small one that is not the soliton): a result
    # is taken only if its peak is the maximum and within a factor 2 of the peak it started from
    def same_wave(r, peak0):
        return bool(r.converged and r.U[0, 0] >= r.U.max() - 1e-12 and 0.5 * peak0 < r.U[0, 0] < 2.0 * peak0)
    solver = make(c)
    res = solver.solve(eps=eps, verbose=verbose)
    if same_wave(res, solver.best_fit_guess()[0, 0]):
        return solver, res
    if res.converged:
        res.message = f"converged to another solution (peak {res.U[0, 0]:.4g})"
    beta = beta1 / beta2
    c0 = 0.5 / np.sqrt(beta) if c_start is None else c_start
    if not 0 <= c0 < c:
        raise RuntimeError(f"Newton failed ({res.message}) and there is no smaller speed to continue from")
    log(f"Newton from the best-fit formula failed ({res.message}): continuation in c from {c0:g}")
    first = make(c0)
    cur = first.solve(eps=eps, verbose=False)
    if not same_wave(cur, first.best_fit_guess()[0, 0]):
        raise RuntimeError(f"continuation: no soliton at the starting speed c = {c0:g} ({cur.message})")
    step = (c - c0) / 10.0 if dc is None else dc
    c_now = c0
    while c_now < c:
        c_next = min(c_now + step, c)
        if c - c_next < 1e-12:
            c_next = c
        solver = make(c_next)
        res = solver.solve(cur.U, eps=eps, verbose=False)
        if res.converged and not same_wave(res, cur.U[0, 0]):
            res.converged, res.message = False, f"converged to another solution (peak {res.U[0, 0]:.4g})"
        if res.converged:
            log(f"  c = {c_next:.6f}: {res.iterations} iterations, peak {res.U[0, 0]:.6f}, mu {res.mu:.6f}")
            c_now, cur = c_next, res
            if res.iterations <= 4:
                step *= 1.5
        else:
            step /= 2.0
            log(f"  c = {c_next:.6f}: {res.message}; step -> {step:.3g}")
            if step < min_dc:
                res.message = f"continuation in c stopped at c = {c_now:g}: {res.message}"
                return solver, res
    return solver, res
