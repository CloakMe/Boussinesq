"""Newton's method for two 2D solitons colliding head-on, in the characteristic coordinates
p = y - c t, q = y + c t (the 2D counterpart of 1D/twowaves/python/pq_solver.py).

Equation:  beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ],  Delta = d2/dx2 + d2/dy2.
With u = U(x, p, q):   d/dy = Dp + Dq,   d/dt = c (Dq - Dp),   so

    G(U) = (X2 + Y2) [ beta U - (X2 + Y2) U + alpha beta U^2 ] - beta c^2 (I - X2 - Y2) T2 U = 0,

    X2 = d2/dx2,   Y2 = (Dp + Dq)^2,   T2 = (Dq - Dp)^2,   Y2 T2 = (Dq^2 - Dp^2)^2.

The wave moving along +y depends on (x, p) only, the one moving along -y on (x, q) only; for
U = U(x, p) the equation is the single-soliton equation of soliton_newton.py. The unknown is a
function of three variables on the box x in [0, x_end], p, q in [-L, L]: the whole collision,
t from -L/c to L/c, as one boundary-value problem with no time stepping.

Symmetries (one unknown per orbit): even in x (the box is the half x >= 0, mirror at x = 0); with
symmetry='xt' also even in t, U(x, p, q) = U(x, q, p), and in y, U(x, p, q) = U(x, -q, -p); 'y'
keeps only the latter, 'none' neither.

Boundary 'soliton': on the outer `border` rows of every side (as deep as the widest stencil, so
no ghost values are used) U is prescribed as two solitons that do not interact,
    B = S(x, p + delta sign q) + S(x, q + delta sign p),
S the single soliton (SolitonProfile, from soliton_newton.py on the same x grid and with the step
of p as its y step), 2 delta the phase shift of the collision (0 unless set).
Unlike in 1D, S has a 1/r^2 tail, so on a side the other wave is small but not gone: at q = L its
value is about mu/L^2. That limits the accuracy of this boundary data at a given L.
This problem is even in t, and its solution is NOT the collision: the collision is far from elastic
(for beta = 1, c = 0.9 the outgoing waves are 5 % higher, slower, and 0.1 away from any shifted pair
of the incoming solitons), so the data on the future sides are wrong. Use 'causal'.

Boundary 'causal': B (with delta = 0) only on the two past sides q = -L and p = +L (t <= 0 there)
and on x = x_end; the future sides q = +L and p = -L are free, so the outgoing waves are found by
the solve and need not be the incoming solitons. Not even in t: symmetry 'y' or 'none'. The stencils
at a future side reach `border` nodes beyond it; there
    U(x, p, L + d) = U(x, p, L) + S(x, L + d) - S(x, L)
(and the same beyond p = -L): the wave that leaves through the side does not change along the normal
(it is steady in its own frame), the other one has its soliton tail. A wave that leaves with another
speed, or radiation, does not fit this and is partly reflected.

Discretisation: every term is a Kronecker product Dx_a (x) Dp_b (x) Dq_d of 1D central difference
matrices of order `order` (2 or 4), applied directly to U or U^2. U has shape (nx, n, n), U[ix, ip, iq].
Newton: exact sparse Jacobian on the reduced unknowns, sparse direct solve (SuperLU), backtracking
line search on ||G||_inf. The direct solve is what limits the grid: see the README for measured sizes.
"""
from dataclasses import dataclass, field
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.interpolate import CubicSpline

from soliton_newton import (SolitonNewtonSolver, asymptotic_function, central_coeff, even_matrix,
                            even_matrix_nodes, solve_soliton)


def line_matrix(n, h, m, order):
    """d^m/dp^m, central, on n nodes; the stencil is cut at both ends (those rows belong to the
    prescribed border and are never used)."""
    band = central_coeff(m, order) / h**m
    s = band.size // 2
    return sp.diags([band[k + s] * np.ones(n - abs(k)) for k in range(-s, s + 1)], list(range(-s, s + 1)),
                    format="csr")


class SolitonProfile:
    """The single soliton S(x_i, xi) at the x nodes of its solver and any xi: cubic spline in xi of
    the Newton solution (even in xi), and mu F beyond its y_end."""

    def __init__(self, solver, result):
        self.solver, self.mu, self.c = solver, result.mu, solver.c
        self.x, self.y_end = solver.x, solver.y[-1]
        self.U = result.U
        self._spline = CubicSpline(solver.y, result.U, axis=1)

    def __call__(self, xi):
        """S(x_i, xi) for xi of any shape: array of shape (nx,) + xi.shape."""
        xi = np.abs(np.asarray(xi, float))
        inside = xi <= self.y_end
        out = self._spline(np.where(inside, xi, self.y_end))             # (nx,) + xi.shape
        if not inside.all():
            X = self.x.reshape((-1,) + (1,) * xi.ndim)
            far = self.mu * asymptotic_function(X, xi[None], self.c)
            out = np.where(inside[None], out, far)
        return out


@dataclass
class PQ2DResult:
    U: np.ndarray                 # solution, shape (nx, n, n): U[ix, ip, iq]
    converged: bool
    iterations: int
    residual_inf: list = field(default_factory=list)
    step_inf: list = field(default_factory=list)
    solve_time: list = field(default_factory=list)
    message: str = ""


class BoussinesqPQ2DSolver:
    """Two-soliton problem on x in [0, x_end] (step hx), p, q in [-L, L] (step h)."""

    SYMMETRIES = ("xt", "y", "none")
    BOUNDARIES = ("soliton", "causal")

    def __init__(self, x_end, hx, L, h, c, alpha=-1.0, beta1=3.0, beta2=1.0, order=4, symmetry=None,
                 delta=0.0, profile=None, verbose=True, boundary="soliton", x=None):
        """profile: a SolitonProfile on the same x grid (default: computed here by solve_soliton, with
        y step h and y_end = L + 4). x: the x nodes, from 0, if they are not equidistant
        (soliton_newton.stretched_grid); x_end and hx are then not used. symmetry: default 'xt' for boundary='soliton', 'y' for 'causal'."""
        if order not in (2, 4):
            raise ValueError("order must be 2 or 4")
        if boundary not in self.BOUNDARIES:
            raise ValueError(f"boundary must be one of {self.BOUNDARIES}")
        if symmetry is None:
            symmetry = "xt" if boundary == "soliton" else "y"
        if symmetry not in self.SYMMETRIES:
            raise ValueError(f"symmetry must be one of {self.SYMMETRIES}")
        if boundary == "causal" and symmetry == "xt":
            raise ValueError("boundary='causal' is not even in t: symmetry must be 'y' or 'none'")
        if boundary == "causal" and delta:
            raise ValueError("boundary='causal' takes no phase shift (delta)")
        self.boundary = boundary
        self.hx, self.h, self.c, self.alpha, self.order, self.symmetry = hx, h, c, alpha, order, symmetry
        self.beta1, self.beta2 = beta1, beta2
        self.beta = beta = beta1 / beta2
        self.x = hx * np.arange(int(round(x_end / hx)) + 1) if x is None else np.asarray(x, float)
        n = self.n = 2 * int(round(L / h)) + 1
        self.p = (np.arange(n) - (n - 1) // 2) * h              # = q
        nx = self.nx = self.x.size
        self.border = border = order // 2 + 1
        if min(nx, n // 2) < 3 * border:
            raise ValueError("grid too small")
        if profile is None:
            sol, res = solve_soliton(x_end, self.L + 4.0, hx, c, alpha, beta1, beta2, order, hy=h, verbose=False, x=x)
            if not res.converged:
                raise RuntimeError(f"no single soliton for the sides: {res.message}")
            profile = SolitonProfile(sol, res)
        if profile.x.size != nx or abs(profile.x[-1] - self.x[-1]) > 1e-12:
            raise ValueError("the soliton profile must be on the same x grid")
        self.profile = profile

        # --- operators -----------------------------------------------------------------------
        if x is None:
            Dx = {2: even_matrix(nx, hx, 2, order), 4: even_matrix(nx, hx, 4, order)}
        else:
            Dx = {2: even_matrix_nodes(self.x, 2, order), 4: even_matrix_nodes(self.x, 4, order)}
        Dx[0] = sp.identity(nx, format="csr")
        # 'causal': `ghost` more nodes beyond the two future sides, p < -L and q > L (see _extend)
        self.ghost = ghost = border if boundary == "causal" else 0
        ne = self.ne = n + ghost
        D = [sp.identity(ne, format="csr")] + [line_matrix(ne, h, m, order) for m in range(1, 5)]
        PQ = lambda a, b: sp.kron(D[a], D[b], format="csr")     # Dp^a Dq^b on the (p, q) plane, index ip*ne + iq
        Y2 = PQ(2, 0) + 2 * PQ(1, 1) + PQ(0, 2)
        T2 = PQ(2, 0) - 2 * PQ(1, 1) + PQ(0, 2)
        Y4 = PQ(4, 0) + 4 * PQ(3, 1) + 6 * PQ(2, 2) + 4 * PQ(1, 3) + PQ(0, 4)
        YT = PQ(4, 0) - 2 * PQ(2, 2) + PQ(0, 4)
        I2 = sp.identity(ne * ne, format="csr")
        K = lambda a, M: sp.kron(Dx[a], M, format="csr")        # index ix*ne*ne + ip*ne + iq
        bc2 = beta * c * c
        L2 = K(2, I2) + K(0, Y2)
        A = (beta * L2 - K(4, I2) - 2 * K(2, Y2) - K(0, Y4) - bc2 * K(0, T2) + bc2 * (K(2, T2) + K(0, YT)))

        # --- symmetry orbits in the (p, q) plane, fixed border -------------------------------
        i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
        images = [(i, j)]
        if symmetry in ("xt", "y"):
            images.append((n - 1 - j, n - 1 - i))               # y -> -y
        if symmetry == "xt":
            images += [(j, i), (n - 1 - i, n - 1 - j)]          # t -> -t, and both
        rep = np.min([a * n + b for a, b in images], axis=0).ravel()
        reps, orbit = np.unique(rep, return_inverse=True)       # plane node -> orbit number
        n_orb = reps.size
        if boundary == "causal":                               # the past sides p = +L and q = -L only
            edge = (i >= n - border) | (j < border)
        else:
            edge = (i < border) | (i >= n - border) | (j < border) | (j >= n - border)
        ixs = np.arange(nx)[:, None]
        fixed_node = (edge.ravel()[None, :] | (ixs >= nx - border)).ravel()           # (nx*n*n,)
        red_of_node = (ixs * n_orb + orbit[None, :]).ravel()                          # node -> reduced index
        red_fixed = np.zeros(nx * n_orb, bool)
        red_fixed[red_of_node[fixed_node]] = True
        if red_fixed[red_of_node].sum() != fixed_node.sum():
            raise AssertionError("the border is not invariant under the symmetry")
        free_number = np.cumsum(~red_fixed) - 1                 # reduced index -> number among the unknowns
        self.n_unknowns = int((~red_fixed).sum())
        self.fixed_nodes = np.flatnonzero(fixed_node)
        free_nodes = np.flatnonzero(~fixed_node)
        self._free_nodes = free_nodes
        S = sp.csr_matrix((np.ones(free_nodes.size), (free_nodes, free_number[red_of_node[free_nodes]])),
                          shape=(nx * n * n, self.n_unknowns))             # unknowns -> the nodes of the box
        rows = (ixs * n * n + reps[None, :]).ravel()[~red_fixed]           # one node per unknown
        self._rows = rows
        # the extended grid: node (ix, a, b), a = ip + ghost (a < ghost: beyond p = -L), b = iq (b >= n:
        # beyond q = L). A ghost node takes the value of the nearest node of the side, plus the known
        # change of the soliton tail along the normal (_extend); without ghosts all this is the identity.
        a, b = np.meshgrid(np.arange(ne), np.arange(ne), indexing="ij")
        src = (np.maximum(a - ghost, 0) * n + np.minimum(b, n - 1)).ravel()                 # plane: ext -> box
        src3 = (ixs * n * n + src[None, :]).ravel()
        self._E = sp.csr_matrix((np.ones(src3.size), (np.arange(src3.size), src3)), shape=(nx * ne * ne, nx * n * n))
        self._box = (ixs * ne * ne + ((i + ghost) * ne + j).ravel()[None, :]).ravel()       # box node -> ext node
        self.p_ext = np.concatenate([self.p[0] - h * np.arange(ghost, 0, -1), self.p])
        self.q_ext = np.concatenate([self.p, self.p[-1] + h * np.arange(1, ghost + 1)])
        erows = self._box[rows]
        self._A = A.tocsr()[erows, :]
        self._L2 = L2.tocsr()[erows, :]
        self._A_full, self._L2_full = A.tocsr(), L2.tocsr()
        self._S = (self._E @ S).tocsr()                                    # unknowns -> extended grid
        self._AS = (self._A @ self._S).tocsr()
        self.set_delta(delta)

    @property
    def L(self):
        return self.p[-1]

    # --- boundary data ---------------------------------------------------------------------
    def two_solitons(self, delta=None):
        """B = S(x, p + delta sign q) + S(x, q + delta sign p) on the whole box."""
        delta = self.delta if delta is None else delta
        P, Q = np.meshgrid(self.p, self.p, indexing="ij")
        return self.profile(P + delta * np.sign(Q)) + self.profile(Q + delta * np.sign(P))

    def set_delta(self, delta):
        self.delta = delta
        B = self.two_solitons(delta).ravel()
        fixed = np.zeros(B.size)
        fixed[self.fixed_nodes] = B[self.fixed_nodes]
        # the two waves on the extended grid (delta = 0 when there are ghost nodes)
        P, Q = np.meshgrid(self.p_ext, self.q_ext, indexing="ij")
        S1, S2 = self.profile(P + delta * np.sign(Q)), self.profile(Q + delta * np.sign(P))
        # ghost values: U(side) + [B(ghost) - B(side)], the tail of the wave that runs along the normal
        self._g = (S1 + S2).ravel() - self._E @ B
        self._u_fixed = self._E @ fixed + self._g
        # the interaction term of the two waves, 2 alpha beta (X2 + Y2)(S1 S2), for the homotopy
        self._cross = 2.0 * self.alpha * self.beta * (self._L2 @ (S1 * S2).ravel())
        self.interaction = 1.0

    def _extend(self, U):
        """U on the box -> the extended grid (flat)."""
        return self._E @ np.asarray(U, float).ravel() + self._g

    # --- the discrete problem --------------------------------------------------------------
    def residual(self, U):
        """G(U) at every node (meaningful at the free ones)."""
        u = self._extend(U)
        G = self._A_full @ u + self.alpha * self.beta * (self._L2_full @ (u * u))
        return G[self._box].reshape(self.nx, self.n, self.n)

    def free_mask(self):
        m = np.zeros(self.nx * self.n * self.n, bool)
        m[self._free_nodes] = True
        return m.reshape(self.nx, self.n, self.n)

    def _unknowns(self, U):
        """Reduced unknowns of U (the value at the representative node of each orbit)."""
        return np.asarray(U, float).ravel()[self._rows]

    def _full(self, z):
        return self._S @ z + self._u_fixed

    def _residual(self, u):
        G = self._A @ u + self.alpha * self.beta * (self._L2 @ (u * u))
        return G if self.interaction == 1.0 else G - (1.0 - self.interaction) * self._cross

    def _linear_solve(self, J, b):
        """Sparse LU. The symmetric-pattern ordering is about twice as fast as the default here;
        if it loses accuracy (no pivoting), the default ordering is used."""
        try:
            x = spla.splu(J, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                          options=dict(SymmetricMode=True)).solve(b)
            if np.all(np.isfinite(x)) and np.abs(J @ x - b).max() <= 1e-6 * max(np.abs(b).max(), 1e-300):
                return x
        except RuntimeError:
            pass
        return spla.spsolve(J, b)

    def _jacobian(self, u):
        return (self._AS + 2.0 * self.alpha * self.beta * (self._L2 @ sp.diags(u) @ self._S)).tocsc()

    # --- Newton ------------------------------------------------------------------------------
    def solve(self, U0=None, eps=1e-9, max_iter=20, verbose=True, interaction=1.0):
        """Newton from U0 (default: the two non-interacting solitons B). Returns a PQ2DResult.
        interaction = e in [0, 1] solves the homotopy problem (see `continuation`)."""
        self.interaction = interaction
        log = print if verbose else (lambda *a, **k: None)
        U0 = self.two_solitons() if U0 is None else np.asarray(U0, float)
        if U0.shape != (self.nx, self.n, self.n):
            raise ValueError(f"U0 must have shape {(self.nx, self.n, self.n)}, got {U0.shape}")
        z = self._unknowns(U0)
        u = self._full(z)
        G = self._residual(u)
        res = np.abs(G).max()
        out = PQ2DResult(U=None, converged=False, iterations=0, residual_inf=[res])
        log(f"Newton it  0: ||G||_inf = {res:.4e}  ({self.n_unknowns} unknowns)")
        it = 0
        while res >= eps and it < max_iter:
            t0 = time.perf_counter()
            dz = self._linear_solve(self._jacobian(u), -G)
            t_solve = time.perf_counter() - t0
            if not np.all(np.isfinite(dz)):
                out.message = f"singular Jacobian at iteration {it + 1}"
                break
            lam = 1.0
            while True:
                u_new = self._full(z + lam * dz)
                G_new = self._residual(u_new)
                res_new = np.abs(G_new).max()
                if res_new <= (1.0 - 1e-4 * lam) * res or lam < 1.0 / 64:
                    break
                lam /= 2.0
            if not res_new < res:
                out.message = f"stalled at iteration {it + 1}: line search could not decrease ||G||"
                break
            it += 1
            z, u, G, res = z + lam * dz, u_new, G_new, res_new
            out.residual_inf.append(res)
            out.step_inf.append(lam * np.abs(dz).max())
            out.solve_time.append(t_solve)
            log(f"Newton it {it:2d}: ||G||_inf = {res:.4e}, ||dU||_inf = {out.step_inf[-1]:.4e}, "
                f"lambda = {lam:g}, solve {t_solve:.1f}s")
        out.iterations = it
        out.converged = bool(res < eps)
        if not out.message:
            out.message = f"converged in {it} iterations" if out.converged else f"not converged after {it} iterations"
        log(f"Newton: {out.message}, ||G||_inf = {res:.4e} (eps = {eps:.1e})")
        out.U = u[self._box].reshape(self.nx, self.n, self.n)
        return out

    def continuation(self, eps=1e-9, steps=4, min_step=1e-3, max_iter=12, verbose=True):
        """Switch the interaction of the two waves on gradually. Newton does not converge from the sum
        of two solitons B = S1 + S2 (it is twice as high at the collision). Homotopy in e:
            G_e(U) = G(U) - (1 - e) 2 alpha beta (X2 + Y2)(S1 S2) = 0.
        At e = 0 the solution is B exactly (each S solves its own equation, and the removed term is
        all that B leaves in G); e = 1 is the two-wave problem. e goes from 0 to 1 in `steps` steps,
        each Newton solve starting from a secant prediction; a failed step is halved, an easy one
        (<= 4 iterations) lengthened by 1.5. Returns (PQ2DResult of the last solve, list of (e, U at
        the collision centre, iterations))."""
        log = print if verbose else (lambda *a, **k: None)
        i0 = (self.n - 1) // 2
        U_prev, e_prev = None, None
        U, e = self.two_solitons(), 0.0
        de, hist, res = 1.0 / steps, [(0.0, float(U[0, i0, i0]), 0)], None
        while e < 1.0:
            e_new = min(e + de, 1.0)
            guess = U if U_prev is None else U + (U - U_prev) * (e_new - e) / (e - e_prev)
            res = self.solve(guess, eps=eps, max_iter=max_iter, verbose=False, interaction=e_new)
            if res.converged:
                U_prev, e_prev, U, e = U, e, res.U, e_new
                hist.append((e, float(U[0, i0, i0]), res.iterations))
                log(f"  interaction {e:.4f}: {res.iterations} Newton iterations "
                    f"({np.mean(res.solve_time) if res.solve_time else 0:.1f}s each), U(0, 0, 0) = {U[0, i0, i0]:.6f}, "
                    f"max U = {U.max():.6f}, min U = {U.min():.6f}")
                if res.iterations <= 4:
                    de *= 1.5
            else:
                de /= 2.0
                log(f"  interaction {e_new:.4f}: {res.message}; step -> {de:.4g}")
                if de < min_step:
                    res.message = f"continuation stopped at interaction {e:g}: {res.message}"
                    res.U, res.converged = U, False
                    self.interaction = 1.0
                    return res, hist
        self.interaction = 1.0
        return res, hist

    # --- the solution in (x, y) at a time ------------------------------------------------------
    def at_time(self, U, k):
        """u(x_i, y_j) and u_t at t = k h / c (k an integer, also negative): the nodes p = y - k h,
        q = y + k h, for the y_j = p nodes with |y| <= L - |k| h. Returns (y, u, u_t), u[ix, iy];
        u_t = c (Dq - Dp) U with central differences of the order of the solver."""
        n, a = self.n, abs(k)
        j = np.arange(a, n - a)
        u = U[:, j - k, j + k]
        band = central_coeff(1, self.order) / self.h
        s = band.size // 2
        ut = np.zeros_like(u)
        ok = (j - a - s >= 0) & (j + a + s <= n - 1)
        jj = j[ok]
        for m in range(-s, s + 1):
            ut[:, ok] += self.c * band[m + s] * (U[:, jj - k, jj + k + m] - U[:, jj - k + m, jj + k])
        return self.p[j], u, ut
