"""Newton's method for the two-wave problem in the characteristic coordinates (p, q).

Equation (the same as newton_solver.py, gamma = theta*al*bt):

    bt*Utt - bt*Uxx - btExt*bt*Uxxtt + Uxxxx - gamma*(U^2)xx = 0.

Coordinates moving with the two waves (v = their speed):

    p = x - v*t   (the right-moving wave depends on p only),
    q = x + v*t   (the left-moving wave depends on q only),

    d/dx = Dp + Dq,   d/dt = v*(Dq - Dp),   so
    Uxx   = (Dp + Dq)^2 U,          Utt = v^2 (Dq - Dp)^2 U,
    Uxxxx = (Dp + Dq)^4 U,          Uxxtt = v^2 (Dq^2 - Dp^2)^2 U.

Why this helps with the t_end problem (see ../t_end_boundary_problem.txt)
-------------------------------------------------------------------------
On a square p, q in [-L, L] each side is far from ONE of the two waves:

* q = +-L: the left-moving wave is far away, so U is a single wave in p,
  U(p, q) -> S(p - p+-), and dU/dq -> 0;
* p = +-L: the same for the right-moving wave, dU/dp -> 0.

U decays to 0 only towards the corners, which are far from both waves. For
U = U(p) the PDE reduces to the travelling-wave ODE, whose solution is the BPE
soliton S of speed v, known exactly (bpe_soliton). Two boundary choices:

* boundary='mirror': dU/dn = 0, d^3U/dn^3 = 0 on every side ("one wave here",
  shape and position left free), plus the corner anchor below for the decay.
* boundary='soliton' (recommended): U = S(p + delta*sign(q)) + S(q + delta*sign(p))
  on every side, the exact BPE waves; this includes the decay at the corners.
  2*delta is the collision phase shift, which is not known for btExt > 0;
  solve_consistent_phase fits it from the solution just inside the side and re-solves.

* boundary='asymptotic': no data on the sides; the ghost values outside a side continue the
  solution by its asymptotic form there. Beyond q = L it is the p-wave, which does not depend
  on q, plus the tail of the q-wave, which decays like exp(-kappa q), kappa = 2 s (S ~ exp(-2 s |xi|)):
      U(p, L + d) = W(p) + T(p) exp(-kappa d),
  with W and T taken from the last two rows, so that
      U_{n-1+j} = U_{n-1} + c_j (U_{n-1} - U_{n-2}),  c_j = (1 - exp(-kappa h j)) / (exp(kappa h) - 1),
  and the same on the other three sides. The shape, the position (so the phase shift) and the
  tail amplitude of the waves stay free; the corner is anchored as for 'mirror'. An oscillating
  (radiation) wave is not of this form and is reflected, as by the other two choices.

* boundary='causal': the two past sides q = -L and p = +L (t <= 0 on them) are prescribed, the two
  future (t-end) sides q = +L and p = -L are free.
  - Past sides: the incoming waves before the collision, U = S(p - delta) + S(q + delta), on the side
    and on the rows next to it as deep as the stencils reach, so no ghost rule is used there. This is
    exact for the causal solution: nothing has radiated yet. delta is only the position of the incoming
    waves (it moves the collision in time), not a phase shift to be fitted.
  - Future sides: no data, ghost values as for boundary='asymptotic'. The outgoing waves, and so the
    phase shift, are found by the solve. Radiation that oscillates along the normal is reflected.
  - Not even in t, so symmetry must be 'x' (the default for this boundary) or 'none'.

Ghost values with boundary='soliton': the side values are prescribed, but the stencils of the
three rows next to a side still reach beyond it. ghost='mirror' (default) reflects U there, which
does not match the wave on the side (an O(tail/h^3) residual near the sides). ghost='asymptotic'
uses the continuation of boundary='asymptotic' instead, with the prescribed value as U_{n-1}:
the side data keep the problem well conditioned, and the exact solution fits the ghost values.
run_pq.py offers this pair as --boundary soliton-asymptotic (it has no separate ghost option).

The pq square covers the collision from t = -L/v to t = L/v, both before and
after it, so there is no t_end side at all. What remains for btExt > 0 is the
resonance of a closed domain (see the README): the solution still depends
on L at the 1e-4 to 1e-3 level, and continuation in btExt stalls.

Discretisation: every term is a sum of Kronecker products Dq_b (x) Dp_a of 1-D
mirror (even) difference matrices, applied directly to U (or U^2), never
composed. U has shape (n, n), axis 0 = p, axis 1 = q, and is vectorised
column-major (p fastest): vec(Dp U Dq') = kron(Dq, Dp) vec(U).

Symmetry: for two equal waves colliding at x = 0, t = 0 the solution is even
in t, U(p, q) = U(q, p), and even in x, U(p, q) = U(-q, -p). The discrete
operator commutes with both (same grid in p and q, centred at 0). Newton is run
on the symmetric functions only (one unknown per orbit of the symmetry group).
This removes the two (near) null directions, the shifts of the collision in x
and in t, that mirror conditions on all four sides would otherwise leave free.

symmetry = 'xt' (default) imposes both, 'x' or 't' only one, 'none' neither. The x symmetry is exact
for two equal waves. The t symmetry is not a property of the causal solution for btExt > 0 (its
radiation is outgoing only), but all the side conditions built here are even in t, so with them the
problem stays even in t whatever `symmetry` is. A solution that is not even in t needs side values
that are not, e.g. from time stepping (compare_ts_newton.py newton --symmetry x).

Anchor (boundary='mirror'): mirror conditions do not fix the background level either. A constant
c plus the soliton of speed v on top of c is also an exact solution, so there
is a one-parameter family, and Newton drifts along it (by 2e-3 at the corners and
1.2e-2 at the collision, for k = 0.3). As in newton_solver.py with mirrors on all sides,
one equation is replaced by a value: the corner orbit (p, q) = (L, L), i.e.
x = L, t = 0, far from both waves, is held at the two soliton tails 2*S(L).
"""
from dataclasses import dataclass, field
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from fd_operators import finite_difference_coeff, even_band_matrix


@dataclass
class PQNewtonResult:
    U: np.ndarray                 # solution, shape (n, n), axis 0 = p, axis 1 = q
    converged: bool
    iterations: int
    residual_inf: list = field(default_factory=list)   # ||G||_inf, entry 0 = initial guess
    step_inf: list = field(default_factory=list)       # ||lambda*dU||_inf per iteration
    step_length: list = field(default_factory=list)    # line-search lambda per iteration
    message: str = ""


def bpe_soliton(xi, v, bt, bt_ext, gamma):
    """Travelling wave of speed v, U(x - v t) = A sech^2(s*xi).

    Putting U(xi) into the PDE and integrating twice (U -> 0 at infinity):
        bt (v^2 - 1) U + (1 - btExt bt v^2) U'' - gamma U^2 = 0,
    so  A = -1.5 bt (1 - v^2) / gamma,  s^2 = bt (1 - v^2) / (4 (1 - btExt bt v^2)).
    Exists for v^2 < 1 and btExt*bt*v^2 < 1. At fixed v the amplitude does not depend on btExt,
    only the width does."""
    D = 1.0 - bt_ext * bt * v**2
    if not (v**2 < 1.0 and D > 0.0):
        raise ValueError(f"no soliton: need v^2 < 1 and btExt*bt*v^2 < 1 (v = {v}, btExt = {bt_ext})")
    A = -1.5 * bt * (1.0 - v**2) / gamma
    s = np.sqrt(bt * (1.0 - v**2) / (4.0 * D))
    return A / np.cosh(s * np.asarray(xi, dtype=float)) ** 2


def decay_band_matrix(band, n, kappa_h):
    """Sparse n x n matrix of the centred stencil `band`; the ghost values continue u as
    w + t exp(-kappa d) beyond each end (d = distance from the end node), w and t from the last
    two nodes:  u_{n-1+j} = u_{n-1} + c_j (u_{n-1} - u_{n-2}),  c_j = (1 - exp(-kappa_h j)) / (exp(kappa_h) - 1),
    and the mirror image of this at the other end. kappa_h = kappa*h > 0."""
    band = np.asarray(band, dtype=float).ravel()
    s = band.size // 2
    if n < band.size:
        raise ValueError(f"need at least {band.size} grid nodes, got {n}")
    c = (1.0 - np.exp(-kappa_h * np.arange(s + 1))) / np.expm1(kappa_h)
    rows, cols, vals = [], [], []
    for i in range(n):
        for k in range(-s, s + 1):
            j, w = i + k, band[k + s]
            if 0 <= j <= n - 1:
                rows.append(i); cols.append(j); vals.append(w)
            else:
                end, inner, cj = (0, 1, c[-j]) if j < 0 else (n - 1, n - 2, c[j - (n - 1)])
                rows += [i, i]; cols += [end, inner]; vals += [w * (1.0 + cj), -w * cj]
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))  # duplicates are summed


def _difference_matrices(n, h, accuracy, kappa=None):
    """Matrices of d^m/dp^m, m = 0..4, centred, order `accuracy` (2 or 4): mirror (even) at the
    ends, or, with kappa, continued by w + t exp(-kappa d) (decay_band_matrix)."""
    if accuracy not in (2, 4):
        raise ValueError("accuracy must be 2 or 4")
    D = [sp.identity(n, format="csr")]
    for m in range(1, 5):
        # half-width of the narrowest centred stencil of that accuracy
        half = {(2, 1): 1, (2, 2): 1, (2, 3): 2, (2, 4): 2,
                (4, 1): 2, (4, 2): 2, (4, 3): 3, (4, 4): 3}[(accuracy, m)]
        band = finite_difference_coeff(list(range(-half, half + 1)), m) / h**m
        D.append(even_band_matrix(band, n) if kappa is None else decay_band_matrix(band, n, kappa * h))
    return D


class BoussinesqPQNewtonSolver:
    """Two-wave problem on the square p, q in [-L, L] with n x n nodes (step h = 2L/(n-1))."""

    BOUNDARIES = ("mirror", "soliton", "asymptotic", "causal")
    SYMMETRIES = ("xt", "x", "t", "none")

    def __init__(self, n, h, v, bt1, bt2, al, bt_ext, theta=1.0, accuracy=2, symmetric=True,
                 boundary="mirror", delta=0.0, ghost="mirror", border=1, symmetry=None):
        """symmetry = 'xt' (even in x and in t, the default), 'x', 't' or 'none': the symmetries imposed
        on the solution (one unknown per orbit). symmetric=False is the older way to ask for 'none'.
        boundary = 'causal': incoming solitons S(p - delta) + S(q + delta) fixed on the past sides
        q = -L and p = +L (border rows deep, default: stencil half-width + 1), asymptotic ghost values
        on the free future sides q = +L and p = -L; symmetry 'x' (default here) or 'none'.
        boundary = 'mirror': mirror on all sides, corner (L, L) anchored to the soliton tails.
        boundary = 'soliton': U is prescribed on all four sides as the BPE solitons
        S(p + delta*sign(q)) + S(q + delta*sign(p)) (2*delta = phase shift, see soliton_boundary);
        delta can be made consistent with the solution by solve_consistent_phase.
        boundary = 'asymptotic': ghost values continue U by (single wave) + (tail decaying with the
        soliton rate kappa = 2 s); corner anchored as for 'mirror'; delta is not used. kappa depends
        on btExt, so set_bt_ext rebuilds the operators.
        ghost = 'mirror' or 'asymptotic': the values beyond the sides that the stencils near them
        use, reflected or continued as for boundary='asymptotic' (which always uses the latter).
        ghost='asymptotic' with boundary='soliton' is the accurate closure of the soliton sides.
        border (boundary='soliton' only): number of outer rows on each side whose values are fixed.
        With border > the stencil half-width (3 for accuracy 4, 2 for accuracy 2), the ghost rule is
        never used by a free equation: the outer border-1 rows act as given ghost values (e.g. from a
        time-stepping run, compare_ts_newton.py --ghost ts); set fixed_values after construction."""
        if boundary not in self.BOUNDARIES:
            raise ValueError(f"boundary must be one of {self.BOUNDARIES}")
        if symmetry is None:
            symmetry = ("x" if boundary == "causal" else "xt") if symmetric else "none"
        if boundary == "causal":
            if "t" in symmetry:
                raise ValueError("boundary='causal' is not even in t: symmetry must be 'x' or 'none'")
            if border == 1:
                border = (3 if accuracy == 4 else 2) + 1
        if symmetry not in self.SYMMETRIES:
            raise ValueError(f"symmetry must be one of {self.SYMMETRIES}")
        self.symmetry = symmetry
        if border < 1 or (border > 1 and boundary not in ("soliton", "causal")):
            raise ValueError("border > 1 needs boundary='soliton' or 'causal'")
        if ghost not in ("mirror", "asymptotic"):
            raise ValueError("ghost must be 'mirror' or 'asymptotic'")
        self.ghost = "asymptotic" if boundary in ("asymptotic", "causal") else ghost
        self.boundary, self.delta = boundary, delta
        self.n, self.h, self.v = n, h, v
        self.bt = bt1 / bt2
        self.gamma = theta * al * self.bt
        self.N = n * n
        self.p = (np.arange(n) - (n - 1) / 2) * h      # = q
        self.accuracy, self.kappa = accuracy, None
        if self.ghost != "asymptotic":                  # for 'asymptotic' they depend on btExt: set_bt_ext
            self._build_operators()

        # orbits of the symmetry group: (p,q)->(q,p) is t -> -t, (p,q)->(-q,-p) is x -> -x,
        # and with both also their product (p,q)->(-p,-q)
        i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
        images = [(i, j)]
        if "t" in symmetry:
            images.append((j, i))
        if "x" in symmetry:
            images.append((n - 1 - j, n - 1 - i))
        if symmetry == "xt":
            images.append((n - 1 - i, n - 1 - j))
        rep = np.min([a + n * b for a, b in images], axis=0).ravel(order="F")
        self.reps, orbit = np.unique(rep, return_inverse=True)
        self.S = sp.csr_matrix((np.ones(self.N), (np.arange(self.N), orbit)), shape=(self.N, self.reps.size))
        self._orbit_size = np.asarray(self.S.sum(axis=0)).ravel()

        # fixed nodes (their equation is replaced by U = value): the corner orbit (p, q) = (L, L)
        # for 'mirror' and 'asymptotic' (vec index N-1), every side node for 'soliton', the nodes of
        # the past sides p = +L and q = -L for 'causal'
        mask = np.zeros((n, n), dtype=bool)
        if boundary == "soliton":
            mask[:border, :] = mask[-border:, :] = mask[:, :border] = mask[:, -border:] = True
        elif boundary == "causal":
            mask[-border:, :] = mask[:, :border] = True
        else:
            mask[-1, -1] = True
        fixed_r = np.unique(orbit[mask.ravel(order="F")])
        self.orbit, self.fixed_r_idx = orbit, fixed_r   # node -> reduced index; reduced side indices
        self.fixed = np.flatnonzero(np.isin(orbit, fixed_r))     # full-grid nodes
        keep = np.ones(self.reps.size)
        keep[fixed_r] = 0.0
        self._keep_r = sp.diags(keep, format="csr")
        self._fixed_r = sp.diags(1.0 - keep, format="csr")
        self.set_bt_ext(bt_ext)

    @property
    def L(self):
        return self.p[-1]

    def _build_operators(self):
        """A = _A_base + btExt*_A_mixed and X2 = d2/dx2 from the 1-D difference matrices."""
        D = _difference_matrices(self.n, self.h, self.accuracy, self.kappa)

        def P(a, b):                                    # Dp^a Dq^b on vec(U)
            return sp.kron(D[b], D[a], format="csr")

        bt, v = self.bt, self.v
        self.X2 = (P(2, 0) + 2 * P(1, 1) + P(0, 2)).tocsr()                           # d2/dx2
        T2 = P(2, 0) - 2 * P(1, 1) + P(0, 2)                                          # d2/dt2 / v^2
        X4 = P(4, 0) + 4 * P(3, 1) + 6 * P(2, 2) + 4 * P(1, 3) + P(0, 4)              # d4/dx4
        XT = P(4, 0) - 2 * P(2, 2) + P(0, 4)                                          # d4/dx2dt2 / v^2
        self._A_base = (bt * v**2 * T2 - bt * self.X2 + X4).tocsr()
        self._A_mixed = (-bt * v**2 * XT).tocsr()

    def set_bt_ext(self, bt_ext):
        """Change btExt (the u_ttxx coefficient) in place, and the fixed values with it
        (with asymptotic ghost values also the decay rate kappa, so the operators are rebuilt)."""
        self.bt_ext = bt_ext
        if self.ghost == "asymptotic":
            # S(xi) ~ 4 A exp(-2 s |xi|), s as in bpe_soliton
            kappa = 2.0 * np.sqrt(self.bt * (1.0 - self.v**2) / (4.0 * (1.0 - bt_ext * self.bt * self.v**2)))
            if kappa != self.kappa:
                self.kappa = kappa
                self._build_operators()
        self.A = (self._A_base + bt_ext * self._A_mixed).tocsr()
        self.set_delta(self.delta)

    def set_delta(self, delta):
        """Half phase shift used by boundary='soliton'; position of the incoming waves for 'causal'
        (ignored for 'mirror' and 'asymptotic')."""
        self.delta = delta
        P, Q = np.meshgrid(self.p, self.p, indexing="ij")
        if self.boundary == "soliton":
            B = soliton_boundary(P, Q, delta, self.v, self.bt, self.bt_ext, self.gamma)
        elif self.boundary == "causal":   # the waves before the collision
            B = (bpe_soliton(P - delta, self.v, self.bt, self.bt_ext, self.gamma)
                 + bpe_soliton(Q + delta, self.v, self.bt, self.bt_ext, self.gamma))
        else:                             # corner anchor: two soliton tails, about 0
            B = np.full((self.n, self.n), 2.0 * float(bpe_soliton(self.L, self.v, self.bt, self.bt_ext, self.gamma)))
        self.fixed_values = self._vec(B)[self.fixed]

    # --- discrete problem -----------------------------------------------------
    def residual_vec(self, u):
        return self.A @ u - self.gamma * (self.X2 @ (u * u))

    def jacobian(self, u):
        return (self.A - 2.0 * self.gamma * (self.X2 @ sp.diags(u))).tocsr()

    def residual(self, U):
        return self.residual_vec(self._vec(U)).reshape(self.n, self.n, order="F")

    def symmetrize(self, U):
        """Average of U over the symmetry group (projection onto the symmetric functions)."""
        u = self._vec(U)
        u = self.S @ ((self.S.T @ u) / self._orbit_size)
        return u.reshape(self.n, self.n, order="F")

    def _vec(self, U):
        return np.asarray(U, dtype=float).ravel(order="F")

    def _free_residual(self, u):
        """G with the equation at the fixed nodes replaced by U - fixed value."""
        G = self.residual_vec(u)
        G[self.fixed] = u[self.fixed] - self.fixed_values
        return G

    # --- Newton ---------------------------------------------------------------
    def solve(self, U0, eps=1e-10, max_iter=30, step_tol=1e-12, verbose=True, U_fixed=None):
        """Newton from U0 (symmetrised first). The fixed values are part of the system, so
        they need not hold in U0. U_fixed is accepted for compatibility with
        continuation.bt_ext_continuation and ignored."""
        if U0.shape != (self.n, self.n):
            raise ValueError(f"U0 must have shape {(self.n, self.n)}, got {U0.shape}")
        log = print if verbose else (lambda *a, **k: None)

        u = self._vec(self.symmetrize(U0))
        u0_norm = np.abs(u).max()
        G = self._free_residual(u)
        res = np.abs(G).max()
        out = PQNewtonResult(U=None, converged=False, iterations=0)
        out.residual_inf.append(res)
        log(f"Newton it  0: ||G||_inf = {res:.4e}")

        it, at_roundoff = 0, False
        while res >= eps and it < max_iter:
            t0 = time.perf_counter()
            Jr = (self._keep_r @ (self.jacobian(u)[self.reps, :] @ self.S) + self._fixed_r).tocsc()
            du = self.S @ spla.spsolve(Jr, -G[self.reps])
            t_solve = time.perf_counter() - t0
            if not np.all(np.isfinite(du)):
                out.message = f"singular Jacobian at iteration {it + 1}"
                break
            if np.abs(du).max() < step_tol * max(np.abs(u).max(), 1e-300):
                at_roundoff = True
                out.message = (f"Newton step at round-off level after {it} iterations "
                               f"(eps = {eps:.1e} not reachable)")
                break

            lam = 1.0                       # backtracking line search on ||G||_inf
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
        out.U = u.reshape(self.n, self.n, order="F")
        return out


# --- the single waves on the boundary ------------------------------------------
def fit_wave_centre(xi, profile, v, bt, bt_ext, gamma):
    """Centre xi0 of the BPE soliton S(xi - xi0) closest (least squares) to `profile`,
    and the max deviation from it."""
    from scipy.optimize import minimize_scalar
    i0 = int(np.argmax(np.abs(profile)))
    span = 4 * (xi[1] - xi[0])

    def err(c):
        return np.sum((profile - bpe_soliton(xi - c, v, bt, bt_ext, gamma)) ** 2)

    c = minimize_scalar(err, bounds=(xi[i0] - span, xi[i0] + span), method="bounded",
                        options={"xatol": 1e-10}).x
    return c, np.abs(profile - bpe_soliton(xi - c, v, bt, bt_ext, gamma)).max()


def soliton_boundary(P, Q, delta, v, bt, bt_ext, gamma):
    """Two BPE solitons that never interact: the p-wave centred at -delta*sign(q) (before the
    collision, q < 0, at +delta; after it at -delta) and, by the t -> -t symmetry, the q-wave
    centred at -delta*sign(p). Right on the sides q = +-L (p = +-L) where the other wave is gone."""
    return (bpe_soliton(P + delta * np.sign(Q), v, bt, bt_ext, gamma)
            + bpe_soliton(Q + delta * np.sign(P), v, bt, bt_ext, gamma))


def two_soliton_pq(p, q, v, bt, gamma):
    """Exact good-Boussinesq (btExt = 0) two-soliton in (p, q), collision at x = t = 0.
    Speed v = sqrt(1 - k^2); same formula as the 'xt' guess of run_ch_1d.py."""
    from approximate_solution import approximate_solution
    k = np.sqrt(1.0 - v**2)
    x = (p + q) / 2.0
    t = (q - p) / (2.0 * v)
    return 3.0 * bt / gamma * approximate_solution("xt", np.sqrt(bt) * x, np.sqrt(bt) * t, k, 0.5, 0.5, 0.25)


def solve_consistent_phase(solver, U0, inset=5.0, tol=1e-5, max_sweeps=10, verbose=True, **solve_kw):
    """boundary='soliton' with an unknown phase shift. For a given delta, solve and fit the centre
    c of the p-wave on the line q = L - inset (inside, where the equation holds); the phase is
    consistent when f(delta) = -c - delta = 0. Root by the secant method (the plain fixed point
    delta <- -c converges slowly: f changes sign each sweep with ratio ~ -0.7).
    Returns (NewtonResult of the last solve, delta, number of solves)."""
    if solver.boundary != "soliton":
        raise ValueError("needs boundary='soliton'")
    j = solver.n - 1 - int(round(inset / solver.h))
    log = print if verbose else (lambda *a, **k: None)
    U, hist = U0, []
    for sweep in range(1, max_sweeps + 1):
        r = solver.solve(U, verbose=False, **solve_kw)
        if not r.converged:
            r.message = f"phase sweep {sweep}: {r.message}"
            return r, solver.delta, sweep
        U = r.U
        c, dev = fit_wave_centre(solver.p, U[:, j], solver.v, solver.bt, solver.bt_ext, solver.gamma)
        f = -c - solver.delta
        log(f"  sweep {sweep}: delta {solver.delta:.6f}, fitted {-c:.6f} ({r.iterations} Newton it, "
            f"wave at q = L - {inset:g} differs from S by {dev:.1e})")
        if abs(f) < tol:
            return r, solver.delta, sweep
        hist.append((solver.delta, f))
        if len(hist) >= 2 and hist[-1][1] != hist[-2][1]:
            (d0, f0), (d1, f1) = hist[-2], hist[-1]
            solver.set_delta(d1 - f1 * (d1 - d0) / (f1 - f0))
        else:
            solver.set_delta(solver.delta + 0.5 * f)
    r.converged = False
    r.message = f"phase shift not settled after {max_sweeps} solves (delta = {solver.delta:.6f})"
    return r, solver.delta, max_sweeps
