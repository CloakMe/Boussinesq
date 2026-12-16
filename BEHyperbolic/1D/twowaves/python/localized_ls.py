"""Residual-floor test: how well can a LOCALIZED two-soliton satisfy the equation?

Newton on the whole pq box (pq_solver.py) always finds a solution, but for btExt > 0 the
Jacobian is nearly singular: standing waves of the closed box are amplified, and the result
changes with L and h by ~3e-4. Here the question is changed so that these box modes are
not available:

    U = B(delta) + w,   B = S(p + delta*tanh(s q)) + S(q + delta*tanh(s p)),
    w = 0 outside the central square max(|p|, |q|) <= R,
    minimise ||G(U)||_2 over w and delta, G taken at every interior node of the L-box.

B is two BPE solitons (width parameter s) whose phases change smoothly, over the width of the
other wave, from +delta before the collision to -delta after it. (With sign(q) instead of
tanh(s q), the phase jumps on the line q = 0 also far out on the soliton tails, where w = 0;
those tiny jumps, through the 4th derivatives, dominated the residual and pulled delta to 0.)
On the sides tanh(s L) = 1 to 1e-10, so B is the side data of boundary='soliton'.

There are more equations than unknowns (least squares, Gauss-Newton). A box mode fills the
whole box, and w cannot follow it outside R, so the problem is well conditioned.

Reading the result, the minimum residual r(R):
* a localized two-soliton exists  ->  r(R) falls exponentially with R (like the tail of the
  correction w), down to the discretisation level, the same for every L;
* it does not (radiation)         ->  r(R) stops falling at a positive floor, independent of L
  and h: the part of the equation that no localized correction can satisfy.
btExt = 0, where the exact two-soliton exists, is the control.

Equations are taken at every node whose stencil does not reach past the sides.
Norm: discrete L2 over the pq square, ||G||_2 = h * sqrt(sum over all nodes G^2) (the
symmetric orbits are weighted by their size).
"""
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from pq_solver import bpe_soliton


@dataclass
class LSResult:
    R: float
    delta: float
    res_l2: float          # min ||G||_2
    res_inf: float         # max |G| at that minimum
    res0_l2: float         # ||G(B(delta0))||_2, the plain superposition, for scale
    iterations: int
    converged: bool
    U: np.ndarray


def localized_least_squares(solver, R, delta0, w0=None, max_iter=25, rtol=1e-10, verbose=False,
                            fix_delta=False):
    """Gauss-Newton for min ||G(B(delta) + w)||, w supported in max(|p|,|q|) <= R.
    solver: BoussinesqPQNewtonSolver with boundary='soliton' (its operators and symmetry are used).
    w0: optional starting w as a full (n, n) array (restricted to the support).
    fix_delta: keep delta = delta0 (only w is free)."""
    log = print if verbose else (lambda *a, **k: None)
    n, h = solver.n, solver.h
    P, Q = np.meshgrid(solver.p, solver.p, indexing="ij")
    inner = (np.maximum(np.abs(P), np.abs(Q)) <= R + 1e-9).ravel(order="F")
    side = np.isin(np.arange(solver.reps.size), solver.fixed_r_idx)
    cols = np.setdiff1d(np.unique(solver.orbit[inner]), np.flatnonzero(side))   # reduced unknowns of w
    # equations: nodes whose stencil (half-width 3) stays inside the square; nearer to the sides
    # the stencil uses mirrored ghost values, which do not match the soliton tails (an O(tail/h^3)
    # boundary artefact, 4e-5 at h = 0.4, that is not part of the PDE)
    i = np.arange(n)
    ok = (i >= 3) & (i <= n - 4)
    near = ~(ok[:, None] & ok[None, :]).ravel(order="F")
    excluded = np.unique(solver.orbit[near])
    rows = np.setdiff1d(np.arange(solver.reps.size), excluded)
    Sin = solver.S[:, cols].tocsc()
    size = np.asarray(solver.S.sum(axis=0)).ravel()
    wt = h * np.sqrt(size[rows])                    # L2 weights of the equations
    Wt = sp.diags(wt)
    eq = solver.reps[rows]

    v, bt, b, g = solver.v, solver.bt, solver.bt_ext, solver.gamma
    s = np.sqrt(bt * (1 - v**2) / (4 * (1 - b * bt * v**2)))       # width parameter of S
    tp, tq = np.tanh(s * P), np.tanh(s * Q)

    def Bvec(d):
        return (bpe_soliton(P + d * tq, v, bt, b, g) + bpe_soliton(Q + d * tp, v, bt, b, g)).ravel(order="F")

    def G_of(w, d):
        u = Bvec(d) + Sin @ w
        return u, wt * solver.residual_vec(u)[eq]

    w = np.zeros(cols.size) if w0 is None else (solver.S.T @ np.asarray(w0).ravel(order="F"))[cols] / size[cols]
    d = float(delta0)
    u, G = G_of(w, d)
    res0 = np.linalg.norm(wt * solver.residual_vec(Bvec(delta0))[eq])
    phi = np.linalg.norm(G)
    log(f"  R={R:g}: start ||G||_2 = {phi:.3e} (superposition {res0:.3e})")
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        J = solver.jacobian(u)[eq, :]
        e = 1e-6
        dB = (Bvec(d + e) - Bvec(d - e)) / (2 * e)
        A = Wt @ (J @ Sin)
        if not fix_delta:
            A = sp.hstack([A, sp.csc_matrix((Wt @ (J @ dB))[:, None])])
        A = A.tocsc()
        N = (A.T @ A).tocsc()
        step = spla.spsolve(N, -(A.T @ G))
        dw, dd = (step, 0.0) if fix_delta else (step[:-1], step[-1])
        lam = 1.0
        while True:                               # backtracking on ||G||_2
            u_new, G_new = G_of(w + lam * dw, d + lam * dd)
            phi_new = np.linalg.norm(G_new)
            if phi_new < phi or lam < 1e-3:
                break
            lam /= 2
        rel_change = abs(phi - phi_new) / max(phi, 1e-300)
        if phi_new < phi:
            w, d, u, G, phi = w + lam * dw, d + lam * dd, u_new, G_new, phi_new
        log(f"  it {it}: ||G||_2 = {phi:.6e}, delta = {d:.6f}, lambda = {lam:g}")
        if rel_change < rtol or not phi_new < phi * (1 + 1e-14):
            converged = True
            break
    return LSResult(R=R, delta=d, res_l2=phi, res_inf=np.abs(G / wt).max(), res0_l2=res0,
                    iterations=it, converged=converged, U=u.reshape(n, n, order="F"))
