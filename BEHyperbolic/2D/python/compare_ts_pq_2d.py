"""Check of the pq Newton solution against time stepping (the 2D counterpart of
1D/twowaves/python/compare_ts_newton.py).

The pq solution U(x, p, q) holds the whole collision. Its layer at t0 = -k0 h/c (the waves at
y = -/+ k0 h, before the collision) and the time derivative there, c (Dq - Dp) U, are given to the
Taylor scheme as the initial condition; the scheme is run to +k0 h/c and its layers are compared with
the layers of U at the same times. Agreement means U solves the initial-value problem too.

Grids. The Taylor engine needs the same step in x and y; the pq solver takes a coarser step hx in x.
So the time stepping runs on the step h (of p and q) in both directions, on a box bigger than the pq
box: |x| <= x_big, |y| <= y_big. Outside the pq box the initial condition is the sum B of two single
solitons (computed on the fine grid); inside it is B + (U - B_pq), the difference interpolated in x by
a cubic spline (U - B_pq is zero on the border of the pq box, so nothing jumps). Layers are compared
where the pq solution has them: |x| <= x_end, |y| <= L - |t| c.
"""
import math

import numpy as np
from scipy.interpolate import CubicSpline

from soliton_newton import solve_soliton
from taylor_zero_bnd import TaylorZeroBndSolver


def compare_with_time_stepping(solver, U, k0, x_big=None, y_big=None, every=None, verbose=True):
    """solver: BoussinesqPQ2DSolver, U its solution, the run goes from t = -k0 h/c to +k0 h/c.
    Returns a list of dicts, one per compared time: t, deviation = max|u_ts - u_pq|,
    interaction_pq = max|u_pq - B|, interaction_ts = max|u_ts - B| (B: the two solitons without
    interaction, so these two say how big the effect being checked is), max_ts, max_pq."""
    log = print if verbose else (lambda *a, **k: None)
    h, c, order = solver.h, solver.c, solver.order
    x_end, L = solver.x[-1], solver.L
    x_big = x_end + 8.0 if x_big is None else x_big
    y_big = L + 8.0 if y_big is None else y_big
    mx, my = int(round(x_big / h)), int(round(y_big / h))
    every = max(k0 // 4, 1) if every is None else every
    if k0 % every:
        raise ValueError("k0 must be a multiple of `every`")

    # the two solitons on the fine grid, at any of the times
    sol, res = solve_soliton(mx * h, (my + k0) * h, h, c, solver.alpha, solver.beta1, solver.beta2, order,
                             verbose=False)
    if not res.converged:
        raise RuntimeError(f"no single soliton on the fine grid: {res.message}")
    x, _, S, St = sol.initial_condition(res)                # y nodes: -(my + k0) h ... (my + k0) h
    ny = 2 * my + 1
    y = h * np.arange(-my, my + 1)
    cut = lambda M, k: M[:, k0 - k: k0 - k + ny]            # M(x, y - k h)
    two = lambda k: cut(S, k) + cut(S, -k)                  # waves at y = k h (moving up) and -k h
    two_t = lambda k: cut(St, k) - cut(St, -k)

    # U - B_pq of the pq solution, moved to the fine grid
    W = U - solver.two_solitons()
    xq = np.concatenate([-solver.x[:0:-1], solver.x])
    ix = np.flatnonzero(np.abs(x) <= x_end + 1e-9)

    def embed(k):
        yk, w, wt = solver.at_time(W, k)
        iy = np.flatnonzero(np.abs(y) <= yk[-1] + 1e-9)
        out = []
        for a in (w, wt):
            full = np.concatenate([a[:0:-1], a], axis=0)
            Z = np.zeros((x.size, ny))
            Z[np.ix_(ix, iy)] = CubicSpline(xq, full, axis=0)(x[ix])
            out.append(Z)
        return out[0], out[1], np.ix_(ix, iy)

    w0, wt0, _ = embed(-k0)
    m = max(math.ceil(2.0 / c), 1)                          # tau = h / (c m) <= h / 2
    tau = h / (c * m)
    ts = TaylorZeroBndSolver(x, y, tau, 2 * k0 * h / c, solver.alpha, solver.beta1, solver.beta2, order=order,
                             estep=m * every, verbose=False)
    run = ts.run(two(-k0) + w0, two_t(-k0) + wt0)
    log(f"time stepping: Taylor order {order}, {x.size} x {ny} nodes, h = {h:g}, tau = {tau:.4g}, "
        f"t from {-k0 * h / c:.3f}: {run.message}")
    rows = []
    for j, layer in enumerate(run.layers):
        k = -k0 + j * every
        w, _, win = embed(k)
        B = two(k)
        dev = np.abs(layer - B - w)[win]
        at = np.unravel_index(dev.argmax(), dev.shape)
        rows.append(dict(t=k * h / c, k=k, deviation=float(dev.max()),
                         where=(float(x[win[0][at[0], 0]]), float(y[win[1][0, at[1]]])),
                         interaction_pq=float(np.abs(w[win]).max()),
                         interaction_ts=float(np.abs(layer - B)[win].max()),
                         max_ts=float(np.abs(layer[win]).max()), max_pq=float(np.abs((B + w)[win]).max())))
        r = rows[-1]
        log(f"  t = {r['t']:8.3f}: max|u_ts - u_pq| = {r['deviation']:.3e}, max|u_pq - B| = {r['interaction_pq']:.3e}, "
            f"max|u_ts - B| = {r['interaction_ts']:.3e}, max u_pq = {r['max_pq']:.4f}, max u_ts = {r['max_ts']:.4f}, "
            f"at x = {r['where'][0]:g}, y = {r['where'][1]:g}")
    return rows
