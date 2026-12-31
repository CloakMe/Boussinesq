"""Self-checks of the single-soliton Newton solver. Run:  py -3.14 -m pytest test_soliton.py"""
import os
import warnings

import numpy as np
import pytest

from ic_2d import best_fit, u_best_fit
from soliton_newton import SolitonNewtonSolver, asymptotic_function, central_coeff, even_matrix, solve_soliton
from taylor_zero_bnd import TaylorZeroBndSolver

HERE = os.path.dirname(os.path.abspath(__file__))


def _solve(L, h, c=0.45, **kw):
    s = SolitonNewtonSolver(L, L, h, c, **kw)
    r = s.solve(verbose=False)
    assert r.converged, r.message
    return s, r


def test_difference_stencils():
    assert np.allclose(central_coeff(2, 2), [1, -2, 1]) and np.allclose(central_coeff(4, 2), [1, -4, 6, -4, 1])
    assert np.allclose(central_coeff(2, 4) * 12, [-1, 16, -30, 16, -1])
    assert np.allclose(central_coeff(4, 4) * 6, [-1, 12, -39, 56, -39, 12, -1])
    assert np.allclose(central_coeff(1, 4) * 12, [1, -8, 0, 8, -1])
    # even functions: exact for cos up to the order, at the mirror end too
    h = 0.1
    x = h * np.arange(60)
    for m, sign in ((2, -1.0), (4, 1.0)):
        for order, tol in ((2, 2e-3), (4, 2e-5), (6, 2e-7)):
            d = even_matrix(x.size, h, m, order) @ np.cos(x)
            assert np.abs(d - sign * np.cos(x))[:40].max() < tol


def test_far_field_function_solves_the_far_field_equation():
    """F_xx + (1 - c^2) F_yy = 0."""
    c, h = 0.45, 0.05
    x = y = 3.0 + h * np.arange(40)
    X, Y = np.meshgrid(x, y, indexing="ij")
    F = asymptotic_function(X, Y, c)
    Fxx = (F[2:, 1:-1] - 2 * F[1:-1, 1:-1] + F[:-2, 1:-1]) / h**2
    Fyy = (F[1:-1, 2:] - 2 * F[1:-1, 1:-1] + F[1:-1, :-2]) / h**2
    assert np.abs(Fxx + (1 - c * c) * Fyy).max() < 1e-3 * np.abs(Fxx).max()


def test_newton_converges_quadratically_to_a_nontrivial_solution():
    s, r = _solve(12, 0.3)
    assert r.iterations <= 6 and r.residual_inf[-1] < 1e-10
    assert r.residual_inf[-2] < 1e-3 and r.residual_inf[-3] > 1e-4 * r.residual_inf[-2]**0.5
    assert 2.0 < r.U[0, 0] < 2.2 and r.U[0, 0] == r.U.max() and 0.19 < r.mu < 0.21
    free = np.zeros(r.U.size, bool)
    free[s.free] = True
    assert np.abs(s.residual(r.U).ravel()[free]).max() < 1e-10
    # the outer rows hold mu F, and mu is its least-squares fit on the ring
    assert np.allclose(r.U.ravel()[s.fixed], r.mu * s.F[s.fixed]) and abs(s.fit_mu(r.U) - r.mu) < 1e-12
    # the tail: U ~ mu F at the edge of the free region, to 15 % there
    j = s.ny - s.border - 1
    assert abs(r.U[0, j] / (r.mu * s.F.reshape(r.U.shape)[0, j]) - 1) < 0.15


def test_fourth_order_in_h_and_box_size():
    U = {}
    for h in (0.4, 0.2, 0.1):
        k = int(round(0.4 / h))
        U[h] = _solve(12, h)[1].U[::k, ::k]
    ratio = np.abs(U[0.4] - U[0.2]).max() / np.abs(U[0.2] - U[0.1]).max()
    assert 12 < ratio < 20
    err = {}
    for bnd in ("asymptotic", "zero"):
        a, b = (_solve(L, 0.2, boundary=bnd)[1].U[:51, :51] for L in (14, 28))
        err[bnd] = np.abs(a - b).max()
    assert err["asymptotic"] < 5e-5 and err["zero"] > 10 * err["asymptotic"]


def test_agrees_with_the_matlab_elliptic_solver():
    """who_10_bt3_c045_h04_ord8.mat: sol_ch_v8 on [-10, 10]^2, h = 0.4, order 8. Its far-field
    constants c1, c2 = 0.2042, 0.2041; its peak 2.104 is 0.027 above the converged 2.077 (h = 0.4)."""
    import scipy.io as sio
    path = os.path.join(HERE, "..", "..", "..", "BEEliptic", "Boussinesq2D", "who_10_bt3_c045_h04_ord8.mat")
    if not os.path.exists(path):
        pytest.skip("elliptic workspace not in the repository")
    d = sio.loadmat(path)
    s, r = _solve(10, 0.2)
    _, _, U = s.full(r.U)
    assert np.abs(U[::2, ::2] - d["bigU"]).max() < 0.03
    assert abs(r.mu - float(d["c1"][0, 0])) < 2e-3


def test_time_stepping_translates_the_soliton():
    c, h = 0.45, 0.2
    s, r = _solve(16, h)
    x, y, u, ut = s.initial_condition(r)
    assert np.allclose(u, u[::-1]) and np.allclose(u, u[:, ::-1]) and np.allclose(ut, -ut[:, ::-1])
    cells = 9                                           # c t = 9 h at t = 4
    shifted = np.zeros_like(u)
    shifted[:, cells:] = u[:, :-cells]
    inner = (slice(15, -15), slice(15, -15))
    dev = {}
    ub, utb = best_fit(x, y, c, 3.0)
    for name, (a, b) in (("newton", (u, ut)), ("bestfit", (ub, utb / np.sqrt(3.0)))):
        res = TaylorZeroBndSolver(x, y, h / 2, cells * h / c, -1.0, 3.0, 1.0, order=4, verbose=False).run(a, b)
        ref = shifted if name == "newton" else np.concatenate([np.zeros_like(a[:, :cells]), a[:, :-cells]], axis=1)
        dev[name] = np.abs(res.u_end - ref)[inner].max()
    assert dev["newton"] < 0.02 and dev["bestfit"] > 20 * dev["newton"]


def test_continuation_in_c_near_the_limit():
    """beta c^2 -> 1: Newton from the best-fit formula fails, continuation from a smaller speed works."""
    direct = SolitonNewtonSolver(20, 20, 0.4, 0.55).solve(verbose=False)
    assert not direct.converged
    s, r = solve_soliton(20, 20, 0.4, 0.55, verbose=False)
    assert r.converged and s.c == 0.55 and 1.5 < r.U[0, 0] < 2.0     # h = 0.4 is coarse here: 1.87 at h = 0.2
    with pytest.raises(ValueError):
        SolitonNewtonSolver(20, 20, 0.4, 0.6)           # beta c^2 > 1


def test_best_fit_angular_correction():
    """The beta-dependent part of the cos(2 theta) term: nothing for beta = 1; for beta = 3 the formula
    with it is closer to the soliton (c = 0.3: 0.037 against 0.086) and u_t is still -c sqrt(beta) du/dy."""
    s, r = _solve(16.0, 0.2, c=0.3, order=4)
    new, old = s.best_fit_guess(), u_best_fit(s.X, s.Y, 0.3, 3.0, angular_fix=False)
    assert np.abs(new - r.U).max() < 0.05 < 0.08 < np.abs(old - r.U).max()
    assert np.array_equal(u_best_fit(s.X, s.Y, 0.3, 1.0), u_best_fit(s.X, s.Y, 0.3, 1.0, angular_fix=False))
    x, y, d = np.linspace(-6, 6, 25), np.linspace(-6, 6, 25) + 0.013, 1e-4
    u, ut = best_fit(x, y, 0.45, 3.0)
    uy = (best_fit(x, y + d, 0.45, 3.0)[0] - best_fit(x, y - d, 0.45, 3.0)[0]) / (2 * d)
    assert np.abs(ut + 0.45 * np.sqrt(3.0) * uy).max() < 1e-5
