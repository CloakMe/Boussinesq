"""Self-checks of the two-wave pq solver. Run:  py -3.14 -m pytest test_pq_2d.py   (1 minute)"""
import warnings

import numpy as np
import pytest

from compare_ts_pq_2d import compare_with_time_stepping
from pq_solver_2d import BoussinesqPQ2DSolver, SolitonProfile, line_matrix
from soliton_newton import (central_coeff, even_matrix, even_matrix_nodes, fd_weights, solve_soliton,
                            stretched_grid)

warnings.filterwarnings("ignore")
C, BETA = 0.9, 1.0


class _NoWave:
    """Stands for the soliton when only the operator is tested."""
    def __init__(self, x):
        self.x, self.U, self.mu = x, np.zeros((x.size, 2)), 0.0

    def __call__(self, xi):
        return np.zeros((self.x.size,) + np.shape(xi))


@pytest.fixture(scope="module")
def profile():
    sol, res = solve_soliton(16, 13, 1.0, C, beta1=BETA, order=4, hy=0.5, verbose=False)
    assert res.converged
    return SolitonProfile(sol, res)


@pytest.fixture(scope="module")
def causal(profile):
    s = BoussinesqPQ2DSolver(16, 1.0, 9, 0.5, C, beta1=BETA, order=4, boundary="causal", profile=profile)
    return s, s.solve(verbose=False)


def test_line_matrix_and_profile(profile):
    h = 0.1
    p = h * np.arange(-30, 31)
    for m, f in ((1, -np.sin(p)), (2, -np.cos(p)), (3, np.sin(p)), (4, np.cos(p))):
        assert np.abs(line_matrix(p.size, h, m, 4) @ np.cos(p) - f)[4:-4].max() < 3e-5
    S = profile(np.array([0.0, 0.5, -0.5, 0.26, 30.0]))
    assert np.allclose(S[:, 0], profile.U[:, 0]) and np.allclose(S[:, 1], S[:, 2])
    assert np.all(S[0, 3] < S[0, 0]) and abs(S[0, 4]) < 5e-3                 # the tail mu F far away


@pytest.mark.parametrize("boundary", ["soliton", "causal"])
def test_operator_is_the_equation(boundary):
    """G_h(u) against the equation for u = cos(a x) cos(b (y - y0)) cos(w (t - t0)), fourth order."""
    beta, alpha, c, a, b, w = 1.3, -1.0, 0.7, 0.6, 0.8, 0.5
    err = []
    for h in (0.5, 0.25):
        x = h * np.arange(int(6 / h) + 1)
        s = BoussinesqPQ2DSolver(6, h, 5, h, c, alpha, beta, 1.0, order=4, profile=_NoWave(x),
                                 boundary=boundary, symmetry="none")
        X, P, Q = np.meshgrid(s.x, s.p, s.p, indexing="ij")
        Y, T = (P + Q) / 2 - 0.3, (Q - P) / (2 * c) - 0.2
        u = np.cos(a * X) * np.cos(b * Y) * np.cos(w * T)
        k2 = a * a + b * b
        lap_u2 = np.cos(w * T)**2 * (-2 * a * a * np.cos(2 * a * X) * np.cos(b * Y)**2
                                     - 2 * b * b * np.cos(2 * b * Y) * np.cos(a * X)**2)
        G = -k2 * beta * u - k2 * k2 * u + alpha * beta * lap_u2 + beta * w * w * (1 + k2) * u
        inner = s.free_mask()
        if boundary == "causal":            # the ghost rule (U constant along the normal) does not hold for u
            inner[:, :3, :] = False
            inner[:, :, -3:] = False
        err.append(np.abs(s.residual(u) - G)[inner].max())
        if h == 0.25:
            yk, uk, utk = s.at_time(u, 3)
            Xk, Yk = np.meshgrid(s.x, yk - 0.3, indexing="ij")
            tk = 3 * h / c - 0.2
            assert np.abs(uk - np.cos(a * Xk) * np.cos(b * Yk) * np.cos(w * tk)).max() < 1e-13
            assert np.abs(utk + w * np.cos(a * Xk) * np.cos(b * Yk) * np.sin(w * tk))[:, 3:-3].max() < 5e-5
    assert err[1] < 1e-3 and 10 < err[0] / err[1] < 22


@pytest.mark.parametrize("boundary", ["soliton", "causal"])
def test_one_wave_and_two_waves_without_interaction(profile, boundary):
    s = BoussinesqPQ2DSolver(16, 1.0, 9, 0.5, C, beta1=BETA, order=4, boundary=boundary, profile=profile)
    free = s.free_mask()
    one = profile(np.broadcast_to(s.p[:, None], (s.n, s.n)))        # S(x, p): solves the single-wave equation
    if boundary == "soliton":
        assert np.abs(s.residual(one)[free]).max() < 1e-9
    B = s.two_solitons()
    assert np.abs(s.residual(B)[free]).max() > 1.0                  # the sum is not a solution
    s.interaction = 0.0                                             # but it is one without the interaction term
    assert np.abs(s._residual(s._full(s._unknowns(B)))).max() < 1e-9
    assert np.abs(s._full(s._unknowns(B))[s._box] - B.ravel()).max() == 0.0
    s.interaction = 1.0


def test_causal_newton_converges_quadratically(causal):
    s, r = causal
    assert r.converged and r.iterations <= 5
    assert r.residual_inf[-1] < 1e-9 and r.residual_inf[-2] < 1e-3
    U, B = r.U, s.two_solitons()
    assert np.abs(s.residual(U)[s.free_mask()]).max() < 1e-9
    assert np.abs(U - U[:, ::-1, ::-1].transpose(0, 2, 1)).max() < 1e-12      # even in y
    assert np.abs(U - U.transpose(0, 2, 1)).max() > 0.2                       # not even in t
    i0 = (s.n - 1) // 2
    assert U[0, i0, i0] > B[0, i0, i0] + 0.1                # higher than the sum at the centre
    assert np.abs(U - B)[:, :, :6].max() < 0.02             # before the collision: the two solitons
    with pytest.raises(ValueError):
        BoussinesqPQ2DSolver(16, 1.0, 9, 0.5, C, beta1=BETA, boundary="causal", symmetry="xt", profile=s.profile)


def test_causal_solution_agrees_with_time_stepping(causal):
    s, r = causal
    rows = compare_with_time_stepping(s, r.U, 8, every=4, verbose=False)
    assert rows[0]["deviation"] < 1e-12
    for row in rows[1:]:                                    # h = 0.5 is coarse: 5 % of the peak
        assert row["deviation"] < 0.06 and row["deviation"] < 0.3 * max(row["interaction_ts"], 0.05)
    assert rows[-1]["interaction_ts"] > 0.2                 # the collision is far from elastic


def test_stretched_x_grid():
    assert np.allclose(fd_weights(0.0, [-2.0, -1.0, 0.0, 1.0, 2.0], 2), central_coeff(2, 4))
    x = 0.5 * np.arange(20)
    for m in (2, 4):                                        # on a uniform grid: the same matrix
        assert np.abs((even_matrix_nodes(x, m, 4) - even_matrix(20, 0.5, m, 4)).toarray())[:-3].max() < 1e-12
    xs = stretched_grid(40, 1.0, 8, 1.2)
    assert xs.size == 20 and np.allclose(xs[:9], np.arange(9)) and 40 <= xs[-1] < 48
    assert np.allclose(np.diff(xs)[8:] / np.diff(xs)[7:-1], 1.2)
    assert np.allclose(stretched_grid(4, 0.5, 8, 1.2), 0.5 * np.arange(9))
    fine = stretched_grid(20, 0.25, 4, 1.2**0.5)
    f = np.cos(0.5 * fine)
    assert np.abs(even_matrix_nodes(fine, 2, 4) @ f + f / 4)[:-3].max() < 1e-3
    assert np.abs(even_matrix_nodes(fine, 4, 4) @ f - f / 16)[:-4].max() < 1e-3
    # the single soliton: 20 stretched nodes against 48 uniform ones
    kw = dict(beta1=BETA, hy=0.5, verbose=False)
    (_, a), (_, b) = solve_soliton(0, 13, 1.0, C, x=xs, **kw), solve_soliton(47, 13, 1.0, C, **kw)
    assert a.converged and b.converged and np.abs(a.U[:9] - b.U[:9]).max() < 3e-3 and a.U[0, 0] > 0.6
    assert abs(a.U[-1, 0]) < 0.01 * a.U[0, 0]               # the x side is in the far tail


def test_causal_on_stretched_x_grid():
    xs = stretched_grid(40, 1.0, 8, 1.2)
    s = BoussinesqPQ2DSolver(0, 1.0, 9, 0.5, C, beta1=BETA, order=4, boundary="causal", x=xs)
    r = s.solve(verbose=False)
    assert r.converged and r.iterations <= 5 and s.x[-1] > 40
    rows = compare_with_time_stepping(s, r.U, 8, every=4, verbose=False)
    assert max(row["deviation"] for row in rows) < 0.06
    assert max(abs(row["where"][0]) for row in rows[1:]) < 10      # the difference is at the waves, not at the side
