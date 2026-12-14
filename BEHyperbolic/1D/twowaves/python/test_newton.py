"""Self-checks for the Newton solver. Run:  python test_newton.py   (or pytest)."""
import numpy as np
import scipy.sparse as sp

from fd_operators import (finite_difference_coeff, even_band_matrix,
                          x_derivative_even, t_derivative_even, residual_xte)
from newton_solver import BoussinesqNewtonSolver

RNG = np.random.default_rng(1)
SX, ST, H, TT = 25, 15, 0.5, 0.4
BT1, BT2, AL, BT_EXT, THETA = 1.0, 1.0, 3.0, 0.1, 1.0


def _setup(order=3):
    nodes = list(range(-(order // 2), order // 2 + 1))
    d2x = finite_difference_coeff(nodes, 2) / H**2
    d2t = finite_difference_coeff(nodes, 2) / TT**2
    s = BoussinesqNewtonSolver(SX, ST, H, TT, BT1, BT2, AL, BT_EXT, d2x, d2t, THETA)
    x = np.arange(SX) * H - 4.0
    t = np.arange(ST) * TT
    U = (-1.2 / np.cosh(0.4 * x[:, None]) ** 2 * np.cos(0.3 * t[None, :])
         + 0.05 * RNG.standard_normal((SX, ST)))
    return s, d2x, d2t, U


def test_fd_coefficients():
    assert np.allclose(finite_difference_coeff([-1, 0, 1], 2), [1, -2, 1])
    assert np.allclose(finite_difference_coeff([-2, -1, 0, 1, 2], 2), [-1/12, 4/3, -5/2, 4/3, -1/12])


def test_band_matrix_matches_mirror_padding():
    for order in (3, 5, 7):
        nodes = list(range(-(order // 2), order // 2 + 1))
        band = finite_difference_coeff(nodes, 2)
        U = RNG.standard_normal((SX, ST))
        assert np.allclose(even_band_matrix(band, SX) @ U, x_derivative_even(U, band))
        assert np.allclose((even_band_matrix(band, ST) @ U.T).T, t_derivative_even(U, band))


def test_band_matrix_3pt_matches_matlab_layout():
    # GenerateBandDiagMatrix([1 -2 1], 4, 'dudxZero', 'dudxZero') by hand
    expected = np.array([[-2, 2, 0, 0], [1, -2, 1, 0], [0, 1, -2, 1], [0, 0, 2, -2]], float)
    assert np.allclose(even_band_matrix([1, -2, 1], 4).toarray(), expected)


def test_residual_equals_getresidual_xte():
    for order in (3, 5):
        s, d2x, d2t, U = _setup(order)
        ref = residual_xte(U, BT1 / BT2, BT_EXT, AL * THETA, d2x, d2t)
        assert np.abs(s.residual(U) - ref).max() < 1e-11 * np.abs(ref).max()


def test_jacobian_against_finite_differences():
    s, _, _, U = _setup()
    u = U.ravel(order="F")
    v = RNG.standard_normal(u.size)
    e = 1e-6
    fd = (s.residual_vec(u + e * v) - s.residual_vec(u - e * v)) / (2 * e)
    Jv = s.jacobian(u) @ v
    assert np.abs(fd - Jv).max() < 1e-7 * np.abs(Jv).max()


def test_redundant_equation_and_singular_jacobian():
    s, _, _, U = _setup()
    wx = np.r_[0.5, np.ones(SX - 2), 0.5]
    wt = np.r_[0.5, np.ones(ST - 2), 0.5]
    w = np.kron(wt, wx)
    for _ in range(3):
        G = s.residual_vec(RNG.standard_normal(SX * ST))
        assert abs(w @ G) < 1e-11 * np.abs(G).max() * w.sum()
    J = s.jacobian(U.ravel(order="F")).toarray()
    assert np.linalg.matrix_rank(J) == J.shape[0] - 1


def test_newton_quadratic_convergence_manufactured():
    s, _, _, Ustar = _setup()
    f = s.residual(Ustar)
    # solve G(U) - f = 0 (exact solution Ustar) by shifting the residual
    orig = s.residual_vec
    fvec = f.ravel(order="F")
    s.residual_vec = lambda u: orig(u) - fvec
    U0 = Ustar + 0.1 * RNG.standard_normal(Ustar.shape)
    U0[-1, 0] = Ustar[-1, 0]           # anchor value of the exact solution
    r = s.solve(U0, eps=1e-9, max_iter=15, verbose=False)
    assert r.converged, r.message
    assert np.abs(r.U - Ustar).max() < 1e-9
    # quadratic convergence: once steps are small, step_k <= C * step_{k-1}^2
    steps = r.step_inf
    assert all(lam == 1.0 for lam in r.step_length[-3:])
    assert steps[-1] < 100 * steps[-2] ** 2, steps


def test_two_soliton_with_fixed_sides():
    """The 'xt' guess is the exact two-soliton for al=3, btExt=0: Newton must stay
    within O(h^2) of it and converge quadratically."""
    from approximate_solution import approximate_solution
    h = tt = 0.2
    x = np.arange(-40, 40 + h / 2, h)
    t = np.arange(0, 6 + tt / 2, tt)
    X, T = np.meshgrid(x, t, indexing="ij")
    c = 0.2862
    k = np.sqrt(0.5 - np.sqrt(1 - 4 * c**2) / 2)
    U0 = approximate_solution("xt", X, T, k, 0.5, 0.5, 0.25)
    d2 = finite_difference_coeff([-1, 0, 1], 2)
    s = BoussinesqNewtonSolver(x.size, t.size, h, tt, 1, 1, 3, 0.0, d2 / h**2, d2 / tt**2,
                               fixed_sides=("x_start", "x_end", "t_end"))
    r = s.solve(U0, eps=1e-10, verbose=False)
    assert r.converged and r.iterations <= 4, r.message
    assert np.abs(r.U - U0).max() < 1e-3 * np.abs(U0).max()
    assert np.allclose(r.U[:, -1], U0[:, -1]) and np.allclose(r.U[0], U0[0])


def test_bt_ext_continuation_reaches_target():
    """Continuation 0 -> 0.5 on a small grid: every accepted step is a converged
    solution of G = 0 at its own btExt, and the fixed nodes keep the guess values."""
    from approximate_solution import approximate_solution
    from continuation import bt_ext_continuation
    h = tt = 0.25
    x = np.arange(-30, 30 + h / 2, h)
    t = np.arange(0, 5 + tt / 2, tt)
    X, T = np.meshgrid(x, t, indexing="ij")
    c = 0.2862
    k = np.sqrt(0.5 - np.sqrt(1 - 4 * c**2) / 2)
    U0 = approximate_solution("xt", X, T, k, 0.5, 0.5, 0.25)
    d2 = finite_difference_coeff([-1, 0, 1], 2)
    s = BoussinesqNewtonSolver(x.size, t.size, h, tt, 1, 1, 3, 0.0, d2 / h**2, d2 / tt**2,
                               fixed_sides=("x_start", "x_end", "t_end"))
    r = bt_ext_continuation(s, U0, bt_to=0.5, step=0.1, verbose=False)
    assert r.completed, r.message
    assert r.bt_ext[0] == 0.0 and abs(r.bt_ext[-1] - 0.5) < 1e-14
    for b, U in zip(r.bt_ext, r.solutions):
        s.set_bt_ext(b)
        G = s.residual(U).ravel(order="F")
        G[s.fixed] = 0.0
        assert np.abs(G).max() < 1e-9
        assert np.array_equal(U.ravel(order="F")[s.fixed], U0.ravel(order="F")[s.fixed])


if __name__ == "__main__":
    import sys
    tests = [v for k, v in list(globals().items()) if k.startswith("test_")]
    failed = 0
    for tst in tests:
        try:
            tst()
            print(f"PASS {tst.__name__}")
        except AssertionError as exc:
            failed += 1
            print(f"FAIL {tst.__name__}: {exc}")
    sys.exit(1 if failed else 0)
