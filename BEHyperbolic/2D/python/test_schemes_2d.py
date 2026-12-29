"""Self-checks of the 2D port. Run:  py -3.14 -m pytest test_schemes_2d.py"""
import os

import numpy as np
import pytest
import scipy.sparse as sp

from energy_save import EnergySaveZeroBndSolver
from ic_2d import best_fit, load_elliptic_mat, mesh
from taylor_zero_bnd import TaylorZeroBndSolver
from utils import (Laplace2D, fin_diff_matrix, fin_diff_matrix_zero_bnd, first_derivative_matrix_zero_bnd,
                   grid, integral)

HERE = os.path.dirname(os.path.abspath(__file__))


def _pulse(x, y, amp=0.5, vy=0.3):
    """A smooth localized pulse and a velocity (moving along y)."""
    X, Y = mesh(x, y)
    u = amp * np.exp(-(X**2 + Y**2) / 4.0)
    return u, vy * Y / 2.0 * u


def test_matrices_match_matlab_helpers():
    D = fin_diff_matrix_zero_bnd(12, 4)
    assert np.allclose(D[0, :5], [-38 / 15, 29 / 20, -2 / 15, 1 / 120, 0])
    assert np.allclose(D[1, :5], [4 / 3, -5 / 2, 4 / 3, -1 / 12, 0])
    assert np.allclose(D[5, 3:8], [-1 / 12, 4 / 3, -5 / 2, 4 / 3, -1 / 12])
    assert np.allclose(D[-1, -4:], [1 / 120, -2 / 15, 29 / 20, -38 / 15])
    D = fin_diff_matrix_zero_bnd(14, 6)
    assert np.allclose(D[0, :6], [-327 / 140, 191 / 168, 167 / 1134, -1 / 7, 19 / 420, -77 / 13331])
    assert np.allclose(D[2, :6], [-3 / 20, 3 / 2, -49 / 18, 3 / 2, -3 / 20, 1 / 90])
    assert np.allclose(D[-2, -6:], [-11 / 11340, 2 / 105, -5 / 28, 884 / 567, -235 / 84, 54 / 35])
    assert np.allclose(fin_diff_matrix_zero_bnd(9, 2), fin_diff_matrix(9, 2))
    S = fin_diff_matrix(12, 4)
    assert np.allclose(S, S.T) and np.allclose(S[0, :3], [-2.5, 4 / 3, -1 / 12])
    F = first_derivative_matrix_zero_bnd(12, 4)
    assert np.allclose(F[0, :4], [4, -3, 4 / 3, -1 / 4]) and np.allclose(F[-1, -4:], [-1 / 4, 4 / 3, -3, 4])
    assert np.allclose(F[5, 3:8], [1 / 12, -2 / 3, 0, 2 / 3, -1 / 12])


@pytest.mark.parametrize("order", [2, 4, 6])
@pytest.mark.parametrize("boundary", ["zero", "ghost"])
def test_fast_solver_inverts_the_operator(order, boundary):
    L = Laplace2D(41, 33, 0.25, order, boundary)
    F = np.random.default_rng(1).standard_normal((41, 33))
    for shift in (1.0, 0.0):
        Z = L.solve(F, shift)
        assert np.abs(shift * Z - L.apply(Z) - F).max() < 1e-10
    # the difference operator has the order it claims (away from the edges)
    x, y = grid(-2, 2, 0.1), grid(-1.6, 1.6, 0.1)
    X, Y = mesh(x, y)
    L = Laplace2D(x.size, y.size, 0.1, order, boundary)
    f = np.sin(X) * np.cos(2 * Y)
    err = np.abs(L.apply(f) + 5 * f)[8:-8, 8:-8].max()
    assert err < {2: 2e-2, 4: 1e-4, 6: 5e-7}[order]


def test_integral_rules():
    x = grid(0, 2, 0.05)
    X, Y = mesh(x, x)
    f = np.sin(X) * np.exp(2 * Y)
    exact = (1 - np.cos(2)) * (np.exp(4) - 1) / 2
    e2, e4, e6 = (abs(integral(f, 0.05, o) - exact) for o in (2, 4, 6))
    assert e2 < 5e-2 and e4 < 1e-4 and e6 < 1e-7 and e6 < e4 < e2


@pytest.mark.parametrize("order", [2, 4, 6])
@pytest.mark.parametrize("beta_at_utt", [True, False])
def test_taylor_u_tt_satisfies_the_discrete_equation(order, beta_at_utt):
    """u_tt of Calc_der2d against the equation written with Kronecker matrices (no fast solver):
    m (I - D) u_tt = D [beta u - D u + alpha beta u^2]."""
    h, alpha, beta = 0.5, -1.5, 3.0
    x, y = grid(-4, 4, h), grid(-3, 3, h)
    u, ut = _pulse(x, y)
    s = TaylorZeroBndSolver(x, y, 0.01, 1.0, alpha, beta, 1.0, order=order, beta_at_utt=beta_at_utt,
                            verbose=False)
    d = s.derivatives(u, ut)
    assert len(d) == order + 2
    Dx, Dy = fin_diff_matrix_zero_bnd(x.size, order), fin_diff_matrix_zero_bnd(y.size, order)
    D = (sp.kron(Dx, sp.identity(y.size)) + sp.kron(sp.identity(x.size), Dy)) / h**2      # row-major [ix, iy]
    m = beta if beta_at_utt else 1.0
    for k in (0, 1):                                    # the equation and its first time derivative
        w = d[k].ravel()
        sq = (u * u if k == 0 else 2 * u * ut).ravel()
        rhs = D @ (beta * w - D @ w + alpha * beta * sq)
        lhs = m * (d[k + 2].ravel() - D @ d[k + 2].ravel())
        assert np.abs(lhs - rhs).max() < 1e-9 * max(1.0, np.abs(rhs).max())


@pytest.mark.parametrize("beta_at_utt", [True, False])
def test_linear_mode_oscillates_with_the_discrete_frequency(beta_at_utt):
    """alpha = 0: an eigenvector phi of Delta_h (eigenvalue -lam) gives u = cos(omega t) phi,
    omega^2 = (beta lam + lam^2) / (m (1 + lam))."""
    h, beta, T = 0.25, 3.0, 2.0
    x, y = grid(-2, 2, h), grid(-1.5, 1.5, h)
    m = beta if beta_at_utt else 1.0
    kw = dict(beta_at_utt=beta_at_utt, verbose=False)

    def mode(lap, i, j):
        phi = np.outer(lap.Px[:, i], lap.Py[:, j])
        lam = -lap.lam[i, j]
        return phi / np.abs(phi).max(), lam, np.sqrt((beta * lam + lam**2) / (m * (1 + lam)))

    # Taylor, order 6 (one-sided rows at the edges): a smooth eigenvector of its own operator
    s = TaylorZeroBndSolver(x, y, 0.05, T, 0.0, beta, 1.0, order=6, **kw)
    phi, lam, omega = mode(s.lap, -1, -2)
    assert 2.0 < lam < 6.0
    r = s.run(phi, 0 * phi)
    assert np.abs(r.u_end - np.cos(omega * T) * phi).max() < 1e-8
    assert np.abs(r.ut_end + omega * np.sin(omega * T) * phi).max() < 1e-8
    # 3-point operator: the eigenvectors are sines, lam = 4 sin^2(.)/h^2 in each direction
    lap = Laplace2D(x.size, y.size, h, 2, "ghost")
    phi, lam, omega = mode(lap, -1, -2)
    Lx, Ly = x[-1] - x[0] + 2 * h, y[-1] - y[0] + 2 * h
    assert abs(lam - (4 * np.sin(np.pi * h / (2 * Lx))**2 + 4 * np.sin(np.pi * h / Ly)**2) / h**2) < 1e-12
    exact = np.cos(omega * T) * phi
    errs = [np.abs(EnergySaveZeroBndSolver(x, y, tau, T, 0.0, beta, 1.0, **kw).run(phi, 0 * phi).u_end
                   - exact).max() for tau in (0.05, 0.025)]
    assert errs[0] < 5e-3 and 3.6 < errs[0] / errs[1] < 4.4          # second order in tau


@pytest.mark.parametrize("order,ratio", [(2, 4.0), (4, 16.0), (6, 64.0)])
def test_taylor_order_in_tau(order, ratio):
    h = 0.5
    x, y = grid(-8, 8, h), grid(-8, 8, h)
    u, ut = _pulse(x, y)
    taus = {2: (0.1, 0.05, 0.025), 4: (0.2, 0.1, 0.05), 6: (0.4, 0.2, 0.1)}[order]
    sol = [TaylorZeroBndSolver(x, y, tau, 2.0, -1.0, 3.0, 1.0, order=order, verbose=False).run(u, ut).u_end
           for tau in taus]
    got = np.abs(sol[0] - sol[1]).max() / np.abs(sol[1] - sol[2]).max()
    assert 0.8 * ratio < got < 1.25 * ratio


def test_conservative_scheme_conserves_its_energy():
    h = 0.5
    x, y = grid(-10, 10, h), grid(-9, 9, h)
    u, ut = _pulse(x, y, amp=1.0)
    for beta_at_utt in (True, False):
        s = EnergySaveZeroBndSolver(x, y, 0.1, 5.0, -1.0, 3.0, 1.0, beta_at_utt=beta_at_utt, verbose=False)
        r = s.run(u, ut)
        assert np.ptp(r.energy) < 1e-11 * abs(r.energy[0])
        assert max(r.picard_iterations) <= 25
        # the present BEEngine.GetEnergy differs from the invariant by (beta - 1) tau^2 |vt|^2 / 2
        vt = (s.cur - s.prev) / s.tau
        assert abs(s.energy() - s.energy_matlab() - (3.0 - 1) * s.tau**2 * h**2 * np.sum(vt * vt) / 2) < 1e-12
    s = EnergySaveZeroBndSolver(x, y, 0.1, 1.0, -1.0, 1.0, 1.0, verbose=False)
    s.run(u, ut)
    assert abs(s.energy() - s.energy_matlab()) < 1e-12              # beta = 1: the same


def test_taylor_and_conservative_agree():
    """Same space discretisation (order 2), so the difference is the time error of the conservative
    scheme: O(tau^2)."""
    h = 0.5
    x, y = grid(-10, 10, h), grid(-10, 10, h)
    u, ut = _pulse(x, y)
    ref = TaylorZeroBndSolver(x, y, 0.0125, 3.0, -1.0, 3.0, 1.0, order=2, verbose=False).run(u, ut).u_end
    d = [np.abs(EnergySaveZeroBndSolver(x, y, tau, 3.0, -1.0, 3.0, 1.0, verbose=False).run(u, ut).u_end
                - ref).max() for tau in (0.1, 0.05)]
    assert d[0] < 2e-3 and 3.3 < d[0] / d[1] < 4.7


def test_beta_at_utt_is_a_change_of_the_time_scale():
    """u(t) of beta (I - D) u_tt = ... equals u(t / sqrt(beta)) of (I - D) u_tt = ... (u_t scaled too)."""
    h, beta = 0.5, 4.0
    x, y = grid(-8, 8, h), grid(-8, 8, h)
    u, ut = _pulse(x, y)
    a = TaylorZeroBndSolver(x, y, 0.1, 2.0, -1.0, beta, 1.0, order=4, verbose=False).run(u, ut)
    b = TaylorZeroBndSolver(x, y, 0.05, 1.0, -1.0, beta, 1.0, order=4, beta_at_utt=False,
                            verbose=False).run(u, ut * 2.0)
    assert np.abs(a.u_end - b.u_end).max() < 1e-12
    assert np.abs(a.ut_end * 2.0 - b.ut_end).max() < 1e-12


def test_best_fit_time_derivative_is_a_translation_along_y():
    """dudt2d_mat3_vc_v2 = -c sqrt(beta) du/dy of u_ex2d_mat_vc (checked where u is not small)."""
    h, c, beta = 0.02, 0.45, 3.0
    x, y = grid(-2, 2, h), grid(-2, 2, h)
    u, ut = best_fit(x, y, c, beta)
    uy = np.gradient(u, h, axis=1)
    inner = (slice(5, -5), slice(5, -5))
    mask = np.zeros(u.shape, bool)
    mask[inner] = True
    X, Y = mesh(x, y)
    mask &= X**2 + Y**2 > 0.05                     # the formula is 0/0 at the origin
    assert np.abs(ut + c * np.sqrt(beta) * uy)[mask].max() < 2e-3 * np.abs(ut).max()
    assert np.isfinite(u).all() and np.isfinite(ut).all() and abs(u.max() - 2.158) < 1e-3


def test_load_elliptic_workspace():
    path = os.path.join(HERE, "..", "..", "..", "BEEliptic", "Boussinesq2D", "who_10_bt3_c045_h04_ord8.mat")
    if not os.path.exists(path):
        pytest.skip("elliptic workspace not in the repository")
    with pytest.raises(ValueError):
        load_elliptic_mat(path)                    # order 8 in the file
    ic = load_elliptic_mat(path, order=2)
    assert ic["u"].shape == (51, 51) and ic["h"] == 0.4 and ic["c"] == 0.45
    assert (ic["alpha"], ic["beta1"], ic["beta2"]) == (-1.0, 3.0, 1.0)
    u, ut, h = ic["u"], ic["ut"], ic["h"]
    assert np.abs(ut[:, 1:-1] + ic["c"] * (u[:, 2:] - u[:, :-2]) / (2 * h)).max() < 1e-14      # u_t = -c u_y
    ic = load_elliptic_mat(path, order=4, bnd_cut=0.8)
    assert ic["u"].shape == (47, 47) and ic["x"][0] == -9.2
    r = TaylorZeroBndSolver(ic["x"], ic["y"], 0.2, 1.0, ic["alpha"], ic["beta1"], ic["beta2"], order=4,
                            verbose=False).run(ic["u"], ic["ut"])
    assert np.isfinite(r.u_end).all() and abs(r.max_v[-1] - np.abs(ic["u"]).max()) < 0.2


def _matlab_object_arrays(path):
    """The numeric arrays held by the MATLAB objects of a v5 .mat file, in the order of storage.
    scipy.io.loadmat does not decode objects; their data is in the '__function_workspace__' variable,
    itself a MAT-file stream, read here with scipy's own (private) reader."""
    import io
    import struct
    import scipy.io as sio
    from scipy.io.matlab._mio5 import MatFile5Reader
    raw = sio.loadmat(path)["__function_workspace__"].tobytes()
    header = b"MATLAB 5.0 MAT-file".ljust(124) + struct.pack("<H", 0x0100) + b"IM"
    stream = io.BytesIO(header + raw[8:])
    reader = MatFile5Reader(stream, struct_as_record=True)
    reader.initialize_read()
    stream.seek(128)
    hdr, _ = reader.read_var_header()
    out = []

    def walk(o):
        if isinstance(o, np.ndarray):
            if o.dtype == object:
                for e in o.ravel():
                    walk(e)
            elif o.dtype.names:
                for n in o.dtype.names:
                    walk(o[n])
            elif o.dtype.kind == "f":
                out.append(o)
    walk(reader.read_var_array(hdr, process=False))
    return out


def test_conservative_scheme_reproduces_the_saved_matlab_run():
    """Hyper_15_bt3_c042_h050_O(h^2).mat: a run of BEEngineEnergySaveZeroBnd saved in 2015 (equation
    without beta at u_tt), with its initial condition inside the saved objects. The first 20 steps
    here; the whole run (600 steps, 3 minutes) agrees with the saved solution at t = 15 to 1.1e-11."""
    import warnings
    import scipy.io as sio
    path = os.path.join(HERE, "..", "OOPDesign", "Hyper_15_bt3_c042_h050_O(h^2).mat")
    if not os.path.exists(path):
        pytest.skip("saved MATLAB workspace not in the repository")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        saved = sio.loadmat(path)
        try:
            big = [a for a in _matlab_object_arrays(path) if a.shape == (601, 601)]
        except Exception as e:                      # scipy internals changed
            pytest.skip(f"cannot decode the MATLAB objects: {e}")
    u0, ut0 = big[0], big[1]                        # WaveFactory.u_t0, dudt_t0
    x, y, tau = saved["x"].ravel(), saved["y"].ravel(), float(saved["tau"][0, 0])
    assert abs(np.abs(u0).max() - saved["max_v"][0, 0]) < 1e-15 and tau == 0.025
    s = EnergySaveZeroBndSolver(x, y, tau, 20 * tau, -1.0, 3.0, 1.0, beta_at_utt=False, verbose=False)
    r = s.run(u0, ut0)
    # MATLAB: max_v(k) is the maximum of the layer at k tau (k >= 2), EN the energy
    assert np.abs(saved["max_v"][0, 1:20] - r.max_v[1:20]).max() < 1e-11
    assert abs(r.energy[-1] - saved["EN"][0, 0]) < 1e-9 and np.ptp(r.energy) < 1e-11
