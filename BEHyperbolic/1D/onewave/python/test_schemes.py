"""Self-checks of the onewave port. Run:  py -3.14 -m pytest test_schemes.py"""
import numpy as np

from conservative_v3 import conservative_v3
from taylor_v2 import taylor_v2
from utils import delta2, delta4
from ic_2waves import default_parameters, two_waves

P = default_parameters()


def _run(f, h, tau, t_end, **kw):
    x = -60 + h * np.arange(int(round(120 / h)) + 1)
    u0, ut0 = two_waves(x, 0.0, **P)
    return f(start_x=-60, end_x=60, h=h, tau=tau, t_end=t_end, beta1=1, beta2=1, alpha=-3,
             u_t0=u0, dudt_t0=ut0, verbose=False, **kw)


def test_matrices_match_matlab_helpers():
    D4 = delta4(7).toarray() * 12
    assert np.allclose(D4[0, :3], [-29, 16, -1]) and np.allclose(D4[1, :4], [16, -30, 16, -1])
    assert np.allclose(D4[3, 1:6], [-1, 16, -30, 16, -1]) and np.allclose(D4, D4.T)
    assert np.allclose(delta2(4).toarray(), [[-2, 1, 0, 0], [1, -2, 1, 0], [0, 1, -2, 1], [0, 0, 1, -2]])


def test_two_soliton_time_derivative_and_equation():
    """du/dt is the t-derivative of u; u solves u_tt = (u - u_xx - 3u^2)_xx (no u_xxtt)."""
    h, dt, t = 0.02, 1e-3, 3.0
    x = np.arange(-40, 40, h)
    u, ut = two_waves(x, t, **P)
    up, _ = two_waves(x, t + dt, **P)
    um, _ = two_waves(x, t - dt, **P)
    assert np.abs((up - um) / (2 * dt) - ut).max() < 1e-8
    dxx = lambda f: (f[2:] - 2 * f[1:-1] + f[:-2]) / h**2
    utt = (up - 2 * u + um) / dt**2
    inner = u[1:-1] - dxx(u) - 3 * u[1:-1] ** 2
    assert np.abs(utt[2:-2] - dxx(inner)).max() < 1e-3 * np.abs(utt).max()   # FD error 4e-5


def test_conservative_scheme_conserves_energy_and_mass():
    r = _run(conservative_v3, 0.4, 0.02, 2.0, sigma=0.75)
    assert np.ptp(r.energy) < 1e-11 * abs(r.energy[0])
    assert np.ptp(r.mass) < 1e-6


def test_taylor_is_fourth_order_in_tau():
    u = [_run(taylor_v2, 0.4, tau, 2.0).u_end for tau in (0.08, 0.04, 0.02)]
    ratio = np.abs(u[0] - u[1]).max() / np.abs(u[1] - u[2]).max()
    assert 13 < ratio < 19


def test_schemes_agree():
    a = _run(taylor_v2, 0.2, 0.01, 2.0).u_end
    b = _run(conservative_v3, 0.2, 0.005, 2.0, sigma=0.75).u_end
    assert np.abs(a - b).max() < 3e-3 * np.abs(a).max()      # measured 2.4e-4 (conservative O(h^2) error)


def _run_vesi(h, tau, t_end, **kw):
    from vesi import vesi
    x = -60 + h * np.arange(int(round(120 / h)) + 1)
    u0, _ = two_waves(x, 0.0, **P)
    u1, _ = two_waves(x, tau, **P)
    r = vesi(start_x=-60, end_x=60, h=h, tau=tau, sigma=0.75, t_end=t_end, alpha=-3.0,
             u_t0=u0, u_t1=u1, verbose=False, **kw)
    return r, np.abs(r.u_end - two_waves(x, r.t_final, **P)[0]).max()


def test_vesi_converges_to_the_exact_two_soliton():
    """Vesi solves the equation the IC_2Waves two-soliton solves: error O(tau^2 + h^2)."""
    (r1, e1), (r2, e2) = _run_vesi(0.4, 0.02, 3.0), _run_vesi(0.2, 0.01, 3.0)
    assert abs(r1.t_final - 3.0) < 1e-12 and abs(r2.t_final - 3.0) < 1e-12
    assert 3.5 < e1 / e2 < 4.5
    assert np.ptp(r2.energy) < 1e-7 * abs(r2.energy[0])


def test_vesi_without_picard_is_close():
    (_, e_p), (_, e_np) = _run_vesi(0.4, 0.02, 3.0), _run_vesi(0.4, 0.02, 3.0, picard=False)
    assert e_np < 2 * e_p


def _run_tv3(h, tau, t_end, **kw):
    from taylor_v3 import taylor_v3
    x = -60 + h * np.arange(int(round(120 / h)) + 1)
    u0, ut0 = two_waves(x, 0.0, **P)
    r = taylor_v3(start_x=-60, end_x=60, h=h, tau=tau, t_end=t_end, beta1=1, beta2=1, alpha=-3,
                  u_t0=u0, dudt_t0=ut0, verbose=False, **kw)
    return r, np.abs(r.u_end - two_waves(x, r.t_final, **P)[0]).max()


def test_taylor_v3_is_fourth_order_against_the_exact_two_soliton():
    (_, e1), (_, e2) = _run_tv3(0.4, 0.005, 3.0), _run_tv3(0.2, 0.002, 3.0)
    assert 13 < e1 / e2 < 19
    (_, f1), (_, f2) = _run_tv3(0.4, 0.005, 3.0, h_order=2), _run_tv3(0.2, 0.002, 3.0, h_order=2)
    assert 3.5 < f1 / f2 < 4.5


def test_taylor_v3_matlab_derivatives_are_first_order_in_tau():
    U = [_run_tv3(0.4, tau, 2.0, derivatives="matlab")[0].u_end for tau in (0.004, 0.002, 0.001)]
    ratio = np.abs(U[0] - U[1]).max() / np.abs(U[1] - U[2]).max()
    assert 1.7 < ratio < 2.3


def _run_single(f, h, tau, t_end, **kw):
    from ic_2waves import single_wave
    x = -60 + h * np.arange(int(round(120 / h)) + 1)
    exact = lambda t: single_wave(x + 30, t, 3.0, -3.0, 1.0, 1.0)
    u0, ut0 = exact(0.0)
    r = f(start_x=-60, end_x=60, h=h, tau=tau, t_end=t_end, beta1=1, beta2=1, alpha=-3,
          u_t0=u0, dudt_t0=ut0, verbose=False, **kw)
    return np.abs(r.u_end - exact(r.t_final)[0]).max()


def test_single_soliton_solves_the_full_bpe():
    """u_ex: Taylor v2 converges to it at 4th order, the conservative scheme at 2nd."""
    e1, e2 = _run_single(taylor_v2, 0.4, 0.0025, 3.0), _run_single(taylor_v2, 0.2, 0.0025, 3.0)
    assert 13 < e1 / e2 < 19
    c1 = _run_single(conservative_v3, 0.4, 0.01, 3.0, sigma=0.75)
    c2 = _run_single(conservative_v3, 0.2, 0.005, 3.0, sigma=0.75)
    assert 3.5 < c1 / c2 < 4.5


def test_good_single_soliton_for_the_equation_without_u_xxtt():
    """single_wave_good: Taylor v3 converges to it at 4th order; it is the one-wave limit of IC_2Waves."""
    from taylor_v3 import taylor_v3
    from ic_2waves import single_wave_good
    errs = []
    for h in (0.4, 0.2):
        x = -60 + h * np.arange(int(round(120 / h)) + 1)
        exact = lambda t: single_wave_good(x + 30, t, 0.8, -3.0, 1.0, 1.0)
        u0, ut0 = exact(0.0)
        r = taylor_v3(start_x=-60, end_x=60, h=h, tau=0.002, t_end=3.0, beta1=1, beta2=1, alpha=-3,
                      u_t0=u0, dudt_t0=ut0, verbose=False)
        errs.append(np.abs(r.u_end - exact(r.t_final)[0]).max())
    assert 13 < errs[0] / errs[1] < 19
    k = 0.5                                     # wave 1 of the two-soliton pushed far away
    x = np.linspace(-20, 20, 4001)
    u2, _ = two_waves(x, 0.0, 1 / 3, k, -200.0, 0.0, 1, 1, 1)
    us, _ = single_wave_good(x - x[u2.argmax()], 0.0, -np.sqrt(1 - k * k), -3.0, 1.0, 1.0)
    assert np.abs(u2 - us).max() < 1e-4


def test_taylor_v3_stability_limit():
    """Explicit: stable up to tau ~ 0.53 h^2 (5-point); above it a warning, and divergence."""
    import warnings
    from taylor_v3 import taylor_v3, taylor_v3_tau_max
    h = 0.1
    assert abs(taylor_v3_tau_max(h) / h**2 - 0.53) < 0.01
    x = -60 + h * np.arange(1201)
    u0, ut0 = two_waves(x, 0.0, **P)
    kw = dict(start_x=-60, end_x=60, h=h, t_end=1.0, beta1=1, beta2=1, alpha=-3, u_t0=u0, dudt_t0=ut0,
              verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert "reached" in taylor_v3(tau=0.005, **kw).message
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert "diverges" in taylor_v3(tau=0.01, **kw).message
    assert any("stability limit" in str(m.message) for m in w)


def test_solver_classes():
    """The abstract base cannot be instantiated; a solver class gives the same result as its function."""
    import pytest
    from base import BE1DSolver
    from taylor_v3 import TaylorV3Solver, taylor_v3
    with pytest.raises(TypeError):
        BE1DSolver(-60, 60, 0.4, 0.01, 1.0, -3.0)
    x = -60 + 0.4 * np.arange(301)
    u0, ut0 = two_waves(x, 0.0, **P)
    a = TaylorV3Solver(-60, 60, 0.4, 0.01, 1.0, alpha=-3.0, verbose=False).run(u0, ut0)
    b = taylor_v3(-60, 60, 0.4, 0.01, 1.0, 1, 1, -3.0, u0, ut0, verbose=False)
    assert np.array_equal(a.u_end, b.u_end) and a.t_final == b.t_final == 1.0


def test_newton_ic_scaling():
    """ic_newton: a (p, q) file holding two non-interacting solitons of the Newton equation,
    U = S(p) + S(q), becomes two solitons of the onewave equation: single_wave (btExt > 0, full
    BPE, beta = btExt bt) or single_wave_good (btExt = 0), with c = v. Inside the square (spline)
    and outside it (formula), u and u_T."""
    import os, tempfile
    from ic_2waves import single_wave, single_wave_good
    from ic_newton import NewtonTwoWave
    v, al, theta = 0.95, 3.0, 1.0
    p = np.linspace(-40, 40, 201)
    Pg, Qg = np.meshgrid(p, p, indexing="ij")
    for bt_ext, bt1, bt2 in ((0.1, 1.0, 1.0), (0.3, 1.5, 2.0), (0.0, 1.0, 1.0), (0.0, 1.5, 2.0)):
        bt = bt1 / bt2
        A = -1.5 * (1 - v**2) / (theta * al)
        s = np.sqrt(bt * (1 - v**2) / (4 * (1 - bt_ext * bt * v**2)))
        U = A / np.cosh(s * Pg)**2 + A / np.cosh(s * Qg)**2
        with tempfile.TemporaryDirectory() as d:
            name = os.path.join(d, "pq.npz")
            np.savez(name, p=p, U=U, bt_ext=bt_ext, v=v, delta=0.0, al=al, bt1=bt1, bt2=bt2, theta=theta)
            ic = NewtonTwoWave(name)
        assert ic.full_bpe == (bt_ext > 0) and ic.alpha == theta * al and not ic.assumed
        X = np.linspace(-90, 90, 721) / ic.x_scale
        for T in (0.0, 0.3 * ic.T_mirror, ic.T_mirror):
            Ts = T + ic.t0 / ic.t_scale                      # time counted from the collision
            if ic.full_bpe:
                assert abs(ic.beta1 / ic.beta2 - bt_ext * bt) < 1e-15
                r, l = (single_wave(sg * X, Ts, v, ic.alpha, ic.beta1, ic.beta2) for sg in (1, -1))
            else:
                assert ic.beta1 == ic.beta2 == 1.0
                r, l = (single_wave_good(sg * X, Ts, v, ic.alpha, 1.0, 1.0) for sg in (1, -1))
            u, uT = ic(X, T)
            assert np.abs(u - r[0] - l[0]).max() < 1e-6 * abs(A)
            assert np.abs(uT - r[1] - l[1]).max() < 1e-5 * np.abs(r[1]).max()
