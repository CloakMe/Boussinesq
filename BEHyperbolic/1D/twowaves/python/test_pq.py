"""Self-checks for the (p, q) solver. Run:  python test_pq.py   (or pytest)."""
import numpy as np

from pq_solver import (BoussinesqPQNewtonSolver, bpe_soliton, fit_wave_centre, solve_consistent_phase,
                       two_soliton_pq)

RNG = np.random.default_rng(2)
K = 0.3
V = np.sqrt(1 - K**2)
AL, BT = 3.0, 1.0
GAMMA = AL * BT


def _solver(n=21, h=0.7, bt_ext=0.3, accuracy=2, symmetric=True):
    return BoussinesqPQNewtonSolver(n, h, V, 1.0, 1.0, AL, bt_ext, accuracy=accuracy, symmetric=symmetric)


def test_operator_matches_xt_equation_on_plane_wave():
    """U = cos(kx x + w t) written in p, q; the x-t residual is known exactly:
    G = (-bt w^2 + bt kx^2 - btExt bt kx^2 w^2 + kx^4) cos(th) + 2 gamma kx^2 cos(2 th).
    Checked away from the sides (mirror conditions do not hold for a plane wave)."""
    kx, w, bt_ext = 0.4, 0.3, 0.3
    errs = []
    for accuracy in (2, 4):
        for n, h in ((81, 0.4), (161, 0.2)):
            s = BoussinesqPQNewtonSolver(n, h, V, 1.0, 1.0, AL, bt_ext, accuracy=accuracy, symmetric=False)
            P, Q = np.meshgrid(s.p, s.p, indexing="ij")
            th = kx * (P + Q) / 2 + w * (Q - P) / (2 * V)
            G = ((-BT * w**2 + BT * kx**2 - bt_ext * BT * kx**2 * w**2 + kx**4) * np.cos(th)
                 + 2 * GAMMA * kx**2 * np.cos(2 * th))
            m = 4 * (n // 81)
            errs.append(np.abs(s.residual(np.cos(th)) - G)[m:-m, m:-m].max())
    assert 3.5 < errs[0] / errs[1] < 4.5       # second order
    assert 14 < errs[2] / errs[3] < 18         # fourth order
    assert errs[3] < 1e-4


def test_bpe_soliton_solves_the_equation():
    """A single wave U(p) = S(p) gives G = O(h^4) (4th-order differences), for every btExt.
    Interior only: near p = +-L the mirror meets the soliton tail, an O(tail/h^3) error."""
    for bt_ext in (0.0, 0.5, 1.0):
        errs = []
        for n, h in ((101, 0.8), (201, 0.4)):                  # L = 40
            s = BoussinesqPQNewtonSolver(n, h, V, 1.0, 1.0, AL, bt_ext, accuracy=4)
            P, _ = np.meshgrid(s.p, s.p, indexing="ij")
            m = n // 10
            errs.append(np.abs(s.residual(bpe_soliton(P, V, BT, bt_ext, GAMMA)))[m:-m].max())
        assert errs[0] / errs[1] > 6, (bt_ext, errs)     # 16 asymptotically; 7.4 at btExt = 1 (s*h = 0.4)


def test_operator_commutes_with_symmetries():
    s = _solver()
    U = RNG.standard_normal((s.n, s.n))
    G = s.residual(U)
    assert np.allclose(s.residual(U.T), G.T)                          # t -> -t
    assert np.allclose(s.residual(U[::-1, ::-1].T), G[::-1, ::-1].T)  # x -> -x
    Us = s.symmetrize(U)
    assert np.allclose(Us, Us.T) and np.allclose(Us, Us[::-1, ::-1].T)


def test_symmetry_options():
    """symmetry = 'xt', 'x', 't', 'none': the projection has exactly the symmetries asked for, and at
    btExt = 0 with soliton sides (even in x and t) Newton gives the same solution for all four."""
    U = RNG.standard_normal((21, 21))
    for sym, n_unknowns in (("xt", 121), ("x", 231), ("t", 231), ("none", 441)):
        s = BoussinesqPQNewtonSolver(21, 0.7, V, 1.0, 1.0, AL, 0.3, symmetry=sym)
        assert s.reps.size == n_unknowns
        Us = s.symmetrize(U)
        assert np.allclose(Us, Us.T) == ("t" in sym)
        assert np.allclose(Us, Us[::-1, ::-1].T) == ("x" in sym)
    assert BoussinesqPQNewtonSolver(21, 0.7, V, 1.0, 1.0, AL, 0.3, symmetric=False).symmetry == "none"
    sols = []
    for sym in ("xt", "x", "t", "none"):
        s = BoussinesqPQNewtonSolver(81, 1.0, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="soliton",
                                     delta=0.5866, symmetry=sym)
        P, Q = np.meshgrid(s.p, s.p, indexing="ij")
        r = s.solve(two_soliton_pq(P, Q, V, BT, GAMMA), eps=1e-11, verbose=False)
        assert r.converged, (sym, r.message)
        sols.append(r.U)
    for U1 in sols[1:]:
        assert np.abs(U1 - sols[0]).max() < 1e-9


def test_causal_boundary_at_bt_ext_0():
    """boundary='causal' at btExt = 0: only the incoming waves are given (past sides), the future
    sides are free, and Newton stays at the exact two-soliton; the phase shift -2*0.5866 of the
    outgoing wave comes out of the solve."""
    s = BoussinesqPQNewtonSolver(161, 0.5, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="causal", delta=0.5866)
    assert s.symmetry == "x" and s.ghost == "asymptotic"
    fixed = np.zeros(s.N, bool)
    fixed[s.fixed] = True
    fixed = fixed.reshape(s.n, s.n, order="F")
    assert fixed[-4:, :].all() and fixed[:, :4].all() and not fixed[:-4, 4:].any()
    P, Q = np.meshgrid(s.p, s.p, indexing="ij")
    U0 = two_soliton_pq(P, Q, V, BT, GAMMA)
    r = s.solve(U0, eps=1e-11, verbose=False)
    assert r.converged, r.message
    assert np.abs(r.U - U0).max() < 1e-3 * np.abs(U0).max()
    j = s.n - 1 - int(round(5.0 / s.h))
    assert abs(fit_wave_centre(s.p, r.U[:, j], V, BT, 0.0, GAMMA)[0] + 0.5866) < 2e-3
    try:
        BoussinesqPQNewtonSolver(21, 0.7, V, 1.0, 1.0, AL, 0.0, boundary="causal", symmetry="xt")
    except ValueError:
        pass
    else:
        raise AssertionError("causal with symmetry in t must be refused")


def test_jacobian_against_finite_differences():
    s = _solver()
    u = RNG.standard_normal(s.N)
    w = RNG.standard_normal(s.N)
    e = 1e-6
    fd = (s.residual_vec(u + e * w) - s.residual_vec(u - e * w)) / (2 * e)
    Jw = s.jacobian(u) @ w
    assert np.abs(fd - Jw).max() < 1e-7 * np.abs(Jw).max()


def test_soliton_boundary_finds_the_phase_shift_at_bt_ext_0():
    """boundary='soliton', starting from a wrong phase shift (delta = 0.3): the secant on delta
    recovers the exact good-Boussinesq value 0.5867 and the exact two-soliton."""
    s = BoussinesqPQNewtonSolver(161, 0.5, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="soliton", delta=0.3)
    P, Q = np.meshgrid(s.p, s.p, indexing="ij")
    U0 = two_soliton_pq(P, Q, V, BT, GAMMA)
    r, delta, _ = solve_consistent_phase(s, U0, verbose=False, eps=1e-11)
    assert r.converged
    exact = -fit_wave_centre(s.p, U0[:, -1], V, BT, 0.0, GAMMA)[0]
    assert abs(delta - exact) < 1e-3
    assert np.abs(r.U - U0).max() < 1e-3 * np.abs(U0).max()


def test_newton_reproduces_two_soliton_at_bt_ext_0():
    """btExt = 0, boundary='mirror': no boundary data at all (only the corner anchor), and Newton stays at the
    exact two-soliton up to the discretisation error; the side profiles are BPE solitons."""
    s = BoussinesqPQNewtonSolver(161, 0.5, V, 1.0, 1.0, AL, 0.0, accuracy=4)
    P, Q = np.meshgrid(s.p, s.p, indexing="ij")
    U0 = two_soliton_pq(P, Q, V, BT, GAMMA)
    r = s.solve(U0, eps=1e-11, verbose=False)
    assert r.converged
    assert np.abs(r.U - U0).max() < 1e-2 * np.abs(U0).max()
    c_minus, dev = fit_wave_centre(s.p, r.U[:, 0], V, BT, 0.0, GAMMA)
    c_plus, _ = fit_wave_centre(s.p, r.U[:, -1], V, BT, 0.0, GAMMA)
    assert dev < 1e-2 * np.abs(U0).max()
    assert np.isclose(c_plus, -c_minus, atol=1e-8)        # by symmetry
    e_minus, _ = fit_wave_centre(s.p, U0[:, 0], V, BT, 0.0, GAMMA)
    assert abs(c_minus - e_minus) < 0.05                  # exact shift is 2*0.5867



def test_localized_least_squares_control_at_bt_ext_0():
    """btExt = 0 (an exact localized two-soliton exists): the least-squares residual falls
    exponentially with the support radius R, and delta tends to the exact value."""
    from localized_ls import localized_least_squares
    s = BoussinesqPQNewtonSolver(101, 0.8, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="soliton", delta=0.5)
    r = [localized_least_squares(s, R, 0.5, rtol=1e-9) for R in (10, 20, 30)]
    assert r[0].res_l2 > 5 * r[1].res_l2 > 25 * r[2].res_l2
    assert abs(r[2].delta - 0.5866) < 5e-3


def test_bt_ext_continuation_with_pq_solver():
    """continuation.bt_ext_continuation drives the (p, q) solver: every accepted step is a
    converged solution at its btExt with a consistent delta, and delta is recorded per step."""
    from continuation import bt_ext_continuation
    s = BoussinesqPQNewtonSolver(101, 0.8, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="soliton", delta=0.5)
    P, Q = np.meshgrid(s.p, s.p, indexing="ij")
    U0 = two_soliton_pq(P, Q, V, BT, GAMMA)

    def solve(guess):
        return solve_consistent_phase(s, guess, verbose=False, eps=1e-10)[0]

    r = bt_ext_continuation(s, U0, bt_to=0.05, step=0.025, solve=solve, verbose=False)
    assert r.completed, r.message
    assert r.bt_ext[0] == 0.0 and abs(r.bt_ext[-1] - 0.05) < 1e-14
    assert len(r.solutions) == len(r.results) == len(r.delta) == len(r.bt_ext)
    assert s.bt_ext == r.bt_ext[-1] and s.delta == r.delta[-1]
    j = s.n - 1 - int(round(5.0 / s.h))
    for b, d, U in zip(r.bt_ext, r.delta, r.solutions):
        s.set_bt_ext(b)
        s.set_delta(d)
        assert np.abs(s._free_residual(s._vec(U))).max() < 1e-10
        assert abs(-fit_wave_centre(s.p, U[:, j], V, BT, b, GAMMA)[0] - d) < 1e-4


def test_decay_band_matrix_continues_constant_plus_decaying_tail():
    """The ghost values of decay_band_matrix are exact for w + t exp(-kappa d) at each end: the
    matrix gives the same as the stencil on a longer grid, in the first and last rows too."""
    from fd_operators import finite_difference_coeff
    from pq_solver import decay_band_matrix
    n, h, kappa, half = 30, 0.4, 0.31, 3
    band = finite_difference_coeff(list(range(-half, half + 1)), 4) / h**4
    x = h * np.arange(-half, n + half)
    right = 2.0 - 0.7 * np.exp(-kappa * (x - x[half + n - 1]))         # decays beyond the right end
    left = 0.3 + 1.1 * np.exp(kappa * (x - x[half]))                   # decays beyond the left end
    # (f, the rows that use the ghost values of that end)
    for f, rows in ((right, slice(n - half, n)), (left, slice(0, half))):
        ref = np.array([band @ f[i:i + 2 * half + 1] for i in range(n)])
        got = decay_band_matrix(band, n, kappa * h) @ f[half:-half]
        assert np.abs(got[rows] - ref[rows]).max() < 1e-9 * np.abs(ref[rows]).max()


def test_asymptotic_boundary_at_bt_ext_0():
    """boundary='asymptotic': the exact two-soliton fits the ghost values far better than with mirrors
    (residual 100 times smaller), the operator keeps the symmetries, and Newton from the exact
    solution finds the phase shift without any side data. The Jacobian is much closer to singular
    than with soliton sides, so U moves by 1e-3 relative (see the README)."""
    sols = {}
    for bnd in ("mirror", "asymptotic"):
        s = BoussinesqPQNewtonSolver(201, 0.4, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary=bnd)
        P, Q = np.meshgrid(s.p, s.p, indexing="ij")
        U0 = two_soliton_pq(P, Q, V, BT, GAMMA)
        sols[bnd] = s, U0, np.abs(s._free_residual(s._vec(U0))).max()
    s, U0, res = sols["asymptotic"]
    assert res < 1e-2 * sols["mirror"][2]
    G = s.residual(U0)
    assert np.abs(G - G.T).max() < 1e-12 and np.abs(G - G[::-1, ::-1].T).max() < 1e-12
    r = s.solve(U0, eps=1e-10, verbose=False)
    assert r.converged and np.abs(r.U - U0).max() < 5e-3 * np.abs(U0).max()
    j = int(round(5.0 / s.h))
    exact = -fit_wave_centre(s.p, U0[:, -1], V, BT, 0.0, GAMMA)[0]
    assert abs(-fit_wave_centre(s.p, r.U[:, -1 - j], V, BT, 0.0, GAMMA)[0] - exact) < 5e-3
    s.set_bt_ext(0.3)                    # kappa follows btExt: the operators are rebuilt
    k0 = s.kappa
    s.set_bt_ext(0.0)
    assert k0 > s.kappa and abs(s.kappa - np.sqrt(1 - V**2)) < 1e-14


def test_soliton_sides_with_asymptotic_ghost_values():
    """boundary='soliton', ghost='asymptotic': the exact two-soliton leaves a residual 50 times
    smaller than with mirrored ghost values (no O(tail/h^3) artefact at the sides), the operator
    keeps the symmetries, and the consistent phase is still the exact one."""
    res = {}
    for ghost in ("mirror", "asymptotic"):
        s = BoussinesqPQNewtonSolver(201, 0.4, V, 1.0, 1.0, AL, 0.0, accuracy=4, boundary="soliton",
                                     delta=0.5866, ghost=ghost)
        P, Q = np.meshgrid(s.p, s.p, indexing="ij")
        U0 = two_soliton_pq(P, Q, V, BT, GAMMA)
        res[ghost] = np.abs(s._free_residual(s._vec(U0))).max()
    assert res["asymptotic"] < 0.02 * res["mirror"]
    G = s.residual(U0)
    assert np.abs(G - G.T).max() < 1e-12 and np.abs(G - G[::-1, ::-1].T).max() < 1e-12
    r, delta, _ = solve_consistent_phase(s, U0, verbose=False, eps=1e-10)
    assert r.converged and abs(delta - 0.5866) < 3e-3
    assert np.abs(r.U - U0).max() < 1e-3 * np.abs(U0).max()


def test_time_stepper_moves_a_bpe_soliton_exactly():
    from bpe_timestep import BPETimeStepper, fit_soliton
    for bt_ext in (0.0, 0.5):
        st = BPETimeStepper(204.8, 1024, BT, bt_ext, GAMMA, sponge=0.0)
        U0 = bpe_soliton(st.x, V, BT, bt_ext, GAMMA)
        Ut0 = -V * np.fft.irfft(1j * st.k * np.fft.rfft(U0), st.N)
        U = st.run(U0, Ut0, 20.0, 0.01, (20.0,))[20.0]
        assert np.abs(U - bpe_soliton(st.x - 20 * V, V, BT, bt_ext, GAMMA)).max() < 1e-10
        v_fit, c_fit, _ = fit_soliton(st.x, U, 20 * V, BT, bt_ext, GAMMA)
        assert abs(v_fit - V) < 1e-8 and abs(c_fit - 20 * V) < 1e-6

if __name__ == "__main__":
    import sys
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS {name}")
            except Exception as exc:                    # noqa: BLE001
                failed += 1
                print(f"FAIL {name}: {exc!r}")
    sys.exit(1 if failed else 0)
