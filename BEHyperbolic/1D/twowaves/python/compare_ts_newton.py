"""Compare the (p, q) Newton solutions with causal time stepping (bpe_timestep.BPETimeStepper).

The time stepper starts from two separated BPE solitons long before the collision and runs forward,
so its radiation is outgoing only. The Newton solution is even in t (incoming + outgoing radiation).
Both solve  bt*Utt - bt*Uxx - btExt*bt*Uxxtt + Uxxxx - gamma*(U^2)xx = 0,  gamma = theta*al*bt.

Coordinates as in pq_solver: p = x - v t, q = x + v t. The right-moving wave is at x = v t + a before the
collision and at x = v t + a + shift after it; the Newton solution has a = delta, shift = -2 delta.
The time-stepping grid is chosen so that every pq node (x, t) is a grid point and a saved time level.

Modes (run from twowaves/python):
    py -3.14 compare_ts_newton.py validate                       # time stepper alone: exact checks
    py -3.14 compare_ts_newton.py phase --bt-ext 0.1,0.5,1        # phase shift and outgoing waves
    py -3.14 compare_ts_newton.py compare pq_bt020.npz            # a run_pq.py --save file vs time stepping
    py -3.14 compare_ts_newton.py newton --bt-ext 0.5 --sides ts  # Newton started from time stepping
    py -3.14 compare_ts_newton.py residual --bt-ext 1 --h 0.4,0.2 # time stepping in the pq equations
    py -3.14 compare_ts_newton.py runge --bt-ext 1 --L 20         # causal Newton on h = 0.4, 0.2, 0.1
    py -3.14 compare_ts_newton.py box FILE --L 20,30,40           # causal Newton on smaller boxes vs FILE
    py -3.14 compare_ts_newton.py box --bt-ext 1 --h 0.2 --L 20,30,40   # ... vs the largest of them

newton: the starting guess is the time-symmetrised causal solution on the pq grid. --sides soliton keeps
the usual pure-soliton side values (as run_pq.py), --sides ts replaces them by the symmetrised causal
values. With --symmetry x (or none) Newton is not forced to be even in t: the guess and the --sides ts
values are then the causal solution itself, so Newton should return the causal solution.
--sides causal is boundary='causal' of the solver: pure incoming solitons on the past sides, the future
sides free (nothing from time stepping but the starting guess); symmetry x.

runge and box check the solution of boundary='causal' (as run_pq.py --boundary causal: direct solve from
the good-Boussinesq two-soliton), with the incoming waves at the same position (--position) in every run.
runge: --h must be a list in which each step is half of the one before (default 0.4,0.2,0.1), one --L.
It prints, in the collision region |p|, |q| < --region and outside it, the differences between successive
grids and their ratio (16 for 4th order), and the residual of the time-stepping solution in the difference
equations on each grid. box: each --L against a reference on the common square, the reference being FILE
(a run_pq.py --boundary causal --save file, which also sets btExt, h and the position) or the largest --L.
See ts_vs_newton_2026-12-27.md for the results.
"""
import argparse
import time
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from bpe_timestep import BPETimeStepper
from pq_solver import (BoussinesqPQNewtonSolver, bpe_soliton, fit_wave_centre, solve_consistent_phase,
                       two_soliton_pq)


@dataclass
class Setup:
    v: float
    bt: float
    gamma: float

    @classmethod
    def from_args(cls, a):
        k = np.sqrt(0.5 - np.sqrt(1 - 4 * a.c**2) / 2)          # as run_pq.py
        bt = a.bt1 / a.bt2
        return cls(np.sqrt(1 - k**2), bt, a.theta * a.al * bt)

    def s(self, bt_ext):
        """Width parameter of the soliton, S = A sech^2(s xi)."""
        return np.sqrt(self.bt * (1 - self.v**2) / (4 * (1 - bt_ext * self.bt * self.v**2)))

    def S(self, xi, bt_ext):
        return bpe_soliton(xi, self.v, self.bt, bt_ext, self.gamma)

    def dS(self, xi, bt_ext):
        A, s = -1.5 * self.bt * (1 - self.v**2) / self.gamma, self.s(bt_ext)
        return -2 * A * s * np.tanh(s * xi) / np.cosh(s * xi) ** 2

    def two_solitons(self, x, t, a, bt_ext):
        """(U, U_t): right wave at x = v t + a, left wave its mirror image."""
        xr, xl = x - self.v * t - a, x + self.v * t + a
        U = self.S(xr, bt_ext) + self.S(xl, bt_ext)
        return U, self.v * (self.dS(xl, bt_ext) - self.dS(xr, bt_ext))


# --- time stepping ------------------------------------------------------------------------------
def stepper(su, bt_ext, half_width, dx=0.1, sponge=80.0):
    """BPETimeStepper on [-X, X) with N a power of 2, X >= half_width + sponge + 20."""
    N = 1024
    while N * dx / 2 < half_width + sponge + 20:
        N *= 2
    return BPETimeStepper(N * dx / 2, N, su.bt, bt_ext, su.gamma, sponge=sponge)


def stable_dt(st, su, bt_ext, base, safety=2.0):
    """Largest base/m that keeps RK4 stable for the highest Fourier mode."""
    kmax = st.k[-1]
    wmax = np.sqrt(kmax**2 * (1 + kmax**2 / su.bt) / (1 + bt_ext * kmax**2))
    return base / int(np.ceil(base * wmax / safety))


def run_with_ut(st, U0, V0, T, dt, every):
    """RK4 like BPETimeStepper.run, but returns (t, U, U_t) every `every` steps (for the energy)."""
    Uh, Vh = np.fft.rfft(U0), np.fft.rfft(V0)
    damp = np.exp(-st.sigma * dt)
    out = [(0.0, U0, V0)]
    for n in range(1, int(round(T / dt)) + 1):
        a1, b1 = st._rhs(Uh, Vh)
        a2, b2 = st._rhs(Uh + 0.5 * dt * a1, Vh + 0.5 * dt * b1)
        a3, b3 = st._rhs(Uh + 0.5 * dt * a2, Vh + 0.5 * dt * b2)
        a4, b4 = st._rhs(Uh + dt * a3, Vh + dt * b3)
        Uh = Uh + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        Vh = Vh + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        if st.sigma.any():
            Vh = np.fft.rfft(np.fft.irfft(Vh, st.N) * damp)
        if n % every == 0:
            out.append((n * dt, np.fft.irfft(Uh, st.N), np.fft.irfft(Vh, st.N)))
    return out


def energy(st, U, Ut, bt, bt_ext, gamma):
    """E = 1/2 <Ut, (-d2)^-1 (1 - btExt d2) Ut> + 1/2 |U|^2 + 1/(2 bt) |Ux|^2 + gamma/(3 bt) int U^3, and mass."""
    dx = st.x[1] - st.x[0]
    k = st.k[1:]
    Vh = np.fft.rfft(Ut)[1:]
    w = np.full(k.size, 2.0)
    w[-1] = 1.0                                                   # rfft holds half of the spectrum
    kin = 0.5 * np.sum(w * np.abs(Vh) ** 2 * (1 + bt_ext * k**2) / k**2) * dx / st.N
    Ux = np.fft.irfft(1j * st.k * np.fft.rfft(U), st.N)
    pot = (0.5 * np.sum(U**2) + 0.5 / bt * np.sum(Ux**2) + gamma / (3 * bt) * np.sum(U**3)) * dx
    return kin + pot, np.sum(U) * dx


def centre(su, x, U, t, bt_ext, width=1.5):
    """Right wave: centre of S (speed fixed at v) fitted on |x - x_peak| < width/s. Returns (c - v t, misfit)."""
    near = np.abs(x - su.v * t) < 10
    xp = x[near][np.argmin(U[near])]
    m = np.abs(x - xp) < width / su.s(bt_ext)
    err = lambda c: np.sum((U[m] - su.S(x[m] - c, bt_ext)) ** 2)
    c = minimize_scalar(err, bounds=(xp - 1, xp + 1), method="bounded", options={"xatol": 1e-12}).x
    return c - su.v * t, np.abs(U[m] - su.S(x[m] - c, bt_ext)).max()


def phase_track(su, bt_ext, t_fit, t0=-80.0, a=0.0):
    """Causal run from t0 (right wave at v t0 + a) to the fit times; the centre c - v t at each of them,
    the misfit, and the final state for further checks."""
    st = stepper(su, bt_ext, su.v * max(t_fit) + 30)
    dt = stable_dt(st, su, bt_ext, 0.1)
    t_fit = [t0 + round((t - t0) / dt) * dt for t in t_fit]
    U0, V0 = su.two_solitons(st.x, t0, a, bt_ext)
    out = st.run(U0, V0, max(t_fit) - t0, dt, snapshots=[t - t0 for t in t_fit])
    cs = np.array([centre(su, st.x, out[t - t0], t, bt_ext) for t in t_fit])
    return np.array(t_fit), cs[:, 0] - a, cs[:, 1], st.x, out[max(t_fit) - t0], dt


def measure_shift(su, bt_ext, t_window):
    """Phase shift of the right wave, averaged over the fit times in t_window (it wobbles with the radiation)."""
    tf, shift, _, _, _, _ = phase_track(su, bt_ext, list(np.arange(t_window[0], t_window[1] + 1e-9, 2.0)))
    return shift.mean()


def ts_on_pq_grid(su, bt_ext, L, h, a):
    """Causal solution (right wave at x = v t + a before the collision) on the pq nodes of [-L, L]^2."""
    n = int(round(2 * L / h)) + 1
    p = (np.arange(n) - (n - 1) / 2) * h
    P, Q = np.meshgrid(p, p, indexing="ij")
    Xg, Tg = (P + Q) / 2, (Q - P) / (2 * su.v)
    tstep = h / (2 * su.v)                          # time levels of the pq nodes
    tk = np.round(Tg / tstep).astype(int)
    dx = (h / 2) / np.ceil((h / 2) / 0.1)            # x = (p + q)/2 are multiples of h/2
    t0_k = -int(np.ceil((L / su.v + 60.0) / tstep))  # start well before the square
    st = stepper(su, bt_ext, L + 60 * su.v + 10, dx=dx)
    dt = stable_dt(st, su, bt_ext, tstep)
    ks = np.arange(tk.min(), tk.max() + 1)
    t0 = t0_k * tstep
    U0, V0 = su.two_solitons(st.x, t0, a, bt_ext)
    t1 = time.perf_counter()
    out = st.run(U0, V0, (ks[-1] - t0_k) * tstep, dt, snapshots=[(k - t0_k) * tstep for k in ks])
    snaps = np.array([out[(k - t0_k) * tstep] for k in ks])
    ix = np.round((Xg + st.x[-1] + dx) / dx).astype(int) % st.N
    return p, Tg, snaps[tk - ks[0], ix], dt, time.perf_counter() - t1


# --- modes ----------------------------------------------------------------------------------------
def mode_validate(su, a):
    print("1) single BPE soliton, error after t = 60 (dt and dt/2):")
    for b in a.bt_ext:
        st = stepper(su, b, 150, sponge=0.0)
        U0, V0 = su.S(st.x + 30, b), -su.v * su.dS(st.x + 30, b)
        ex = su.S(st.x + 30 - 60 * su.v, b)
        errs = []
        for f in (1, 2):
            dt = stable_dt(st, su, b, 0.1) / f
            errs.append(f"dt={dt:.4f}: {np.abs(st.run(U0, V0, 60.0, dt, snapshots=[60.0])[60.0] - ex).max():.2e}")
        print(f"   btExt={b:g}: " + ", ".join(errs))

    print("2) btExt = 0: exact two-soliton (two_soliton_pq) from t = -50 through the collision:")
    st = stepper(su, 0.0, 150, sponge=0.0)
    ex = lambda t: two_soliton_pq(st.x - su.v * t, st.x + su.v * t, su.v, su.bt, su.gamma)
    t0, e = -50.0, 1e-3
    Ut0 = (ex(t0 - 2 * e) - 8 * ex(t0 - e) + 8 * ex(t0 + e) - ex(t0 + 2 * e)) / (12 * e)
    dt = stable_dt(st, su, 0.0, 0.1)
    times = [-20.0, 0.0, 20.0, 50.0]
    out = st.run(ex(t0), Ut0, 100.0, dt, snapshots=[t - t0 for t in times])
    print(f"   dt={dt:.4f}: max error " + ", ".join(f"t={t:+.0f}: {np.abs(out[t - t0] - ex(t)).max():.2e}" for t in times))

    print("3) energy and mass of the two-wave collision from t = -80 (radiation not yet in the sponge):")
    for b in a.bt_ext:
        st = stepper(su, b, 200)
        dt = stable_dt(st, su, b, 0.1)
        U0, V0 = su.two_solitons(st.x, -80.0, 0.0, b)
        rec = run_with_ut(st, U0, V0, 240.0, dt, every=int(round(80.0 / dt)))
        E0, M0 = energy(st, U0, V0, su.bt, b, su.gamma)
        rows = []
        for t, U, Ut in rec[1:]:
            E, M = energy(st, U, Ut, su.bt, b, su.gamma)
            rows.append(f"t={t - 80:+.0f}: dE/E {(E - E0) / abs(E0):+.1e}, dM {M - M0:+.1e}")
        print(f"   btExt={b:g}: " + "; ".join(rows))


def mode_phase(su, a):
    print("phase shift of the right wave (centre fit with speed v), t = 30..160; outgoing amplitude at t = 160")
    A_in = 1.5 * su.bt * (1 - su.v**2) / su.gamma
    for b in a.bt_ext:
        tf, shift, mis, x, U, dt = phase_track(su, b, list(np.arange(30.0, 160.0 + 1e-9, 1.0)))
        trend = np.polyfit(tf, shift, 1)
        A_out = -U[np.abs(x - su.v * tf[-1]) < 15].min()
        v_out = np.sqrt(1 - A_out * su.gamma / (1.5 * su.bt))
        print(f"  btExt={b:g} (dt {dt:.4f}): shift mean {shift.mean():+.5f}, std {shift.std():.4f} "
              f"[{shift.min():+.4f}, {shift.max():+.4f}], trend {trend[0]:+.1e} per unit t, misfit {mis.mean():.1e}; "
              f"|A| out {A_out:.6f} (in {A_in:.6f}) -> v {v_out:.6f} (in {su.v:.6f})")


def mode_compare(su, a):
    d = np.load(a.file, allow_pickle=True)
    p, Upq, b, delta = d["p"], d["U"], float(d["bt_ext"]), float(d["delta"])
    h, L = p[1] - p[0], p[-1]
    _, Tg, Uts, dt, el = ts_on_pq_grid(su, b, L, h, delta)
    D = Upq - Uts
    i = np.abs(D).argmax()
    P, Q = np.meshgrid(p, p, indexing="ij")
    print(f"{a.file}: btExt={b:g}, L={L:g}, h={h:g}, delta={delta:.5f}; causal run dt={dt:.4f} ({el:.0f}s)")
    print(f"  max|U_newton - U_ts| = {np.abs(D).max():.2e} at (x, t) = ({(P.flat[i] + Q.flat[i]) / 2:.1f}, {Tg.flat[i]:.1f});"
          f" before t<0 {np.abs(D[Tg < 0]).max():.2e}, after {np.abs(D[Tg > 0]).max():.2e}; "
          f"max|U| newton {np.abs(Upq).max():.5f}, ts {np.abs(Uts).max():.5f}")
    shift = measure_shift(su, b, (30.0, max(50.0, L / su.v)))
    if "boundary" in d and str(d["boundary"]) == "causal":   # delta = incoming position; fit the outgoing wave
        j = len(p) - 1 - int(round(5.0 / h))
        c = fit_wave_centre(p, Upq[:, j], su.v, su.bt, b, su.gamma)[0]
        print(f"  phase shift: newton {c - delta:+.5f} (wave centre on q = L - 5), time stepping {shift:+.5f}")
    else:
        print(f"  phase shift: newton {-2 * delta:+.5f} (-2 delta), time stepping {shift:+.5f}")


def mode_newton(su, a):
    for b in a.bt_ext:
        for L in a.L:
            for h in a.h:
                shift = a.shift if a.shift is not None else measure_shift(su, b, (30.0, max(50.0, L / (2 * su.v))))
                delta = -shift / 2
                # --ghost ts: solve on the square grown by w rows, the outer w + 1 rows fixed to the
                # time-stepping values, so the w ghost rows beyond each side come from time stepping
                w = (3 if a.accuracy == 4 else 2) if a.ghost == "ts" else 0
                p, Tg, Uts, dt, el = ts_on_pq_grid(su, b, L + w * h, h, delta)
                n = len(p)
                if a.sides == "causal":
                    kw = dict(boundary="causal")
                else:
                    kw = dict(boundary="soliton", ghost="mirror" if a.ghost == "ts" else a.ghost, border=w + 1)
                s = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                             delta=delta, symmetry=a.symmetry, **kw)
                Ug = s.symmetrize(Uts)                  # the guess: Uts projected on the imposed symmetries
                pure = s.fixed_values.copy()
                if a.sides == "ts":
                    s.fixed_values = s._vec(Ug)[s.fixed]
                G0 = np.abs(s._free_residual(s._vec(Ug))).max()
                t1 = time.perf_counter()
                if a.consistent_phase:
                    r, delta, _ = solve_consistent_phase(s, Ug, verbose=False, eps=a.eps)
                else:
                    r = s.solve(Ug, verbose=False, eps=a.eps)
                side_diff = np.abs(s._vec(Ug)[s.fixed] - pure).max()
                if w:                                   # back to the [-L, L] square
                    cut = (slice(w, n - w), slice(w, n - w))
                    p, Uts, Ug = p[w:n - w], Uts[cut], Ug[cut]
                    r.U = r.U[cut]
                print(f"btExt={b:g} L={L:g} h={h:g} sides={a.sides} ghost={s.ghost if a.sides == 'causal' else a.ghost} symmetry={a.symmetry} "
                      f"({s.reps.size} unknowns): time-stepping shift {shift:+.5f}, "
                      f"|ts sides - pure solitons| {side_diff:.1e}, ||G(guess)|| {G0:.1e}")
                print(f"   Newton: {r.message} ({time.perf_counter() - t1:.0f}s), delta {delta:.5f}; "
                      f"max|U_newton - U_ts| {np.abs(r.U - Uts).max():.2e}, max|U_newton - sym(U_ts)| "
                      f"{np.abs(r.U - Ug).max():.2e}, max|U_ts - sym(U_ts)| {np.abs(Uts - Ug).max():.2e}; "
                      f"t-asymmetry max|U - U^T|: Newton {np.abs(r.U - r.U.T).max():.2e}, ts {np.abs(Uts - Uts.T).max():.2e}")
                if a.sides == "causal":
                    j = n - 1 - int(round(5.0 / h))
                    cn, ct = (fit_wave_centre(p, W[:, j], su.v, su.bt, b, su.gamma)[0] for W in (r.U, Uts))
                    print(f"   phase shift from the wave centre on q = L - 5: Newton {cn - delta:+.5f}, "
                          f"time stepping {ct - delta:+.5f}")
                if a.save:
                    name = a.save.format(bt=b, L=L, h=h)
                    np.savez(name, p=p, U=r.U, U0=Ug, Uts=Uts, bt_ext=b, delta=delta,
                             residual_inf=np.array(r.residual_inf), boundary=s.boundary, ghost=a.ghost,
                             sides=a.sides, symmetry=a.symmetry, converged=r.converged, v=su.v, al=a.al, bt1=a.bt1, bt2=a.bt2, theta=a.theta)
                    print(f"   saved {name}")


def mode_residual(su, a):
    for b in a.bt_ext:
        shift = a.shift if a.shift is not None else measure_shift(su, b, (30.0, 50.0))
        for h in a.h:
            p, Tg, Uts, dt, el = ts_on_pq_grid(su, b, a.L[0], h, -shift / 2)
            n = len(p)
            s = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                         boundary="soliton", delta=-shift / 2, symmetric=False)
            inner = np.zeros((n, n), bool)
            inner[5:-5, 5:-5] = True                      # stencils inside the square
            R = s.residual(Uts)[inner]
            Rs = s.residual(0.5 * (Uts + Uts.T))[inner]  # (p, q) -> (q, p) is t -> -t
            print(f"btExt={b:g} L={a.L[0]:g} h={h:g}: interior residual of the causal solution {np.abs(R).max():.2e}, "
                  f"of its time-symmetrised version {np.abs(Rs).max():.2e} "
                  f"(linear terms up to {np.abs(s._A_base @ s._vec(Uts)).max():.1e})")


def incoming_position(su):
    """Position of the incoming waves used when none is given: the good-Boussinesq half phase shift
    (the same number on every grid, unlike the grid-dependent fit of run_pq.py)."""
    p = np.linspace(-40.0, 40.0, 801)
    return -fit_wave_centre(p, two_soliton_pq(p, 40.0, su.v, su.bt, su.gamma), su.v, su.bt, 0.0, su.gamma)[0]


def causal_solve(su, a, b, L, h, pos):
    """Newton with boundary='causal' on [-L, L]^2, started from the good-Boussinesq two-soliton."""
    n = int(round(2 * L / h)) + 1
    s = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                 boundary="causal", delta=pos)
    P, Q = np.meshgrid(s.p, s.p, indexing="ij")
    t = time.perf_counter()
    r = s.solve(two_soliton_pq(P, Q, su.v, su.bt, su.gamma), verbose=False, eps=a.eps)
    return s, P, Q, r, time.perf_counter() - t


def mode_runge(su, a):
    L, hs = a.L[0], a.h
    if len(hs) < 2 or any(not np.isclose(h0, 2 * h1) for h0, h1 in zip(hs, hs[1:])):
        raise SystemExit("runge: --h must list at least two steps, each half of the one before")
    if not np.isclose(2 * L / hs[0], round(2 * L / hs[0])):
        raise SystemExit("runge: 2L must be a multiple of the largest h")
    pos = a.position if a.position is not None else incoming_position(su)
    for b in a.bt_ext:
        print(f"btExt={b:g}, L={L:g}, incoming waves at {pos:.5f}; collision region |p|, |q| < {a.region:g}")
        U, res = [], []
        for h in hs:
            s, P, Q, r, el = causal_solve(su, a, b, L, h, pos)
            n = s.n
            _, _, Uts, _, _ = ts_on_pq_grid(su, b, L, h, pos)
            s0 = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                          boundary="soliton", symmetry="none")
            R = np.abs(s0.residual(Uts))
            inner = np.zeros((n, n), bool)
            inner[5:-5, 5:-5] = True                      # stencils inside the square
            coll = (np.abs(P) < a.region) & (np.abs(Q) < a.region)
            res.append((R[inner & coll].max(), R[inner & ~coll].max()))
            U.append(r.U)
            print(f"  h={h:g}: Newton {r.message}, ||G|| {r.residual_inf[-1]:.1e} ({el:.0f}s); "
                  f"max|U_newton - U_ts| {np.abs(r.U - Uts).max():.2e}; residual of U_ts: collision region "
                  f"{res[-1][0]:.2e}, elsewhere {res[-1][1]:.2e}", flush=True)
            if not r.converged:
                print("  not converged: the differences below are not meaningful")
        n0 = U[0].shape[0]
        p0 = (np.arange(n0) - (n0 - 1) / 2) * hs[0]
        P, Q = np.meshgrid(p0, p0, indexing="ij")
        coll = (np.abs(P) < a.region) & (np.abs(Q) < a.region)
        # differences of successive grids on the nodes of the coarsest one
        D = [np.abs(U[i][::2**i, ::2**i] - U[i + 1][::2**(i + 1), ::2**(i + 1)]) for i in range(len(hs) - 1)]
        for name, m in (("collision region", coll), ("elsewhere", ~coll)):
            d = [x[m].max() for x in D]
            i = D[0][m].argmax()
            print(f"  Runge, {name}: max|U_h - U_h/2| " + ", ".join(f"{x:.2e}" for x in d)
                  + (", ratio " + ", ".join(f"{x / y:.1f}" for x, y in zip(d, d[1:])) if len(d) > 1 else "")
                  + f"; largest at (p, q) = ({P[m][i]:.1f}, {Q[m][i]:.1f})")
        for k, name in enumerate(("collision region", "elsewhere")):
            print(f"  residual of U_ts, {name}: ratio " + ", ".join(f"{x[k] / y[k]:.1f}" for x, y in zip(res, res[1:])))


def mode_box(su, a):
    inset = 5.0
    if a.file:
        d = np.load(a.file, allow_pickle=True)
        if "boundary" not in d or str(d["boundary"]) != "causal":
            raise SystemExit(f"box: {a.file} is not a --boundary causal file")
        p_ref, U_ref, h, pos = d["p"], d["U"], float(d["p"][1] - d["p"][0]), float(d["delta"])
        cases = [(float(d["bt_ext"]), p_ref, U_ref, f"{a.file} (L = {p_ref[-1]:g})")]
        Ls = sorted(a.L)
    else:
        h, pos = a.h[0], a.position if a.position is not None else incoming_position(su)
        Ls = sorted(a.L)[:-1]
        if not Ls:
            raise SystemExit("box: give at least two values of --L, or a file")
        cases = []
        for b in a.bt_ext:
            s, _, _, r, el = causal_solve(su, a, b, max(a.L), h, pos)
            print(f"btExt={b:g} L={max(a.L):g} h={h:g} (reference): Newton {r.message} ({el:.0f}s)", flush=True)
            cases.append((b, s.p, r.U, f"L = {max(a.L):g}"))
    for b, p_ref, U_ref, ref in cases:
        print(f"btExt={b:g}, h={h:g}, incoming waves at {pos:.5f}; differences from {ref} on the common square")
        n_ref = len(p_ref)
        for L in Ls:
            if L >= p_ref[-1] - 1e-9:
                print(f"  L={L:g}: not smaller than the reference, skipped")
                continue
            s, P, Q, r, el = causal_solve(su, a, b, L, h, pos)
            n = s.n
            k = (n_ref - n) // 2
            if not np.allclose(p_ref[k:k + n], s.p, rtol=0, atol=1e-9 * p_ref[-1]):
                print(f"  L={L:g}: its nodes are not nodes of the reference grid, skipped")
                continue
            D = np.abs(r.U - U_ref[k:k + n, k:k + n])
            i = D.argmax()
            j = int(round(inset / h))
            c = fit_wave_centre(s.p, r.U[:, -1 - j], su.v, su.bt, b, su.gamma)[0]
            c_ref = fit_wave_centre(p_ref, U_ref[:, k + n - 1 - j], su.v, su.bt, b, su.gamma)[0]
            coll = (np.abs(P) < a.region) & (np.abs(Q) < a.region)
            print(f"  L={L:g}: Newton {r.message} ({el:.0f}s); max difference {D.max():.2e} at (p, q) = "
                  f"({P.flat[i]:.1f}, {Q.flat[i]:.1f}), in the collision region {D[coll].max():.2e}; wave centre on "
                  f"q = L - {inset:g}: {c:+.5f} (reference on the same line {c_ref:+.5f})", flush=True)


def main():
    floats = lambda s: [float(v) for v in s.split(",")]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("validate", "phase", "compare", "newton", "residual", "runge", "box"))
    ap.add_argument("file", nargs="?", help="compare: a run_pq.py --save file; box: optional reference file")
    ap.add_argument("--bt-ext", type=floats, default=None, help="comma-separated list")
    ap.add_argument("--L", type=floats, default=None,
                    help="half side of the pq square; newton, residual: default 40; runge: 20; box: list, default 20,30,40")
    ap.add_argument("--h", type=floats, default=None,
                    help="pq grid step(s); newton, residual: default 0.4; runge: default 0.4,0.2,0.1; box: 0.2")
    ap.add_argument("--position", type=float, default=None,
                    help="runge, box: position of the incoming waves (default: the good-Boussinesq half phase shift)")
    ap.add_argument("--region", type=float, default=8.0, help="runge, box: the collision region is |p|, |q| < this")
    ap.add_argument("--sides", choices=("soliton", "ts", "causal"), default="ts",
                    help="newton: side values; causal = incoming solitons on the past sides, future sides free")
    ap.add_argument("--ghost", choices=("mirror", "asymptotic", "ts"), default="asymptotic",
                    help="newton: ghost values beyond the sides; ts = from time stepping (needs --sides ts)")
    ap.add_argument("--symmetry", choices=BoussinesqPQNewtonSolver.SYMMETRIES, default=None,
                    help="newton: symmetries imposed on the solution; x = even in x only, so it may differ "
                         "between t < 0 and t > 0 (default xt; x with --sides causal)")
    ap.add_argument("--consistent-phase", action="store_true", help="newton (sides soliton): fit delta and re-solve")
    ap.add_argument("--shift", type=float, default=None, help="phase shift to use instead of measuring it")
    ap.add_argument("--accuracy", type=int, default=4, choices=(2, 4))
    ap.add_argument("--eps", type=float, default=1e-10)
    ap.add_argument("--save", default="", help="newton: file name, may use {bt}, {L}, {h}")
    ap.add_argument("--c", type=float, default=0.2862)
    ap.add_argument("--al", type=float, default=3.0)
    ap.add_argument("--bt1", type=float, default=1.0)
    ap.add_argument("--bt2", type=float, default=1.0)
    ap.add_argument("--theta", type=float, default=1.0)
    a = ap.parse_args()
    if a.bt_ext is None:
        a.bt_ext = {"validate": [0.05, 0.5, 1.0], "phase": [0.05, 0.1, 0.2, 0.5, 1.0],
                    "newton": [0.2], "residual": [0.2], "runge": [1.0], "box": [1.0]}.get(a.mode)
    if a.L is None:
        a.L = {"runge": [20.0], "box": [20.0, 30.0, 40.0]}.get(a.mode, [40.0])
    if a.h is None:
        a.h = {"runge": [0.4, 0.2, 0.1], "box": [0.2]}.get(a.mode, [0.4])
    if a.mode == "compare" and not a.file:
        ap.error("compare needs a file")
    if a.symmetry is None:
        a.symmetry = "x" if a.sides == "causal" else "xt"
    if a.sides == "causal" and "t" in a.symmetry:
        ap.error("--sides causal needs --symmetry x or none")
    if a.ghost == "ts" and a.sides != "ts":
        ap.error("--ghost ts needs --sides ts")
    if a.consistent_phase and a.sides != "soliton":
        ap.error("--consistent-phase only with --sides soliton")
    su = Setup.from_args(a)
    t = time.perf_counter()
    {"validate": mode_validate, "phase": mode_phase, "compare": mode_compare,
     "newton": mode_newton, "residual": mode_residual, "runge": mode_runge, "box": mode_box}[a.mode](su, a)
    print(f"elapsed {time.perf_counter() - t:.0f}s")


if __name__ == "__main__":
    main()
