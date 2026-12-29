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
    py -3.14 compare_ts_newton.py elastic --bt-ext 0,0.2,0.5,1    # is the collision elastic? btExt = 0 as control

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
elastic: what is left of the solution after two fitted solitons are subtracted, at the same distance
before and after the collision (t = -+L/(3v), waves at x = -+L/3), for the causal Newton solution and for
time stepping on the same nodes. btExt = 0 is the control: the good Boussinesq collision is exactly
elastic, and its exact two-soliton is put through the same fit, so whatever is left there is the error
of the procedure (grid, box, the fit of overlapping tails) and not radiation. A remainder for btExt > 0
means something only where it is well above the btExt = 0 rows.

Output, the same in every mode: a banner (what the mode does, the parameters, the setup), then tables
with one row per case and, under each table, what its columns mean. Newton is 'ok' or 'FAILED'; the
message of a failed solve is a note under the table.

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


# --- output -----------------------------------------------------------------------------------------
# Every mode prints the same way: one banner (what the mode does, the parameters), then tables with
# fixed columns, one row per case, and under each table what its columns mean. Differences and
# residuals are max norms printed as 1.23e-05, positions and phase shifts as +1.23456.
def banner(mode, what, su, a, **extra):
    amp = 1.5 * su.bt * (1 - su.v**2) / su.gamma
    print(f"== compare_ts_newton.py {mode}: {what} ==")
    print(f"parameters: k = {np.sqrt(1 - su.v**2):.4f}, v = {su.v:.5f}, bt = {su.bt:g}, al = {a.al:g}, "
          f"theta = {a.theta:g}; soliton amplitude {amp:.6f}")
    if extra:
        print("setup: " + ", ".join(f"{k.replace('_', ' ')} = {v}" for k, v in extra.items()))


class Table:
    """Text table with fixed columns, printed row by row. cols: (heading, width, format) with a number
    format such as '.2e', or 's' for text; None in a row prints as '-'."""

    def __init__(self, title, cols, legend=()):
        self.cols, self.legend, self.notes = cols, legend, []
        print(f"\n{title}")
        line = "  " + "  ".join(f"{head:>{w}}" for head, w, _ in cols)
        print(line)
        print("  " + "-" * (len(line) - 2), flush=True)

    def row(self, *vals):
        cells = []
        for (_, w, fmt), val in zip(self.cols, vals):
            cells.append(f"{'-' if val is None else format(val, fmt):>{w}}")
        print("  " + "  ".join(cells), flush=True)

    def note(self, text):
        self.notes.append(text)

    def end(self):
        for text in self.notes:
            print(f"  note: {text}")
        for text in self.legend:
            print(f"  {text}")


def _max(values):
    """Maximum, or None (printed as '-') when the region holds no node."""
    return float(values.max()) if values.size else None


def _ratio(a, b):
    return a / b if a is not None and b else None


def newton_cells(r, seconds):
    """(status, iterations, seconds) for a Newton result; the full message of a failure goes to a note."""
    return "ok" if r.converged else "FAILED", r.iterations, seconds


CASE = [("btExt", 6, "g"), ("L", 5, "g"), ("h", 5, "g")]
NEWTON = [("Newton", 6, "s"), ("it", 3, "d"), ("time s", 6, ".0f")]


# --- modes ----------------------------------------------------------------------------------------
def mode_validate(su, a):
    banner("validate", "checks of the time stepper alone", su, a)
    t = Table("1. Single BPE soliton: error after t = 60",
              [("btExt", 6, "g"), ("dt", 8, ".4f"), ("error", 9, ".2e"), ("dt/2", 8, ".4f"), ("error", 9, ".2e"),
               ("ratio", 6, ".1f")],
              ["error: max|U - exact soliton|; ratio: error(dt) / error(dt/2), 16 for RK4"])
    for b in a.bt_ext:
        st = stepper(su, b, 150, sponge=0.0)
        U0, V0 = su.S(st.x + 30, b), -su.v * su.dS(st.x + 30, b)
        ex = su.S(st.x + 30 - 60 * su.v, b)
        dt = stable_dt(st, su, b, 0.1)
        e = [np.abs(st.run(U0, V0, 60.0, dt / f, snapshots=[60.0])[60.0] - ex).max() for f in (1, 2)]
        t.row(b, dt, e[0], dt / 2, e[1], e[0] / e[1])
    t.end()

    st = stepper(su, 0.0, 150, sponge=0.0)
    ex = lambda t: two_soliton_pq(st.x - su.v * t, st.x + su.v * t, su.v, su.bt, su.gamma)
    t0, e = -50.0, 1e-3
    Ut0 = (ex(t0 - 2 * e) - 8 * ex(t0 - e) + 8 * ex(t0 + e) - ex(t0 + 2 * e)) / (12 * e)
    dt = stable_dt(st, su, 0.0, 0.1)
    times = [-20.0, 0.0, 20.0, 50.0]
    out = st.run(ex(t0), Ut0, 100.0, dt, snapshots=[t - t0 for t in times])
    t = Table(f"2. Exact good-Boussinesq two-soliton (btExt = 0), started at t = -50, dt = {dt:.4f}",
              [("t", 6, "+.0f"), ("error", 9, ".2e")], ["error: max|U - exact two-soliton|; the collision is at t = 0"])
    for tt in times:
        t.row(tt, np.abs(out[tt - t0] - ex(tt)).max())
    t.end()

    t = Table("3. Energy and mass of the two-wave collision, started at t = -80",
              [("btExt", 6, "g"), ("t", 6, "+.0f"), ("dE/E", 9, "+.1e"), ("dM", 9, "+.1e")],
              ["dE/E: relative change of the energy, dM: change of the mass, both since the start",
               "(up to t = 160 the radiation has not reached the damping layer)"])
    for b in a.bt_ext:
        st = stepper(su, b, 200)
        dt = stable_dt(st, su, b, 0.1)
        U0, V0 = su.two_solitons(st.x, -80.0, 0.0, b)
        rec = run_with_ut(st, U0, V0, 240.0, dt, every=int(round(80.0 / dt)))
        E0, M0 = energy(st, U0, V0, su.bt, b, su.gamma)
        for tt, U, Ut in rec[1:]:
            E, M = energy(st, U, Ut, su.bt, b, su.gamma)
            t.row(b, tt - 80, (E - E0) / abs(E0), M - M0)
    t.end()


def mode_phase(su, a):
    A_in = 1.5 * su.bt * (1 - su.v**2) / su.gamma
    banner("phase", "phase shift and outgoing waves from time stepping", su, a)
    t = Table("Right-moving wave, fitted at t = 30, 31, .., 160",
              [("btExt", 6, "g"), ("dt", 7, ".4f"), ("shift", 9, "+.5f"), ("std", 7, ".4f"), ("min", 8, "+.4f"),
               ("max", 8, "+.4f"), ("trend", 9, "+.1e"), ("misfit", 8, ".1e"), ("|A| out", 9, ".6f"),
               ("v out", 9, ".6f")],
              ["shift: mean over the fit times of (centre - v t) minus its value before the collision;",
               "  std, min, max: its spread in time; trend: its slope per unit t",
               "misfit: mean of max|U - fitted soliton| near the wave (the soliton has speed v, free centre)",
               f"|A| out: depth of the wave at t = 160 (incoming {A_in:.6f}); v out: the speed of a soliton of that depth "
               f"(incoming {su.v:.6f})"])
    for b in a.bt_ext:
        tf, shift, mis, x, U, dt = phase_track(su, b, list(np.arange(30.0, 160.0 + 1e-9, 1.0)))
        A_out = -U[np.abs(x - su.v * tf[-1]) < 15].min()
        t.row(b, dt, shift.mean(), shift.std(), shift.min(), shift.max(), np.polyfit(tf, shift, 1)[0], mis.mean(),
              A_out, np.sqrt(1 - A_out * su.gamma / (1.5 * su.bt)))
    t.end()


def setup_from_file(su, a, d):
    """The equation parameters of a saved solution (v, al, bt1, bt2, theta) replace those of the command
    line, so a file is always compared with time stepping of its own equation. Older files hold only v."""
    names = [n for n in ("al", "bt1", "bt2", "theta") if n in d]
    for n in names:
        setattr(a, n, float(d[n]))
    bt = a.bt1 / a.bt2
    new = Setup(float(d["v"]) if "v" in d else su.v, bt, a.theta * a.al * bt)
    if not np.allclose([new.v, new.bt, new.gamma], [su.v, su.bt, su.gamma], rtol=1e-12, atol=0):
        print(f"note: the parameters are taken from {a.file}, not from the command line")
    return new


def mode_compare(su, a):
    d = np.load(a.file, allow_pickle=True)
    su = setup_from_file(su, a, d)
    p, Upq, b, delta = d["p"], d["U"], float(d["bt_ext"]), float(d["delta"])
    h, L = p[1] - p[0], p[-1]
    causal = "boundary" in d and str(d["boundary"]) == "causal"
    banner("compare", "a saved Newton solution against time stepping", su, a, file=a.file,
           boundary=str(d["boundary"]) if "boundary" in d else "?", btExt=f"{b:g}", L=f"{L:g}", h=f"{h:g}",
           **{"position of the incoming waves" if causal else "delta": f"{delta:.5f}"})
    _, Tg, Uts, dt, el = ts_on_pq_grid(su, b, L, h, delta)
    D = np.abs(Upq - Uts)
    P, Q = np.meshgrid(p, p, indexing="ij")
    X = (P + Q) / 2
    t = Table(f"Difference on the pq nodes (time stepping: dt = {dt:.4f}, {el:.0f} s)",
              [("region", 14, "s"), ("N - ts", 9, ".2e"), ("at x", 7, "+.1f"), ("at t", 7, "+.1f")],
              ["N - ts: max|U_newton - U_ts| in the region, and where it is",
               f"max|U|: Newton {np.abs(Upq).max():.5f}, time stepping {np.abs(Uts).max():.5f}"])
    for name, m in (("whole square", np.ones_like(D, bool)), ("t < 0", Tg < 0), ("t > 0", Tg > 0)):
        i = np.where(m, D, -1.0).argmax()
        t.row(name, D.flat[i], X.flat[i], Tg.flat[i])
    t.end()
    shift = measure_shift(su, b, (30.0, max(50.0, L / su.v)))
    if causal:                              # delta = incoming position; fit the outgoing wave
        j = len(p) - 1 - int(round(5.0 / h))
        newton, how = fit_wave_centre(p, Upq[:, j], su.v, su.bt, b, su.gamma)[0] - delta, "wave centre on q = L - 5"
    else:
        newton, how = -2 * delta, "-2 delta"
    t = Table("Phase shift of the right-moving wave", [("Newton", 9, "+.5f"), ("ts", 9, "+.5f")],
              [f"Newton: {how}; ts: time stepping, mean of the centre fit over t = 30 .. {max(50.0, L / su.v):.0f}",
               "(the two are measured differently and agree only to about 3e-3)"])
    t.row(newton, shift)
    t.end()


def mode_newton(su, a):
    causal = a.sides == "causal"
    banner("newton", "Newton started from the time-stepping solution", su, a, sides=a.sides,
           ghost="asymptotic" if causal else a.ghost, symmetry=a.symmetry, accuracy=a.accuracy,
           consistent_phase="yes" if a.consistent_phase else "no")
    t = Table("Solve", CASE + [("unknowns", 8, "d"), ("ts shift", 9, "+.5f"), ("delta", 8, ".5f"),
                               ("sides - S", 9, ".1e"), ("G(guess)", 9, ".1e")] + NEWTON,
              ["ts shift: phase shift measured in time stepping; delta: position of the incoming waves (= -shift/2,",
               "  or the fitted value with --consistent-phase)",
               "sides - S: max|guess - pure solitons| on the fixed nodes; G(guess): residual ||G||_inf of the guess",
               "guess: the time-stepping solution projected on the imposed symmetry"])
    rows = []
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
                if causal:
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
                t.row(b, L, h, s.reps.size, shift, delta, side_diff, G0, *newton_cells(r, time.perf_counter() - t1))
                if not r.converged:
                    t.note(f"btExt = {b:g}, L = {L:g}, h = {h:g}: {r.message}")
                row = [b, L, h, np.abs(r.U - Uts).max(), np.abs(r.U - Ug).max(), np.abs(Uts - Ug).max(),
                       np.abs(r.U - r.U.T).max(), np.abs(Uts - Uts.T).max()]
                if causal:
                    j = len(p) - 1 - int(round(5.0 / h))
                    row += [fit_wave_centre(p, W[:, j], su.v, su.bt, b, su.gamma)[0] - delta for W in (r.U, Uts)]
                rows.append(row)
                if a.save:
                    name = a.save.format(bt=b, L=L, h=h)
                    np.savez(name, p=p, U=r.U, U0=Ug, Uts=Uts, bt_ext=b, delta=delta,
                             residual_inf=np.array(r.residual_inf), boundary=s.boundary, ghost=a.ghost,
                             sides=a.sides, symmetry=a.symmetry, converged=r.converged, v=su.v, al=a.al,
                             bt1=a.bt1, bt2=a.bt2, theta=a.theta)
                    t.note(f"btExt = {b:g}, L = {L:g}, h = {h:g}: saved {name}")
    t.end()
    cols = CASE + [("N - ts", 9, ".2e"), ("N - guess", 9, ".2e"), ("ts - guess", 10, ".2e"), ("asym N", 9, ".2e"),
                   ("asym ts", 9, ".2e")]
    legend = ["N - ts: max|U_newton - U_ts|; N - guess: how far Newton moved; ts - guess: what the projection on the",
              "  symmetry removed from the time-stepping solution (0 unless the symmetry includes t)",
              "asym N, asym ts: time asymmetry max|U(p, q) - U(q, p)| of the Newton and time-stepping solutions"]
    if causal:
        cols += [("shift N", 9, "+.5f"), ("shift ts", 9, "+.5f")]
        legend.append("shift N, shift ts: phase shift from the wave centre on q = L - 5, the same fit for both")
    t = Table("Result", cols, legend)
    for row in rows:
        t.row(*row)
    t.end()


def mode_residual(su, a):
    banner("residual", "the time-stepping solution put into the pq difference equations", su, a,
           accuracy=a.accuracy)
    t = Table("Residual at the interior nodes", CASE + [("causal", 9, ".2e"), ("ratio", 6, ".1f"),
                                                        ("symmetrised", 11, ".2e"), ("linear terms", 12, ".1e")],
              ["causal: ||G||_inf of the time-stepping solution; ratio: to the row above (16 when h is halved, 4th order)",
               "symmetrised: the same for its time-symmetrised version (U(p, q) + U(q, p))/2",
               "linear terms: size of the linear part of G, for scale"])
    for b in a.bt_ext:
        shift = a.shift if a.shift is not None else measure_shift(su, b, (30.0, 50.0))
        prev = None
        for h in a.h:
            p, Tg, Uts, dt, el = ts_on_pq_grid(su, b, a.L[0], h, -shift / 2)
            n = len(p)
            s = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                         boundary="soliton", delta=-shift / 2, symmetric=False)
            inner = np.zeros((n, n), bool)
            inner[5:-5, 5:-5] = True                      # stencils inside the square
            R = np.abs(s.residual(Uts)[inner]).max()
            Rs = np.abs(s.residual(0.5 * (Uts + Uts.T))[inner]).max()   # (p, q) -> (q, p) is t -> -t
            t.row(b, a.L[0], h, R, prev / R if prev else None, Rs, np.abs(s._A_base @ s._vec(Uts)).max())
            prev = R
    t.end()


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
    banner("runge", "step-size check of the causal Newton solution", su, a, boundary="causal",
           position_of_the_incoming_waves=f"{pos:.5f}", collision_region=f"|p|, |q| < {a.region:g}",
           accuracy=a.accuracy)
    for b in a.bt_ext:
        t = Table(f"Solve, btExt = {b:g}", CASE + NEWTON + [("G final", 9, ".1e"), ("N - ts", 9, ".2e"),
                                                           ("res coll", 9, ".2e"), ("res else", 9, ".2e")],
                  ["G final: Newton residual ||G||_inf; N - ts: max|U_newton - U_ts|",
                   "res coll, res else: residual of the time-stepping solution in the difference equations, in the",
                   "  collision region and elsewhere (interior nodes)"])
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
            res.append((_max(R[inner & coll]), _max(R[inner & ~coll])))
            U.append(r.U)
            t.row(b, L, h, *newton_cells(r, el), r.residual_inf[-1], np.abs(r.U - Uts).max(), *res[-1])
            if not r.converged:
                t.note(f"h = {h:g}: {r.message}; the differences below are not meaningful")
        t.end()

        n0 = U[0].shape[0]
        p0 = (np.arange(n0) - (n0 - 1) / 2) * hs[0]
        P, Q = np.meshgrid(p0, p0, indexing="ij")
        coll = (np.abs(P) < a.region) & (np.abs(Q) < a.region)
        # differences of successive grids on the nodes of the coarsest one
        D = [np.abs(U[i][::2**i, ::2**i] - U[i + 1][::2**(i + 1), ::2**(i + 1)]) for i in range(len(hs) - 1)]
        i_c, i_e = np.where(coll, D[0], -1.0).argmax(), np.where(~coll, D[0], -1.0).argmax()
        t = Table(f"Runge, btExt = {b:g}",
                  [("grids", 12, "s"), ("diff coll", 9, ".2e"), ("ratio", 6, ".1f"), ("diff else", 9, ".2e"),
                   ("ratio", 6, ".1f"), ("res ratio coll", 14, ".1f"), ("res ratio else", 14, ".1f")],
                  ["diff coll, diff else: max|U_h - U_h/2| on the nodes of the coarsest grid, in the collision region and",
                   "  elsewhere; ratio: to the row above. res ratio: residual(h) / residual(h/2) from the table above.",
                   "  All ratios are 16 for a 4th-order scheme.",
                   f"largest difference of the first pair: collision region at (p, q) = ({P.flat[i_c]:.1f}, {Q.flat[i_c]:.1f}), "
                   f"elsewhere at ({P.flat[i_e]:.1f}, {Q.flat[i_e]:.1f})"])
        prev = None
        for i, Di in enumerate(D):
            d = (_max(Di[coll]), _max(Di[~coll]))
            t.row(f"{hs[i]:g} -> {hs[i + 1]:g}", d[0], _ratio(prev[0], d[0]) if prev else None, d[1],
                  _ratio(prev[1], d[1]) if prev else None, _ratio(res[i][0], res[i + 1][0]),
                  _ratio(res[i][1], res[i + 1][1]))
            prev = d
        t.end()


def mode_box(su, a):
    inset = 5.0
    if a.file:
        d = np.load(a.file, allow_pickle=True)
        if "boundary" not in d or str(d["boundary"]) != "causal":
            raise SystemExit(f"box: {a.file} is not a --boundary causal file")
        su = setup_from_file(su, a, d)
        p_ref, U_ref, h, pos = d["p"], d["U"], float(d["p"][1] - d["p"][0]), float(d["delta"])
        bts, Ls, ref = [float(d["bt_ext"])], sorted(a.L), f"{a.file} (L = {p_ref[-1]:g})"
    else:
        h, pos = a.h[0], a.position if a.position is not None else incoming_position(su)
        bts, Ls, ref = a.bt_ext, sorted(a.L)[:-1], f"the L = {max(a.L):g} solution"
        if not Ls:
            raise SystemExit("box: give at least two values of --L, or a file")
    banner("box", "box-size check of the causal Newton solution", su, a, boundary="causal", reference=ref,
           position_of_the_incoming_waves=f"{pos:.5f}", collision_region=f"|p|, |q| < {a.region:g}",
           accuracy=a.accuracy)
    for b in bts:
        t = Table(f"Difference from the reference on the common square, btExt = {b:g}",
                  CASE + NEWTON + [("diff", 9, ".2e"), ("at p", 7, "+.1f"), ("at q", 7, "+.1f"), ("diff coll", 9, ".2e"),
                                   ("centre", 9, "+.5f"), ("ref centre", 10, "+.5f")],
                  ["diff: max|U_L - U_reference| on the whole L square, and where; diff coll: in the collision region",
                   f"centre: outgoing wave centre fitted on q = L - {inset:g}; ref centre: the reference on the same line"])
        if not a.file:
            s, _, _, r, el = causal_solve(su, a, b, max(a.L), h, pos)
            p_ref, U_ref = s.p, r.U
            t.row(b, max(a.L), h, *newton_cells(r, el), None, None, None, None, None, None)
            t.note(f"L = {max(a.L):g} is the reference" + ("" if r.converged else f": {r.message}"))
        n_ref = len(p_ref)
        for L in Ls:
            if L >= p_ref[-1] - 1e-9:
                t.note(f"L = {L:g}: not smaller than the reference, skipped")
                continue
            s, P, Q, r, el = causal_solve(su, a, b, L, h, pos)
            n = s.n
            k = (n_ref - n) // 2
            if not np.allclose(p_ref[k:k + n], s.p, rtol=0, atol=1e-9 * p_ref[-1]):
                t.note(f"L = {L:g}: its nodes are not nodes of the reference grid, skipped")
                continue
            D = np.abs(r.U - U_ref[k:k + n, k:k + n])
            i = D.argmax()
            j = int(round(inset / h))
            c = fit_wave_centre(s.p, r.U[:, -1 - j], su.v, su.bt, b, su.gamma)[0]
            c_ref = fit_wave_centre(p_ref, U_ref[:, k + n - 1 - j], su.v, su.bt, b, su.gamma)[0]
            coll = (np.abs(P) < a.region) & (np.abs(Q) < a.region)
            t.row(b, L, h, *newton_cells(r, el), D.max(), P.flat[i], Q.flat[i], D[coll].max(), c, c_ref)
            if not r.converged:
                t.note(f"L = {L:g}: {r.message}")
        t.end()


def two_soliton_remainder(su, x, u, b):
    """u on one time level minus the best pair S(x - c) + S(x + c) of BPE solitons (centre c and speed
    free, so amplitude and width free). Returns the remainder split by region, and the fitted values."""
    from scipy.optimize import least_squares
    S = lambda xi, speed: bpe_soliton(xi, speed, su.bt, b, su.gamma)
    model = lambda par: S(x - par[0], par[1]) + S(x + par[0], par[1])
    c0 = abs(x[np.where(x >= 0, np.abs(u), -1.0).argmax()])
    r = least_squares(lambda par: model(par) - u, [c0, su.v], x_scale=[1.0, 1e-3],
                      bounds=([0.0, 0.5 * su.v], [np.inf, 0.5 * (1.0 + su.v)]))
    c, speed = r.x
    d = u - model(r.x)
    half = 2.0 / (su.s(b) * np.sqrt((1 - b * su.bt * su.v**2) / (1 - b * su.bt * speed**2) * (1 - speed**2) / (1 - su.v**2)))
    dist = np.abs(np.abs(x) - c)                        # distance from the nearer wave centre
    on, behind, ahead = dist <= half, np.abs(x) < c - half, np.abs(x) > c + half
    return dict(all=_max(np.abs(d)), on=_max(np.abs(d[on])), behind=_max(np.abs(d[behind])),
                ahead=_max(np.abs(d[ahead])), mid=float(d[np.abs(x).argmin()]), c=c, speed=speed,
                amp=float(S(0.0, speed)))


def mode_elastic(su, a):
    L, h = a.L[0], a.h[0]
    pos = a.position if a.position is not None else incoming_position(su)
    n = int(round(2 * L / h)) + 1
    k = int(round(2 * L / (3 * h)))                     # time level of t = L/(3v): q - p = k h
    t_fit = k * h / (2 * su.v)
    amp = -1.5 * su.bt * (1 - su.v**2) / su.gamma
    banner("elastic", "what is left besides two solitons, before and after the collision", su, a, boundary="causal",
           L=f"{L:g}", h=f"{h:g}", position_of_the_incoming_waves=f"{pos:.5f}", fit_times=f"t = -+{t_fit:.3f}",
           accuracy=a.accuracy)
    t = Table("Remainder u - (two fitted solitons), max norm",
              [("btExt", 6, "g"), ("solution", 8, "s"), ("before", 9, ".2e"), ("after", 9, ".2e"), ("on wave", 9, ".2e"),
               ("behind", 9, ".2e"), ("ahead", 9, ".2e"), ("at x = 0", 9, "+.1e"), ("shift", 9, "+.5f"),
               ("speed", 8, ".5f"), ("amp", 9, ".6f")],
              ["solution: exact = the good-Boussinesq two-soliton formula (btExt = 0 only), Newton = boundary 'causal',",
               "  ts = time stepping; all on the same pq nodes",
               f"before, after: the remainder at t = -{t_fit:.3f} and t = +{t_fit:.3f}; the fit is S(x - c) + S(x + c) with the centre c",
               "  and the speed of the BPE soliton free (so its amplitude and width too)",
               "on wave, behind, ahead: the remainder after the collision within 2 widths (2/s) of a wave centre, between",
               "  the two waves, and outside them ('-': no node there); at x = 0: its signed value midway between the waves",
               "shift: phase shift, (c after) + (c before) - 2 v t: how far the wave is from where free motion from its",
               "  position before the collision would have put it; speed, amp: fitted after the",
               f"  collision (incoming: speed {su.v:.5f}, amplitude {amp:.6f})",
               "Newton solves: see the notes below the table; btExt = 0 is the control (an elastic collision)"])
    for b in a.bt_ext:
        s, P, Q, r, el = causal_solve(su, a, b, L, h, pos)
        _, _, Uts, _, el_ts = ts_on_pq_grid(su, b, L, h, pos)
        t.note(f"btExt = {b:g}: Newton {r.message} ({el:.0f} s), ||G|| {r.residual_inf[-1]:.1e}; time stepping {el_ts:.0f} s; "
               f"max|U_newton - U_ts| {np.abs(r.U - Uts).max():.2e}")
        sols = [("Newton", r.U), ("ts", Uts)]
        if b == 0:
            sols.insert(0, ("exact", two_soliton_pq(P, Q, su.v, su.bt, su.gamma)))
        x = s.p[0] + k * h / 2.0 + h * np.arange(n - k)
        for name, U in sols:
            before = two_soliton_remainder(su, x, np.diagonal(U, offset=-k), b)
            after = two_soliton_remainder(su, x, np.diagonal(U, offset=k), b)
            t.row(b, name, before["all"], after["all"], after["on"], after["behind"], after["ahead"], after["mid"],
                  after["c"] + before["c"] - 2 * su.v * t_fit, after["speed"], after["amp"])
    t.end()


def main():
    floats = lambda s: [float(v) for v in s.split(",")]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("validate", "phase", "compare", "newton", "residual", "runge", "box", "elastic"))
    ap.add_argument("file", nargs="?",
                    help="compare: a run_pq.py --save file; box: optional reference file. btExt, L, h, the position "
                         "or delta and the equation parameters are read from the file")
    ap.add_argument("--bt-ext", type=floats, default=None, help="comma-separated list")
    ap.add_argument("--L", type=floats, default=None,
                    help="half side of the pq square; newton, residual: default 40; runge: 20; box: list, default "
                         "20,30,40; elastic: 60")
    ap.add_argument("--h", type=floats, default=None,
                    help="pq grid step(s); newton, residual, elastic: default 0.4; runge: default 0.4,0.2,0.1; box: 0.2")
    ap.add_argument("--position", type=float, default=None,
                    help="runge, box, elastic: position of the incoming waves (default: the good-Boussinesq half "
                         "phase shift)")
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
                    "newton": [0.2], "residual": [0.2], "runge": [1.0], "box": [1.0],
                    "elastic": [0.0, 0.2, 0.5, 1.0]}.get(a.mode)
    if a.L is None:
        a.L = {"runge": [20.0], "box": [20.0, 30.0, 40.0], "elastic": [60.0]}.get(a.mode, [40.0])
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
     "newton": mode_newton, "residual": mode_residual, "runge": mode_runge, "box": mode_box,
     "elastic": mode_elastic}[a.mode](su, a)
    print(f"\nelapsed {time.perf_counter() - t:.0f} s")


if __name__ == "__main__":
    main()
