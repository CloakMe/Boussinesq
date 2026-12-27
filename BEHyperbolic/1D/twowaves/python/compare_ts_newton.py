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

newton: the starting guess is the time-symmetrised causal solution on the pq grid. --sides soliton keeps
the usual pure-soliton side values (as run_pq.py), --sides ts replaces them by the symmetrised causal
values. See ../ts_vs_newton_2026-12-27.md for the results.
"""
import argparse
import time
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from bpe_timestep import BPETimeStepper
from pq_solver import BoussinesqPQNewtonSolver, bpe_soliton, solve_consistent_phase, two_soliton_pq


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
                s = BoussinesqPQNewtonSolver(n, h, su.v, a.bt1, a.bt2, a.al, b, a.theta, accuracy=a.accuracy,
                                             boundary="soliton", delta=delta,
                                             ghost="mirror" if a.ghost == "ts" else a.ghost, border=w + 1)
                Ug = s.symmetrize(Uts)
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
                print(f"btExt={b:g} L={L:g} h={h:g} sides={a.sides} ghost={a.ghost}: time-stepping shift {shift:+.5f}, "
                      f"|ts sides - pure solitons| {side_diff:.1e}, ||G(guess)|| {G0:.1e}")
                print(f"   Newton: {r.message} ({time.perf_counter() - t1:.0f}s), delta {delta:.5f}; "
                      f"max|U_newton - U_ts| {np.abs(r.U - Uts).max():.2e}, max|U_newton - sym(U_ts)| "
                      f"{np.abs(r.U - Ug).max():.2e}, max|U_ts - sym(U_ts)| {np.abs(Uts - Ug).max():.2e}")
                if a.save:
                    name = a.save.format(bt=b, L=L, h=h)
                    np.savez(name, p=p, U=r.U, U0=Ug, Uts=Uts, bt_ext=b, delta=delta,
                             residual_inf=np.array(r.residual_inf), boundary="soliton", ghost=a.ghost,
                             sides=a.sides, converged=r.converged, v=su.v, al=a.al, bt1=a.bt1, bt2=a.bt2, theta=a.theta)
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


def main():
    floats = lambda s: [float(v) for v in s.split(",")]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("validate", "phase", "compare", "newton", "residual"))
    ap.add_argument("file", nargs="?", help="compare: a run_pq.py --save file")
    ap.add_argument("--bt-ext", type=floats, default=None, help="comma-separated list")
    ap.add_argument("--L", type=floats, default=[40.0], help="newton, residual: half side of the pq square")
    ap.add_argument("--h", type=floats, default=[0.4], help="newton, residual: pq grid step(s)")
    ap.add_argument("--sides", choices=("soliton", "ts"), default="ts", help="newton: side values")
    ap.add_argument("--ghost", choices=("mirror", "asymptotic", "ts"), default="asymptotic",
                    help="newton: ghost values beyond the sides; ts = from time stepping (needs --sides ts)")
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
                    "newton": [0.2], "residual": [0.2]}.get(a.mode)
    if a.mode == "compare" and not a.file:
        ap.error("compare needs a file")
    if a.ghost == "ts" and a.sides != "ts":
        ap.error("--ghost ts needs --sides ts")
    if a.consistent_phase and a.sides == "ts":
        ap.error("--consistent-phase only with --sides soliton")
    su = Setup.from_args(a)
    t = time.perf_counter()
    {"validate": mode_validate, "phase": mode_phase, "compare": mode_compare,
     "newton": mode_newton, "residual": mode_residual}[a.mode](su, a)
    print(f"elapsed {time.perf_counter() - t:.0f}s")


if __name__ == "__main__":
    main()
