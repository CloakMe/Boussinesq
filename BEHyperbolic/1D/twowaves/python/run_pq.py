"""Driver for the two-wave Newton solver in (p, q) coordinates (pq_solver.py).

    python run_pq.py                                  # btExt = 0, compare with the exact two-soliton
    python run_pq.py --bt-ext 0.2 --continuation --consistent-phase
    python run_pq.py --boundary mirror --no-plot
    python run_pq.py --bt-ext 0.2 --continuation --consistent-phase --boundary soliton-asymptotic
    python run_pq.py --bt-ext 0.2 --continuation --boundary causal
    python run_pq.py --bt-ext 0.05 --continuation --consistent-phase --save bt005.npz
    python run_pq.py --bt-ext 0.1 --continuation --consistent-phase --start bt005.npz   # resume at 0.05

The square p, q in [-L, L]; on each side there is a single wave. --boundary soliton (default)
prescribes it as the exact BPE soliton with phase shift 2*delta (delta starts at the
good-Boussinesq value; --consistent-phase fits it from the solution). --boundary mirror only
asks dU/dn = 0. --boundary asymptotic gives no side data either: beyond a side the solution is continued
as (single wave) + (tail decaying with the soliton rate), so the phase shift is found by the solve.
--boundary soliton-asymptotic prescribes the sides as soliton does, and uses that continuation (not
the reflection of soliton) for the stencils that reach beyond them, which is more accurate. After the
--boundary causal prescribes only the incoming waves, on the two past sides q = -L and p = +L, and
leaves the two future (t-end) sides free, with that continuation; the solution is then even in x only
(not in t), delta is the position of the incoming waves, and the phase shift is found by the solve.
After the solve, the profile just inside two sides is compared with the BPE soliton, and the phase
shift is read off.

--start FILE takes U, delta and btExt from a file written by --save (same grid) instead of the
good-Boussinesq two-soliton at btExt = 0: with --continuation the march goes from the saved btExt
to --bt-ext, without it there is one solve at --bt-ext from the saved U.

Two windows are shown (unless --no-plot): the solution in p, q with the side profiles and the Newton
history, and a slide show of U(x) at one time, stepped by hand with buttons (xt_slides.py; it also opens
a --save file: python xt_slides.py FILE).
"""
import argparse
import time

import numpy as np

from continuation import bt_ext_continuation
from pq_solver import (BoussinesqPQNewtonSolver, bpe_soliton, fit_wave_centre, solve_consistent_phase,
                       two_soliton_pq)

# --boundary choice -> (boundary, ghost) of BoussinesqPQNewtonSolver
BOUNDARIES = {"soliton": ("soliton", "mirror"),
              "soliton-asymptotic": ("soliton", "asymptotic"),
              "mirror": ("mirror", "mirror"),
              "asymptotic": ("asymptotic", "asymptotic"),
              "causal": ("causal", "asymptotic")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--L", type=float, default=40.0, help="p and q in [-L, L]")
    ap.add_argument("--h", type=float, default=0.4, help="step in p and q")
    ap.add_argument("--accuracy", type=int, default=4, choices=(2, 4), help="order of the differences")
    ap.add_argument("--al", type=float, default=3.0)
    ap.add_argument("--bt1", type=float, default=1.0)
    ap.add_argument("--bt2", type=float, default=1.0)
    ap.add_argument("--bt-ext", type=float, default=0.0)
    ap.add_argument("--c", type=float, default=0.2862, help="sets k as in run_ch_1d.py; wave speed v = sqrt(1 - k^2)")
    ap.add_argument("--theta", type=float, default=1.0)
    ap.add_argument("--eps", type=float, default=1e-10, help="tolerance on ||G||_inf")
    ap.add_argument("--max-iter", type=int, default=30)
    ap.add_argument("--boundary", default="soliton", choices=tuple(BOUNDARIES),
                    help="soliton: sides prescribed as BPE solitons, values beyond them reflected; "
                         "soliton-asymptotic: the same sides, values beyond them continued as (single wave) + "
                         "(decaying tail), more accurate; mirror: dU/dn = 0; asymptotic: no side data, only "
                         "that continuation; causal: incoming solitons on the past sides q = -L and p = +L, "
                         "the future sides free with that continuation, even in x only")
    ap.add_argument("--consistent-phase", action="store_true",
                    help="with --boundary soliton or soliton-asymptotic: fit the phase shift from the "
                         "solution and re-solve")
    ap.add_argument("--inset", type=float, default=5.0,
                    help="distance from the side of the line where the wave is fitted")
    ap.add_argument("--continuation", action="store_true",
                    help="continuation in btExt from 0 (or the --start btExt) to --bt-ext "
                         "(continuation.py: adaptive step)")
    ap.add_argument("--cont-step", type=float, default=0.05, help="initial btExt step of the continuation")
    ap.add_argument("--start", default="", metavar="FILE",
                    help="resume from a --save file: start from its U and delta, and with "
                         "--continuation from its btExt (needs the same --L and --h)")
    ap.add_argument("--save", default="", help="save p, U, U0, btExt, delta and the parameters to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    k = np.sqrt(0.5 - np.sqrt(1 - 4 * args.c**2) / 2)
    v = np.sqrt(1 - k**2)
    bt = args.bt1 / args.bt2
    gamma = args.theta * args.al * bt
    n = int(round(2 * args.L / args.h)) + 1
    L = (n - 1) * args.h / 2
    grid = np.linspace(-L, L, n)
    P, Q = np.meshgrid(grid, grid, indexing="ij")
    U0 = two_soliton_pq(P, Q, v, bt, gamma)          # exact at btExt = 0
    # good-Boussinesq half phase shift: the p-wave on q = +L is centred at -delta
    delta0 = -fit_wave_centre(grid, U0[:, -1], v, bt, 0.0, gamma)[0]

    params = dict(v=v, al=args.al, bt1=args.bt1, bt2=args.bt2, theta=args.theta)
    U_start, bt_from, delta_start = U0, 0.0, delta0
    if args.start:
        with np.load(args.start) as f:
            if f["U"].shape != (n, n) or not np.allclose(f["p"], grid, rtol=0, atol=1e-9 * L):
                ap.error(f"--start {args.start}: grid {f['p'].size} points on [{f['p'][0]:g}, {f['p'][-1]:g}] "
                         f"does not match this run ({n} points on [{-L:g}, {L:g}]); use the same --L and --h")
            U_start, bt_from, delta_start = f["U"], float(f["bt_ext"]), float(f["delta"])
            for name, val in params.items():           # files from before these were saved only have v
                if name in f and not np.isclose(float(f[name]), val, rtol=1e-12, atol=0):
                    print(f"warning: --start file has {name} = {float(f[name]):g}, this run has {val:g}")
        print(f"start: {args.start}, btExt = {bt_from:g}, delta = {delta_start:.4f}")
    continuation = args.continuation and args.bt_ext != bt_from
    boundary, ghost = BOUNDARIES[args.boundary]
    solver = BoussinesqPQNewtonSolver(n, args.h, v, args.bt1, args.bt2, args.al,
                                      bt_from if continuation else args.bt_ext, args.theta,
                                      accuracy=args.accuracy, boundary=boundary, delta=delta_start,
                                      ghost=ghost)
    p = solver.p
    print(f"grid: {n} x {n} = {n * n} nodes, {solver.reps.size} unknowns after symmetry ({solver.symmetry}); "
          f"k = {k:.4f}, v = {v:.4f}, t from {-L / v:.1f} to {L / v:.1f}; "
          f"good-Boussinesq delta = {delta0:.4f}")

    tic = time.perf_counter()
    attempts = []

    def solve(guess, verbose=False):
        kw = dict(eps=args.eps, max_iter=args.max_iter, verbose=verbose)
        if args.consistent_phase and boundary == "soliton":
            r, _, _ = solve_consistent_phase(solver, guess, inset=args.inset, **kw)
        else:
            r = solver.solve(guess, **kw)
        attempts.append(r)
        return r

    if continuation:
        cont = bt_ext_continuation(solver, U_start, bt_from=bt_from, bt_to=args.bt_ext, step=args.cont_step,
                                   solve=solve)
        # solver is now at the last accepted btExt (and its delta); report that solution
        res = cont.results[-1] if cont.results else attempts[-1]
    else:
        res = solve(U_start, verbose=True)
    print(f"btExt = {solver.bt_ext:.4f}: {res.message}, delta = {solver.delta:.4f}, "
          f"max|U| = {np.abs(res.U).max():.5f}")
    print(f"elapsed time = {time.perf_counter() - tic:.2f}s")
    U = res.U
    b = solver.bt_ext
    print(f"max|U0| = {np.abs(U0).max():.5f}, max|U| = {np.abs(U).max():.5f}, "
          f"max|U - U0| = {np.abs(U - U0).max():.3e}  (U0 = good-Boussinesq two-soliton)")

    # the single waves just inside the sides q = -L and q = +L (by symmetry the p = +-L sides
    # carry the same waves in q)
    print(f"BPE soliton of speed v: amplitude {bpe_soliton(0.0, v, bt, b, gamma):.5f}, width parameter "
          f"{np.sqrt(bt * (1 - v**2) / (4 * (1 - b * bt * v**2))):.4f}")
    j = int(round(args.inset / args.h))
    lines = {f"q = -L+{args.inset:g}": U[:, j], f"q = +L-{args.inset:g}": U[:, -1 - j]}
    centres = {}
    for name, prof in lines.items():
        c, dev = fit_wave_centre(p, prof, v, bt, b, gamma)
        centres[name] = c
        print(f"  {name}: wave centre p = {c:+.4f}, max|U - S(p - centre)| = {dev:.2e}, min U = {prof.min():.5f}")
    c_before, c_after = centres.values()
    print(f"phase shift of the right-moving wave (p after - p before) = {c_after - c_before:+.4f}")

    if args.save:
        np.savez(args.save, p=p, U=U, U0=U0, bt_ext=b, delta=solver.delta, residual_inf=res.residual_inf,
                 boundary=boundary, ghost=ghost, symmetry=solver.symmetry, converged=res.converged, **params)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(12, 9))
        mesh = ax[0, 0].pcolormesh(p, p, U.T, shading="auto", cmap="viridis")
        fig.colorbar(mesh, ax=ax[0, 0])
        ax[0, 0].set_xlabel("p = x - v t"); ax[0, 0].set_ylabel("q = x + v t"); ax[0, 0].set_title("U(p, q)")
        mesh = ax[0, 1].pcolormesh(p, p, (U - U0).T, shading="auto", cmap="RdBu_r")
        fig.colorbar(mesh, ax=ax[0, 1])
        ax[0, 1].set_xlabel("p"); ax[0, 1].set_ylabel("q"); ax[0, 1].set_title("U - U0 (good Boussinesq)")
        for name, prof in lines.items():
            ax[1, 0].plot(p, prof, label=f"U(p, {name[4:]})")
            ax[1, 0].plot(p, bpe_soliton(p - centres[name], v, bt, b, gamma), "k:", lw=1)
        ax[1, 0].set_xlabel("p"); ax[1, 0].set_title("single waves near the sides (dotted: BPE soliton)")
        ax[1, 0].legend(); ax[1, 0].set_xlim(-25, 25)
        ax[1, 1].semilogy(res.residual_inf, "o-b", label="||G||_inf")
        ax[1, 1].semilogy(range(1, len(res.step_inf) + 1), res.step_inf, "s-r", label="||dU||_inf")
        ax[1, 1].set_xlabel("Newton iteration (last solve)"); ax[1, 1].legend(); ax[1, 1].grid(True, which="both")
        fig.tight_layout()
        # second window: the solution in x, t, one time level per slide (xt_slides.py)
        from xt_slides import incoming_waves, single_wave, xt_slideshow
        xt_slideshow(p, U, v, title=f"btExt = {b:g} ({args.boundary})",
                     incoming=incoming_waves(v, bt, b, gamma, solver.delta), soliton=single_wave(bt, b, gamma))
        plt.show()


if __name__ == "__main__":
    main()
