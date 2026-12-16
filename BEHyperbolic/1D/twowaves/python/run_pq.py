"""Driver for the two-wave Newton solver in (p, q) coordinates (pq_solver.py).

    python run_pq.py                                  # btExt = 0, compare with the exact two-soliton
    python run_pq.py --bt-ext 0.2 --continuation --consistent-phase
    python run_pq.py --boundary mirror --no-plot

The square p, q in [-L, L]; on each side there is a single wave. --boundary soliton (default)
prescribes it as the exact BPE soliton with phase shift 2*delta (delta starts at the
good-Boussinesq value; --consistent-phase fits it from the solution). --boundary mirror only
asks dU/dn = 0. After the solve, the profile just inside two sides is compared with the BPE
soliton, and the phase shift is read off.
"""
import argparse
import time

import numpy as np

from pq_solver import (BoussinesqPQNewtonSolver, bpe_soliton, fit_wave_centre, solve_consistent_phase,
                       two_soliton_pq)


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
    ap.add_argument("--boundary", default="soliton", choices=BoussinesqPQNewtonSolver.BOUNDARIES)
    ap.add_argument("--consistent-phase", action="store_true",
                    help="with --boundary soliton: fit the phase shift from the solution and re-solve")
    ap.add_argument("--inset", type=float, default=5.0,
                    help="distance from the side of the line where the wave is fitted")
    ap.add_argument("--continuation", action="store_true", help="march btExt from 0 to --bt-ext")
    ap.add_argument("--cont-step", type=float, default=0.05)
    ap.add_argument("--save", default="", help="save p, U, U0 to this .npz file")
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

    bt_steps = [args.bt_ext]
    if args.continuation and args.bt_ext != 0.0:
        m = max(1, int(np.ceil(abs(args.bt_ext) / args.cont_step - 1e-9)))
        bt_steps = list(np.linspace(0.0, args.bt_ext, m + 1))
    solver = BoussinesqPQNewtonSolver(n, args.h, v, args.bt1, args.bt2, args.al, bt_steps[0], args.theta,
                                      accuracy=args.accuracy, boundary=args.boundary, delta=delta0)
    p = solver.p
    print(f"grid: {n} x {n} = {n * n} nodes, {solver.reps.size} unknowns after symmetry; "
          f"k = {k:.4f}, v = {v:.4f}, t from {-L / v:.1f} to {L / v:.1f}; "
          f"good-Boussinesq delta = {delta0:.4f}")

    tic = time.perf_counter()
    start = U0
    for b in bt_steps:
        solver.set_bt_ext(b)
        last = b == bt_steps[-1]
        kw = dict(eps=args.eps, max_iter=args.max_iter)
        if args.consistent_phase and args.boundary == "soliton":
            res, _, _ = solve_consistent_phase(solver, start, inset=args.inset, verbose=last, **kw)
        else:
            res = solver.solve(start, verbose=last, **kw)
        print(f"btExt = {b:.4f}: {res.message}, delta = {solver.delta:.4f}, "
              f"max|U| = {np.abs(res.U).max():.5f}")
        if not res.converged:
            break
        start = res.U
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
        np.savez(args.save, p=p, U=U, U0=U0, bt_ext=b, v=v, delta=solver.delta, residual_inf=res.residual_inf)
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
        plt.show()


if __name__ == "__main__":
    main()
