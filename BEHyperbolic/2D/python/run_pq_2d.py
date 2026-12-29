"""Driver of the two-wave pq Newton solver (pq_solver_2d.py): the head-on collision of two 2D
solitons as one boundary-value problem for U(x, p, q), p = y - c t, q = y + c t.

    python run_pq_2d.py                         # beta = 1, c = 0.9: 20 x 65 x 65 nodes, 2 minutes
    python run_pq_2d.py --check 12              # and the comparison with time stepping
    python run_pq_2d.py --h 0.5 --L 9           # a quick look, 10 s
    python run_pq_2d.py --boundary soliton --h 0.25    # two solitons on all sides, even in t (20 minutes)
    python run_pq_2d.py --save pq.npz --no-plot

Defaults are beta = 1, c = 0.9 and not the beta = 3, c = 0.45 of run_be2d.py: there the collision blows
up (time stepping shows it), and Newton finds no solution. See the README.

The wave is narrow in y (half height at |y| = 1) and wide in x (at |x| = 4.5), so the step of p and q
(--h) is smaller than the step of x (--hx). In x the tail is long (5 % of the peak at x = 16), and the
two solitons are prescribed on the x side also after the collision, so that side must be far: the x
grid is uniform up to --x-uniform and then every step is --x-ratio times the one before, until
--x-end (20 nodes reach x = 46.6). --x-ratio 1 gives the uniform grid.

--boundary causal (default): the two solitons are prescribed on the past sides only, the outgoing
    waves are found. Newton converges from the sum of the two solitons in 4 iterations and the
    solution agrees with time stepping.
--boundary soliton: the two solitons on all sides, even in t. The collision is not elastic, so this
    is not the collision (it differs from time stepping by 0.2 of the peak); kept for the record.
    Newton does not converge from the sum of the two solitons there: the interaction is switched on
    in --steps steps (BoussinesqPQ2DSolver.continuation); --direct tries Newton from the sum.

--check K   time-steps from the layer t = -K h/c of the solution to +K h/c with the Taylor scheme and
            prints the difference to the pq layers (compare_ts_pq_2d.py). The layer at that time is
            |y| <= L - K h and the waves are at y = -/+ K h, so K <= (L - 3)/(2 h) or so.
--save FILE.npz  writes U (nx, n, n), x, p and the parameters.
Windows (unless --no-plot): U(0, p, q); u(x, y) at five times; max over x, y against t with the value
for two solitons that do not interact.
"""
import argparse
import time

import numpy as np

from pq_solver_2d import BoussinesqPQ2DSolver
from soliton_newton import stretched_grid


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--x-end", type=float, default=40.0, help="x from 0 to at least x_end (even in x)")
    ap.add_argument("--hx", type=float, default=1.0, help="step in x (up to --x-uniform)")
    ap.add_argument("--x-uniform", type=float, default=8.0, help="the x grid is uniform up to here")
    ap.add_argument("--x-ratio", type=float, default=1.2,
                    help="beyond --x-uniform every x step is this times the one before; 1: uniform to x_end")
    ap.add_argument("--L", type=float, default=12.0, help="p, q in [-L, L]")
    ap.add_argument("--h", type=float, default=0.375, help="step in p and q")
    ap.add_argument("--c", type=float, default=0.9, help="speed; needs beta c^2 < 1")
    ap.add_argument("--alpha", type=float, default=-1.0)
    ap.add_argument("--beta1", type=float, default=1.0)
    ap.add_argument("--beta2", type=float, default=1.0)
    ap.add_argument("--order", type=int, default=4, choices=(2, 4))
    ap.add_argument("--boundary", default="causal", choices=BoussinesqPQ2DSolver.BOUNDARIES)
    ap.add_argument("--symmetry", default=None, choices=BoussinesqPQ2DSolver.SYMMETRIES,
                    help="y: even in y (default for causal); xt: also even in t (default for soliton); none")
    ap.add_argument("--delta", type=float, default=0.0,
                    help="soliton boundary: half of the phase shift in the boundary data")
    ap.add_argument("--steps", type=int, default=4, help="soliton boundary: steps of the interaction homotopy")
    ap.add_argument("--direct", action="store_true",
                    help="soliton boundary: Newton from the sum of two solitons, no homotopy")
    ap.add_argument("--eps", type=float, default=1e-9, help="Newton stops at ||G||_inf < eps")
    ap.add_argument("--check", type=int, default=0, metavar="K",
                    help="compare with time stepping from t = -K h/c to K h/c")
    ap.add_argument("--save", default="", help="save the solution to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    x = stretched_grid(args.x_end, args.hx, args.x_uniform, args.x_ratio) if args.x_ratio > 1.0 else None
    s = BoussinesqPQ2DSolver(args.x_end, args.hx, args.L, args.h, args.c, args.alpha, args.beta1, args.beta2,
                             args.order, args.symmetry, args.delta, boundary=args.boundary, x=x)
    print(f"x in [0, {s.x[-1]:.4g}] step {s.x[1]:g}{f' to {s.x[-1] - s.x[-2]:.3g}' if x is not None else ''}, p, q in [-{s.L:g}, {s.L:g}] step {s.h:g}: "
          f"{s.nx} x {s.n} x {s.n} nodes, {s.n_unknowns} unknowns (boundary {s.boundary}, symmetry {s.symmetry}), "
          f"order {args.order}")
    print(f"single soliton: peak {s.profile.U[0, 0]:.6f}, mu = {s.profile.mu:.6f}; t from {-s.L / s.c:.2f} to {s.L / s.c:.2f}")
    if args.direct or args.boundary == "causal":
        res = s.solve(eps=args.eps)
    else:
        res, _ = s.continuation(eps=args.eps, steps=args.steps)
    U, B = res.U, s.two_solitons()
    i0 = (s.n - 1) // 2
    print(f"\n{res.message}, {time.perf_counter() - t0:.0f} s")
    print(f"  U at the centre of the collision = {U[0, i0, i0]:.6f} (two solitons without interaction: {B[0, i0, i0]:.6f})")
    print(f"  max U = {U.max():.6f}, min U = {U.min():.6f}, max|U - B| = {np.abs(U - B).max():.6f}")
    if not res.converged:
        return
    print(f"  ||G||_inf = {np.abs(s.residual(U)[s.free_mask()]).max():.2e}")

    if args.check:
        from compare_ts_pq_2d import compare_with_time_stepping
        compare_with_time_stepping(s, U, args.check)

    if args.save:
        np.savez(args.save, U=U, x=s.x, p=s.p, hx=s.hx, h=s.h, c=s.c, alpha=s.alpha, beta1=s.beta1, beta2=s.beta2,
                 order=s.order, boundary=s.boundary, symmetry=s.symmetry, delta=s.delta)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
        for a, M, name in ((ax[0], U[0], "U(0, p, q)"), (ax[1], (U - B)[0], "U - B at x = 0 (the interaction)")):
            m = a.pcolormesh(s.p, s.p, M.T, shading="auto"); fig.colorbar(m, ax=a)
            a.set_aspect("equal"); a.set_xlabel("p = y - c t"); a.set_ylabel("q = y + c t"); a.set_title(name)
        fig.tight_layout()

        kmax = int((s.L - 4.0) / s.h)
        ks = [-kmax, -kmax // 2, 0, kmax // 2, kmax]
        fig2, ax2 = plt.subplots(1, 5, figsize=(19, 4.2), sharey=True)
        xf = np.concatenate([-s.x[:0:-1], s.x])
        for a, k in zip(ax2, ks):
            y, u, _ = s.at_time(U, k)
            m = a.pcolormesh(xf, y, np.concatenate([u[:0:-1], u], axis=0).T, shading="auto", vmin=U.min(), vmax=U.max())
            a.set_title(f"t = {k * s.h / s.c:.2f}"); a.set_xlabel("x")
        ax2[0].set_ylabel("y"); fig2.colorbar(m, ax=ax2, fraction=0.015)

        fig3, a3 = plt.subplots(figsize=(8, 5))
        kk = np.arange(-kmax, kmax + 1)
        a3.plot(kk * s.h / s.c, [s.at_time(U, k)[1].max() for k in kk], "b", label="max u, pq solution")
        a3.plot(kk * s.h / s.c, [s.at_time(B, k)[1].max() for k in kk], "k--", label="two solitons without interaction")
        a3.set_xlabel("t"); a3.set_title("max over x, y"); a3.legend(); a3.grid(alpha=0.3)
        fig3.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
