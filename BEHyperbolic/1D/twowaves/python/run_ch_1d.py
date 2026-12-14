"""Driver for the Newton solver (Python counterpart of test_ch_1d.m).

    python run_ch_1d.py              # solve and plot
    python run_ch_1d.py --no-plot    # solve only
    python run_ch_1d.py --t-end 10 --h 0.2 --guess xt
    python run_ch_1d.py --fixed              # mirror boundaries everywhere (as sol_ch_1d_v6.m)
    python run_ch_1d.py --continuation --bt-ext 1   # follow the solution from btExt = 0 to 1
"""
import argparse
import time

import numpy as np

from approximate_solution import approximate_solution
from fd_operators import finite_difference_coeff, residual_xte
from newton_solver import BoussinesqNewtonSolver
from continuation import bt_ext_continuation


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--x-end", type=float, default=40.0, help="x domain is [-x_end, x_end]")
    ap.add_argument("--t-end", type=float, default=10.0, help="t domain is [0, t_end]")
    ap.add_argument("--h", type=float, default=0.2, help="x step")
    ap.add_argument("--tau", type=float, default=0.2, help="t step (tTau in MATLAB)")
    ap.add_argument("--order", type=int, default=3, choices=(3, 5, 7), help="stencil width of d2/dx2, d2/dt2")
    ap.add_argument("--al", type=float, default=3.0)
    ap.add_argument("--bt1", type=float, default=1.0)
    ap.add_argument("--bt2", type=float, default=1.0)
    ap.add_argument("--bt-ext", type=float, default=0.1)
    ap.add_argument("--c", type=float, default=0.2862)
    ap.add_argument("--theta", type=float, default=1.0)
    ap.add_argument("--guess", default="xt", choices=("xt", "pq"), help="GetApproximateSolution type for the initial guess")
    ap.add_argument("--eps", type=float, default=5e-4, help="tolerance on ||G||_inf")
    ap.add_argument("--max-iter", type=int, default=30)
    ap.add_argument("--fixed", nargs="*", default=["x_start", "x_end", "t_end"],
                    choices=BoussinesqNewtonSolver.SIDES,
                    help="boundary sides held at the initial guess (default: x_start x_end t_end; "
                         "t_start stays a mirror = du/dt 0 at the collision time). "
                         "Pass --fixed with no sides for mirrors everywhere, like sol_ch_1d_v6.m")
    ap.add_argument("--continuation", action="store_true",
                    help="continuation in btExt from 0 (where the 'xt' guess is exact) to --bt-ext")
    ap.add_argument("--cont-step", type=float, default=0.1, help="initial btExt step of the continuation")
    ap.add_argument("--save", default="", help="save x, t, U, P, norms to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    x = np.arange(-args.x_end, args.x_end + args.h / 2, args.h)
    t = np.arange(0.0, args.t_end + args.tau / 2, args.tau)
    X, T = np.meshgrid(x, t, indexing="ij")          # shape (len(x), len(t)) like Domain.m
    print(f"grid: {x.size} x {t.size} = {x.size * t.size} unknowns")

    c = args.c
    k = np.sqrt(0.5 - np.sqrt(1 - 4 * c**2) / 2)
    a1, a2, a12 = 0.5, 0.5, 0.25
    bt = args.bt1 / args.bt2
    if args.guess == "xt":
        # the 'xt' formula solves bt=1, theta*al=3, btExt=0; for other values the exact
        # good-Boussinesq two-soliton is (3/(theta*al)) * U_xt(sqrt(bt)*x, sqrt(bt)*t)
        U0 = 3.0 / (args.theta * args.al) * approximate_solution(
            "xt", np.sqrt(bt) * X, np.sqrt(bt) * T, k, a1, a2, a12)
    else:
        U0 = args.theta * approximate_solution(args.guess, X, T, k, a1, a2, a12)

    nodes = list(range(-(args.order // 2), args.order // 2 + 1))
    d2x = finite_difference_coeff(nodes, 2) / args.h**2
    d2t = finite_difference_coeff(nodes, 2) / args.tau**2

    tic = time.perf_counter()
    solver = BoussinesqNewtonSolver(x.size, t.size, args.h, args.tau, args.bt1, args.bt2,
                                    args.al, args.bt_ext, d2x, d2t, args.theta,
                                    fixed_sides=args.fixed)
    if args.continuation:
        cont = bt_ext_continuation(solver, U0, bt_from=0.0, bt_to=args.bt_ext, step=args.cont_step,
                                   eps=args.eps, max_iter=min(args.max_iter, 10))
        # solver is now at the last accepted btExt; re-solve there to get the full result
        res = solver.solve(cont.solutions[-1] if cont.solutions else U0, eps=args.eps,
                           max_iter=args.max_iter, U_fixed=U0)
    else:
        res = solver.solve(U0, eps=args.eps, max_iter=args.max_iter)
    print(f"elapsed time = {time.perf_counter() - tic:.2f}s")

    check = residual_xte(res.U, bt, solver.bt_ext, args.al * args.theta, d2x, d2t).ravel(order="F")
    check[solver.fixed] = 0.0        # fixed (Dirichlet) nodes do not solve the equation
    print(f"btExt = {solver.bt_ext:g}")
    print(f"check: ||GetResidual('xte')||_inf on free nodes = {np.abs(check).max():.4e}")
    print(f"max|U0| = {np.abs(U0).max():.4f}, max|U| = {np.abs(res.U).max():.4f}, "
          f"max|U - U0| = {np.abs(res.U - U0).max():.4e}")

    if args.save:
        np.savez(args.save, x=x, t=t, U=res.U, P=res.P, U0=U0,
                 residual_inf=res.residual_inf, step_inf=res.step_inf)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        fig = plt.figure(figsize=(13, 8))
        for i, (Z, title) in enumerate([(U0, "start solution"), (res.U, "end solution"),
                                        (solver.residual(U0), "start residual"),
                                        (solver.residual(res.U), "end residual")]):
            ax = fig.add_subplot(2, 3, i + 1 + (i >= 2), projection="3d")
            ax.plot_surface(X, T, Z, cmap="viridis", linewidth=0)
            ax.set_xlabel("x"); ax.set_ylabel("t"); ax.set_title(title)
        ax = fig.add_subplot(2, 3, 3)
        ax.semilogy(res.residual_inf, "o-b", label="||G||_inf")
        ax.semilogy(range(1, len(res.step_inf) + 1), res.step_inf, "s-r", label="||dU||_inf")
        ax.set_xlabel("Newton iteration"); ax.legend(); ax.grid(True, which="both")
        fig.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
