"""Driver of the single-soliton Newton solver (soliton_newton.py), counterpart of
BEEliptic/Boussinesq2D/test_ch_v8.m.

    python run_soliton.py                                  # beta = 3, c = 0.45, quarter [0, 24]^2, h = 0.2
    python run_soliton.py --c 0.55 --x-end 30 --y-end 30   # close to beta c^2 = 1: continuation in c
    python run_soliton.py --h 0.1 --check 4 --save sol.npz

Solves for the steady wave u = U(x, y - c t) of
    beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ]
on the quarter x in [0, x_end], y in [0, y_end] (U is even in x and y). Far from the wave U ~ mu F,
F = ((1 - c^2) x^2 - y^2) / ((1 - c^2) x^2 + y^2)^2; --boundary asymptotic (default) uses it on the outer
rows with mu found by the solve, --boundary zero puts U = 0 there.

--check T  time-steps the soliton with the Taylor scheme (order as --order, tau = h/2) to about t = T
           (rounded so that c t is a whole number of cells) and prints max|u(t) - U(y - c t)|.
--save FILE.npz  writes x, y, u, ut (whole grid, u_t = -c U_y), mu and the parameters.
The two windows (unless --no-plot): the soliton, and its cross-sections with the best-fit formula and
the tail against mu F.
"""
import argparse

import numpy as np

from soliton_newton import asymptotic_function, solve_soliton


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--x-end", type=float, default=24.0, help="the quarter is [0, x_end] x [0, y_end]")
    ap.add_argument("--y-end", type=float, default=24.0)
    ap.add_argument("--h", type=float, default=0.2)
    ap.add_argument("--c", type=float, default=0.45, help="speed; needs beta c^2 < 1")
    ap.add_argument("--alpha", type=float, default=-1.0)
    ap.add_argument("--beta1", type=float, default=3.0)
    ap.add_argument("--beta2", type=float, default=1.0)
    ap.add_argument("--order", type=int, default=4, choices=(2, 4, 6), help="accuracy of the differences")
    ap.add_argument("--boundary", default="asymptotic", choices=("asymptotic", "zero"))
    ap.add_argument("--eps", type=float, default=1e-10, help="Newton stops at ||G||_inf < eps")
    ap.add_argument("--check", type=float, default=0.0, metavar="T",
                    help="time-step the soliton to about t = T and compare with its translation")
    ap.add_argument("--save", default="", help="save the soliton to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args()

    solver, res = solve_soliton(args.x_end, args.y_end, args.h, args.c, args.alpha, args.beta1, args.beta2,
                                args.order, args.boundary, eps=args.eps)
    U, h, c = res.U, args.h, args.c
    guess = solver.best_fit_guess()
    free = np.zeros(U.size, bool)
    free[solver.free] = True
    print(f"\n{res.message}; {solver.nx} x {solver.ny} nodes on the quarter, order {args.order}, "
          f"boundary {args.boundary}")
    print(f"  U(0, 0) = {U[0, 0]:.8f}, min U = {U.min():.6f}, mu = {res.mu:.8f}")
    print(f"  ||G||_inf = {np.abs(solver.residual(U).ravel()[free]).max():.2e} "
          f"(best-fit formula: {np.abs(solver.residual(guess).ravel()[free]).max():.2e})")
    print(f"  max|U - best fit| = {np.abs(U - guess).max():.4f}")
    if not res.converged:
        return
    x, y, u, ut = solver.initial_condition(res)

    if args.check > 0:
        from taylor_zero_bnd import TaylorZeroBndSolver
        cells = max(int(round(args.check * c / h)), 1)
        T = cells * h / c
        r = TaylorZeroBndSolver(x, y, h / 2, T, args.alpha, args.beta1, args.beta2, order=args.order,
                                verbose=False).run(u, ut)
        shifted = np.zeros_like(u)
        shifted[:, cells:] = u[:, :-cells]
        m = max(x.size // 10, 1)
        dev = np.abs(r.u_end - shifted)[m:-m, m:-m].max()
        print(f"  time stepping (Taylor order {args.order}, tau = {h / 2:g}) to t = {T:g}: {r.message}; "
              f"max|u(t) - U(y - c t)| = {dev:.3e} (shift {cells} cells)")

    if args.save:
        np.savez(args.save, x=x, y=y, u=u, ut=ut, mu=res.mu, h=h, c=c, alpha=args.alpha, beta1=args.beta1,
                 beta2=args.beta2, order=args.order, boundary=args.boundary)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(17, 5))
        m = ax[0].pcolormesh(x, y, u.T, shading="auto"); fig.colorbar(m, ax=ax[0])
        ax[0].set_aspect("equal"); ax[0].set_xlabel("x"); ax[0].set_ylabel("y")
        ax[0].set_title(f"soliton, c = {c:g}, beta = {args.beta1 / args.beta2:g}")
        ax[1].plot(solver.x, U[:, 0], "b", label="U(x, 0)"); ax[1].plot(solver.y, U[0, :], "r", label="U(0, y)")
        ax[1].plot(solver.x, guess[:, 0], "b--", label="best fit (x, 0)")
        ax[1].plot(solver.y, guess[0, :], "r--", label="best fit (0, y)")
        ax[1].set_xlim(0, min(10.0, solver.x[-1])); ax[1].set_title("cross-sections"); ax[1].legend()
        F = asymptotic_function(solver.X, solver.Y, c)
        with np.errstate(divide="ignore"):
            ax[2].loglog(solver.x[1:], np.abs(U[1:, 0]), "b", label="|U(x, 0)|")
            ax[2].loglog(solver.y[1:], np.abs(U[0, 1:]), "r", label="|U(0, y)|")
            ax[2].loglog(solver.x[1:], np.abs(res.mu * F[1:, 0]), "b:", label="|mu F(x, 0)|")
            ax[2].loglog(solver.y[1:], np.abs(res.mu * F[0, 1:]), "r:", label="|mu F(0, y)|")
        ax[2].set_ylim(1e-6, 5); ax[2].set_title(f"tail, mu = {res.mu:.5f}"); ax[2].legend()
        fig.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
