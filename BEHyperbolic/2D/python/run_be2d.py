"""Driver of the 2D solvers, Python counterpart of ../OOPDesign/BEEliptHyperbConnector.m.

    python run_be2d.py                                    # Taylor (BEEngineTaylorZeroBnd), order 2
    python run_be2d.py --order 4                          # Taylor O(h^4 + tau^4)
    python run_be2d.py --scheme conservative              # BEEngineEnergySaveZeroBnd, O(h^2 + tau^2)
    python run_be2d.py --scheme taylor conservative --h 0.2 --no-plot

Equation (u = 0 outside the domain, beta = beta1/beta2):
    beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ]
(--old-equation: without the beta on the left, the engines before 2019-06-06 and the 1D Python code).

Initial condition (--ic):
  bestfit (default) WaveFactory('BestFitIC'): Christov's best-fit formula of the 2D soliton moving
          along y (u_ex2d_mat_vc.m), on x in [-30, 30], y in [-27, 27], h = 0.1, beta1 = 3, c = 0.45,
          alpha = -1, as BestFitIC.m. An approximation of the soliton, not an exact solution.
          u_t: the formula of dudt2d_mat3_vc_v2.m is -c sqrt(beta) du/dy, the velocity for the equation
          without beta at u_tt. For the present equation the wave moves with speed c, so the formula is
          divided by sqrt(beta) (--raw-ut: use it as it is, as WaveFactory2 does).
          The cos(2 theta) term of the MATLAB formula does not depend on beta; its missing part
          c^2 (beta1 - 1) D(R) cos(2 theta) is added (ic_2d.angular_correction; nothing for beta1 = 1).
          --raw-u: the MATLAB formula as it is. For the defaults the two start on opposite sides of
          the unstable soliton: the MATLAB formula decays, the corrected one blows up at t = 6.45.
  newton  the steady soliton u = U(x, y - c t) of this equation, found by Newton's method on the same
          grid and with differences of the same order (soliton_newton.py; --x-end, --y-end, --h, --c,
          --alpha, --beta1, --beta2 as for bestfit). u_t = -c dU/dy. It keeps its shape; the best fit
          does not.
  mat     WaveFactory(partialPath, name, bndCutSize, twoWaves): the soliton of the elliptic solver,
          read from its workspace --mat-file (BEEliptic/Boussinesq2D); grid, h, c, alpha, beta1, beta2
          and the order come from the file (--order overrides the order); u_t = -c du/dy.
          --bnd-cut removes a strip at the boundary.
tau defaults to h/2 and t_end to 10, as in BEEliptHyperbConnector.m.

Two waves (--two-waves SHIFT; bestfit, newton): the sum of two equal solitons on the y axis, one at
y = -SHIFT moving up and one at y = +SHIFT moving down, each with speed c (c sqrt(beta) with
--old-equation), so they collide head-on at y = 0 at t = SHIFT / speed. SHIFT is rounded to a multiple of
h. The sum is a solution only while the waves are apart (their tails overlap by the size of u at the
distance 2 SHIFT), so take SHIFT large enough, --y-end larger than SHIFT by the room one wave needs, and
--t-end beyond the collision:
    python run_be2d.py --ic newton --order 4 --two-waves 6 --x-end 12 --y-end 16 --h 0.25 --t-end 14

Output: max|u|, the energy and the mass at every step; with two schemes, their difference at t_end
(CompareTaylorVsEnergySave.m). --save FILE.npz writes x, y, the final layers and these series
(and the layers kept with --save-every).
"""
import argparse

import numpy as np

from energy_save import energy_save_tau_max, energy_save_zero_bnd
from ic_2d import best_fit, load_elliptic_mat
from soliton_newton import solve_soliton
from taylor_zero_bnd import GROWTH_LIMIT, taylor_stability, taylor_zero_bnd
from utils import grid

KEYS = {"TaylorZeroBnd": "taylor", "EnergySave": "conservative"}


def check_stability(schemes, nx, ny, h, tau, t_end, beta, m, order):
    """Print, for every chosen scheme, whether (h, tau) meets its stability condition. True if all do.
    Taylor: the condition the solver warns about, the fastest grid mode grows by at most GROWTH_LIMIT
    over the run (taylor_zero_bnd.py); conservative: tau <= energy_save_tau_max."""
    ok = True
    head = f"stability, h = {h:g}, tau = {tau:g}:"
    if "taylor" in schemes:
        z, rho, growth = taylor_stability(nx, ny, h, tau, t_end, beta, m, order)
        good = growth <= np.log(GROWTH_LIMIT)
        ok &= good
        what = "stable" if rho <= 1.0 + 1e-12 else (f"grows by {rho:.4f} per step, by 1e{growth / np.log(10):.1f} "
                                                    f"up to t = {t_end:g}; the limit is {GROWTH_LIMIT:g}")
        print(f"{head} Taylor order {order} {'ok' if good else 'NOT STABLE'} (tau omega = {z:.2f}: {what})")
    if "conservative" in schemes:
        tau_max = energy_save_tau_max(h, beta, m)
        good = tau <= tau_max
        ok &= good
        print(f"{head} conservative {'ok' if good else 'NOT STABLE'} (needs tau <= {tau_max:.4g} = {tau_max / h:.3g} h)")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scheme", nargs="+", default=["taylor"], choices=("taylor", "conservative"))
    ap.add_argument("--ic", default="bestfit", choices=("bestfit", "newton", "mat"))
    ap.add_argument("--mat-file", default="", metavar="FILE", help="--ic mat: workspace of the elliptic solver")
    ap.add_argument("--x-end", type=float, default=30.0, help="bestfit, newton: x in [-x_end, x_end]")
    ap.add_argument("--y-end", type=float, default=27.0, help="bestfit, newton: y in [-y_end, y_end]")
    ap.add_argument("--h", type=float, default=0.1, help="bestfit, newton: grid step")
    ap.add_argument("--tau", type=float, default=None, help="default h/2")
    ap.add_argument("--t-end", type=float, default=10.0)
    ap.add_argument("--alpha", type=float, default=-1.0, help="bestfit, newton (mat: from the file)")
    ap.add_argument("--beta1", type=float, default=3.0, help="bestfit, newton (mat: from the file)")
    ap.add_argument("--beta2", type=float, default=1.0, help="bestfit, newton (mat: from the file)")
    ap.add_argument("--c", type=float, default=0.45, help="bestfit, newton: phase speed (mat: from the file)")
    ap.add_argument("--two-waves", type=float, default=0.0, metavar="SHIFT",
                    help="bestfit, newton: two solitons at y = -+SHIFT moving towards each other "
                         "(collision at t = SHIFT / speed); default 0: one soliton at the origin")
    ap.add_argument("--order", type=int, default=None, choices=(2, 4, 6),
                    help="Taylor: O(h^order + tau^order); default 2 (mat: the order of the file)")
    ap.add_argument("--old-equation", action="store_true",
                    help="(I - Delta) u_tt = ..., without beta at u_tt (the engines before 2019-06-06)")
    ap.add_argument("--raw-ut", action="store_true",
                    help="bestfit: u_t of dudt2d_mat3_vc_v2.m as it is (speed c sqrt(beta)), also for the "
                         "present equation")
    ap.add_argument("--raw-u", action="store_true",
                    help="bestfit: the formula of u_ex2d_mat_vc.m and dudt2d_mat3_vc_v2.m as it is, without "
                         "the beta-dependent part of the cos(2 theta) term")
    ap.add_argument("--bnd-cut", type=float, default=0.0, help="mat: width of the strip removed at the boundary")
    ap.add_argument("--save-every", type=float, default=0.0, metavar="DT",
                    help="keep the layers at t = DT, 2 DT, ... (for --save); default: only the last one")
    ap.add_argument("--save", default="", help="save the results to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--check-stability", action="store_true",
                    help="only report whether h, tau meet the stability condition of the chosen schemes "
                         "(exit code 3 if not); nothing is solved")
    args = ap.parse_args()

    def check(nx, ny, h, beta, order):
        """--check-stability: report and stop, before the initial condition and the solvers."""
        if args.check_stability:
            ok = check_stability(args.scheme, nx, ny, h, args.tau if args.tau is not None else h / 2,
                                 args.t_end, beta, 1.0 if args.old_equation else beta, order)
            raise SystemExit(0 if ok else 3)

    def nodes(end):
        return int(round(2 * end / args.h)) + 1

    # two waves: the soliton is computed on a y grid longer by k nodes at each end and cut twice
    k = int(round(args.two_waves / args.h)) if args.two_waves else 0
    if k < 0 or k * args.h >= args.y_end:
        ap.error(f"--two-waves {args.two_waves:g}: SHIFT must be between 0 and y_end = {args.y_end:g}")
    if k and args.ic == "mat":
        ap.error("--two-waves works with --ic bestfit and --ic newton (the grid of a mat file is fixed)")
    y_ext = args.y_end + k * args.h

    def two_waves(y, S, St):
        """One wave (k = 0), or S(x, y + k h) + S(x, y - k h) with u_t = St(x, y + k h) - St(x, y - k h)."""
        if not k:
            return y, S, St
        ny = y.size - 2 * k
        up, down = slice(2 * k, 2 * k + ny), slice(0, ny)
        return y[k:k + ny], S[:, up] + S[:, down], St[:, up] - St[:, down]

    if args.ic == "mat":
        if not args.mat_file:
            ap.error("--ic mat needs --mat-file FILE")
        try:
            ic = load_elliptic_mat(args.mat_file, order=args.order, bnd_cut=args.bnd_cut)
        except ValueError as e:
            ap.error(f"{e}; use --order")
        x, y, h, u0, ut0 = ic["x"], ic["y"], ic["h"], ic["u"], ic["ut"]
        alpha, beta1, beta2, c, order = ic["alpha"], ic["beta1"], ic["beta2"], ic["c"], ic["order"]
        check(x.size, y.size, h, beta1 / beta2, order)
        if args.old_equation:              # there the wave moves with speed c sqrt(beta)
            ut0 = ut0 * np.sqrt(beta1 / beta2)
        ic_name = f"elliptic solution {args.mat_file} (order {ic['file_order']} in the file)"
    elif args.ic == "newton":
        h, alpha, beta1, beta2, c = args.h, args.alpha, args.beta1, args.beta2, args.c
        order = args.order or 2
        check(nodes(args.x_end), nodes(args.y_end), h, beta1 / beta2, order)
        sol, res = solve_soliton(args.x_end, y_ext, h, c, alpha, beta1, beta2, order, verbose=False)
        if not res.converged:
            ap.error(f"no soliton: {res.message}")
        x, y, u0, ut0 = sol.initial_condition(res)
        if args.old_equation:               # there the wave moves with speed c sqrt(beta)
            ut0 = ut0 * np.sqrt(beta1 / beta2)
        y, u0, ut0 = two_waves(y, u0, ut0)
        ic_name = f"Newton soliton ({res.iterations} iterations, mu = {res.mu:.6f})"
    else:
        h, alpha, beta1, beta2, c = args.h, args.alpha, args.beta1, args.beta2, args.c
        order = args.order or 2
        check(nodes(args.x_end), nodes(args.y_end), h, beta1 / beta2, order)
        x, y = grid(-args.x_end, args.x_end, h), grid(-y_ext, y_ext, h)
        u0, ut0 = best_fit(x, y, c, beta1, beta2, angular_fix=not args.raw_u)
        if not (args.old_equation or args.raw_ut):
            ut0 = ut0 / np.sqrt(beta1 / beta2)
        y, u0, ut0 = two_waves(y, u0, ut0)
        ic_name = "best-fit formula" + (" (MATLAB, no angular correction)" if args.raw_u else "")
    tau = args.tau if args.tau is not None else h / 2
    estep = max(int(round(args.save_every / tau)), 1) if args.save_every > 0 else 0

    print(f"IC: {ic_name}")
    if k:
        speed = c * np.sqrt(beta1 / beta2) if args.old_equation or (args.ic == "bestfit" and args.raw_ut) else c
        print(f"two waves at y = -+{k * h:g} moving towards each other with speed {speed:g}: "
              f"collision at t = {k * h / speed:g}")
    print(f"x in [{x[0]:g}, {x[-1]:g}], y in [{y[0]:g}, {y[-1]:g}], {x.size} x {y.size} nodes, h = {h:g}, "
          f"tau = {tau:g}, t_end = {args.t_end:g}")
    print(f"alpha = {alpha:g}, beta1 = {beta1:g}, beta2 = {beta2:g}, c = {c:g}, "
          f"{'(I - D) u_tt' if args.old_equation else 'beta (I - D) u_tt'} = D[beta u - D u + alpha beta u^2]")
    print(f"max|u0| = {np.abs(u0).max():.6f}, max|u_t0| = {np.abs(ut0).max():.6f}\n")

    common = dict(x=x, y=y, tau=tau, t_end=args.t_end, beta1=beta1, beta2=beta2, alpha=alpha, u_t0=u0,
                  dudt_t0=ut0, estep=estep, beta_at_utt=not args.old_equation)
    results = {}
    if "taylor" in args.scheme:
        results["TaylorZeroBnd"] = taylor_zero_bnd(order=order, **common)
    if "conservative" in args.scheme:
        results["EnergySave"] = energy_save_zero_bnd(**common)

    for name, r in results.items():
        print(f"\n{name}: t = {r.t_final:g}")
        print(f"  max|u|: {r.max_v[0]:.6f} -> {r.max_v[-1]:.6f} (min {r.max_v.min():.6f}, max {r.max_v.max():.6f})")
        print(f"  energy: {r.energy[0]:.10f}, max change {np.ptp(r.energy):.2e} "
              f"(relative {np.ptp(r.energy) / abs(r.energy[0]):.1e})")
        print(f"  mass:   {r.mass[0]:.10f} -> {r.mass[-1]:.10f} (max change {np.ptp(r.mass):.2e})")
    if len(results) == 2:
        a, b = results["TaylorZeroBnd"], results["EnergySave"]
        if a.t_final == b.t_final:
            diff = a.u_end - b.u_end
            print(f"\n||v_Taylor - v_EnSave||_L2  = {h * np.linalg.norm(diff):.3e}")
            print(f"||v_Taylor - v_EnSave||_Inf = {np.abs(diff).max():.3e}")
            print(f"||v_EnSave||_Inf            = {np.abs(b.u_end).max():.6f}")

    if args.save:
        out = dict(x=x, y=y, h=h, tau=tau, alpha=alpha, beta1=beta1, beta2=beta2, c=c, u_t0=u0, dudt_t0=ut0,
                   two_waves=k * h)
        for name, r in results.items():
            key = KEYS[name]
            out.update({f"{key}_t": r.t, f"{key}_max_v": r.max_v, f"{key}_energy": r.energy,
                        f"{key}_mass": r.mass, f"{key}_vl": r.u_end, f"{key}_dvl": r.ut_end})
            if r.layers:
                out.update({f"{key}_t_saved": r.t_saved, f"{key}_layers": np.array(r.layers)})
        np.savez(args.save, **out)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        names = list(results)
        fig, ax = plt.subplots(2, 3, figsize=(16, 9))
        m = ax[0, 0].pcolormesh(x, y, u0.T, shading="auto"); fig.colorbar(m, ax=ax[0, 0])
        ax[0, 0].set_title("u at t = 0")
        r = results[names[0]]
        m = ax[0, 1].pcolormesh(x, y, r.u_end.T, shading="auto"); fig.colorbar(m, ax=ax[0, 1])
        ax[0, 1].set_title(f"{names[0]}, t = {r.t_final:g}")
        ix = int(np.argmin(np.abs(x)))
        ax[0, 2].plot(y, u0[ix], "k--", label="t = 0")
        for name, r in results.items():
            ax[0, 2].plot(y, r.u_end[ix], label=f"{name}, t = {r.t_final:g}")
        ax[0, 2].set_xlabel("y"); ax[0, 2].set_title(f"cross-section x = {x[ix]:g}"); ax[0, 2].legend()
        for a in ax[0, :2]:
            a.set_xlabel("x"); a.set_ylabel("y"); a.set_aspect("equal")
        for name, r in results.items():
            ax[1, 0].plot(r.t, r.max_v, label=name)
            ax[1, 1].plot(r.t, r.energy, label=name)
            ax[1, 2].plot(r.t, r.mass, label=name)
        for a, title in zip(ax[1], ("max|v_h|", "energy", "mass (integral of v_h)")):
            a.set_xlabel("t"); a.set_title(title); a.legend()
        fig.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
