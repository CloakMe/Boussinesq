"""Driver, Python counterpart of TEST_BE1D.m (same defaults).

    python run_test_be1d.py                               # Taylor v2, O(tau^4 + h^4)
    python run_test_be1d.py --scheme conservative         # conservative scheme (BE1D_v3), O(tau^2 + h^2)
    python run_test_be1d.py --scheme vesi                 # Vesi (BE1D_vesi), O(tau^2 + h^2)
    python run_test_be1d.py --scheme taylor3              # Taylor v3 (BE1D_tv3), O(tau^4 + h^4), as TEST_BE1D.m runs it
    python run_test_be1d.py --scheme taylor conservative vesi --no-plot

Initial condition (--ic), as TEST_BE1D.m's ic_new switch:
  two-good (ic_new = true, default; the old name "two" still works): two waves of the good Boussinesq
         equation, the exact two-soliton of IC_2Waves.m (k1 = 1/3, k2 = -1/2, unequal waves). It solves the
         equation WITHOUT u_xxtt (Vesi, Taylor v3). With Taylor v2 or the conservative scheme the waves
         are not solitons of the equation solved: they change shape and shed waves from the start.
  two-bpe (not in the MATLAB code): two waves of the full BPE with u_xxtt (Taylor v2, conservative
         scheme): the sum of two equal solitons u_ex moving towards each other from x = -+shift with
         speed c sqrt(beta) (--c, default 0.953939 = sqrt(1 - 0.3^2); --shift 30). Exact while the waves
         are apart; the collision is at t = shift / speed (31.4 at the defaults, so use --t-end 60 or so).
             python run_test_be1d.py --ic two-bpe --scheme taylor conservative --start-x -100 --end-x 100 --h 0.1 --t-end 60
  single (ic_new = false): the soliton of u_ex.m / dudt_ex.m at x + shift (--c 3, --shift 30). It solves
         the full BPE with u_xxtt (Taylor v2, conservative scheme).
  good   (not in the MATLAB code): the soliton of the equation without u_xxtt,
         3 (c^2 - beta)/(2 alpha beta) sech^2(sqrt(beta - c^2) (x + shift - c t)/2), c^2 < beta (--c 0.8,
         --shift 30). Exact for Taylor v3, and for Vesi when beta = 1.
  newton (not in the MATLAB code): a Newton two-wave solution, --newton-file FILE written by
         ../../twowaves/python/run_pq.py --save, taken at the Newton time --t0 (default: waves at -+L/2).
         x and t are rescaled so that the equation becomes the one of the schemes (ic_newton.py); alpha,
         beta1, beta2 come from the file. btExt > 0: full BPE (Taylor v2, conservative); btExt = 0: the
         equation without u_xxtt (Taylor v3, Vesi). Without --start-x, --end-x, --t-end: twice the Newton
         square in x, and the run goes to the mirror time after the collision.
             python run_test_be1d.py --ic newton --newton-file ../../twowaves/python/bt010.npz
Vesi also takes its second layer from the IC formula at t = tau. At the end the solution is compared
with the same formula at t_end, as TEST_BE1D.m does; this is the true error only for the schemes
whose equation the formula solves (marked in the output).

Two windows are shown (unless --no-plot): the summary picture, and a slide show of u(x) at one saved
time, stepped by hand with buttons (xt_slides_1d.py; it also opens a --save file). The slides are the
saved time layers: every --save-every-th one (default as TEST_BE1D.m, max(1, floor(1/(200 tau))), i.e.
every layer for tau >= 0.005). For long runs on fine grids give a larger --save-every to save memory.
"""
import argparse

import numpy as np

from conservative_v3 import conservative_v3
from taylor_v2 import taylor_v2, taylor_v2_tau_max
from taylor_v3 import taylor_v3, taylor_v3_tau_max
from vesi import vesi
from ic_2waves import default_parameters, single_wave, single_wave_good, two_waves, two_waves_bpe
from ic_newton import NewtonTwoWave

# which IC formula solves the equation of which scheme
FULL_BPE = ("Taylor v2", "conservative v3")


def three_level_tau_max(h, sigma, full_bpe):
    """Largest stable tau of the sigma-weighted three-level schemes (linear analysis, the condition
    that keeps their discrete energy positive): no limit for sigma >= 1/4; below it
    tau^2 (1/4 - sigma) w <= 1 with w = lam (conservative scheme, full BPE) or lam (1 + lam) (Vesi,
    no u_xxtt), lam = 4/h^2 the largest eigenvalue of the 3-point -D."""
    if sigma >= 0.25:
        return np.inf
    lam = 4.0 / h**2
    return 1.0 / np.sqrt((0.25 - sigma) * (lam if full_bpe else lam * (1.0 + lam)))


def check_stability(args):
    """Print, for every chosen scheme, whether (h, tau) meets its stability condition. True if all do."""
    h, tau, beta = args.h, args.tau, args.beta1 / args.beta2
    limits = {}
    if "taylor" in args.scheme:
        limits["Taylor v2"] = taylor_v2_tau_max(h, beta)
    if "conservative" in args.scheme:
        limits["conservative v3"] = three_level_tau_max(h, args.sigma, True)
    if "vesi" in args.scheme:
        limits["Vesi"] = three_level_tau_max(h, args.sigma, False)
    if "taylor3" in args.scheme:
        limits["Taylor v3"] = taylor_v3_tau_max(h, beta, args.h_order, args.tau_order)
    for name, tau_max in limits.items():
        limit = "no limit on tau" if np.isinf(tau_max) else f"needs tau <= {tau_max:.4g}"
        print(f"stability, h = {h:g}, tau = {tau:g}: {name} {'ok' if tau <= tau_max else 'NOT STABLE'} ({limit})")
    return all(tau <= tau_max for tau_max in limits.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scheme", nargs="+", default=["taylor"], choices=("taylor", "conservative", "vesi", "taylor3"))
    ap.add_argument("--start-x", type=float, default=None, help="default -60 (newton: twice the Newton square)")
    ap.add_argument("--end-x", type=float, default=None, help="default 60 (newton: twice the Newton square)")
    ap.add_argument("--h", type=float, default=0.4)
    ap.add_argument("--tau", type=float, default=0.01)
    ap.add_argument("--t-end", type=float, default=None,
                    help="t_interval in TEST_BE1D.m; default 10 (newton: the mirror time after the collision)")
    ap.add_argument("--beta1", type=float, default=1.0)
    ap.add_argument("--beta2", type=float, default=1.0)
    ap.add_argument("--alpha", type=float, default=-3.0)
    ap.add_argument("--sigma", type=float, default=0.75, help="sgm (conservative and Vesi schemes)")
    ap.add_argument("--h-order", type=int, default=4, choices=(2, 4), help="Taylor v3: hOrder")
    ap.add_argument("--tau-order", type=int, default=4, choices=(2, 4), help="Taylor v3: tauOrder")
    ap.add_argument("--matlab-derivatives", action="store_true",
                    help="Taylor v3: u_ttt.. as in calc_der_sub.m (only O(tau); diverges at the defaults)")
    ap.add_argument("--no-picard", action="store_true", help="Vesi: nonlinear term at the middle layer, no iteration")
    ap.add_argument("--ic", default="two-good", type=lambda s: "two-good" if s == "two" else s,
                    choices=("two-good", "two-bpe", "single", "good", "newton"),
                    help="two-good: two-soliton of the good Boussinesq equation (no u_xxtt); two-bpe: sum of two "
                         "solitons of the full BPE; single: one soliton of the full BPE; good: one soliton "
                         "without u_xxtt; newton: a Newton two-wave solution (--newton-file)")
    ap.add_argument("--newton-file", default="", metavar="FILE",
                    help="--ic newton: .npz written by twowaves/python/run_pq.py --save")
    ap.add_argument("--t0", type=float, default=None,
                    help="--ic newton: Newton time (unscaled t) of the initial condition; default -L/(2v)")
    ap.add_argument("--c", type=float, default=None,
                    help="single soliton: c (default 3, speed c*sqrt(beta1/beta2)); two-bpe: c of both waves "
                         "(default 0.953939); good: speed (default 0.8)")
    ap.add_argument("--shift", type=float, default=30.0,
                    help="single soliton: u_ex(x + shift, t); two-bpe: the waves start at x = -+shift")
    ap.add_argument("--save-every", type=int, default=None, metavar="N",
                    help="keep every N-th time layer for the slide show, the pictures and --save "
                         "(default max(1, floor(1/(200 tau))))")
    ap.add_argument("--save", default="", help="save x, t, v, mass (and energy) to this .npz file")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--check-stability", action="store_true",
                    help="only report whether h, tau meet the stability condition of the chosen schemes "
                         "(exit code 3 if not); nothing is solved")
    args = ap.parse_args()

    P = default_parameters()
    newton = None
    if args.ic == "newton":
        if not args.newton_file:
            ap.error("--ic newton needs --newton-file FILE")
        newton = exact = NewtonTwoWave(args.newton_file, args.t0)
        if args.check_stability:            # beta comes from the file
            args.beta1, args.beta2 = newton.beta1, newton.beta2
            raise SystemExit(0 if check_stability(args) else 3)
        ic_name = "Newton two-wave solution"
        print(newton.describe())
        # the equation is fixed by the file
        args.alpha, args.beta1, args.beta2 = newton.alpha, newton.beta1, newton.beta2
        half = float(np.ceil(2.0 * newton.L / newton.x_scale))
        if args.start_x is None:
            args.start_x = -half
        if args.end_x is None:
            args.end_x = half
        if args.t_end is None:
            args.t_end = newton.T_mirror
        if args.t_end <= 0:
            ap.error(f"t_end = {args.t_end:g}: give --t-end, or a --t0 before the collision (t0 < 0)")
        print(f"  X in [{args.start_x:g}, {args.end_x:g}], t_end = {args.t_end:g}")
    elif args.ic == "two-good":
        exact = lambda xx, t: two_waves(xx, t, **P)
        ic_name = "IC_2Waves two-soliton"
    elif args.ic == "two-bpe":
        c = np.sqrt(1 - 0.3**2) if args.c is None else args.c
        exact = lambda xx, t: two_waves_bpe(xx, t, c, args.shift, args.alpha, args.beta1, args.beta2)
        ic_name = "sum of two BPE solitons"
    elif args.ic == "single":
        c = 3.0 if args.c is None else args.c
        exact = lambda xx, t: single_wave(xx + args.shift, t, c, args.alpha, args.beta1, args.beta2)
        ic_name = "u_ex single soliton"
    else:
        c = 0.8 if args.c is None else args.c
        exact = lambda xx, t: single_wave_good(xx + args.shift, t, c, args.alpha, args.beta1, args.beta2)
        ic_name = "single soliton without u_xxtt"
    if args.check_stability:
        raise SystemExit(0 if check_stability(args) else 3)
    if args.start_x is None:
        args.start_x = -60.0
    if args.end_x is None:
        args.end_x = 60.0
    if args.t_end is None:
        args.t_end = 10.0
    h = args.h
    n = int(round((args.end_x - args.start_x) / h)) + 1
    x = args.start_x + h * np.arange(n)
    u0, ut0 = exact(x, 0.0)
    common = dict(start_x=args.start_x, end_x=args.end_x, h=h, tau=args.tau, t_end=args.t_end,
                  beta1=args.beta1, beta2=args.beta2, alpha=args.alpha, u_t0=u0, dudt_t0=ut0,
                  estep=args.save_every)

    results = {}
    if "taylor" in args.scheme:
        results["Taylor v2"] = taylor_v2(**common)
    if "conservative" in args.scheme:
        results["conservative v3"] = conservative_v3(sigma=args.sigma, **common)
    if "vesi" in args.scheme:
        u1, _ = exact(x, args.tau)
        results["Vesi"] = vesi(start_x=args.start_x, end_x=args.end_x, h=h, tau=args.tau, sigma=args.sigma,
                               t_end=args.t_end, alpha=args.alpha, u_t0=u0, u_t1=u1,
                               picard=not args.no_picard, estep=args.save_every)

    if "taylor3" in args.scheme:
        results["Taylor v3"] = taylor_v3(h_order=args.h_order, tau_order=args.tau_order,
                                         derivatives="matlab" if args.matlab_derivatives else "exact", **common)

    t_last = None
    for name, r in results.items():
        t_last = r.t_final
        u_ex, _ = exact(x, t_last)
        if args.ic == "newton":
            exact_here = (name in FULL_BPE) == newton.full_bpe and (name != "Vesi" or args.beta1 == args.beta2)
        elif args.ic == "single":
            exact_here = name in FULL_BPE
        else:   # two-soliton (beta = 1 only) and good soliton: equation without u_xxtt; Vesi has no beta
            exact_here = name not in FULL_BPE and (args.ic == "good" and name == "Taylor v3"
                                                   or args.beta1 == args.beta2)
        if args.ic == "two-bpe":
            exact_here = False
            note = ("two waves that do not interact; " +
                    ("exact for this equation only until they meet, afterwards the difference is the phase "
                     "shift and the radiation" if name in FULL_BPE else
                     "NOT a solution of this equation: it has no u_xxtt"))
        elif exact_here and args.ic == "newton":
            note = "Newton solution of this equation at the same time; not exact, the difference checks both"
        elif args.ic == "newton":
            note = "NOT a solution of this equation: " + ("btExt > 0 needs Taylor v2 or the conservative scheme"
                                                         if newton.full_bpe else "btExt = 0 needs Taylor v3 or Vesi")
        elif exact_here:
            note = "exact solution of this equation"
        elif args.ic == "single":
            note = "NOT exact here: solves the full BPE with u_xxtt, see --help"
        else:
            note = "NOT exact here: solves the equation without u_xxtt (or beta != 1), see --help"
        print(f"\n{name}: t = {t_last:g}")
        print(f"  |u_ex - u_h|_L2  = {h * np.linalg.norm(r.u_end - u_ex):.10f}   (u_ex: {ic_name}, {note})")
        print(f"  |u_ex - u_h|_Inf = {np.abs(r.u_end - u_ex).max():.10f}")
        print(f"  mass h*sum(v): {r.mass[0]:.10f} -> {r.mass[-1]:.10f} (max change {np.ptp(r.mass):.2e})")
        if r.energy is not None and r.energy.size:
            print(f"  energy: {r.energy[0]:.12f}, max change {np.ptp(r.energy):.2e} "
                  f"(relative {np.ptp(r.energy) / abs(r.energy[0]):.1e})")
    if "Taylor v2" in results and "conservative v3" in results:
        a, b = results["Taylor v2"], results["conservative v3"]
        print(f"\n|Taylor v2 - conservative v3|_Inf at t = {t_last:g}: {np.abs(a.u_end - b.u_end).max():.3e}")

    if args.save:
        out = {}
        keys = {"Taylor v2": "taylor", "conservative v3": "conservative", "Vesi": "vesi", "Taylor v3": "taylor3"}
        for name, r in results.items():
            key = keys[name]
            out.update({f"{key}_t": r.t, f"{key}_v": r.v, f"{key}_mass": r.mass})
            if r.energy is not None:
                out[f"{key}_energy"] = r.energy
        np.savez(args.save, x=x, **out)
        print(f"saved {args.save}")

    if not args.no_plot:
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 2, figsize=(12, 8))
        ax[0, 0].plot(x, u0, "g", label="u"); ax[0, 0].plot(x, ut0, "b", label="du/dt")
        ax[0, 0].set_title("Initial condition"); ax[0, 0].legend()
        r = next(iter(results.values()))
        m = ax[0, 1].pcolormesh(x, r.t, r.v.T, shading="auto"); fig.colorbar(m, ax=ax[0, 1])
        ax[0, 1].set_xlabel("x"); ax[0, 1].set_ylabel("t"); ax[0, 1].set_title(next(iter(results)))
        u_ex, _ = exact(x, t_last)
        for name, r in results.items():
            ax[1, 0].plot(x, r.u_end, label=name)
        ax[1, 0].plot(x[::10], u_ex[::10], "bo", label=ic_name)
        ax[1, 0].set_title(f"t = {t_last:g}"); ax[1, 0].legend()
        for name, r in results.items():
            ax[1, 1].plot(r.t, r.mass - r.mass[0], label=f"mass, {name}")
            if r.energy is not None and r.energy.size:
                ax[1, 1].plot(r.t, r.energy - r.energy[0], label=f"energy, {name}")
        ax[1, 1].set_xlabel("t"); ax[1, 1].set_title("change of the discrete integrals"); ax[1, 1].legend()
        fig.tight_layout()
        # second window: u(x) at one saved time, stepped by hand (xt_slides_1d.py)
        from xt_slides_1d import slideshow
        first = next(iter(results))
        soliton = speed0 = None
        if args.ic in ("two-bpe", "newton") and first in FULL_BPE and (args.ic == "two-bpe" or newton.full_bpe):
            # two equal waves of the full BPE meeting at x = 0: show what is left besides two solitons
            speed0 = c if args.ic == "two-bpe" else newton.v      # the parameter c of u_ex (speed c sqrt(beta))
            soliton = lambda xi, cc: single_wave(xi, 0.0, cc, args.alpha, args.beta1, args.beta2)[0]
        slideshow(x, {name: (r.t, r.v) for name, r in results.items() if r.t.size},
                  title=f"--ic {args.ic}", reference=lambda xx, t: exact(xx, t)[0], reference_name=ic_name,
                  soliton=soliton, speed0=speed0)
        plt.show()


if __name__ == "__main__":
    main()
