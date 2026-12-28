"""Slide show of a (p, q) solution in the x, t coordinates: U(x) at one time, stepped by hand.

    python xt_slides.py sol_btext1_L60_h02.npz            # a run_pq.py --save file
    python xt_slides.py sol_btext1_L60_h02.npz --step 10 --t0 -20

run_pq.py opens the same window for its result (unless --no-plot).

The pq nodes with q - p = k h lie on the time level t = k h / (2 v), at x = (p + q)/2, h apart
(levels with odd k are shifted by h/2). So every time level of the solution is one diagonal of
U(p, q): nothing is interpolated. The square p, q in [-L, L] is a diamond in x, t: the level at
time t covers |x| <= L - v |t|, so the picture gets narrower away from t = 0.

Controls: the buttons "< back" and "forward >" (or the left and right arrow keys) move by the number
of time levels in the "step" field; type a new number there and press Enter. Home goes to t = 0.
The dotted line is the two waves as they come in, moved without interaction; after the collision
the distance of the solution from it shows the phase shift.

The radiation is about 100 times smaller than the waves, so it cannot be seen in U(x). The middle
panel shows what is left of U after two fitted solitons are subtracted, on its own scale: at each time
a pair S(x - c) + S(x + c) of BPE solitons with free centre c and free speed (so free amplitude and
width) is fitted by least squares. Away from the collision the remainder is the radiation; while the
waves overlap (near t = 0) it is the interaction itself and is much larger.
"""
import argparse

import numpy as np


def fit_two_solitons(x, u, soliton, v, c0):
    """Least-squares fit of soliton(x - c, speed) + soliton(x + c, speed) to u. Returns (model, c, speed)."""
    from scipy.optimize import least_squares

    def model(par):
        return soliton(x - par[0], par[1]) + soliton(x + par[0], par[1])

    r = least_squares(lambda par: model(par) - u, [c0, v], bounds=([0.0, 0.5 * v], [np.inf, 0.5 * (1.0 + v)]),
                      x_scale=[1.0, 1e-3])
    return model(r.x), r.x[0], r.x[1]


def xt_slideshow(p, U, v, title="", incoming=None, step=None, t0=None, soliton=None):
    """New figure with the slide show. p: nodes of the p (= q) grid, U[i, j] = U(p_i, q_j), v: speed.
    incoming(x, t) -> U of the waves before the collision, continued to all t (dotted line), or None.
    soliton(xi, speed) -> the single wave of that speed; if given, a middle panel shows U minus two
    fitted solitons (the radiation, away from the collision).
    step: time levels per click (default: about one unit of t); t0: starting time (default -L/(2v)).
    Returns the figure; the widgets are kept alive on it."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button, TextBox

    p = np.asarray(p, dtype=float)
    n, h, L = len(p), p[1] - p[0], p[-1]
    dt = h / (2.0 * v)                      # time between neighbouring levels
    k_max = n - 2                           # at least two nodes on a level
    state = {"k": 0, "step": int(step) if step else max(1, int(round(1.0 / dt)))}
    state["k"] = int(np.clip(round((-L / (2.0 * v) if t0 is None else t0) / dt), -k_max, k_max))

    def level(k):
        u = np.diagonal(U, offset=k)        # U[i, i + k]: q - p = k h
        return p[0] + abs(k) * h / 2.0 + h * np.arange(u.size), u

    fig = plt.figure(figsize=(11, 8))
    fig.canvas.manager.set_window_title("U(x, t): slide show") if fig.canvas.manager else None
    if soliton is None:
        ax = fig.add_axes([0.08, 0.40, 0.88, 0.52])
        ax_map = fig.add_axes([0.08, 0.13, 0.88, 0.20])
        ax_res = None
    else:
        ax = fig.add_axes([0.08, 0.60, 0.88, 0.33])
        ax_res = fig.add_axes([0.08, 0.34, 0.88, 0.19])
        ax_map = fig.add_axes([0.08, 0.13, 0.88, 0.14])
        res_line, = ax_res.plot([], [], "r-", lw=1)
        ax_res.axhline(0.0, color="0.6", lw=0.8)
        ax_res.set_xlim(-L, L)
        ax_res.grid(True, alpha=0.3)
        ax_res.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    x, u = level(state["k"])
    line, = ax.plot(x, u, "b-", lw=1.5, label="U(x, t)")
    ref = None
    if incoming is not None:
        ref, = ax.plot(x, incoming(x, state["k"] * dt), "k:", lw=1, label="incoming waves, no interaction")
        ax.legend(loc="lower right")
    lo, hi = float(np.min(U)), float(np.max(U))
    pad = 0.06 * (hi - lo or 1.0)
    ax.set_xlim(-L, L)
    ax.set_ylim(lo - pad, hi + pad)
    if ax_res is None:                      # with the middle panel the label would run into its title
        ax.set_xlabel("x")
    ax.set_ylabel("U")
    ax.grid(True, alpha=0.3)
    edge = [ax.axvline(0.0, color="0.6", lw=0.8, ls="--") for _ in range(2)]   # ends of the time level

    # the whole solution in the x, t plane, with the current time marked
    m = max(1, (n - 1) // 300)
    P, Q = np.meshgrid(p[::m], p[::m], indexing="ij")
    ax_map.pcolormesh((P + Q) / 2.0, (Q - P) / (2.0 * v), U[::m, ::m], shading="gouraud", cmap="viridis")
    t_line = ax_map.axhline(0.0, color="r", lw=1.2)
    ax_map.set_xlim(-L, L)
    ax_map.set_xlabel("x")
    ax_map.set_ylabel("t")

    def draw():
        k = state["k"]
        t = k * dt
        x, u = level(k)
        line.set_data(x, u)
        if ref is not None:
            ref.set_data(x, incoming(x, t))
        for e, xe in zip(edge, (x[0], x[-1])):
            e.set_xdata([xe, xe])
        t_line.set_ydata([t, t])
        if ax_res is not None:
            if x.size >= 20:
                c0 = abs(x[np.argmin(np.where(x >= 0, u, np.inf))])     # the trough on x >= 0
                fit, c, speed = fit_two_solitons(x, u, soliton, v, c0)
                d = u - fit
                res_line.set_data(x, d)
                top = max(float(np.abs(d).max()), 1e-12)
                ax_res.set_ylim(-1.15 * top, 1.15 * top)
                ax_res.set_title(f"U minus two fitted solitons: max {top:.2e}; fitted centres x = -+{c:.3f}, speed {speed:.5f} "
                                 f"(v = {v:.5f}), amplitude {float(soliton(0.0, speed)):.5f}", fontsize=9)
            else:
                res_line.set_data([], [])
                ax_res.set_title("U minus two fitted solitons: too few nodes on this time level", fontsize=9)
        ax.set_title(f"{title + ': ' if title else ''}t = {t:+.3f}   (time level {k:+d} of {-k_max:+d} .. {k_max:+d}, "
                     f"step {state['step']} levels = {state['step'] * dt:.3f} in t)")
        fig.canvas.draw_idle()

    def move(sign):
        state["k"] = int(np.clip(state["k"] + sign * state["step"], -k_max, k_max))
        draw()

    def set_step(text):
        try:
            state["step"] = max(1, int(round(float(text))))
        except ValueError:
            pass
        box.set_val(str(state["step"])) if box.text != str(state["step"]) else None
        draw()

    b_back = Button(fig.add_axes([0.08, 0.03, 0.14, 0.05]), "< back")
    b_fwd = Button(fig.add_axes([0.24, 0.03, 0.14, 0.05]), "forward >")
    b_zero = Button(fig.add_axes([0.40, 0.03, 0.10, 0.05]), "t = 0")
    box = TextBox(fig.add_axes([0.72, 0.03, 0.10, 0.05]), "step (time levels, Enter)  ", initial=str(state["step"]))
    b_back.on_clicked(lambda _e: move(-1))
    b_fwd.on_clicked(lambda _e: move(+1))
    b_zero.on_clicked(lambda _e: (state.update(k=0), draw()))
    box.on_submit(set_step)

    def on_key(event):
        if getattr(box, "capturekeystrokes", False):     # typing in the step field
            return
        if event.key == "right":
            move(+1)
        elif event.key == "left":
            move(-1)
        elif event.key == "home":
            state.update(k=0)
            draw()

    fig.canvas.mpl_connect("key_press_event", on_key)
    fig._xt_slides = dict(widgets=(b_back, b_fwd, b_zero, box), move=move, set_step=set_step, state=state)
    draw()
    return fig


def incoming_waves(v, bt, bt_ext, gamma, position):
    """(x, t) -> the two BPE solitons before the collision, right wave at x = v t + position."""
    from pq_solver import bpe_soliton
    return lambda x, t: (bpe_soliton(x - v * t - position, v, bt, bt_ext, gamma)
                         + bpe_soliton(x + v * t + position, v, bt, bt_ext, gamma))


def single_wave(bt, bt_ext, gamma):
    """(xi, speed) -> the BPE soliton of that speed."""
    from pq_solver import bpe_soliton
    return lambda xi, speed: bpe_soliton(xi, speed, bt, bt_ext, gamma)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help="a run_pq.py --save file (or compare_ts_newton.py newton --save)")
    ap.add_argument("--step", type=int, default=None, help="time levels per click (default: about one unit of t)")
    ap.add_argument("--t0", type=float, default=None, help="starting time (default -L/(2v))")
    ap.add_argument("--no-incoming", action="store_true", help="do not draw the incoming waves (dotted line)")
    ap.add_argument("--no-radiation", action="store_true", help="no middle panel (U minus two fitted solitons)")
    a = ap.parse_args()

    import matplotlib.pyplot as plt
    with np.load(a.file, allow_pickle=True) as f:
        p, U, v, b = f["p"], f["U"], float(f["v"]), float(f["bt_ext"])
        incoming = soliton = None
        if all(name in f for name in ("al", "bt1", "bt2", "theta", "delta")):
            bt = float(f["bt1"]) / float(f["bt2"])
            gamma = float(f["theta"]) * float(f["al"]) * bt
            if not a.no_incoming:
                incoming = incoming_waves(v, bt, b, gamma, float(f["delta"]))
            if not a.no_radiation:
                soliton = single_wave(bt, b, gamma)
        bnd = f" ({f['boundary']})" if "boundary" in f else ""
    xt_slideshow(p, U, v, title=f"btExt = {b:g}{bnd}", incoming=incoming, step=a.step, t0=a.t0, soliton=soliton)
    plt.show()


if __name__ == "__main__":
    main()
