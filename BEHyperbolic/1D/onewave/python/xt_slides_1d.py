"""Slide show of a time-stepping run: u(x) at one saved time, stepped by hand.

    python xt_slides_1d.py run.npz                 # a run_test_be1d.py --save file
    python xt_slides_1d.py run.npz --step 20 --t0 25

run_test_be1d.py opens the same window for its result (unless --no-plot). The schemes keep every
estep-th time layer (run_test_be1d.py --save-every N); the slides are those saved layers.

Controls: the buttons "< back" and "forward >" (or the left and right arrow keys) move by the number
of saved layers in the "step" field; type a new number there and press Enter. "start" (or Home) goes
back to the first layer.

Panels: u(x) of every scheme at the current time, with the formula of the initial condition as a
dotted line when there is one; then, for two equal waves that meet at x = 0 (--ic two-bpe, newton), what
is left of u after two fitted solitons are subtracted, on its own scale (centre and speed of the pair
free; away from the collision this is the radiation, near it the interaction itself); then the first
scheme in the x, t plane with the current time marked.
"""
import argparse

import numpy as np


def fit_two_solitons(x, u, soliton, speed0, c0):
    """Least-squares fit of soliton(x - c, speed) + soliton(x + c, speed) to u. Returns (model, c, speed)."""
    from scipy.optimize import least_squares

    def model(par):
        return soliton(x - par[0], par[1]) + soliton(x + par[0], par[1])

    # stay on the side of speed 1 where the soliton exists
    lo, hi = (0.5 * speed0, 0.5 * (1.0 + speed0)) if speed0 < 1 else (0.5 * (1.0 + speed0), 2.0 * speed0)
    r = least_squares(lambda par: model(par) - u, [c0, speed0], bounds=([0.0, lo], [np.inf, hi]), x_scale=[1.0, 1e-3])
    return model(r.x), r.x[0], r.x[1]


def slideshow(x, runs, title="", reference=None, reference_name="", soliton=None, speed0=None, step=None, t0=None):
    """New figure with the slide show.
    x: grid; runs: {name: (t, v)} with v[:, j] the layer at time t[j] (as BE1DResult.t, .v).
    reference(x, t) -> u of a formula to draw dotted, or None.
    soliton(xi, speed) -> single wave, speed0 its expected speed: adds the panel 'u minus two fitted
    solitons' for the first run. step: saved layers per click; t0: starting time.
    Returns the figure; the widgets are kept alive on it."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Button, TextBox

    x = np.asarray(x, dtype=float)
    names = list(runs)
    t_main, v_main = runs[names[0]]
    nt = len(t_main)
    if nt == 0:
        raise ValueError("no saved time layers to show")
    dt = (t_main[-1] - t_main[0]) / max(nt - 1, 1)
    state = {"j": 0 if t0 is None else int(np.abs(t_main - t0).argmin()),
             "step": int(step) if step else max(1, int(round(1.0 / dt))) if dt > 0 else 1}

    fig = plt.figure(figsize=(11, 8))
    if fig.canvas.manager:
        fig.canvas.manager.set_window_title("u(x, t): slide show")
    if soliton is None:
        ax = fig.add_axes([0.08, 0.40, 0.88, 0.52])
        ax_map = fig.add_axes([0.08, 0.13, 0.88, 0.20])
        ax_res = None
        ax.set_xlabel("x")
    else:
        ax = fig.add_axes([0.08, 0.60, 0.88, 0.33])
        ax_res = fig.add_axes([0.08, 0.34, 0.88, 0.19])
        ax_map = fig.add_axes([0.08, 0.13, 0.88, 0.14])
        res_line, = ax_res.plot([], [], "r-", lw=1)
        ax_res.axhline(0.0, color="0.6", lw=0.8)
        ax_res.set_xlim(x[0], x[-1])
        ax_res.grid(True, alpha=0.3)
        ax_res.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    lines = {name: ax.plot(x, runs[name][1][:, 0], lw=1.5, label=name)[0] for name in names}
    ref = None
    if reference is not None:
        ref, = ax.plot(x, reference(x, t_main[0]), "k:", lw=1, label=reference_name or "formula")
    ax.legend(loc="upper right")
    lo = min(float(np.min(v)) for _, v in runs.values())
    hi = max(float(np.max(v)) for _, v in runs.values())
    pad = 0.06 * (hi - lo or 1.0)
    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_ylabel("u")
    ax.grid(True, alpha=0.3)

    mx, mt = max(1, len(x) // 400), max(1, nt // 400)
    ax_map.pcolormesh(x[::mx], t_main[::mt], v_main[::mx, ::mt].T, shading="auto", cmap="viridis")
    t_line = ax_map.axhline(t_main[0], color="r", lw=1.2)
    ax_map.set_xlabel("x")
    ax_map.set_ylabel(f"t ({names[0]})")

    def draw():
        j = state["j"]
        t = t_main[j]
        for name in names:
            tt, v = runs[name]
            lines[name].set_ydata(v[:, j] if name == names[0] else v[:, int(np.abs(tt - t).argmin())])
        if ref is not None:
            ref.set_ydata(reference(x, t))
        t_line.set_ydata([t, t])
        if ax_res is not None:
            u = v_main[:, j]
            side = np.where(x >= 0, np.abs(u), -1.0)
            fit, c, speed = fit_two_solitons(x, u, soliton, speed0, abs(x[side.argmax()]))
            d = u - fit
            res_line.set_data(x, d)
            top = max(float(np.abs(d).max()), 1e-12)
            ax_res.set_ylim(-1.15 * top, 1.15 * top)
            ax_res.set_title(f"{names[0]} minus two fitted solitons: max {top:.2e}; fitted centres x = -+{c:.3f}, "
                             f"speed {speed:.5f} (expected {speed0:.5f}), amplitude {float(soliton(0.0, speed)):.5f}",
                             fontsize=9)
        ax.set_title(f"{title + ': ' if title else ''}t = {t:.3f}   (saved layer {j + 1} of {nt}, "
                     f"step {state['step']} layers = {state['step'] * dt:.3f} in t)")
        fig.canvas.draw_idle()

    def move(sign):
        state["j"] = int(np.clip(state["j"] + sign * state["step"], 0, nt - 1))
        draw()

    def set_step(text):
        try:
            state["step"] = max(1, int(round(float(text))))
        except ValueError:
            pass
        if box.text != str(state["step"]):
            box.set_val(str(state["step"]))
        draw()

    def go_start(_event=None):
        state["j"] = 0
        draw()

    b_back = Button(fig.add_axes([0.08, 0.03, 0.14, 0.05]), "< back")
    b_fwd = Button(fig.add_axes([0.24, 0.03, 0.14, 0.05]), "forward >")
    b_start = Button(fig.add_axes([0.40, 0.03, 0.10, 0.05]), "start")
    box = TextBox(fig.add_axes([0.72, 0.03, 0.10, 0.05]), "step (saved layers, Enter)  ", initial=str(state["step"]))
    b_back.on_clicked(lambda _e: move(-1))
    b_fwd.on_clicked(lambda _e: move(+1))
    b_start.on_clicked(go_start)
    box.on_submit(set_step)

    def on_key(event):
        if getattr(box, "capturekeystrokes", False):     # typing in the step field
            return
        if event.key == "right":
            move(+1)
        elif event.key == "left":
            move(-1)
        elif event.key == "home":
            go_start()

    fig.canvas.mpl_connect("key_press_event", on_key)
    fig._xt_slides = dict(widgets=(b_back, b_fwd, b_start, box), move=move, set_step=set_step, state=state)
    draw()
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help="a run_test_be1d.py --save file")
    ap.add_argument("--step", type=int, default=None, help="saved layers per click (default: about one unit of t)")
    ap.add_argument("--t0", type=float, default=None, help="starting time (default: the first saved layer)")
    a = ap.parse_args()

    import matplotlib.pyplot as plt
    names = {"taylor": "Taylor v2", "conservative": "conservative v3", "vesi": "Vesi", "taylor3": "Taylor v3"}
    with np.load(a.file) as f:
        x = f["x"]
        runs = {names[k]: (f[f"{k}_t"], f[f"{k}_v"]) for k in names if f"{k}_v" in f}
    if not runs:
        ap.error(f"{a.file} holds no saved layers (it is not a run_test_be1d.py --save file)")
    slideshow(x, runs, title=a.file, step=a.step, t0=a.t0)
    plt.show()


if __name__ == "__main__":
    main()
