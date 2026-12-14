"""Continuation in btExt: follow the Newton solution from btExt = 0 (good Boussinesq,
where the 'xt' two-soliton is exact) to btExt = 1 (Boussinesq paradigm equation).

Each step starts Newton from a secant prediction through the last two solutions,
with the fixed boundary nodes kept at U_fixed. The step dbt is halved when Newton
fails and grown when it converges quickly.
"""
from dataclasses import dataclass, field

import numpy as np


@dataclass
class ContinuationResult:
    bt_ext: list = field(default_factory=list)       # accepted btExt values
    solutions: list = field(default_factory=list)    # U for each accepted btExt
    iterations: list = field(default_factory=list)   # Newton iterations per accepted step
    completed: bool = False
    message: str = ""


def bt_ext_continuation(solver, U_start, bt_from=0.0, bt_to=1.0, step=0.1, eps=1e-10,
                        max_iter=10, fast_iter=3, min_step=1e-4, max_step=0.25,
                        U_fixed=None, verbose=True):
    """Run the continuation. `solver` is a BoussinesqNewtonSolver; its btExt is changed.

    U_start  : starting guess at bt_from (e.g. the 'xt' two-soliton)
    U_fixed  : values held at the fixed boundary nodes (default U_start)
    max_iter : Newton iterations allowed per step before the step is halved
    fast_iter: grow the step by 1.5 when Newton needs at most this many iterations
    """
    log = print if verbose else (lambda *a, **k: None)
    if U_fixed is None:
        U_fixed = U_start
    direction = np.sign(bt_to - bt_from) or 1.0
    out = ContinuationResult()

    solver.set_bt_ext(bt_from)
    r = solver.solve(U_start, eps=eps, max_iter=max_iter, verbose=False, U_fixed=U_fixed)
    if not r.converged:
        out.message = f"no solution at btExt = {bt_from}: {r.message}"
        log(out.message)
        return out
    out.bt_ext.append(bt_from)
    out.solutions.append(r.U)
    out.iterations.append(r.iterations)
    log(f"btExt = {bt_from:.4f}: {r.iterations} it, ||G|| = {r.residual_inf[-1]:.2e}, "
        f"max|U| = {np.abs(r.U).max():.5f}")

    dbt = abs(step)
    while direction * (bt_to - out.bt_ext[-1]) > 1e-14:
        b_prev = out.bt_ext[-1]
        b_next = b_prev + direction * min(dbt, abs(bt_to - b_prev))
        # secant predictor (zeroth order on the first step)
        if len(out.solutions) >= 2:
            s = (b_next - b_prev) / (b_prev - out.bt_ext[-2])
            guess = out.solutions[-1] + s * (out.solutions[-1] - out.solutions[-2])
        else:
            guess = out.solutions[-1]

        solver.set_bt_ext(b_next)
        r = solver.solve(guess, eps=eps, max_iter=max_iter, verbose=False, U_fixed=U_fixed)
        if r.converged:
            out.bt_ext.append(b_next)
            out.solutions.append(r.U)
            out.iterations.append(r.iterations)
            log(f"btExt = {b_next:.4f}: {r.iterations} it, ||G|| = {r.residual_inf[-1]:.2e}, "
                f"max|U| = {np.abs(r.U).max():.5f}, step {dbt:.4f}")
            if r.iterations <= fast_iter:
                dbt = min(1.5 * dbt, max_step)
        else:
            dbt /= 2.0
            log(f"btExt = {b_next:.4f}: Newton failed ({r.message}), step -> {dbt:.4g}")
            if dbt < min_step:
                out.message = f"step below {min_step} at btExt = {b_prev:.4f}; stopped"
                log(out.message)
                solver.set_bt_ext(b_prev)
                return out

    out.completed = True
    out.message = f"reached btExt = {bt_to} in {len(out.bt_ext) - 1} steps"
    log(out.message)
    return out
