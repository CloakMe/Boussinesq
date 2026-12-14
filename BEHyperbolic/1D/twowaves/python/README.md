# Two-wave Newton solver (Python)

Python version of `../sol_ch_1d_v6.m`. It solves the stationary (x, t) problem

    bt*Utt - bt*Uxx - btExt*bt*Uxxtt + Uxxxx - theta*al*bt*(U^2)xx = 0

on a grid, with Newton's method, an exact sparse Jacobian and a backtracking line search.
The discrete operator is the same as `GetResidual('xte', ...)`.

| file | contents |
|---|---|
| `newton_solver.py` | `BoussinesqNewtonSolver` (operators, residual, Jacobian, `solve`) |
| `fd_operators.py` | finite-difference coefficients, mirror (even) band matrices, `residual_xte` |
| `approximate_solution.py` | port of `GetApproximateSolution.m` (initial guesses `'xt'`, `'pq'`) |
| `continuation.py` | `bt_ext_continuation`: follow the solution in btExt (e.g. 0 → 1) |
| `run_ch_1d.py` | driver, counterpart of `test_ch_1d.m` (`--help` for options) |
| `test_newton.py` | self-checks (`python test_newton.py` or `pytest`) |

Requirements: `numpy`, `scipy`, plus `matplotlib` for plots.

## Boundaries
- `fixed_sides=()` (MATLAB v6 behaviour): mirror reflection on all four sides. The system then has one
  redundant equation, so a single node `(x_end, t_0)` is held at its initial value.
- `fixed_sides=("x_start", "x_end", "t_end")` (driver default): U is held at the initial guess on those
  sides, and the mirror at `t = 0` gives du/dt = 0 at the collision time. With a mirror at `t_end`,
  outgoing waves are reflected back, and Newton converges to a different solution with a
  reflected wave.

## Continuation in btExt (`continuation.py`)
`bt_ext_continuation(solver, U0, bt_from=0, bt_to=1)` starts at btExt = 0 (good Boussinesq, where the
`'xt'` two-soliton is exact) and steps btExt up to the target. Each step starts from a secant
prediction. The step is halved when Newton fails and grown ×1.5 when Newton needs ≤ 3 iterations.
The fixed boundary nodes keep the btExt = 0 guess values. Driver: `--continuation --bt-ext 1`.

The initial guess for `--guess xt` is scaled to the exact good-Boussinesq two-soliton for any
`al`, `theta`, `bt`: `(3/(theta*al)) * U_xt(sqrt(bt)*x, sqrt(bt)*t)`.

Caveats (measured on the default grid, x in [-40,40], t in [0,10], h = tau = 0.2):
- `bt1 = bt2` (the default): at btExt = 1 every soliton has the same width (k = 1), so the
  k = 0.3 waves cannot be solitons there. The continuation reaches btExt = 1 in 6 steps, but the
  solution depends on the t_end data. With t_end = 16 instead of 10 it changes by up to 1e-2, at an
  amplitude of 0.1.
- `bt1 = 1.5, bt2 = 0.5`: max|U| jumps between steps (0.08 to 0.12), and the continuation stops at
  btExt ≈ 0.724, where Newton stalls. With t_end = 16 instead of 10 the solution changes by about
  5e-2. Fixing U on both t = 0 (by symmetry) and t = t_end makes a two-point problem in time for a
  wave-type equation. That problem has resonances, and its solution is dominated by the t_end data,
  which are only the good-Boussinesq asymptotics.

## Example
    python run_ch_1d.py --bt-ext 0.1 --eps 1e-10
    python run_ch_1d.py --fixed --no-plot        # mirrors everywhere, as in sol_ch_1d_v6.m
