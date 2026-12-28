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
| `pq_solver.py` | `BoussinesqPQNewtonSolver`: the same equation in p = x - v t, q = x + v t; `bpe_soliton`, `solve_consistent_phase` |
| `run_pq.py` | driver for the pq solver (`--help` for options) |
| `xt_slides.py` | slide show of a pq solution in x, t: U(x) at one time, stepped with back/forward buttons and a step field; `python xt_slides.py FILE` for a `run_pq.py --save` file, and `run_pq.py` opens it as a second window |
| `localized_ls.py` | `localized_least_squares`: residual-floor test, does a localized two-soliton exist? |
| `bpe_timestep.py` | `BPETimeStepper`: Fourier pseudospectral + RK4 time stepping of the same equation; `fit_soliton` |
| `test_pq.py` | self-checks of the pq solver and of the least-squares test and the time stepper |

Requirements: `numpy`, `scipy`, plus `matplotlib` for plots, `pytest` for the tests
(`py -3.14 -m pip install --user numpy scipy matplotlib pytest`; tests: `py -3.14 -m pytest`).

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

Both drivers use it (`run_ch_1d.py` and `run_pq.py`, flag `--continuation`). For the (p, q) solver the
boundary values follow btExt, `solver.delta` is recorded per accepted step (`ContinuationResult.delta`)
and put back after a failed step, and `solve=` replaces the plain Newton solve, which is how
`run_pq.py` runs `solve_consistent_phase` at every step.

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

## Characteristic coordinates p = x - v t, q = x + v t (`pq_solver.py`, `run_pq.py`, `test_pq.py`)
The same equation on the square p, q in [-L, L], covering t from -L/v to L/v, with no t_end side.
Each side is far from one of the two waves, so U there is a single wave, U(p, +-L) = S(p -+ delta),
and not zero; U decays to 0 only towards the corners. S, the BPE soliton of speed v, is known
exactly (`bpe_soliton`): amplitude -1.5 bt (1 - v^2)/gamma, width^2 = bt (1 - v^2)/(4 (1 - btExt bt v^2)).
Symmetry in t and x is imposed (one unknown per orbit), so the collision cannot shift. The solver argument
`symmetry` = `'xt'` (default), `'x'`, `'t'` or `'none'` chooses which; `run_pq.py` always uses `'xt'`, because its
side conditions are even in t and x anyway. `compare_ts_newton.py newton --symmetry x` drops the time symmetry
(see `ts_vs_newton_2026-12-27.md`, 4.1). Its modes `runge` and `box` check the `causal` solution in h and in L (4.3).

Boundary choices (`--boundary`: `soliton`, `soliton-asymptotic`, `mirror`, `asymptotic`, `causal`). There is no separate
`--ghost` option: the rule for the values beyond the sides is part of the choice.
- `soliton` (default): U = S(p + delta sign q) + S(q + delta sign p) on all four sides; this also gives
  the decay at the corners. The stencils next to a side use reflected (mirrored) values beyond it. For btExt > 0 the half phase shift delta is unknown: `--consistent-phase`
  (`solve_consistent_phase`) fits it from the solution 5 units inside the side and re-solves (secant, 3-4 solves).
- `mirror`: dU/dn = 0 on the sides, plus one corner held at the soliton tails (about 0). Without that anchor
  the background level drifts (constant + soliton is also a solution).
- `asymptotic`: no data on the sides. The ghost values beyond a side continue U by its asymptotic form there,
  beyond q = L: U(p, L + d) = W(p) + T(p) exp(-kappa d), the p-wave (no q dependence) plus the tail of the
  q-wave, kappa = 2 s the soliton decay rate; W, T from the last two rows (`decay_band_matrix`). Shape, phase
  shift and tail amplitude stay free; corner anchored as for `mirror`. It does NOT remove the resonances:
  an oscillating wave is not of this form and is reflected, and without side data the Jacobian is much
  closer to singular. Measured (L = 40, h = 0.4, 4th order):

  | | soliton | mirror | asymptotic |
  |---|---|---|---|
  | residual of the exact two-soliton, btExt = 0 | 4.1e-5 | 7.4e-5 | 3.6e-7 |
  | Newton from it, max\|U - U0\| | 2.9e-6 | 1.9e-4 | 3.4e-4 |
  | smallest singular value of the Jacobian, btExt = 0 | 8.7e-4 | 1.8e-7 | 1.2e-9 |
  | the same, btExt = 0.02 | 1.9e-4 | 2.5e-8 | 1.7e-8 |
  | continuation with steps <= 0.0125 to btExt = 0.05 | reached | reached | stops at 0.030 (L = 50: 0.022) |
  | \|U(L=40) - U(L=50)\| at btExt = 0.05 | 1.9e-4 | 1.35e-3 | - |

  So the asymptotic ghost values are the most accurate closure (the exact solution fits them 100 times
  better), but the problem they pose is the worst conditioned, and delta jumps by 1e-2 between neighbouring
  btExt (0.5713, 0.5795, 0.5675, 0.5779 at 0.015 .. 0.030).
- `soliton-asymptotic` (`boundary='soliton', ghost='asymptotic'`): the side values are prescribed as for `soliton`,
  and the stencils of the three rows next to a side use the asymptotic continuation above in place of the
  reflection that `soliton` uses. This keeps the side data, which condition the problem, and
  removes the O(tail/h^3) residual of the reflected ghost values. It moves the resonances; it does not
  remove them. Measured (h = 0.4, 4th order, consistent delta, continuation with steps <= 0.0125):

  | | `soliton` (ghost mirror) | `soliton-asymptotic` (ghost asymptotic) |
  |---|---|---|
  | residual of the exact two-soliton, btExt = 0, L = 40 | 4.1e-5 | 4.5e-7 |
  | Newton from it, max\|U - U0\|, L = 40 / L = 50 / L = 40 with h = 0.2 | 3.4e-6 / 1.5e-6 / 6.2e-6 | 2.9e-5 / 2.0e-6 / 3.2e-6 |
  | smallest singular value of the Jacobian, btExt = 0, L = 40 | 8.7e-4 | 4.2e-4 |
  | continuation, L = 40 | stops at 0.12 (a failed step at 0.0375) | reaches 0.2 (one halved step, at 0.14) |
  | continuation, L = 50 | | stops at 0.106 |
  | \|U(L=40) - U(L=50)\| at btExt = 0.05 | 1.9e-4 | 5.7e-4 (1.7e-5, 1.2e-4, 6.2e-5 at 0.0125, 0.025, 0.0375) |

  With L = 40 delta falls from 0.588 to 0.520 between btExt = 0 and 0.2, with wiggles of 3e-3 to 1e-2.

      python run_pq.py --bt-ext 0.2 --continuation --consistent-phase --boundary soliton-asymptotic

- `causal` (`boundary='causal'`): only the incoming waves are given. On the two past sides q = -L and p = +L
  (t <= 0 there) U = S(p - delta) + S(q + delta), fixed on the side and on the rows the stencils reach; the two
  future (t-end) sides q = +L and p = -L are free, with the asymptotic ghost values. The solution is even in x
  only, delta is the position of the incoming waves, and the phase shift is found by the solve. This is the
  causal solution (radiation only after the collision), not the time-symmetric one of the other choices. One
  direct solve from the good-Boussinesq two-soliton converges in 3-5 iterations for btExt = 0.2, 0.5 and 1 and
  is 1e-6 .. 7e-6 from time stepping, the same for L = 40 and 50 (`ts_vs_newton_2026-12-27.md`, 4.2):

      python run_pq.py --bt-ext 0.5 --boundary causal

Wider and lower waves do not help (btExt = 0, where U0 is exact; L = 12/k, h = 0.12/k, 201 nodes, amplitude
k^2/2): max|U - U0|/amplitude = 8.7e-5, 3.4e-5, 7.2e-5, 1.9e-5, (no convergence), 3.5e-5 for k = 0.4, 0.3, 0.2,
0.15, 0.1, 0.05, with the smallest singular value between 9e-4 and 6e-8 and no trend; at k = 0.1 the box is
at a resonance (6.4e-8) and Newton fails already at btExt = 0. For k = 0.15, a larger box with a larger step
(L = 80, 120, 160 with h = 0.8, 1.2, 1.6) gives 1.9e-5, 2.4e-5, 5.8e-4. So Newton has a small oscillating
error also for the good Boussinesq equation; there it is driven only by the discretisation and the ghost
values, and it is as large as that forcing divided by the smallest singular value.

Examples.

Simple continuation, btExt from 0 to 0.1 (delta fitted at every step):

    python run_pq.py --bt-ext 0.1 --continuation --consistent-phase

Save and resume. `--save FILE` writes U, delta, btExt and the parameters; `--start FILE` resumes from such a
file on the same grid (same `--L` and `--h`): with `--continuation` from the saved btExt to `--bt-ext`,
without it one solve at `--bt-ext`. The first command goes 0 → 0.05 and saves, the second continues
0.05 → 0.1 from that file and saves again:

    python run_pq.py --bt-ext 0.05 --continuation --consistent-phase --save bt005.npz
    python run_pq.py --bt-ext 0.1  --continuation --consistent-phase --start bt005.npz --save bt010.npz

The saved file is also an initial condition for the time-stepping schemes in `../../onewave/python`
(`run_test_be1d.py --ic newton --newton-file bt010.npz`, see the README there): they start from the Newton
solution before the collision and are compared with it after the collision.

Measured (k = 0.3, v = 0.954, h = 0.4, 4th order), |U(L=40) - U(L=50)|:

| btExt | soliton, consistent delta | soliton, delta fixed | mirror | xt, t_end 10 vs 16 |
|---|---|---|---|---|
| 0    | 2.8e-6 | 2.1e-6 | 1.3e-4 | 5.3e-5 |
| 0.02 | | 7.7e-4 | 7.9e-3 | 3.7e-4 |
| 0.05 | 1.9e-4 | 7.1e-4 | fails at L=50 | 2.5e-3 (0.04) |

- btExt = 0: exact two-soliton reproduced; starting from a wrong delta, the exact phase shift (2*0.5867) is found.
- Phase shift found: delta = 0.587, 0.571, 0.558 at btExt = 0, 0.05, 0.10 (L = 40 and 50 agree to 1e-3; at
  0.05 all Newton runs give 0.570..0.578, the least-squares test below gives 0.5692, the better value).
- Limit: continuation stalls at btExt = 0.15 (L = 40) / 0.1 (L = 50), with consistent delta; 0.3 / 0.8 with
  delta fixed, but then the result depends on L at 1e-3. The Jacobian is near singular (smallest singular
  value 1e-4..1e-3 with soliton sides, 1e-6..1e-9 with mirrors), from resonances of the closed domain; the
  worst mode sits at the collision. An absorbing layer, sigma*sign(t)*d/dt(U - B), did not improve it and was removed.

Refinement check of Newton on the whole box, btExt = 0.05 (soliton sides, delta solved for), L = 40/50/60/70,
h = 0.4 and 0.2:
- btExt = 0 (control): changing L or h changes U by at most 6e-6, and delta = 0.5866 for every run.
- btExt = 0.05, changing L (h = 0.4): differences 1e-4..1.9e-4 that do not shrink with L. They oscillate in sign
  (18-26 sign changes along x at t = 0 and along t at x = 0), fill the box and peak at the collision.
  The value at the collision goes back and forth with L (-0.097786, -0.097950, -0.097805). L = 70 jumped to
  another solution (delta 1.107, max|U| 0.1035), close to a resonance of the box.
- btExt = 0.05, changing h: halving h changes U by 1.5e-4..3.2e-4, as much as changing L (it should be 16x
  smaller than the h = 0.4 error, as at btExt = 0). The L-differences have a different shape at the two steps
  (correlation -0.4..+0.1), so this part is not converged: it is an amplified near-null mode of the Jacobian,
  not a resolved radiation field. Newton's solution is reliable to ~3e-4, not below.
- delta = 0.570..0.578 in all runs, clearly below the good-Boussinesq 0.5866.

### Does a localized two-soliton exist at btExt = 0.05? Residual-floor test (`localized_ls.py`)
Newton on the whole box cannot answer this: the Jacobian has near-null modes of the closed domain, and
below ~3e-4 the solution changes with L and h. `localized_least_squares` changes the question so those modes
are not available:

    U = B(delta) + w,  B = S(p + delta tanh(s q)) + S(q + delta tanh(s p)),  w = 0 outside max(|p|,|q|) <= R,
    minimise ||G(U)||_2 (h * l2 over the square) over w and delta.

- More equations than unknowns (Gauss-Newton least squares), well conditioned: a box mode fills the whole box
  and w cannot follow it outside R.
- Equations within 3 nodes of the sides are left out: the mirrored ghost values there do not match the
  soliton tails (a 4e-5 boundary artefact that is not part of the PDE).
- The phase in B changes smoothly (tanh(s q), s = width parameter). With sign(q), the phase jumps on q = 0 also
  far out on the soliton tails, where w = 0; those tiny jumps dominated the residual and pulled delta to 0.
- If a localized solution exists, the minimum residual falls exponentially with R (the correction w decays like
  exp(-2 s r) along the soliton tracks, rate 0.3, from the other wave's tail). If it does not, it levels off.

Usage:

    from pq_solver import BoussinesqPQNewtonSolver
    from localized_ls import localized_least_squares
    v = (1 - 0.3**2) ** 0.5                                   # k = 0.3
    s = BoussinesqPQNewtonSolver(201, 0.4, v, 1, 1, 3, 0.05, accuracy=4, boundary="soliton")  # L = 40
    r = localized_least_squares(s, R=30, delta0=0.5866)    # r.res_l2, r.delta, r.U

Results (k = 0.3, v = 0.954, 4th order), min ||G||_2 (delta at the minimum):

| R | btExt = 0 (control) | btExt = 0.05, L = 40/50/60, h = 0.4 | btExt = 0.05, h = 0.2 |
|---|---|---|---|
| 10 | 2.0e-3 | 2.0e-3 | |
| 20 | 1.4e-4 | 1.2e-4 | |
| 25 | 3.2e-5 | 3.5e-5 | 3.7e-5 |
| 30 | 6.7e-6 | 1.82e-5 (0.5687) | 1.90e-5 |
| 35 | 1.6e-6 (0.5866) | 1.56e-5 (0.5690) | 1.60e-5 |
| 40 | 7.7e-7 | 1.43e-5 | |
| 45 | 6.2e-7 | 1.34e-5 | |
| 50 | 5.1e-7 (0.58666) | 1.26e-5 (0.5692) | |

- Control: exponential decay (about 4.5x per 5 units of R) to ~5e-7; delta -> 0.5866, the exact value.
  The remaining residual sits at the edge of the support and outside it, on the soliton tracks (truncation).
- btExt = 0.05: same decay up to R = 25, then a floor of 1.3e-5..1.8e-5 that falls only slowly (about R^-0.7),
  25x above the control at R = 50. The floor is the same for L = 40, 50, 60 (to 3 digits) and for h = 0.4
  and 0.2 (within 4%), so it belongs to the equation, not to the box or the grid.
- At R = 40, 97% of the btExt = 0.05 residual is inside the support, largest at the collision (x = -4.4, t = 0),
  not at the edge. No localized correction satisfies the equation at the collision; what would be needed
  does not decay with distance (radiation), and allowing larger R helps only algebraically.
- Conclusion (numerical evidence, not a proof): at btExt = 0.05 there is no exact localized, time-symmetric
  two-soliton; the collision radiates. There is a two-soliton that satisfies the equation up to a residual of
  ~1e-5 (against 4e-3 for the plain superposition B), with delta = 0.5692 (phase shift 1.138, good Boussinesq
  1.173). Only btExt = 0.05 was tested.
- Confirmed directly by time stepping, next section.

### Time-stepping check (`bpe_timestep.py`)
MATLAB is not available here, so the onewave solvers were not used. `BPETimeStepper` integrates

    (1 - btExt d2/dx2) Utt = d2/dx2 [U - Uxx/bt + (gamma/bt) U^2]

with Fourier differences in x (dx = 0.4, x in [-819.2, 819.2), periodic, damping layer of width 100 at the
ends) and RK4 in time (dt = 0.01). A single BPE soliton travels to t = 120 with an error of 5e-13.
Start: t = 0 is the collision; U(x, 0) is the diagonal p = q of the least-squares solution (L = 50, R = 40, h = 0.4),
U_t(x, 0) = 0. At t = 50..400 a BPE soliton (speed and centre free) is fitted to each wave, and R = U - 2 solitons.

- btExt = 0 (control): the outgoing solitons have speed v to 6e-7 and phase shift -0.5866 (exact); R is
  1e-8..1e-7 everywhere: the noise level of the procedure.
- btExt = 0.05: a dispersive wave packet runs ahead of each soliton. Its peak is 15, 21, 29, 36, 43 units ahead
  at t = 50, 100, 200, 300, 400 (relative speed 0.075, so speed ~1.03, the group velocity of long BPE waves),
  amplitude 8e-6 at t = 100, falling roughly like t^(-1/3) (5e-6 at t = 300). The deviation in the soliton core
  falls from 6e-6 to 5e-7 as the soliton sheds it; behind the solitons R stays at 1e-8.
- Starting from the least-squares solutions with R = 30 and R = 40 gives the same packet (to 5%, same
  positions), so it comes from the collision, not from the start data. From the whole-box Newton solution the
  radiation is 5-8x larger (its box artefact); from the good-Boussinesq two-soliton (not adapted) 100x larger.
- Change of the soliton speed: below the resolution of the fit (|speed - v| < 6e-6; the sign differs between
  starts), so an amplitude change (inelasticity) is not resolved, |dA/A| < 2e-4.
- Conclusion: the head-on collision at btExt = 0.05 radiates, with amplitude ~1e-5 (2e-4 of the soliton
  amplitude 0.045), as the residual-floor test predicted. The localized least-squares solution is the
  best starting state found: it emits only this intrinsic radiation.

## Caveats (session of 2026-12-21; full text in `../chat_continuation_newton_ic_2026-12-21.txt`)
What to keep in mind when using the pq solver, the continuation and the saved solutions.

**A converged solution is not yet a trustworthy one.**
- Newton fails only in narrow windows of btExt, where the Jacobian is nearly singular (resonances of the
  closed box). A large continuation step can jump over a window: `--bt-ext 0.2 --cont-step 0.05` reached 0.2
  in 3 steps, while steps <= 0.0125 stopped at 0.12 (`--boundary soliton`, L = 40).
- A solution found after a jump solves the discrete problem (||G|| ~ 1e-10), but the continuation no longer
  shows that it is on the same branch as the btExt = 0 two-soliton. Near a window it is visibly distorted
  (delta = 0.4347 at btExt = 0.125 against 0.55 on either side).
- delta scatters by 1e-2 between neighbouring btExt and between L = 40 and 50: trust two digits, not four.
- Checks for such a solution: another box (`--L 50`), another `--cont-step`, and time stepping from it
  (`../../onewave/python`, `--ic newton`).

**What does not remove the resonances.** All measured, tables above.
- `--boundary asymptotic`: most accurate ghost values, worst conditioning, stops at btExt = 0.03.
- `--boundary soliton-asymptotic`: reaches 0.2 in small steps for L = 40 but stops at 0.106 for
  L = 50; the dependence on L is not smaller. It moves the windows.
- Wider and lower waves on a larger box with a larger step: no trend; at k = 0.1 (L = 120, h = 1.2) the box is
  at a resonance and Newton fails already for btExt = 0.
- A condition built on exp(-kappa d) fits soliton tails; an oscillating wave is not of that form and is
  reflected. Also the solver imposes U(x, t) = U(x, -t), and for btExt > 0 the collision radiates (time-stepping
  check above), so a time-symmetric solution must carry that radiation before the collision too. The second
  argument is reasoning, not a measurement.
- Newton has a small oscillating error for the good Boussinesq equation as well (3.4e-6 at the defaults, 12
  sign changes along t = 0): forcing from the discretisation and the ghost values, divided by the smallest
  singular value.

**Continuation (`--continuation`).**
- It is `continuation.py` now: adaptive step, secant predictor. `--cont-step` is only the first step; the step
  grows by 1.5 up to 0.25 after a quick solve and is halved after a failed one.
- With `--consistent-phase` the step grows after nearly every accepted step, because only the Newton iterations
  of the last solve of the phase sweep are counted. To stay on a branch, call `bt_ext_continuation` with a
  small `max_step` (the driver has no option for it).
- delta is constant during a Newton solve. It is updated between complete solves (`solve_consistent_phase`,
  secant, 3-4 solves), and carried from one btExt to the next. Without `--consistent-phase` it stays at the
  good-Boussinesq value 0.5867 for every btExt, and the waves near the sides fit the soliton 10 times worse.
  Solving for (U, delta) together in one Newton (bordered system) would be faster; it is not implemented and
  would not move the stall.

**`--save` and `--start`.**
- `--start` needs the same `--L` and `--h` (error otherwise); a different `--c`, `al`, `bt1`, `bt2`, `theta`
  gives only a warning. Files saved before 2026-12-21 hold only `v` of these (`pq_bt010.npz`, `pq_bt020.npz`).
- `--bt-ext` is the target also with `--start`: left out, it is 0, and the run marches back to btExt = 0.
- The plot window opens after the solve and after `--save`; closing it only ends the script.
