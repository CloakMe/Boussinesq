# 2D solvers in Python (port of the Taylor and the conservative engine of `../OOPDesign`)

Both schemes integrate, with u = 0 outside the rectangle and beta = beta1/beta2,

    beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ].

This is the equation of the MATLAB engines since the commit of 2019-06-06 ("add beta parameter in front
of u_tt"). Before it the engines solved `(I - Delta) u_tt = ...`, which is also the form of the 1D Python
solvers; `beta_at_utt=False` (`--old-equation`) selects it. The two differ by the time scale only:
u(x, y, t) solves the first iff u(x, y, t sqrt(beta)) solves the second.

| file | contents |
|---|---|
| `base.py` | `BE2DResult`; abstract `BE2DSolver` with the common time loop (`run`: steps, max\|u\|, energy and mass at every step, kept layers, divergence check, timing); `TaylorSolver2D` (state u, u_t) and `ThreeLevelSolver2D` (state u^{n-1}, u^n) |
| `taylor_zero_bnd.py` | `TaylorZeroBndSolver`, `taylor_zero_bnd(...)`: port of `BEEngineTaylorZeroBnd.m` + `BEEngineTaylor.m` (`BESolver`, `Calc_der2d`), orders 2, 4, 6; `step_amplification` |
| `energy_save.py` | `EnergySaveZeroBndSolver`, `energy_save_zero_bnd(...)`: port of `BEEngineEnergySaveZeroBnd.m` + `BEEngine.GetEnergy` |
| `utils.py` | `grid`, matrices `fin_diff_matrix` (`BEUtilities.GetFinDiffMat`), `fin_diff_matrix_zero_bnd` (`GetFinDiffMatZeroBnd`), `first_derivative_matrix_zero_bnd` (`GetFinDiffMat1DerZeroBnd`); `Laplace2D` (Delta_h and the fast solver of (shift I - Delta_h) Z = F); `integral` (`BEEngine.GetIntegralOf`); `picard` |
| `ic_2d.py` | `best_fit`: port of `u_ex2d_mat_vc.m` + `dudt2d_mat3_vc_v2.m` (`WaveFactory('BestFitIC')`); `load_elliptic_mat`: port of `WaveFactory(partialPath, name, bndCutSize, 0)`, the soliton of the elliptic solver from its saved workspace |
| `run_be2d.py` | driver, counterpart of `BEEliptHyperbConnector.m` (`--help`) |
| `soliton_newton.py` | `SolitonNewtonSolver`, `solve_soliton`: Newton's method for one steady soliton U(x, y - ct), the Python counterpart of the elliptic solver `BEEliptic/Boussinesq2D/sol_ch_v8.m` |
| `run_soliton.py` | driver of the soliton solver (`--help`) |
| `pq_solver_2d.py` | `BoussinesqPQ2DSolver`: Newton's method for the head-on collision of two solitons as one boundary-value problem for U(x, p, q), p = y - ct, q = y + ct |
| `run_pq_2d.py` | driver of the pq solver (`--help`) |
| `compare_ts_pq_2d.py` | `compare_with_time_stepping`: the pq solution against the Taylor scheme started from one of its layers |
| `test_schemes_2d.py`, `test_soliton.py`, `test_pq_2d.py` | self-checks (`py -3.14 -m pytest`, 40 s) |

    py -3.14 run_be2d.py                                  # Taylor, order 2, best-fit initial condition
    py -3.14 run_be2d.py --order 4                        # Taylor O(h^4 + tau^4)
    py -3.14 run_be2d.py --scheme conservative            # conservative scheme
    py -3.14 run_be2d.py --scheme taylor conservative --save run.npz
    py -3.14 run_be2d.py --ic mat --mat-file FILE.mat     # soliton of the elliptic solver
    py -3.14 run_be2d.py --ic newton --order 4            # start from the Newton soliton
    py -3.14 run_soliton.py --check 4                     # the soliton alone, and a time-stepping check

`py -3.14 ../gui_launcher.py` opens the same form-based launcher as in 1D (it uses the code of
`1D/gui_launcher.py`) for the driver and the tests.

Arrays are indexed `[ix, iy]`, as in MATLAB. The grid has the same step h in x and y.

## The two forms of the equation (beta at u_tt)
The 2019 change is only a change of the time variable, not a different model.

- 2015 code, and the 1D Python solvers: `(I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ]`
- present MATLAB engines: `beta (I - Delta) u_tt = Delta [ beta u - Delta u + alpha beta u^2 ]`

If w(x, y, s) solves the first, then u(x, y, t) = w(x, y, t/sqrt(beta)) solves the second. So the present
form is the 1D variant taken to 2D, with time stretched by sqrt(beta). The soliton profile is the same, and
it travels with speed c sqrt(beta) in the first form and c in the second. With beta = 1 the two forms are
identical.

The same numbers mean different things in the two forms, so they cannot be mixed:

- **Initial velocity.** u_t must be -c sqrt(beta) u_y for the first form and -c u_y for the second. The
  best-fit formula `dudt2d_mat3_vc_v2.m` gives the first, `WaveFactory.GetTDer` the second. Feeding the
  best-fit velocity to the present engines starts the wave sqrt(beta) times too fast, and that run blows up
  at t = 4.
- **Time and step.** t = 15 in the saved 2015 file corresponds to t = 15 sqrt(3) = 26 in the present form,
  and tau scales the same way. The stability limit of the Taylor step, expressed in tau/h, therefore
  differs by sqrt(beta).
- **Energy.** The kinetic part carries the factor beta in the present form, so energy values of old and
  new runs are not comparable (21.1 against 33.4 for the same initial data).

That is why the port has the switch `beta_at_utt` / `--old-equation`: to reproduce the saved `.mat` the 2015
form has to be run, since the file's initial velocity and time axis belong to it.

## Code structure
As in `1D/onewave/python`: each scheme is a class in its own file, derived from `BE2DSolver` through
`TaylorSolver2D` (supplies `derivatives`, `taylor_step`) or `ThreeLevelSolver2D` (supplies `next_layer`);
both supply `energy`. Each file also has a function with a MATLAB-like argument list.

    from taylor_zero_bnd import TaylorZeroBndSolver
    res = TaylorZeroBndSolver(x, y, tau, t_end, alpha, beta1, beta2, order=4).run(u0, ut0)

`res.t`, `res.max_v`, `res.energy`, `res.mass` have one entry per step (layers 1, 2, ...); `res.u_end`,
`res.ut_end` are the last layer. Layers are kept in memory only with `estep=N` (every N-th, in
`res.layers`); the MATLAB code writes them to `SOL\`.

## The schemes
- **Taylor, O(tau^p + h^p), p = 2, 4, 6** (`BEEngineTaylorZeroBnd`): explicit. The time derivatives come
  from the equation differentiated j times,
  u^(j+2) = [ (I - D)^-1 D N_j + D u^(j) ] / beta, N_j = alpha beta (u^2)^(j) + (beta - 1) u^(j), D = Delta_h.
  D has the central stencil of order p inside and one-sided rows at the edges (`GetFinDiffMatZeroBnd`).
  As in the MATLAB loop, u gets the terms up to tau^min(p+1, 6) and u_t up to tau^p.
- **Conservative, O(tau^2 + h^2)** (`BEEngineEnergySaveZeroBnd`): implicit three-level scheme, 3-point D,

      beta (I - D)(v+ - 2v + v-)/tau^2 = D [ v - D v + (beta - 1)(v+ + v-)/2 + alpha beta (v+^2 + v+ v- + v-^2)/3 ],

  Picard iteration for v+ (one fast solve per iteration). Second layer: u0 + tau u_t0 + tau^2 u_tt/2.

(I - D)^-1 is applied through the eigenvectors of the 1D difference matrices in x and y (four dense matrix
products per solve). `BEEngineTaylorZeroBnd` does the same; `BEEngine` diagonalises in x and solves banded
systems in y. The eigenvalues of the one-sided matrices of order 4 and 6 are real (checked up to n = 601).

## Initial conditions (`--ic`)
- `bestfit` (default): Christov's best-fit formula for the soliton moving along y, with the grid and
  parameters of `BestFitIC.m` (x in [-30, 30], y in [-27, 27], h = 0.1, beta1 = 3, c = 0.45, alpha = -1,
  order 2). The two long expressions were translated from the `.m` files by a script, not by hand.
  It is an approximation: the wave is not steady (see the numbers below).
  **u_t.** `dudt2d_mat3_vc_v2.m` is -c sqrt(beta) du/dy (checked), the velocity of the wave in the equation
  without beta at u_tt. In the present equation the wave has speed c, so the driver divides the formula by
  sqrt(beta). `WaveFactory('BestFitIC')` passes it unchanged to the present engines; `--raw-ut` does the
  same, and then the solution blows up at t = 4 (all schemes; the wave is started sqrt(beta) times too fast).
  **The cos(2 theta) term.** In scaled coordinates (R^2 = beta1 (x^2 + y^2)) the c^2 correction W of the
  soliton obeys Delta[W - Delta W - 2 F W] = (1 - beta1) F_yy + beta1 (I - Delta) F_yy, so its radial and
  its cos(2 theta) part are both (1 - beta1) (.)_a + beta1 (.)_b. `u_ex2d_mat_vc.m` has two functions in
  the radial part but the same H twice in the angular one, which then does not depend on beta1. Solving the
  radial equations: the H of the formula is H_b (to 0.11), and D = H_b - H_a (maximum 0.378 at R = 1.71,
  decaying like exp(-R)) is missing. `ic_2d.angular_correction` adds c^2 (beta1 - 1) D(R) cos(2 theta), with
  D = R^2 a (1 + b R^2) / cosh(R) / (1 + c R^2)^q fitted to 5e-4, and its derivative to u_t. Nothing changes
  for beta1 = 1. max|formula - Newton soliton| for beta = 3 (h = 0.2, order 4), MATLAB formula -> corrected:
  0.044 -> 0.040 (c = 0.1), 0.086 -> 0.037 (c = 0.3), 0.30 -> 0.18 (c = 0.45); what is left at c = 0.45 is
  the c^4 term (beta c^2 = 0.61). `--raw-u` (`angular_fix=False`) gives the MATLAB formula as it is; the
  `.m` files are not changed.
  **The two formulas lie on opposite sides of the soliton.** The soliton of beta = 3, c = 0.45 is unstable:
  a perturbation of one sign disperses it, of the other sign makes it blow up. With the defaults the MATLAB
  formula decays (max|u| 2.157 -> 1.49 at t = 10) and the corrected one blows up at t = 6.45 (Taylor order 4,
  the same for h = 0.2 and 0.1 and tau = 0.1 and 0.05; the conservative scheme stops at t = 5.8). Soliton
  + s (formula - soliton), s = +-0.25: MATLAB formula decays for s > 0 and grows for s < 0 (7.3 at t = 12),
  the corrected one blows up for s > 0 (t = 10.8) and decays for s < 0.
- `newton`: the steady soliton computed by `soliton_newton.py` on the same grid, with differences of the
  order of the scheme; u_t = -c dU/dy. See the next section.
- `mat`: workspace of the elliptic solver (`bigU`, `x`, `y`, `h`, `c`, `al`, `bt1`, `bt2`, `derivative`);
  u_t = -c du/dy with `GetFinDiffMat1DerZeroBnd`. The only such file in the repository is
  `BEEliptic/Boussinesq2D/who_10_bt3_c045_h04_ord8.mat` (51 x 51, h = 0.4, order 8: needs `--order`).
  Not ported from `WaveFactory`: the two-wave options (`twoWaves`, `CloneWave`) and mu, theta, which only the
  engines with the asymptotic boundary use.
- `--two-waves SHIFT` (bestfit, newton; in place of `twoWaves`): the sum of two equal solitons at y = -+SHIFT
  moving towards each other, u = S(y + SHIFT) + S(y - SHIFT), u_t = S_t(y + SHIFT) - S_t(y - SHIFT), cut from
  one soliton computed on a y grid longer by SHIFT at each end; head-on collision at y = 0 at t = SHIFT / c.
  Measured (newton, c = 0.45, beta = 3, SHIFT = 6, x_end = 12, y_end = 16, h = 0.25, order 4): peaks 2.088 at
  y = -+6 at t = 0, one peak 6.51 at y = 0 at t = 13.25 (predicted collision 13.33). After the collision the
  Taylor run blows up (t = 14.9; 14.4 at h = 0.125, also with tau = h/4), while the conservative scheme at
  h = 0.25 reaches t = 26 with max|u| decayed to 0.45. A single soliton on the same grid also decays (2.07 ->
  0.56 by t = 26), so a long approach (large SHIFT, or c = 0.55 with SHIFT = 8) leaves nothing to collide.

## The single soliton by Newton's method (`soliton_newton.py`, `run_soliton.py`)
u = U(x, y - c t) turns the equation into

    Delta [ beta U - Delta U + alpha beta U^2 ] - beta c^2 (I - Delta) U_yy = 0,

elliptic for beta c^2 < 1 (c < 0.577 for beta = 3). `sol_ch_v8.m` solves the same equation, written as
a system for U and P, by simple iteration; here it is one Newton iteration with an exact sparse Jacobian
(5 iterations, 2 s for the 121 x 121 quarter grid).

- **Domain**: the quarter x in [0, x_end], y in [0, y_end]; U is even in x and y (mirror at 0), which
  also removes the translations. Central differences of order 2, 4 or 6 for d2 and d4, applied directly.
- **Far field**: U ~ mu F, F = ((1 - c^2) x^2 - y^2)/((1 - c^2) x^2 + y^2)^2, a 1/r^2 tail that changes sign
  (`GetApproximationForBoundary.m`). `boundary="asymptotic"` (default) puts U = mu F on the outer rows, with
  mu an unknown of the Newton system, fitted by least squares to U on the ring next to them
  (`FindBoundaryConstants.m`). `boundary="zero"` puts U = 0 there.
- **Initial guess**: the best-fit formula. U = 0 is also a solution, so the guess matters. Close to
  beta c^2 = 1 the formula is poor and Newton fails (c = 0.55 for beta = 3, c = 0.9 for beta = 1);
  `solve_soliton` then continues in c from 0.5/sqrt(beta).

Measured (beta = 3, c = 0.45, alpha = -1, order 4):
- U(0, 0) = 2.16637, 2.08213, 2.07705 for h = 0.4, 0.2, 0.1 (L = 16): difference ratio 16.6, fourth order;
  the limit is about 2.0767. The best-fit formula has 2.157 and differs from the soliton by up to 0.18
  (0.30 without the angular correction).
- Box size (h = 0.2, differences on [0, 12]^2 from L = 48): 1.4e-5, 2.4e-6, 6.2e-7 for L = 16, 24, 32 with
  the asymptotic boundary; 7.0e-4, 1.9e-4, 7.8e-5 with the zero boundary.
- mu = 0.20442, 0.20422, 0.20415, 0.20410 for L = 16, 24, 32, 48. The MATLAB workspace
  `who_10_bt3_c045_h04_ord8.mat` has c1 = 0.20422, c2 = 0.20410. Its solution (h = 0.4, order 8, peak 2.104)
  is 0.022 from the Newton soliton of h = 0.2; with h = 0.4 Newton gives the peak 2.166 (order 4) and 2.128
  (order 6), so that difference is the coarse grid of the file.
- **Time stepping** (Taylor order 4, tau = h/2, box [-24, 24]^2): max|u(t) - U(y - c t)| at t = 4 is 1.4e-2
  for h = 0.2 and 8.8e-4 for h = 0.1 (ratio 16); with the best-fit formula (MATLAB, `--raw-u`) 0.58 for both. At t = 8:
  9.5e-2 and 6.1e-3, seven times the value at t = 4. I did not check whether this growth is the
  instability of the soliton or the zero boundary of the time-stepping schemes.
- Other speeds (h = 0.2): peak 2.394, 2.344, 2.275, 1.979, 1.870 and mu 0, 0.062, 0.126, 0.197, 0.134 for
  c = 0, 0.2, 0.3, 0.5, 0.55. Near the limit the wave gets narrow in y (1.62 against 1.87 for the peak at
  c = 0.55 with h = 0.4 and 0.2), so h must be smaller there. beta = 1, c = 0.9: peak 0.672.

- Newton can converge to another solution: for beta = 1, c = 0.9 on a stretched x grid with hy = 0.5 it
  went from the best-fit formula to a small one (peak 0.066, not 0.677) with ||G|| = 4e-15. `solve_soliton`
  takes a result only if its peak is the maximum and within a factor 2 of the peak it started from, and
  continues in c otherwise. `SolitonNewtonSolver.solve` alone has no such check.

Not done: the theta scaling of `sol_ch_v8.m` is not needed (Newton does not drift to U = 0); mu is not
forced to be >= 0 as in `FindBoundaryConstants.m`.

## Two waves by Newton's method in p, q (`pq_solver_2d.py`, `run_pq_2d.py`)
With p = y - c t, q = y + c t and u = U(x, p, q): d/dy = Dp + Dq, d/dt = c (Dq - Dp), and

    G(U) = (X2 + Y2)[beta U - (X2 + Y2) U + alpha beta U^2] - beta c^2 (I - X2 - Y2) T2 U = 0,
    X2 = d2/dx2,  Y2 = (Dp + Dq)^2,  T2 = (Dq - Dp)^2.

The wave moving up depends on (x, p), the one moving down on (x, q). The unknown is a function of three
variables on x in [0, x_end], p, q in [-L, L]: the whole collision, t from -L/c to L/c, with no time
stepping. Central differences of order 2 or 4, steps hx in x and h in p and q, exact sparse Jacobian,
SuperLU. U is even in x and in y (`symmetry='y'`: U(x, p, q) = U(x, -q, -p)).

    py -3.14 run_pq_2d.py --check 12        # beta = 1, c = 0.9, 20 x 65 x 65 nodes, 2 minutes

**Which collisions exist.** Time stepping two Newton solitons towards each other:
- beta = 3, c = 0.45 (the default of `run_be2d.py`) and beta = 1, c = 0.5: the solution blows up at the
  collision (t = 14.5 for waves 12 apart, the same for h = 0.2 and 0.1). There is nothing for Newton to find.
- beta = 3, c = 0.55: no blow-up, but the single soliton itself decays (peak 1.81 -> 0.58 by t = 24).
- beta = 1, c = 0.9 and 0.95 (peak 0.67 and 0.35): the single soliton keeps its shape to t = 24 and the
  waves pass through each other. All numbers below are for beta = 1, c = 0.9, alpha = -1, order 4,
  L = 12 and, unless the stretched grid is named, x_end = 16, hx = 1. This wave is narrow in y (half height at |y| = 1) and wide in x (|x| = 4.5).

**The collision is not elastic.** Time stepping from solitons 24 apart (h = 0.25): before the collision
the solution is the two solitons to 0.002-0.02; at t = 0 the peak is 1.50 (the sum has 1.34); after it the
waves are higher (0.704 against 0.671) and slower (they lag by 0.31 at t = 3.3 and 0.51 at t = 13.3), and
the best shifted pair of the incoming solitons is still 0.09-0.11 away. In 1D this effect was 1e-5.

**`boundary='causal'` (default).** The two solitons B = S(x, p) + S(x, q) are prescribed on the past sides
q = -L and p = +L (and on x = x_end), `order/2 + 1` rows deep; the future sides q = L and p = -L are
free. The stencils there reach beyond the box: U(x, p, L + d) = U(x, p, L) + S(x, L + d) - S(x, L), i.e.
the wave that leaves through the side does not change along the normal and the other one has its
soliton tail. Newton from B converges quadratically in 4 iterations (||G|| = 2.7, 0.57, 0.045, 1e-4, 5e-10).

| h | nodes | unknowns | one solve | all |
|---|---|---|---|---|
| 0.5 (L = 9) | 17 x 37 x 37 | 8 330 | 1.8 s | 8 s |
| 0.375 | 17 x 65 x 65 | 27 342 | 20 s | 82 s |
| 0.3 | 17 x 81 x 81 | 43 134 | 65 s | 264 s |
| 0.25 | 17 x 97 x 97 | 62 510 | 110 s | 441 s |

Check (`--check`, `compare_ts_pq_2d.py`): the layer of U at t = -5 and c (Dq - Dp) U there start the
Taylor scheme (order 4, step h in x and y, a box 8 bigger on every side); max|u_ts - u_pq| on the layers:

| h | t <= 2.5 | t = 5 | size of the interaction max|u - B| |
|---|---|---|---|
| 0.5 (L = 9, from t = -4.4) | 0.052 | 0.046 | 0.47 |
| 0.375 | 0.024 | 0.021 | 0.47 |
| 0.3 | 0.0043 | 0.019 | 0.47 |
| 0.25 | 0.0039 | 0.021 | 0.48 |

At the collision (h = 0.25) the peak is 1.5065 against 1.5054. The 0.02 at t >= 4, which does not fall
with h, sits at |x| = 15.4: the pq box holds B at x = 16, where the soliton is still 5 % of its peak and
the outgoing waves are no longer B; the time stepping has its sides at 24.

**Stretched x grid** (`soliton_newton.stretched_grid`, `even_matrix_nodes`; the default of `run_pq_2d.py`:
`--x-end 40 --x-uniform 8 --x-ratio 1.2`). The x step is 1 up to x = 8 and then grows by 1.2 per node:
20 nodes reach x = 46.6, where the soliton is 0.6 % of its peak (17 uniform nodes reach 16). The
differences are Fornberg weights on the actual nodes, with as many nodes per stencil as on the uniform
grid (on a uniform grid they are the same matrices). The single soliton on it is within 3e-4 of the one
on 48 uniform nodes (hy = 0.375). The pq check, same columns:

| h | unknowns | all | t <= 2.5 | t = 5 |
|---|---|---|---|---|
| 0.375 | 33 201 | about 2 minutes | 0.023 | 0.020 |
| 0.3 | 52 377 | 369 s | 0.0055 | 0.0057 |

So the x side was the cause: at h = 0.3 the difference at t = 4 and 5 fell from 0.018-0.019 to 0.0056-0.0057
(what is left is again largest at the x side, now at x = 46). At h = 0.375 the step of p and q dominates
and nothing changes; a uniform box to x = 24 gave the same 0.020 there. h = 0.25 on this grid was not
run (about 77 000 unknowns).

**`boundary='soliton'`.** B on all sides, with an optional phase shift `delta`, and `symmetry='xt'`
(also even in t). Newton from B does not converge; `continuation` switches the interaction on
(G - (1 - e) 2 alpha beta (X2 + Y2)(S1 S2), e from 0 to 1; B is the exact solution at e = 0). It reached
e = 1 for h = 0.25 (29 624 unknowns, 20 minutes) and stopped at e = 0.43 for h = 0.375. The converged
solution is not the collision: it is 0.14-0.29 from time stepping and 0.14 from B even before the waves
meet. The reason is above: the outgoing waves are not the incoming solitons, so no solution that is even
in t has B on the future sides. Kept for the record; for beta = 3, c = 0.45 it stops at e = 0.21.

**Limits.** The sparse direct solve: 62 510 unknowns took 110 s per solve on a machine with 7 GB free;
an ILU-GMRES trial needed a nearly full factorisation to converge. Waves
that leave through a future side with another speed than c, and radiation, are partly reflected by the
ghost rule; within t <= 5 on L = 12 this was not visible. Only two equal waves, head-on.

## Checks
- **Against MATLAB.** `../OOPDesign/Hyper_15_bt3_c042_h050_O(h^2).mat` is a run of
  `BEEngineEnergySaveZeroBnd` saved in 2015 (601 x 601, h = 0.05, tau = 0.025, t = 15, beta = 3, c = 0.42),
  and its initial condition is inside the saved objects. From it, with `beta_at_utt=False`, the conservative
  scheme gives the saved solution at t = 15 to 1.1e-11 (max|u| = 0.397), max|u| at all 600 steps to 5e-12,
  and the energy 21.1058434306 (MATLAB: 21.1058434306). The test suite repeats the first 20 steps.
  There is no saved run of the present equation or of the Taylor engine in the repository.
  From the same data Taylor order 4 (tau = 0.025) is 0.041 from that solution at t = 15 and Taylor order 2
  (tau = 0.005) 0.048; I did not separate how much of this is the time error of the conservative scheme.
- u_tt and u_ttt of the Taylor scheme satisfy the discrete equation written with Kronecker matrices
  (no fast solver), orders 2, 4, 6, both forms of the equation.
- alpha = 0: an eigenvector of Delta_h oscillates with omega^2 = (beta lam + lam^2)/(beta (1 + lam));
  Taylor order 6 reproduces it to 2e-9, the conservative scheme with ratio 4.0 in tau.
- Taylor in tau: difference ratios 4, 16, 64 for orders 2, 4, 6.
- Conservative scheme: energy constant to 1e-13 (relative); it agrees with Taylor order 2 (same Delta_h)
  with ratio 4 in tau.
- Defaults with `--raw-u` (MATLAB best fit, 601 x 541, h = 0.1, tau = 0.05, t = 10; the corrected formula
  blows up at t = 6.45, see above): max|u| goes from 2.157 to 1.589 (Taylor
  order 2), 1.551 (conservative), 1.489 (Taylor order 4 and 6); the two order-2 schemes differ by 0.098.
  Conservative energy 21.8674545, change 4e-13; Taylor energy changes by 2e-3 (relative). Run time 28 s,
  56 s (conservative, 6 Picard iterations per step), 48 s, 71 s.

## Stability of the Taylor step
For a linear mode with frequency omega and z = tau omega one step multiplies the amplitude by
- p = 2: sqrt(1 + z^4/12), above 1 for every tau;
- p = 4: at most 1 for z <= 2.65;
- p = 6: 1 + 1.5e-4 at z = 1, 1 + 2e-3 at z = 1.41, above 1 for every tau.

The fastest grid mode has omega about 2.8/(h sqrt(beta)) (order 2; 3.3 and 3.5 for orders 4 and 6), so
tau = h/2 gives z = 0.82 for beta = 3: order 2 then grows by 1.8 % per step, 40 times over the 200 steps of
the default run, which stays harmless there. With the 2015 equation (no beta, z = 1.41) order 2 at
tau = h/2 diverged at t = 3.2 on the 601 x 601 grid. The solver warns before it starts when this growth over
the run exceeds 1000. The MATLAB engine has the same property: it is the same series.

## Differences from the MATLAB code
- **Energy of the conservative scheme.** The scheme conserves
  E = h^2 sum[ beta((-D)^-1 vt + vt) vt + (beta - 1)(v^2 + v+^2)/2 + (v+ - D v+) v + alpha beta (v^3 + v+^3)/3 ],
  vt = (v+ - v)/tau. This is `BEEngine.GetEnergy` as it was in 2015. The present `GetEnergy` has
  beta (v+, v) in place of (beta - 1)(|v|^2 + |v+|^2)/2 + (v+, v), i.e. it is E - (beta - 1) tau^2 h^2 sum(vt^2)/2
  and for beta != 1 is not constant to round-off. `energy()` returns E, `energy_matlab()` the present formula.
- (I - D)^-1 D N is computed as (I - D)^-1 N - N for every beta (MATLAB: for beta = 1 only; the same up to
  round-off).
- The first Taylor step is like all the others (`BEEngineTaylor.BESolver` drops the tau^3 term of u in the
  first step for order 2 and keeps the tau^6 term for order 4, where it is zero).
- max|u|, energy and mass are recorded for the new layer at every step (MATLAB: the mass of the previous
  layer). The conservative energy is the plain h^2 sum, the Taylor energy and the mass use the quadrature
  of the order (trapezoid, Simpson, Boole). Simpson and Boole need a number of intervals divisible by 2
  and 4; MATLAB stops otherwise, here the trapezoid rule is used with a warning.
- Picard iteration: stops at relative change 1e-13, at most 25 iterations (then an error). MATLAB has
  1e-15 compared with a vector of column maxima.
- `BEDomainUtils.YDerivative` computes the interior only if one boundary value of its argument is not
  exactly 0; here the Laplacian is always computed.
- `GetFinDiffMat1DerZeroBnd` (u_t of the `mat` initial condition) is ported as it is: for orders 4 and 6
  its one-sided rows at the far end have the signs of the near end. It touches 2 edge rows, where u ~ 0.
- The loop makes round(t_end/tau) steps (MATLAB shortens the last step to hit t_end). It also stops when
  max|u| exceeds 1e6 (MATLAB: on NaN only).

## Not ported
The other engines (`BEEngineTaylor` with the asymptotic boundary function, `TaylorSoftBnd`, `TaylorLyche`,
`TaylorShrink`, `EnergySaveSoftBnd`, `Alternating`), the comparison and picture scripts, the movie.
