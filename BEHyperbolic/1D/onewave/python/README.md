# onewave solvers in Python (port of part of `../TEST_BE1D.m`)

Taylor v2 and the conservative scheme integrate, with u = 0 just outside [start_x, end_x],

    (I - d2/dx2) u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2.

Vesi integrates the equation without u_xxtt and without beta (the "good" Boussinesq equation),

    u_tt = u_xx - u_xxxx + alpha (u^2)_xx,

and Taylor v3 the same equation with beta, u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ]. For beta = 1
(the defaults) the two-soliton of `IC_2Waves.m` solves it exactly.

| file | contents |
|---|---|
| `base.py` | `BE1DResult`; abstract `BE1DSolver` with the common time loop (`run`: steps, saving every estep-th layer with mass and energy, divergence check, progress, timing); `TaylorSolver` (one-step Taylor series, state u, u_t) and `ThreeLevelSolver` (implicit, state u^{n-1}, u^n) |
| `taylor_v2.py` | `TaylorV2Solver`, `taylor_v2(...)`: port of `BE1D_tv2.m` + `calc_der.m` (`FullBPEDerivatives`) |
| `conservative_v3.py` | `ConservativeV3Solver`, `conservative_v3(...)`: port of `BE1D_v3.m` + `SIT_v3.m`; energy of `LE.m` + `NLE.m` |
| `vesi.py` | `VesiSolver`, `vesi(...)`: port of `BE1D_vesi.m` + `SIT_v4_vesi.m` + `vesi_create_matrix.m` (`vesi_matrix`) |
| `taylor_v3.py` | `TaylorV3Solver`, `taylor_v3(...)`, `taylor_v3_tau_max`: port of `BE1D_tv3.m` + `calc_der_sub.m` |
| `utils.py` | `grid`, `default_estep`, matrices `delta2` (`deltah.m`), `delta4` (`deltaOh4.m`), `delta2_zero_ends` (`vesi_deltah.m`), `factorize` (sparse LU, replaces `pentsolv`, `diag3solv`, `BMM`), `picard` (the iteration of the `SIT_*.m` files) |
| `ic_2waves.py` | `two_waves`: port of `IC_2Waves.m` (`GetInitialCondition2w`), the two-soliton u = 2 (log F)_xx and u_t; `single_wave`: port of `u_ex.m` + `dudt_ex.m`, the soliton of the full BPE; `single_wave_good`: the soliton of the equation without u_xxtt (new, not in MATLAB) |
| `ic_newton.py` | `NewtonTwoWave`: initial condition from a Newton two-wave solution of `../../twowaves/python/run_pq.py --save` (new, not in MATLAB) |
| `xt_slides_1d.py` | slide show of a run: u(x) at one saved time, stepped with back/forward buttons and a step field; for two equal BPE waves also u minus two fitted solitons (the radiation). `run_test_be1d.py` opens it as a second window, `python xt_slides_1d.py FILE` opens a `--save` file; `--save-every N` sets which layers are kept |
| `run_test_be1d.py` | driver, counterpart of `TEST_BE1D.m`, same defaults (`--help`) |
| `test_schemes.py` | self-checks (`py -3.14 -m pytest test_schemes.py`) |

    py -3.14 run_test_be1d.py                          # Taylor v2
    py -3.14 run_test_be1d.py --scheme conservative    # conservative scheme
    py -3.14 run_test_be1d.py --scheme vesi                    # Vesi
    py -3.14 run_test_be1d.py --scheme taylor3                 # Taylor v3, hOrder 4, tauOrder 4 (as TEST_BE1D.m)
    py -3.14 run_test_be1d.py --scheme taylor conservative vesi taylor3 --no-plot

## Code structure
Each scheme is a class in its own file, derived from `BE1DSolver` (`base.py`) through `TaylorSolver`
(Taylor v2, Taylor v3: they supply `derivatives(u, u_t)`) or `ThreeLevelSolver` (conservative v3, Vesi:
they supply `next_layer()`, and `energy()`). The time loop, saving, mass, divergence check and output are
in `BE1DSolver.run`. Each file also has a function with the MATLAB-like argument list (`taylor_v2`,
`conservative_v3`, `vesi`, `taylor_v3`), which builds the solver and runs it:

    from taylor_v3 import TaylorV3Solver
    res = TaylorV3Solver(-60, 60, 0.4, 0.01, 10.0, alpha=-3.0).run(u0, ut0)     # same as taylor_v3(...)

A new scheme subclasses `TaylorSolver` or `ThreeLevelSolver` (or `BE1DSolver` for another kind) and
implements those methods. Layer k is at t_start + k tau; every scheme stops when max|u| > 50.

## Initial conditions (`--ic`)
`TEST_BE1D.m` switches with `ic_new`:
- `--ic two-good` (ic_new = true, the default; the old name `two` still works): two waves of the good
  Boussinesq equation, the two-soliton of `IC_2Waves.m`. Exact for the equation WITHOUT u_xxtt: use it to
  measure the error of Vesi and Taylor v3. With Taylor v2 or the conservative scheme (full BPE) the waves are
  not solitons of the equation solved, so they change shape and shed waves from the start.
- `--ic two-bpe` (not in the MATLAB code): two waves of the full BPE, the sum of two equal solitons u_ex that
  move towards each other from x = -+shift with speed c sqrt(beta) (`--c`, default 0.953939; `--shift`, default
  30; `two_waves_bpe`). Use it with Taylor v2 and the conservative scheme. Exact while the waves are apart (at
  t = 20, h = 0.1, tau = 0.01: Taylor v2 is 8.5e-7 from it, the conservative scheme 2.2e-4); they meet at
  t = shift/speed = 31.4, and afterwards the difference from the formula is the phase shift and the radiation.

      python run_test_be1d.py --ic two-bpe --scheme taylor conservative --start-x -100 --end-x 100 --h 0.1 --t-end 60

- `--ic single` (ic_new = false): u_ex(x + shift, t), c = 3, shift = 30 (`--c`, `--shift`), the soliton
  3 (c^2 - 1)/(2 alpha) sech^2(s (x - c sqrt(beta) t)/2), s = sqrt(beta1 (c^2-1)/(beta1 c^2 - beta2)).
  Exact for the full BPE (I - d2/dx2) u_tt = d2/dx2 [beta u - u_xx + alpha beta u^2] (residual checked for
  several alpha, beta1, beta2): use it to measure the error of Taylor v2 and the conservative scheme.
  At the defaults the amplitude is -4 and the wave moves from x = -30 to x = 0 by t = 10.
- `--ic good` (not in the MATLAB code): the soliton of the equation without u_xxtt,
  u_tt = d2/dx2 [beta u - u_xx + alpha beta u^2]:
  3 (c^2 - beta)/(2 alpha beta) sech^2(sqrt(beta - c^2) (x + shift - c t)/2), with c^2 < beta (subsonic);
  defaults c = 0.8, shift = 30 (amplitude 0.18 for alpha = -3, beta = 1). Exact for Taylor v3, and for Vesi
  when beta = 1. For beta = 1, c = sqrt(1 - k^2) it is the one-wave limit of the IC_2Waves two-soliton,
  (k^2/2) sech^2(k (x - c t)/2). MATLAB has no single wave for this equation: `u_ex` (full BPE) and
  `vesi_GetInitialCondition.m` (a symmetric two-wave, k and -k) do not fit.
- `--ic newton --newton-file FILE` (not in the MATLAB code): a Newton two-wave solution, the `.npz` written by
  `../../twowaves/python/run_pq.py --save FILE`. It holds U(p, q), p = x - v t, q = x + v t, a solution of
  bt U_tt - bt U_xx - btExt bt U_xxtt + U_xxxx - theta al bt (U^2)_xx = 0. The solvers here have coefficient 1
  at u_xxtt, so x and t are rescaled, with u(X, T) = U(x, t):
  - btExt > 0: x = sqrt(btExt) X, t = t0 + btExt sqrt(bt) T, beta = btExt bt, alpha = theta al: the full BPE
    (Taylor v2, conservative);
  - btExt = 0: x = X/sqrt(bt), t = t0 + T/sqrt(bt), beta = 1, alpha = theta al: the equation without u_xxtt
    (Taylor v3, Vesi).

  alpha, beta1, beta2 are taken from the file (`--alpha`, `--beta1`, `--beta2` are ignored). `--t0` is the
  Newton time of the initial condition (default -L/(2v): the waves at x = -+L/2, moving towards each other).
  `--start-x`, `--end-x`, `--h`, `--tau`, `--t-end` are in X and T; without them the x interval is twice the
  Newton square and the run ends at the mirror time t = -t0 after the collision. Outside the square
  (wider x, or times beyond +-L/v) the solution is continued by the two single BPE solitons that the Newton
  problem has on its sides, shifted by the file's delta. At the end the scheme is compared with the Newton
  solution at the same time: neither is exact, the difference checks both.

      python ../../twowaves/python/run_pq.py --bt-ext 0.1 --continuation --consistent-phase --save bt010.npz
      python run_test_be1d.py --ic newton --newton-file bt010.npz --scheme taylor conservative

  Measured, max difference from the Newton solution at the mirror time (max|u| = 0.045 there; Newton with
  L = 40, h = 0.4; schemes with h = 0.4, tau = 0.01 in X, T): btExt = 0: Taylor v3 5.6e-6, Vesi 1.8e-4;
  btExt = 0.1: Taylor v2 9.4e-5; btExt = 0.2: Taylor v2 1.5e-4, conservative 1.5e-4.
  The mass h*sum(v) is not constant with this initial condition (it changes by 3e-4 at btExt = 0, 1e-2 to
  2e-2 at 0.1 and 0.2, linearly in t): h*sum(u_t) of the Newton solution is not exactly 0 (8e-6 at btExt = 0,
  where it is 0 for the exact two-soliton on the same grid).

The driver marks, for each scheme, whether the comparison at t_end is with an exact solution of its equation.

## The schemes
- **Taylor v2, O(tau^4 + h^4)** (`BE1D_tv2`): explicit; u_tt .. u_ttttt from the equation and its time
  derivatives, Taylor series of order 4 for u and u_t; 5-point second difference.
- **Conservative, O(tau^2 + h^2)** (`BE1D_v3`): implicit three-level scheme; linear terms weighted with
  sigma (sigma v^{n+1} + (1 - 2 sigma) v^n + sigma v^{n-1}); nonlinear term
  [G(v^{n+1}) - G(v^{n-1})] / (v^{n+1} - v^{n-1}), G(v) = alpha beta v^3/3 + (beta-1) v^2/2; Picard iteration.
  It conserves a discrete energy exactly. Of the first five schemes in `TEST_BE1D.m`, v3 and v4 have this
  conservative nonlinear term (v10, v11, vnum1 do not); `BE1D_v4` computes the same scheme as v3 with a
  rearranged right-hand side, so only v3 is ported. The second time layer is one Taylor step, as in MATLAB.

- **Vesi, O(tau^2 + h^2)** (`BE1D_vesi`): implicit three-level scheme for the equation without u_xxtt,
  (U - 2u1 + u0)/tau^2 = (D - D^2)(sigma U + (1 - 2 sigma) u1 + sigma u0) + alpha D (u0^2 + u0 U + U^2)/3,
  Picard iteration (or, with `--no-picard`, alpha D u1^2 and no iteration). The matrix of the left side is
  pentadiagonal with the same diagonal in every row (`vesi_create_matrix.m`); the right-side differences are
  zero in the first and last rows (`vesi_deltah.m`). Started from two exact layers, t = 0 and t = tau.

- **Taylor v3, O(tau^4 + h^4)** (`BE1D_tv3`): as Taylor v2, but for the equation without u_xxtt, so the
  time derivatives need no solve: u_t^(m+2) = D[beta u^(m) - D u^(m) + alpha beta (u^2)^(m)]. `--h-order 2|4`
  (3-point, or 5-point with zero ghost values, corner -30/12) and `--tau-order 2|4` as hOrder/tauOrder.
  This is the scheme `TEST_BE1D.m` currently runs (hOrder = tauOrder = 4).
  **Explicit, so tau must scale like h^2**: the fastest grid mode has omega ~ 16/(3 h^2) (5-point), and the
  order-4 Taylor step is stable for tau omega <= 2 sqrt(2), i.e. **tau <= 0.53 h^2** (0.71 h^2 with
  `--h-order 2`; measured: stable at 0.53 h^2, diverges at 0.56 h^2). The default tau = 0.01 is fine for
  h = 0.4 (limit 0.085) but not for h = 0.1 (limit 0.0053): use e.g. `--h 0.1 --tau 0.005`. `taylor_v3`
  warns before it starts when tau is above the limit (`taylor_v3_tau_max`). The MATLAB `BE1D_tv3` has the
  same limit. Taylor v2 is far less restricted (its (I - d2/dx2)^-1 bounds omega by about 2.3/h).

## Checks (defaults: x in [-60, 60], h = 0.4, tau = 0.01, t = 10, alpha = -3, beta = 1, sigma = 0.75)
- Taylor v2: 4th order in tau (difference ratio 15.9 for tau = 0.04/0.02/0.01) and in h (15.7 for
  h = 0.4/0.2/0.1).
- Conservative: 2nd order (ratio 4.0 for h = 0.4/0.2/0.1, tau = h/40); energy constant to 2e-13 (relative)
  over t = 10; 2-4 Picard iterations per step.
- The two schemes agree to 8e-4 at the defaults and to 2.3e-5 at h = 0.1.
- Mass h*sum(v) changes by 4e-7 (both schemes; u is not exactly 0 at the ends of the domain).
- Vesi against the exact two-soliton at t = 10: max error 6.1e-4, 1.51e-4, 3.78e-5 for (h, tau) = (0.4, 0.01),
  (0.2, 0.005), (0.1, 0.0025): ratio 4.0, second order. Energy constant to 2e-9 (relative), not to round-off:
  the left-side matrix and the right-side differences treat the two end nodes differently (ported as in MATLAB).
  Mass changes by 4e-8; 3-4 Picard iterations per step.

- Taylor v3 against the exact two-soliton at t = 10: max error 7.2e-6 at the defaults. In h (tau = 5e-4):
  7.16e-6, 4.54e-7, 3.89e-8 for h = 0.4, 0.2, 0.1 (ratios 15.8, 11.7; the last approaches the floor), and with
  `--h-order 2` 6.08e-4, 1.51e-4, 3.77e-5 (ratio 4.0, the same as Vesi). In tau: ratio 16.2.

## Taylor v3: the derivatives in `calc_der_sub.m`
`calc_der_sub.m` computes u_ttt, u_tttt, u_ttttt with the linear part `beta*vz - D*vz` of u itself instead of
u_t, u_tt, u_ttt (copied from the u_tt line), and adds `(beta-1)*d3vz` to u_ttttt. The tau^3 term of the
Taylor series is then wrong and the method is only first order in tau (difference ratio 2.0 for tau = 0.004,
0.002, 0.001). At the defaults of `TEST_BE1D.m` (h = 0.4, tau = 0.01) it diverges at t = 9.52, before t = 10.
`taylor_v3` uses the exact derivatives by default; `derivatives="matlab"` (`--matlab-derivatives`)
reproduces the MATLAB formulas. (Not checked against MATLAB itself: if the MATLAB run reaches t = 10 at
the defaults, the port of these formulas differs somewhere.)

- With `--ic single` (single soliton, t = 10, tau = 0.0025 for Taylor v2, tau = h/40 for the conservative
  scheme), max error against u_ex for h = 0.4, 0.2, 0.1: Taylor v2 1.92e-3, 1.23e-4, 7.72e-6 (ratios 15.6,
  15.9); conservative 8.58e-2, 2.16e-2, 5.41e-3 (ratios 4.0, 4.0). Amplitude 4. Mass constant to 1e-10 and
  6e-9; energy of the conservative scheme to 5e-14 (relative).

- With `--ic good` (c = 0.8, t = 10), max error for h = 0.4, 0.2, 0.1: Taylor v3 (tau = 5e-4) 1.98e-5, 1.25e-6,
  7.9e-8 (ratio 15.8); Vesi (tau = h/40) 1.38e-3, 3.45e-4, 8.6e-5 (ratio 4.0). Vesi's mass changes by 1.5e-5
  at h = 0.4 (1.7e-6 at h = 0.1): a small wave of 3e-5 reaches x = -60, and Vesi's end rows do not conserve mass.

## The "exact solution" in TEST_BE1D.m
The two-soliton of `IC_2Waves.m` solves u_tt = (u - u_xx + alpha u^2)_xx, the equation WITHOUT u_xxtt
(the one integrated by `BE1D_tv3` and by Vesi; for these two the comparison is the true error): residual 4e-5 relative, the finite-difference error of the check.
In the equation of these two schemes its residual is as large as u_tt. So |u_ex - u_h| at t = 10 (0.027 in
max norm, against an amplitude of 0.125) measures the difference between the two equations, not the error
of the scheme. The driver prints it as TEST_BE1D.m does, with this note; for these two schemes use
`--ic single`.

## Differences from the MATLAB code
- Banded solvers (`pentsolv`, `diag3solv`, `BMM`) are replaced by sparse LU factorisations (computed once).
- `calc_der.m` builds u_ttttt with M(1,1) = sdh(3) + 1 instead of sdh11 in the first and last rows;
  here the same matrix is used for every derivative (affects only the two end nodes, where u ~ 0).
- `LE.m` uses v_t = (v^{n+1} - v^{n-1})/(2 tau) with v^n + v^{n+1}; the energy the scheme conserves uses
  v_t = (v^{n+1} - v^n)/tau, which `energy_v3` uses (and which is constant to round-off).
- The mass is recorded for the saved layer (MATLAB records the previous layer).
- `BE1D_vesi.m` makes M = (T - T0)/tau steps after the two starting layers, so its last layer is at T + tau
  while TEST_BE1D.m compares it with the exact solution at T (and the saved times are labelled j*tau for the
  layer at T0 + (j+1) tau). Here Vesi stops at T and the times are the true ones. At the defaults the
  layer at T is 6.1e-4 from the exact solution at T, the MATLAB layer (T + tau) 4.0e-4: the scheme lags
  slightly in phase and the extra step happens to offset part of it, so errors printed by the MATLAB
  code are not directly comparable with these.
- All schemes save layer k when k is a multiple of estep (`BE1D_vesi.m` saves when k - 1 is; this
  matters only for tau < 0.005, where estep > 1), and all stop when max|u| > 50 (in MATLAB only the
  Taylor schemes do).
- The Vesi energy in `BE1D_vesi.m` uses v_t = (v^{n+1} - v^{n-1})/(2 tau), like `LE.m`; `energy_vesi` uses
  (v^{n+1} - v^n)/tau.
- `BE1D_tv3.m` saves the layer at (k-1) tau under the time k tau, and its hOrder-4 mass formula weights the
  interior nodes with 3h (3 times the integral); here the times are the true ones and the mass is h*sum(v).
- Not ported: the other schemes (v10, v11, vnum1, v4, Taylor v1), the movie and the
  convergence figures at the end of `TEST_BE1D.m`, and the `.mat` save (use `--save file.npz`).

## Caveats for `--ic newton` (session of 2026-12-21; full text in `../../twowaves/chat_continuation_newton_ic_2026-12-21.txt`)
- **Units.** The run is in the rescaled X, T (x = sqrt(btExt) X, t = t0 + btExt sqrt(bt) T for btExt > 0).
  `--h`, `--tau`, `--start-x`, `--end-x`, `--t-end` are in X, T; only `--t0` is a Newton time. At btExt = 0.1 the
  default h = 0.4 is 0.126 in x and tau = 0.01 is 0.001 in t: finer than needed, 42,000 steps, 12 s.
- **Parameters come from the file.** `--alpha`, `--beta1`, `--beta2` are overwritten (alpha = theta al = +3 for
  the defaults, not the -3 of the other initial conditions; beta = btExt bt). Files written by `run_pq.py`
  before 2026-12-21 do not hold al, bt1, bt2, theta: its defaults are assumed, and this is printed.
- **Scheme and btExt must match.** btExt > 0: Taylor v2 or the conservative scheme. btExt = 0: Taylor v3 or
  Vesi. Other combinations run, and the output marks them "NOT a solution of this equation".
- **The difference at the end is not an error of the scheme.** Neither side is exact for btExt > 0. Measured:
  9.4e-5 (btExt = 0.1) and 1.5e-4 (0.2) of an amplitude 0.045, so 0.2-0.3 %. How much of it is a phase-shift
  error of the Newton solution and how much is radiation was not separated.
- **The mass drifts linearly** (3e-4 at btExt = 0, 1e-2 to 2e-2 at 0.1 and 0.2 over the run). At btExt = 0 this
  comes from the Newton solution: h*sum(u_t) is 8e-6 where the exact two-soliton on the same grid gives 0. It
  is not a fault of the schemes; with the other initial conditions the mass changes by 1e-7.
- **Outside the Newton square** (wider x, or |t| > L/v) the solution is two single solitons placed with the
  file's delta. At the default t0 = -L/(2v) the wave centres lie on the edge of the square, so half of each
  wave is this formula and half is the Newton solution. For files made with `--boundary mirror` or
  `asymptotic` delta is not fitted and the pieces need not join well.
- **The Newton solution itself has caveats** (resonances of its box, delta good to two digits, solutions
  reached by jumping over a stall): see the caveats in `../../twowaves/python/README.md`.
