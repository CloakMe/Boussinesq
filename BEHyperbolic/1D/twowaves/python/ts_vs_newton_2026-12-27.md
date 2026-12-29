# Two waves: pq Newton vs causal time stepping (2026-12-26/27)

## Goal

Compare the (p, q) Newton solution of the two-wave collision with direct time stepping
(`bpe_timestep.py`, Fourier pseudospectral + RK4). Check whether the time stepping makes sense for
two waves. Get Newton solutions for btExt in [0.2, 1.0], ideally up to 1.0, and compare both at the
same btExt.

Default parameters: k = 0.3 (`--c 0.2862`), v = 0.95393, bt = 1, al = 3, theta = 1. The soliton
amplitude is |A| = 0.045 for every btExt. The width parameter s grows from 0.15 at btExt = 0 to 0.5 at
btExt = 1, so the waves get sharper as btExt grows.

The script is `python/compare_ts_newton.py`, with modes `validate`, `phase`, `compare`, `newton` and
`residual`. Every number below comes from it or from its scratch predecessor.

## 1. Earlier steps in this dialogue

### Large box, L = 110

Command:

    run_pq.py --L 110 --h 0.4 --bt-ext 0.05 --continuation --cont-step 0.0125 --boundary soliton-asymptotic

- It reached btExt = 0.05, but took 772 s.
- The first steps of 0.0125 and 0.00625 failed. These steps had passed at L = 40: a larger box
  puts the resonances closer together in btExt.
- The far field carries a standing radiation of 2-9e-5 that does not decay with distance.
- That radiation comes from the time symmetry the pq solver imposes: a time-symmetric solution must
  hold incoming + outgoing radiation.

### Reproducing the saved L = 40 files

- A direct jump from btExt = 0 to 0.2 fails, and so does a jump from 0.2 to 0.5.
- `pq_bt020_re.npz` and `pq_bt050_re.npz` were saved from those failed runs: `run_pq.py` saves even
  when Newton fails.
- The chain below reproduces the three files exactly (`--boundary soliton`, the default: mirrored ghost values):

      run_pq.py --bt-ext 0.1 --consistent-phase --save pq_bt010.npz
      run_pq.py --start pq_bt010.npz --bt-ext 0.2 --consistent-phase --save pq_bt020.npz
      run_pq.py --start pq_bt020.npz --bt-ext 0.5 --continuation --consistent-phase --save pq_bt050.npz

- Along the third step δ went 0.519 → 0.397 → 0.421 → 0.446 → 0.437 → 0.436 → 0.417 → 0.336.
  That non-monotone path already suggested a resonance branch.

## 2. Tries to push Newton towards btExt = 1

| Try | Result |
|---|---|
| Continuation with `--consistent-phase`, from `pq_bt050.npz` to 1.0 (L = 40) | **Failed.** δ: 0.48, 0.66, 0.33, -0.12, -0.20, then -22.4 (max\|U\| = 0.17) at 0.6618; step below 1e-4 (382 s). |
| Newton started from the time-symmetrised causal solution, pure-soliton sides, btExt = 0.2 | **Worked.** Converged in 1-3 iterations for all 4 variants (mirror or asymptotic ghosts, δ fixed or consistent); within 1.6-2.4e-4 of time stepping. |
| Same, btExt = 0.5 | **Converged but wrong.** Mirror ghosts stall at L = 30, 40, 50 and converge at 60; asymptotic ghosts converge, but Newton moves 1.3e-3 (L = 30), 3.1-3.4e-3 (L = 40), 1.3e-3 (L = 50) or 1.8e-3 (L = 60) away from time stepping. The gap depends on L and does not shrink as L grows: a box effect. |
| Same, btExt = 1.0 | **Failed.** Stalls, or reaches a solution 4.8e-3 to 2.4e-2 away from time stepping. |
| Sides prescribed from the time-symmetrised causal solution (`--sides ts`), btExt = 0.2 and 0.5 | **Worked.** Converged in 1-2 iterations, within 2e-6 (0.2) and 1.5e-5 (0.5) of the guess, the same at L = 40 and 50. |
| `--sides ts`, btExt = 1.0, h = 0.4 | **Failed or inaccurate.** Stalls at L = 30 and 50; at L = 40 it converges but moves 9e-4. Cause: the grid is too coarse for s = 0.5 (see 3.4). |
| `--sides ts`, btExt = 1.0, h = 0.2, L = 30 | **Worked.** Converged in 2 iterations, within 2.3e-5 of the guess. |
| `--sides ts --ghost ts` (ghost rows beyond the sides also from time stepping), btExt = 1.0, h = 0.2, L = 30 and 40 | **Worked, small gain.** The residual of the guess drops 8× (1.4e-4 to 1.7e-5): the asymptotic ghost rule did not fit the radiation. But Newton still moves 2.2e-5 (L = 30) and 6.1e-5 (L = 40) from the guess, against 2.3e-5 and 6.4e-5 with asymptotic ghosts. The correction lies in the interior, so the ghost rule was not the main source; it is the error of the time symmetrisation (exact only for linear waves), slightly amplified by the box. |
| Pure-soliton sides, btExt = 1.0, h = 0.2, L = 30 | Converges, but 3.6e-3 away from time stepping. |

## 3. Checks of the time stepper (`compare_ts_newton.py validate`, `phase`, `residual`)

### 3.1 Exact checks

- **Single BPE soliton, error after t = 60:**
  - btExt = 0.05: 1.7e-12
  - btExt = 0.5: 2.0e-10
  - btExt = 1: 1.2e-7

  Halving dt reduces the error 16×, i.e. RK4 order 4.
- **Exact good-Boussinesq two-soliton (btExt = 0), from t = -50 through the collision:** error
  1e-13 throughout.

### 3.2 Conservation during the two-wave collision

The energy is

    E = 1/2 <Ut, (-d2)^-1 (1 - btExt d2) Ut> + 1/2|U|^2 + |Ux|^2/(2 bt) + gamma/(3 bt) int U^3

- Relative energy drift up to t = 160: 1e-11 (btExt = 0.05), 1e-10 (0.5), 4e-7 (1.0, RK4, shrinks with dt).
- Mass is conserved to 1e-13.
- The sponge has not absorbed anything up to that time.

### 3.3 Physics of the outgoing waves

- The collision is inelastic, as expected for a non-integrable equation: the outgoing amplitude is
  0.044997 (btExt = 0.1) and 0.044914 (btExt = 1.0), against 0.045006 incoming.
- So the outgoing waves are slightly faster (v = 0.95394 and 0.95403).
- The phase shift, measured with a fixed-speed centre fit and averaged over t = 30-160, falls smoothly:

  | btExt | 0 | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 | 1.0 |
  |---|---|---|---|---|---|---|---|---|
  | phase shift | -1.173 | -1.145 | -1.109 | -1.035 | -0.965 | -0.836 | -0.654 | -0.26 |

- The value wobbles in time (std 0.001 at btExt = 0.1, 0.02 at btExt = 1.0) because radiation rides
  on the soliton. So the phase shift is only defined to about that accuracy.
- Its slight negative drift in time is a bias of the fixed-speed fit, not a real slowing: the
  amplitude says the outgoing waves are faster.

### 3.4 Both methods solve the same equation

The causal solution, put into Newton's difference equations at interior nodes, leaves a residual of:

| btExt | h = 0.4 | h = 0.2 | ratio |
|---|---|---|---|
| 0.2 | 3.9e-7 | 2.5e-8 | 15.6 |
| 0.5 | 1.2e-6 | 8.0e-8 | 15.4 |
| 1.0 | 1.9e-4 | 1.4e-5 | 13.4 |

That is the O(h^4) truncation error. At btExt = 1, h = 0.4 is too coarse for s = 0.5.

## 4. Newton vs time stepping (`compare_ts_newton.py compare`, `newton`)

| Newton solution | max\|U_N - U_ts\| | Phase shift, Newton (-2δ) / time stepping |
|---|---|---|
| `big_L110.npz`, btExt 0.05, δ fixed at the btExt = 0 value | 3.2e-4 | -1.173 / -1.143 |
| `pq_bt010.npz`, btExt 0.1 | 1.6e-4 | -1.115 / -1.110 |
| `pq_bt020.npz`, btExt 0.2 | 2.0e-4 | -1.037 / -1.041 |
| `pq_bt050.npz`, btExt 0.5 | **3.2e-3** | **-0.671** / -0.809 |
| btExt 0.5, `--sides ts`, L = 40 and 50 | 2.6e-4 (= max\|U_ts - sym(U_ts)\|) | -0.809 (from time stepping) |
| btExt 1.0, `--sides ts`, L = 30, h = 0.2 | 8.2e-4 (= max\|U_ts - sym(U_ts)\| 8.1e-4) | -0.212 (from time stepping) |

The remaining difference with `--sides ts` is exactly the time asymmetry of the causal solution: its
outgoing radiation against the incoming + outgoing radiation of the symmetric solution. It is not an
error of either method.

### 4.1 Without the time symmetry (added 2026-12-28)

`BoussinesqPQNewtonSolver(symmetry=...)` takes `'xt'` (default, as before), `'x'`, `'t'` or `'none'`;
`compare_ts_newton.py newton --symmetry x` uses it. With `x` the solution is even in x only, the guess
is the causal solution itself and `--sides ts` takes its un-symmetrised values. Twice the unknowns.

max|U_newton - U_ts|, `--sides ts`:

| btExt, L, h | `--symmetry xt`, ghost asymptotic / ts | `--symmetry x`, ghost asymptotic / ts |
|---|---|---|
| 0.2, 40, 0.4 | 8.2e-5 / 9.3e-5 | 2.3e-6 / 1.5e-5 |
| 0.2, 50, 0.4 | 8.2e-5 / stalled | 3.8e-6 / stalled |
| 0.5, 40, 0.4 | 2.6e-4 / 2.6e-4 | 1.7e-5 / 4.7e-6 |
| 0.5, 50, 0.4 | 2.6e-4 / 2.6e-4 | 8.7e-5 / 2.6e-5 |
| 1.0, 30, 0.2 | - / 8.2e-4 | - / 1.8e-5 |

- With `xt` the difference is the time asymmetry of the causal solution (max|U_ts - sym(U_ts)| =
  8.1e-5, 2.6e-4, 8.1e-4), as before.
- With `x` Newton converges in 1-3 iterations and keeps the causal solution to 2e-6 .. 9e-5: its time
  asymmetry max|U(p,q) - U(q,p)| equals that of time stepping (1.6e-4, 5.1e-4, 1.6e-3).
- The box still acts: L = 50 is 2-5 times worse than L = 40, and btExt = 0.2, L = 50 with ghost ts
  stalls with either symmetry.
- **Dropping the symmetry alone changes nothing.** `--sides soliton --symmetry x`, started from the
  causal solution, returns to a solution even in t (max|U(p,q) - U(q,p)| = 8e-14), 2.1e-4 (btExt =
  0.2) and 3.1e-3 (0.5) from time stepping, the same as with `xt`. The pure-soliton sides are even in
  t, so the problem is. The asymmetry has to come from the side values.

### 4.2 Causal boundary: incoming solitons on the past sides, future sides free (added 2026-12-28)

`boundary='causal'` of the solver (`run_pq.py --boundary causal`, `compare_ts_newton.py newton --sides
causal`):

- Past sides q = -L and p = +L (t <= 0 on them): U = S(p - a) + S(q + a), the waves before the
  collision, fixed on the side and on the 3 rows next to it (4th order), so no ghost rule is used there.
  The causal solution differs from this by 5e-10 .. 6e-7 on those rows: it is exact.
- Future (t-end) sides q = +L and p = -L: no values, asymptotic ghost values.
- Even in x only. a (`delta`) is the position of the incoming waves, not a fitted phase shift. Nothing
  comes from time stepping.

Direct solve from the good-Boussinesq two-soliton, no continuation, a = 0.5867 (`run_pq.py --bt-ext B
--boundary causal`, then `compare_ts_newton.py compare`):

| btExt, L, h | Newton iterations (time) | max\|U_newton - U_ts\| | phase shift (wave centre on q = L - 5) |
|---|---|---|---|
| 0.2, 40, 0.4 | 3 (5 s) | 8.5e-7 | -1.0414 |
| 0.5, 40, 0.4 | 4 (7 s) | 2.2e-6 | -0.8104 |
| 0.5, 50, 0.4 | 4 | 2.1e-6 | -0.8112 |
| 1.0, 40, 0.4 | 5 (9 s) | 4.4e-5 (h too coarse, see 3.4) | -0.2152 |
| 1.0, 30, 0.2 | 5 (40 s) | 6.7e-6 | -0.2140 |

- Started from the time-stepping solution (`newton --sides causal`) it converges in 1-2 iterations to
  the same distances (8e-7 at 0.2, 2.2e-6 at 0.5 for L = 40 and 50, 6.6e-6 and 6.8e-6 at 1.0 for
  L = 30 and 40 with h = 0.2), and at btExt = 0 it is 1.9e-6 (L = 40) and 5e-7 (L = 50) from the exact
  two-soliton.
- With the same fit on q = L - 5 the two phase shifts agree to 3e-5 .. 6e-5. The fit differs from the
  t = 30-160 average of 3.3 by up to 3e-3 (the radiation rides on the wave).
- No dependence on L and no failed solves in these runs: the resonances of the closed box did not
  show. The radiation (up to 8e-4 at btExt = 1) is not visibly reflected by the free sides: for
  bt = 1 it travels with the soliton and varies slowly along the normal to the side.
- Not tested: other k, bt != 1, larger L, unequal waves.

### 4.3 Checks of the causal solution: collision region, step size, box size (added 2026-12-28)

The final Newton residual (1e-12 .. 1e-10) says only that the difference equations are solved; Newton
reaches it on any grid. The checks below use quantities that depend on h or L. They are the modes
`runge` and `box` of `compare_ts_newton.py`; "collision region" is |p|, |q| < 8 (`--region`).

**The file `sol_btext1_L60_h02.npz`** (`run_pq.py --boundary causal --bt-ext 1 --L 60 --h 0.2`, 5
iterations, ||G|| from 2.9e-2 for the starting guess to 1.1e-12):

- max|U_newton - U_ts| = 7.1e-6 (`compare_ts_newton.py compare`).
- On the lines 5, 10 and 20 inside the past side q = -L the wave is the BPE soliton to 2e-7 .. 6e-7,
  centred at +0.5867 (the given position).
- On the same lines inside the future side q = +L it differs from the soliton by 8.3e-4 .. 8.6e-4 and
  its minimum is -0.04445 .. -0.04454 (soliton -0.045006; sampled on the grid): radiation on the wave
  and a small loss of amplitude. Centre +0.370 .. +0.372, phase shift -0.217 .. -0.215.

**Residual of the time-stepping solution in the pq difference equations** (interior nodes, L = 20; as
3.4, but split by region):

| btExt | region | h = 0.4 | h = 0.2 | h = 0.1 | ratios |
|---|---|---|---|---|---|
| 1.0 | collision | 1.8e-4 | 1.4e-5 | 9.4e-7 | 12.6, 15.0 |
| 1.0 | elsewhere | 4.3e-5 | 3.2e-6 | 2.2e-7 | 13.2, 15.1 |
| 0.5 | collision | 1.2e-6 | 8.0e-8 | 5.0e-9 | 15.2, 15.9 |
| 0.5 | elsewhere | 3.1e-7 | 2.0e-8 | 1.3e-9 | 15.1, 15.9 |

The residual is 4 times larger in the collision region, and falls as h^4 there as elsewhere. No
value stays behind.

**Runge check of the causal Newton solution** (L = 20, h = 0.4, 0.2, 0.1, same position of the
incoming waves, differences on the nodes of the coarsest grid):

| btExt | region | max\|U_h - U_h/2\| | max\|U_h/2 - U_h/4\| | ratio | max\|U_newton - U_ts\| at h = 0.4, 0.2, 0.1 |
|---|---|---|---|---|---|
| 1.0 | collision | 2.3e-5 | 1.6e-6 | 14.4 | 2.9e-5, 6.0e-6, 4.4e-6 |
| 1.0 | elsewhere | 2.3e-5 | 1.6e-6 | 14.7 | |
| 0.5 | collision | 1.9e-5 | 7.9e-6 | 2.4 | 1.1e-4, 8.8e-5, 7.9e-5 |
| 0.5 | elsewhere | 2.1e-5 | 9.0e-6 | 2.4 | |

- btExt = 1: fourth order (16 expected). The distance from time stepping stops falling at about
  4e-6.
- btExt = 0.5: not fourth order on L = 20, and 8e-5 .. 1e-4 from time stepping, against 2e-6 on
  L = 40 and 50 (4.2). Probably L = 20 is too small for the wider wave (s = 0.20 against 0.5 at
  btExt = 1), so the error of the side conditions dominates. Not confirmed: it needs h = 0.1 on L = 40.

**Box size** (btExt = 1, h = 0.2; each solution against the L = 60 file on the common square):

| L | max difference | in the collision region | wave centre on q = L - 5 (L = 60 solution on the same line) |
|---|---|---|---|
| 20 | 4.3e-6 at (p, q) = (-20, -1.2) | 3.4e-6 | +0.37309 (+0.37307) |
| 30 | 4.6e-6 at (-30, -1.4) | 2.5e-6 | +0.37267 (+0.37266) |
| 40 | 4.4e-6 at (-40, -1.6) | 1.8e-6 | +0.37201 (+0.37200) |

- In the collision region the difference falls as L grows.
- The largest difference is always on the free side p = -L where the outgoing wave crosses it, and
  stays at about 4.4e-6. So the error left, a few 1e-6, most likely comes from the condition on the
  free sides; this also fits the 4e-6 floor against time stepping. Not isolated further.
- The wave centre moves with the line it is fitted on (0.3731, 0.3727, 0.3720, 0.3700 for q = 15,
  25, 35, 55): the phase shift is defined only to about 3e-3, as in 3.3.

### 4.4 Control with the good Boussinesq equation: is the collision elastic? (added 2026-12-29)

Question: are the remainder after the collision, a nonzero level behind the waves, or a misfit to the
solitons also there for btExt = 0, where the collision is known to be elastic? Then they would be
normal for these computations and would say nothing about the BPE.

`compare_ts_newton.py elastic`: on one time level before and one after the collision, at the same
distance (t = -+L/(3v) = -+20.97, waves at x = -+20; L = 60, h = 0.4), two solitons S(x - c) + S(x + c)
are fitted with free centre and free speed (so free amplitude and width) and subtracted. Max norm of
what is left:

| btExt | solution | before | after | behind the waves, after | at x = 0, after | phase shift |
|---|---|---|---|---|---|---|
| 0 | exact formula | 1.9e-15 | 1.9e-15 | 1.0e-16 | -9e-18 | -1.1734 |
| 0 | time stepping | 3.2e-14 | 2.2e-14 | 1.1e-14 | -1e-14 | -1.1734 |
| 0 | Newton (causal) | 1.3e-7 | 2.7e-7 | 6.6e-9 | -9e-10 | -1.1734 |
| 0.05 | Newton | 1.4e-7 | 2.0e-5 | 7.1e-6 | -2.8e-6 | -1.1416 |
| 0.1 | Newton | 1.6e-7 | 4.1e-5 | 1.4e-5 | -5.1e-6 | -1.1090 |
| 0.2 | Newton | 2.0e-7 | 8.8e-5 | 2.9e-5 | -8.1e-6 | -1.0411 |
| 0.5 | Newton | 4.6e-7 | 2.8e-4 | 9.4e-5 | -6.8e-6 | -0.8100 |
| 1.0 | Newton | 9.4e-6 | 8.1e-4 | 4.4e-4 | +1.5e-6 | -0.2150 |

(Phase shift: (c after) + (c before) - 2 v t, i.e. how far the wave is from where free motion would
have put it. Time stepping gives the same "after" values as Newton to 3% for every btExt > 0, the same
phase shift to 6e-4, and 1e-10 .. 1e-7 before.)

- **btExt = 0: nothing is left.** No remainder, no level behind the waves: 3e-7 or less with Newton,
  round-off with the exact formula and with time stepping. That is the error of the procedure.
- **btExt > 0: the remainder after the collision is 70 to 3000 times that**, and grows smoothly, about
  4e-4 btExt for small btExt.
- **It is made by the collision**: at the same distance before it, the remainder is at the error level.
  An elastic collision would look the same before and after.
- On L = 40 (waves 13 from x = 0): btExt = 0 leaves 3e-15 (exact), 3e-14 (time stepping), 1.6e-6
  (Newton); btExt = 1 leaves 8.2e-4 (Newton) and 8.3e-4 (time stepping), phase shift -0.2138 and -0.2133.

Why the exact formula leaves round-off: for two equal waves the good-Boussinesq two-soliton is
u = 2 d2/dx2 ln[cosh(k x) + a cosh(k v t)] = 2 k^2 (1 + a cosh(kx) cosh(kvt)) / (cosh(kx) + a cosh(kvt))^2,
a = sqrt(1 - 4k^2)/sqrt(1 - k^2), and this is exactly (k^2/2) [sech^2(k(x - c)/2) + sech^2(k(x + c)/2)] with
cosh(k c) = a cosh(k v t), whenever a cosh(k v t) >= 1. So away from the collision the solution IS two
solitons of unchanged shape; only their centres move non-uniformly. For q -> +-infinity it gives
(k^2/2) sech^2(k (p +- delta)/2), delta = -ln(a)/k = 0.5866 for k = 0.3.

The onewave schemes (`../../onewave/python/run_test_be1d.py`) show the same:

| run | result |
|---|---|
| Taylor v3, good Boussinesq, exact two-soliton (`--ic two-good`) through its collision to t = 60, h = 0.2 | 9.5e-7 from the exact solution: no radiation |
| Taylor v2, full BPE, from the causal Newton solution (`--ic newton`, btExt = 1), 15 after the collision | 2.2e-5 (h = 0.2), 1.2e-6 (h = 0.1) from Newton |
| conservative scheme, the same | 1.9e-3 (h = 0.2), 4.9e-4 (h = 0.1): second order, as large as the remainder itself |
| Taylor v2, full BPE, from the sum of two BPE solitons (`--ic two-bpe`, h = 0.1) | before the collision 8.5e-7 from the formula; after it a remainder of 8.3e-4 on each wave |

A better phase shift cannot remove the remainder: with `boundary='causal'` the phase shift is not an
input (the future sides are free), the fit has a free centre and speed, and time stepping has no such
parameter. Where it is an input (`boundary='soliton'`, re-fitted between solves by
`--consistent-phase`), pure solitons are forced on all sides, i.e. an elastic collision is assumed;
that reproduces the exact solution at btExt = 0 to 3e-6 but depends on L for btExt > 0 (sections 2, 4).

## 5. Conclusions

1. **The time stepper is sound for two waves:**
   - It is exact on known solutions and conserves energy and mass.
   - It satisfies the pq difference equations to O(h^4).
   - It gives a smooth, physically sensible phase shift and a small amplitude loss.

   It is the reference.
2. **Newton with pure-soliton sides agrees with time stepping up to btExt = 0.2:** to about 2e-4,
   i.e. 0.2% of the amplitude, and to about 0.5% in phase shift.
3. **Above btExt = 0.2, the pure-soliton side condition is what breaks Newton.**
   - The true time-symmetric solution differs from pure solitons on the sides by 1.3e-4 (btExt = 0.5)
     and 4-5e-4 (btExt = 1).
   - The near-resonant box amplifies that mismatch 10-20×, so the Newton solution depends on L.
   - At btExt = 1 there is an extra reason: for bt = 1 the linear waves travel at exactly speed 1,
     the solitons at 0.954. The radiation stays glued to each soliton (about 2 units ahead at the
     sides of an L = 40 box) and reaches the sides with it.
4. **`pq_bt050.npz` (δ = 0.336) is not physical:** a resonance branch. The physical phase shift at
   0.5 is about -0.81 to -0.84, i.e. δ ≈ 0.41.
5. **With side values taken from time stepping, Newton converges in 1-2 iterations up to btExt = 1**
   (needs h = 0.2 there). It is L-independent and consistent with time stepping to 1e-5.
6. **For btExt near 1 the grid must resolve s = 0.5:** use h = 0.2, or s·h ≤ 0.1.
7. **Newton without the time symmetry reproduces the causal solution** (to 2e-5 at btExt = 1) when
   the side values are causal. With side values even in t it finds the even solution again (4.1).
8. **`boundary='causal'` is a pure Newton method that works up to btExt = 1** (4.2): only the
   incoming solitons are given, one direct solve of 3-5 iterations from the good-Boussinesq
   two-soliton, 1e-6 .. 7e-6 from time stepping, the same for L = 40 and 50.
9. **The causal solution passes the checks in h and L at btExt = 1** (4.3): Runge ratio 14.4-14.7,
   the residual of the time-stepping solution falls as h^4 in the collision region too, and L = 20,
   30, 40 and 60 agree to 4.6e-6. This supports, but does not prove, that the continuous solution
   (two pure solitons before the collision, two solitons and radiation after it) exists.

### 5.1 Does a continuous two-wave solution exist? (added 2026-12-28)

**Nothing found speaks against the causal two-wave solution**: two pure solitons coming in, two
soliton-like waves and a small remainder going out. For btExt up to 1:

- Two independent methods agree: Newton with `boundary='causal'` and the pseudospectral time stepper
  differ by 1e-6 .. 7e-6 (4.2).
- Step size: at btExt = 1 the Runge ratio is 14.4-14.7, against 16 for a fourth-order scheme (4.3).
- The collision region is not special: the time-stepping solution leaves a residual in the difference
  equations that falls as h^4 there as elsewhere (4.3).
- Box size: L = 20, 30, 40 and 60 agree to about 4.5e-6, and the difference in the collision region
  falls as L grows (4.3).

**The evidence speaks against an elastic collision** (pure solitons before and after, as for the good
Boussinesq equation) for btExt > 0:

- Before the collision the waves are solitons to 4e-7. After it a remainder of about 8e-4 stays at
  btExt = 1 (8.3e-4 on `sol_btext1_L60_h02.npz` at t = 26), also when the speed and the centre of the
  soliton are fitted freely (middle panel of `xt_slides.py`).
- That is about 100 times the numerical error of a few 1e-6, so it is not an effect of the grid or of
  the box.
- The time stepper shows a small loss of amplitude of the outgoing waves (3.3).

So the solution that exists is "two solitons in, two slightly changed waves and a small remainder
out", not "two solitons in, two solitons out".

**Limits:**

- This is numerical evidence, not a proof.
- One case only: k = 0.3, bt = 1, equal waves.
- At btExt = 0.5 the Runge check on L = 20 gave a ratio of 2.4, probably because that box is too small.
  On L = 40 and 50 Newton is 2e-6 from time stepping, but the Runge check on a large enough box is
  still to be done.
- The remainder sits on each outgoing wave (an oscillation about 10 wide), not between them. The boxes
  are too short in time to tell whether it later separates as free radiation or stays as a lasting
  change of the wave.

### 5.2 Conclusion: the head-on collision of two BPE solitons is not elastic (added 2026-12-29)

**Statement.** For two equal BPE solitons of speed v = 0.95393 (k = 0.3) colliding head-on, with bt = 1
and btExt = 0.05, 0.1, 0.2, 0.5 and 1, the solution that consists of two pure solitons before the
collision does not consist of two pure solitons after it. This is a numerical counterexample to an
elastic collision; it is not a mathematical proof.

**Grounds** (4.3, 4.4):

- After the collision, what is left besides two best-fitting solitons is 2.0e-5 (btExt = 0.05) to 8.1e-4
  (btExt = 1). The same procedure at btExt = 0, where the collision is elastic, leaves 3e-7 or less:
  a factor of 70 to 3000.
- It is made by the collision: at the same distance before it the remainder is at the error level.
- It does not belong to one method: causal Newton, pseudospectral time stepping and the Taylor scheme
  agree on it to 3%.
- It stays under refinement: at btExt = 1 fourth-order convergence in h, and the same solution on
  L = 20 .. 60 to 4.5e-6.
- It grows smoothly from zero, about in proportion to btExt for small btExt: it comes with the u_xxtt
  term.
- The solution is determined by its start, so a solution that is two pure solitons before the
  collision is this one. No other candidate could be elastic.

**How far it reaches:**

- alpha and theta only scale the amplitude (U is proportional to 1/gamma, gamma = theta al bt), so the
  statement holds for every nonzero alpha and theta.
- After rescaling x and t by sqrt(bt), the equation contains bt and btExt only as the product btExt bt.
  So the runs cover every pair with btExt bt = 0.05 .. 1, for the correspondingly rescaled wave.
- Not computed: other speeds, unequal waves.

**Why it is not a proof:**

- The errors are estimated, not rigorously bounded. A proof needs analysis, or a computer-assisted
  argument with guaranteed bounds.
- The remainder is measured at finite times: 21 to 26 after the collision in the pq squares, and time
  stepping shows a lasting misfit and loss of amplitude up to t = 160 (3.3). Elasticity is a statement
  about t -> infinity.

**Not excluded:** a two-wave solution even in t whose incoming waves are not pure solitons but carry a
small incoming remainder, the mirror image of the outgoing one (what `run_pq.py` computes with the
other boundaries).

Wording that the evidence supports: "numerical evidence, consistent across independent methods and far
above the measured error, shows that the head-on collision of two equal BPE solitons is inelastic for
btExt bt between 0.05 and 1".

## 6. Commands

From `twowaves/python`:

    py -3.14 compare_ts_newton.py validate
    py -3.14 compare_ts_newton.py phase --bt-ext 0.05,0.1,0.2,0.5,1
    py -3.14 compare_ts_newton.py compare pq_bt020.npz
    py -3.14 compare_ts_newton.py newton --bt-ext 0.5 --L 40,50 --sides ts
    py -3.14 compare_ts_newton.py newton --bt-ext 0.5 --L 40 --sides soliton
    py -3.14 compare_ts_newton.py residual --bt-ext 1 --L 30 --h 0.4,0.2
    py -3.14 compare_ts_newton.py newton --bt-ext 1 --L 30 --h 0.2 --sides ts --save nts_b{bt}_L{L}_h{h}.npz
    py -3.14 compare_ts_newton.py newton --bt-ext 1 --L 30,40 --h 0.2 --sides ts --ghost ts
    py -3.14 compare_ts_newton.py newton --bt-ext 0.2,0.5 --L 40,50 --sides ts --symmetry x
    py -3.14 compare_ts_newton.py newton --bt-ext 1 --L 30 --h 0.2 --sides ts --ghost ts --symmetry x
    py -3.14 compare_ts_newton.py newton --bt-ext 0.5 --L 40 --sides soliton --symmetry x
    py -3.14 compare_ts_newton.py newton --bt-ext 0,0.2,0.5 --L 40,50 --sides causal
    py -3.14 run_pq.py --bt-ext 1 --L 30 --h 0.2 --boundary causal --no-plot --save causal_b1.npz
    py -3.14 compare_ts_newton.py compare causal_b1.npz
    py -3.14 compare_ts_newton.py runge --bt-ext 1,0.5 --L 20
    py -3.14 run_pq.py --bt-ext 1 --L 60 --h 0.2 --boundary causal --no-plot --save sol_btext1_L60_h02.npz
    py -3.14 compare_ts_newton.py box sol_btext1_L60_h02.npz --L 20,30,40
    py -3.14 compare_ts_newton.py elastic --bt-ext 0,0.05,0.1,0.2,0.5,1          # 4 min
    py -3.14 compare_ts_newton.py elastic --bt-ext 0,1 --L 40

Each command takes 5-60 s, except `runge` (2 min per btExt, the h = 0.1 solve), `box` (3 min) and the
L = 60 solve.

The same options can be chosen in a GUI: `py -3.14 gui_launcher.py` in `BEHyperbolic/1D`. It builds a
form for every onewave and twowaves starter from the script's own argparse options.

## 7. Open points

- **`--sides ts` is not a pure Newton result:** the side data come from time stepping. A pure Newton
  method for high btExt would need side conditions that let the radiation through; with
  `symmetry='x'` only the two future sides (q = L and p = -L) need them, the past sides (q = -L and
  p = L) are pure solitons. `boundary='causal'` (4.2) does this with the asymptotic ghost values on
  the future sides, and it was enough in the runs made so far. Exact transparent
  conditions for a dispersive equation are nonlocal.
- **`run_pq.py` saves the file even when Newton fails.** Refusing to save, or marking the file as not
  converged, would prevent mistakes like `pq_bt020_re.npz` and `pq_bt050_re.npz`.
- **Runge check at btExt = 0.5 on a large enough box** (h = 0.1, L = 40): on L = 20 the ratio is 2.4
  (4.3).
- **The error of the free-side condition** (about 4e-6 at btExt = 1) has not been separated from the
  other errors, and `boundary='causal'` has been run only for k = 0.3, bt = 1 and equal waves.
- **The amplitude of the outgoing radiation as a function of btExt** (about 2e-5 at btExt = 0.1 up to
  about 8e-4 at btExt = 1, measured as the soliton misfit) would be a cleaner measure of how inelastic
  the collision is than the phase shift.
