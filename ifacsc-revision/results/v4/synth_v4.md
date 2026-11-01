# Algorithm 1 on the corrected model class (v4)

For the major revision of IFACSC-D-26-00899.
Code: `code_v4/synth_v4.py` (all stages and the rules), `code_v4/cert_v4.py` (certificate), `code_v4/filt_v4.py` (filter rows), `code_v4/model.py` (reads `results/v4/ident_v4.json`).
Numbers: `results/v4/synth_v4.json`. Controller for the simulator: `results/v4/controller_v4.json`. Stage files: `results/v4/synth_v4_work/`.
Every number below is in `synth_v4.json`. At most 6 processes were used.

## 1. Result in short

- **Algorithm 1 runs to the end on the v4 intervals.** Both allowed remedies were needed, and no line failed after them.
- Line 2: Assumption 2 failed with the submitted trim gain. The trim pitch rate was 42.2 deg/s. Remedy (a) sets g_hat = 0.81, the midpoint of the g interval. The trim pitch rate is then 26.5 deg/s, below 40 deg/s.
- Line 6: no common P exists for R_u scaled by 1, 2, 4, 8, 16 or 32. Remedy (b) stops at R_u x 64. There alpha_max = 0.0625 1/s.
- The verified decay rate with the airspeed remainder is 0.0368 1/s. The submitted one was 0.151 1/s.
- c* = 1.024. It is set by the lift margin (Lemma 5). The operating level is c = 0.5 c* = 0.512.
- M1 gains: pitch 3.51, angle of attack 15.10, lift 76.57 with threshold 3.33 N, flight path (5.0, 3.71) and (5.0, 3.60), all in 1/s.
- M3 (3 N): lift gain 306.3 1/s and threshold 3.83 N.
- The filter is idle on all 20 000 tube samples at the nominal plant, for M1 and M3. With random plants it is idle on every sample above the lift threshold.
- The hard QP is feasible on 35.5 % of 4000 samples of S. The cause is the new attitude loop box. The rate rows alone admit a setpoint only for |theta| <= 7.44 deg. The hard QP is feasible at every trim of the schedule.
- Constraint generation rebuilds the certificate from 50 of the 10240 vertices.
- Nominal-polar rows would need a lift tightening of 42.3 N by Corollary 2. The smallest lift margin at trim is 11.77 N.

## 2. Rules

The rules S0 to S12 are written in the header of `code_v4/synth_v4.py` and copied into `synth_v4.json` (key `rules`).
They were written before any number of the script was computed. No interval or bound was changed.
In short:
- S1 fixes the trim check and remedy (a). S2 fixes the design loop of remedy (b): R_u x 1, 2, 4, ..., 1024, smallest feasible scale.
- S3 fixes the volume SDP of Proposition 3 as written: log det objective, the pairs of Lemmas 4 and 5, the remainder term in pass 2.
- S5 fixes c_sat, c_safe, mu_4, c* and c by Lemmas 4 and 5 as written, on a 0.01 m/s airspeed grid.
- S6 fixes the gains by Lemma 6 with closed-form h_min, and the pitch gain by the pitch-row lemma.
- S7 to S12 fix the checks: idleness, feasibility, Corollary 2, nominal-polar rows, constraint generation, Proposition 4.

One implementation note was added after the first volume run. Clarabel stops with "InsufficientProgress" on the exponential-cone form of log det.
The SDP therefore maximises det(Q)^(1/5) in its semidefinite and power-cone form. It has the same maximiser. No rule changed.

## 3. Line 2: trims and Assumption 2

| Check | g_hat = 0.646 (nominal g, submitted rule) | g_hat = 0.81 (remedy (a)) |
|---|---|---|
| Trim inputs inside U | yes | yes |
| Trim inside S_m for m_4 = 0 and 3 N | yes | yes |
| Trim pitch rate q^t [deg/s] (bound 40) | 42.2, fails from 14.87 m/s | **26.5**, holds |
| max \|g/g_hat - 1\| | 1.199 | 0.753 |
| Smallest pitch setpoint margin [deg] | 22.4 | 23.9 |

- The other margins are the same in both rows: pusher 3.39 N, rotors 10.0 N, smallest lift margin 11.77 N.
- At 15 m/s the trim pitch is -4.93 deg and the trim setpoint is -6.09 deg.
- The trim with g_hat = 0.81 is not an equilibrium of the nominal plant above 12.97 m/s, where theta^t < 0. This trim bias enters Proposition 4 (Section 10).
- Lemma 1 holds with alpha_l = -15 deg. The smallest ratio in (eq:mono) is 1.76 on [-15, 0] deg and on [-15, 15] deg. It is 4.10 on [-5, 5] deg.
  The text claim "a factor of at least four" holds only for |alpha| <= 5 deg.
- T_r(-15 deg) is at least 54.8 N, above T_idle.
- Wing-borne speed with idle rotors: 12.97 m/s. With zero rotor thrust at alpha = 0: 13.88 m/s.

## 4. Lines 3 to 6: vertex family, gain, design loop

- The family has 10 airspeeds x 64 loop corners x 16 local aero corners = 10240 vertices.
- Local aero box at the cruise trim: C_L 0.715 to 1.025, C_D 0.068 to 0.404.

| R_u scale | Slowest vertex mode [1/s] | Common P at alpha = 0 |
|---|---|---|
| 1 (submitted weights) | -0.269 | infeasible |
| 2 | -0.190 | infeasible |
| 4 | -0.136 | infeasible |
| 8 | -0.104 | infeasible |
| 16 | -0.088 | infeasible |
| 32 | -0.079 | infeasible |
| **64** | -0.079 | **optimal** |

- Bisection at R_u x 64: alpha 0.5, 0.25 and 0.125 infeasible, 0.0625 feasible, 0.09375 infeasible. So alpha_max = 0.0625 1/s.
- The gain is soft. The rotor command answers 1 deg of flight-path error with 0.74 N (submitted 17.6 N).
  The pusher answers 1 m/s of airspeed error with 0.375 N (submitted 4.40 N).

K in physical units (rows: pitch setpoint, pusher, rotors; columns V, gamma, theta, T_c, T_r):

| Row | K (v4, R_u x 64) |
|---|---|
| theta_sp | 0.000489, 0.01069, 0.01170, 6.27e-06, 1.55e-05 |
| T_c,cmd | 0.3751, -0.05078, 0.4262, 0.02344, 0.001043 |
| T_r,cmd | 1.657, 42.40, 31.54, 0.03129, 0.05434 |

## 5. Line 7: P and Proposition 1

- Pass 1 (alpha_d = 0.03125, no remainder, mu_4 = 0): optimal. delta_rho = 0.0169, delta_P = 0.00265. Verified rate 0.0165 1/s.
- The pass-1 P gives c_sat = 14.06 and the curvature bound mu_4 = 1.324.
- Pass 2 (alpha_t = 0.03125, remainder term, mu_4 = 1.324): optimal. delta_P = 0.00219, eps = 3117. Verified rate **0.0368 1/s**.
- The final P comes from pass 2. cond(Pbar) = 99.9. The tightest pair is the lift pair at 15 m/s.
- Proposition 1 check at alpha = 0.0368: largest eigenvalue of M_i is -0.00080 on all 10240 vertices of the 1 m/s grid and on all 19456 vertices of the 0.5 m/s grid. No vertex fails.
- Direct check A'P + PA + 2 alpha P < 0 on the 0.1 m/s grid: 93184 vertices, largest eigenvalue -0.355, no failure.

## 6. Line 8: c_sat, c_safe, c*, c

| Quantity | Value | Binding item |
|---|---|---|
| q^t (0.01 m/s grid) | 0.463 rad/s (26.5 deg/s) | 15 m/s, kappa 7.14, g 0.2 |
| c_sat (Lemma 4, rate term (qbar - q^t)^2) | 19.84 | rotor command saturation (rate terms 44.9 and 46.6) |
| mu_4 on T(c_sat) | 0.993 | corner of the Hessian box at T_r = 79.2 N |
| c_safe, m_4 = 0 (Lemma 5 with mu_4 c/2) | 1.024 | lift; the next is angle of attack, 3.30 |
| c_safe, m_4 = 3 N | 0.625 | lift |
| c* = min(c_sat, c_safe) | **1.024** | lift |
| c = 0.5 c* | **0.512** | below both c_safe values |

- mu_4 of the final P (0.993) is below the value used in its SDP (1.324). So Proposition 3 gives c* >= 1, and c* = 1.024 agrees.
- Half extents at c: V 0.288 m/s, gamma 1.95 deg, theta 0.197 deg, T_c 0.75 N, T_r 2.47 N.

## 7. Lines 9 and 10: gains and thresholds

Lemma 6 at c = 0.512 on 27 600 tube samples. h_min is in closed form (Lemma 3, and the Lemma 5 bound for lift).

| Barrier | h_min closed form (sampled) | M | Gain(s) [1/s] |
|---|---|---|---|
| Pitch up | 0.3456 rad (0.3456) | 0.487 | 3.51 (Lemma 6 needs 1.69) |
| Pitch down | 0.1723 rad (0.1724) | 0.487 | 3.51 (Lemma 6 needs 3.39) |
| Angle of attack | 0.0529 rad (0.0531) | 0.666 | 15.10 |
| Lift, M1 | 4.00 N (4.69) | 255.2 N/s | 76.57, threshold 3.33 N |
| Lift, M3 (m_4 = 3 N) | 4.00 N | 255.2 N/s | 306.3, threshold 3.83 N |
| Flight path up | 0.2278 rad (0.2280) | 0.197; 3.39 | (5.0, 3.71) |
| Flight path down | 0.2278 rad (0.2280) | 0.197; 3.39 | (5.0, 3.60) |

- The closed-form h_min is below the sampled one for every barrier, as it must be.
- Theorem 1 needs a_4 h_4^min >= M_4: 76.57 x 4.00 = 306 >= 255.
- The M3 lift gain times the 20 ms period is 6.1. The M1 value is 1.5.

**Pitch rows (lemma lem:pitch).**
- Closed form: a_1 >= 2.630 (upper row), a_2 >= 3.507 (lower row, binding at theta = 20 deg). Common gain >= 3.507 1/s. Used: 3.51.
- Check on the actual rows (0.05 deg grid): the two pitch rows share a setpoint on all of [-15, 20] deg. The smallest gap is 0.080 deg.
- Remark rem:pitchrate: theta_lo = -7.15 deg, theta_hi = 7.52 deg, theta_q = 7.44 deg. Pitch and rate rows together admit a setpoint on [-7.15, 7.44] deg. The row check gives [-7.15, 7.40] deg on the 0.05 deg grid.
- Submitted intervals for comparison: theta_q = 16.6 deg and the joint range [-12.76, 13.59] deg.

## 8. Idleness (Lemma 6 check)

20 000 fresh tube samples at c on the interpolated schedule.

| Variant | Nominal plant: failures | Random plants: failures above the threshold | Samples above the threshold | Lift-row activations (all below) | Largest true margin with an active lift row |
|---|---|---|---|---|---|
| M1 | 0 | 0 | 19 796 | 53 | 1.87 N |
| M3 | 0 | 0 | 19 731 | 184 | 3.37 N |

No pitch, angle-of-attack, flight-path, rate or box row failed on any sample.

## 9. Line 11: hard-QP feasibility of the M1 rows

| Sample | Feasible |
|---|---|
| 4000 samples of S, nominal measured coefficients | 1420 (35.5 %) |
| Same states, a random plant in Theta_a each | 1390 (34.8 %) |
| Same states with theta in [-7.15, 7.44] deg (2085 states) | 68.1 % |
| Same states within 100 c of the schedule (51 states) | 100 % |
| Schedule x^t(rho), 0.01 m/s grid (901 states) | 100 %; u^t meets every row |

Infeasible states (nominal set, 2580):
- 1856 have |theta| outside [-7.44, 7.44] deg. There the rate rows and the box alone have no solution.
- The most common irreducible infeasible sets are {rate, pitch down} (1311), {box, flight path up, flight path down} (414) and {box, flight path up, flight path down, pitch down} (403).
- The lift family is in 39 of the sets.
- Every infeasible state is at least 139 c from the schedule in the P metric. The median is 2134 c.
- Where stage 2 is defined, the median t* is 1.61 and the largest is 20.9.

## 10. Corollary 2, nominal-polar rows and Proposition 4

**Thrust-state error for S9.** Along the nominal front and back transitions (Lyapunov command, nominal plant) the largest error between the nominal actuator estimate and the actuator models on the Z grid is 9.70 N for the pusher and 19.22 N for the rotors.

**Shortfall of the lift condition (states: 4000 S samples and 4000 tube samples with random plants).**

| Error | Dh [N] | Dhdot [N/s] |
|---|---|---|
| Accelerometer 0.05 g per axis | 5.33 | 18.40 |
| Thrust states (9.70 N, 19.22 N), H_T | 4.68 | 73.58 |
| Both | 10.02 | 79.50 |

**Meaning of the 3 N of M3 (Corollary 2).**
- Budget a_4 m_4 = 306.3 x 3 = 918.9 N/s.
- It covers an accelerometer error of 0.028 g per axis alone.
- With the thrust-state error it covers none. The thrust part alone is 1508 N/s. It comes from e_c |sin alpha| at the large angles of attack of S.
- On the tube states alone it covers 0.034 g, or 0.021 g with the thrust-state error.
- Proposition 5 without tightening (M1, 0.05 g): h_4 >= -5.57 N; with the thrust error h_4 >= -11.05 N. For M3: -2.39 N and -7.28 N.

**Nominal-polar rows (response letter).** Shortfall of the nominal-polar lift row against the Theta_a hull: Dh = 35.6 N, Dhdot = 508.7 N/s.
- At the M1 lift gain, Corollary 2 needs m_4 = 42.3 N. On the tube states alone it needs 20.0 N.
- With the gain recomputed by Lemma 6, the fixed point is m_4 = 15.9 N. That is above h_4^min = 4.00 N, so no gain exists.
- Both exceed the smallest lift margin at trim, 11.77 N. The old-model value was 32.1 N.

**Proposition 4.**
- Budget alpha sqrt(c) = 0.0263. The largest ||dx^t/drho||_P is 11.1, at the wing-borne speed.
- The nominal residual on the schedule is ||f(x^t, u^t)||_P = 6.64. It is 252 times the budget.
- It comes from the g_hat trim bias, which grows with |theta^t| above 12.97 m/s.
- Below the wing-borne speed the bias is zero. The interpolation residual there is 0.090, still above the budget.
- So Proposition 4(ii) gives no admissible reference rate. At a corner of the boxes the bias is 3970 times the budget (submitted 446).
- The Lyapunov command on the nominal transitions reaches x~'P x~ = 79.8, that is 156 c.
- Safety during the transition rests on Theorem 1(b), as the text already says.

## 11. Constraint generation

- Pass-2 SDP at alpha_t = 0.03125 with the pass-1 eps and delta_P, started from the nominal model and the 20 one-at-a-time extremes at 15 m/s.
- 14 solves in 10 s. 50 active vertices, 71 matrices in all. 13 of the 50 vertices are at 6 m/s.
- The resulting P passes Proposition 1 on all 10240 and all 19456 vertices at the same verified rate, 0.0368 1/s.
- It differs from the full-family P by 2.6e-5 (relative Frobenius norm).

## 12. Code versus text (EDITOR_ISSUES Section 4)

- Item 5, h_min: every order-one barrier uses the closed form of Lemma 3. Lift uses the Lemma 5 bound. The flight-path h_min is closed form too.
- Item 5, lift inclusion: Lemma 5 and the SDP pairs use m_4 and mu_4 c/2. mu_4 is computed (Section 6), not a 10 % allowance.
- Item 5, rate term: c_sat and the SDP pairs use (qbar - q^t)^2.
- Item 4: pass 2 of Proposition 3 carries eps delta^2 Q + eps^-1 E E'. Part 06 now has that clause.
- Proposition 3 needs delta >= delta_rho for W = P (EDITOR_ISSUES 8.2). The SDP used delta = 0.00265. The final P has delta_P = 0.00219. It holds.
- Proposition 3 says log det. The submitted code used the trace. v4 uses log det, in its equivalent det(Q)^(1/5) form.
  So the sentence of Part 06 that says the computed P uses tr Q (EDITOR_ISSUES 8.1) can go, and the largest-volume claim holds for v4.
  If the editors keep tr Q, the volume stage must be rerun with the trace objective (one switch in `cert_v4.volume_sdp`).
- Item 1: stage 2 keeps the rate rows hard only for |theta| <= theta_q = 7.44 deg (submitted 16.6 deg).
- EDITOR_ISSUES 8.8: at |theta| = theta_q the rate rows leave one setpoint, 9.18 deg. It is inside the 30 deg box, so the box stays hard. At 0.01 deg above theta_q the rate rows and the box have no common setpoint.
- Item 2: the pitch-row lemma now has both conditions. The final gain 3.51 meets both.
- Item 3: c = 0.512 is below c_safe = 1.024 (and 0.625 for M3).

## 13. Every certificate number, submitted against v4

"Code form" marks submitted numbers that were not computed by the lemmas as written.

| Quantity | Submitted | v4 |
|---|---|---|
| Vertices (1 m/s / 0.5 m/s / 0.1 m/s grids) | 10240 / 19456 / not run | 10240 / 19456 / 93184 |
| Trim setpoint gain g_hat | 0.65 | 0.81 |
| Trim pitch rate q^t [deg/s] (bound 40) | 13.6 | 26.5 (42.2 with g_hat = nominal g) |
| R_u scale | 1 | 64 |
| Slowest vertex mode [1/s] | -0.462 | -0.079 |
| alpha_max [1/s] | 0.438 | 0.0625 |
| Design rate, pass 2 [1/s] | 0.150 | 0.03125 |
| delta_rho | 0.0237 | 0.0169 |
| delta_P | 0.00313 | 0.00219 |
| eps | 2468 | 3117 |
| Verified alpha [1/s] | 0.1512 | 0.0368 |
| mu_4 | not computed (code form: 10 % of b_4) | 0.993 |
| c_sat | 1.000 (code form: qbar, no q^t) | 19.84 |
| c_safe | 2.220 (code form: no m_4, no mu_4) | 1.024 (0.625 with m_4 = 3 N) |
| c* (binding) | 1.000 (rotor command) | 1.024 (lift) |
| Operating level c | 0.500 | 0.512 |
| Half extents at c: V, gamma, theta, T_c, T_r | 0.362 m/s, 0.48 deg, 0.24 deg, 4.52 N, 4.82 N | 0.288 m/s, 1.95 deg, 0.197 deg, 0.75 N, 2.47 N |
| Pitch gain: closed form, used [1/s] | 1.857, 1.86 | 3.507, 3.51 |
| theta_q; joint pitch range [deg] | 16.6; -12.76 to 13.59 | 7.44; -7.15 to 7.44 |
| Angle-of-attack gain a_3 [1/s] | 6.64 | 15.10 |
| Lift design margin h_4^min [N] | 6.45 (sampled) | 4.00 (closed form; 4.69 sampled) |
| M_4 [N/s] | 241.6 | 255.2 |
| M1 lift gain, threshold | 44.97 1/s, 5.37 N | 76.57 1/s, 3.33 N |
| M3 lift gain, threshold | 84.10 1/s, 5.87 N | 306.3 1/s, 3.83 N |
| Flight-path gains (a_1, a_2) up / down [1/s] | (5.0, 5.26) / (5.0, 5.25) | (5.0, 3.71) / (5.0, 3.60) |
| Idle failures, nominal / random above threshold (M1) | 0 / 0 | 0 / 0 |
| Hard QP feasible on 4000 samples of S | 68.3 % | 35.5 % |
| Constraint generation: active vertices | 72 | 50 |
| M3 budget a_4 m_4 [N/s] | 252.3 | 918.9 |
| M3 covers, accelerometer alone / with thrust error [g] | 0.032 / 0.012 | 0.028 / 0 |
| Nominal-polar lift margin for Corollary 2 [N] | 32.1 | 42.3 |
| Smallest lift margin at trim [N] | 11.77 | 11.77 |
| Prop. 4 budget alpha sqrt(c) | 0.107 | 0.0263 |
| Prop. 4 admissible reference rate [m/s^2] | 0.0111 | none |
| Prop. 4 corner bias / budget | 446 | 3970 |

The M1 and M3 entries of the submitted column are the old-model values of `results/design/meas_family.md`.

## 14. What the authors should look at

- The certified rate fell from 0.151 to 0.0368 1/s. The gain is soft. In v3 the rotor lag interval set the failure of the common P. v4 widens that interval to 1.49 s.
- The rate bound with kappa up to 7.14 1/s and g from 0.2 to 1.42 limits the hard QP to |theta| <= 7.44 deg. On the samples, (H3) holds at all 51 states within 100 c of the schedule and fails at all 1856 states with |theta| > 7.44 deg. The feasibility map should show this.
- The M3 lift gain is 306 1/s. In `meas_family.md` a lift gain of 829 1/s caused stage-2 violations (M2). M3 should be checked in the Monte Carlo before it is shown as the worked case.
- With the thrust-state error, the 3 N of M3 covers no accelerometer error on the whole safe set. On the tube it covers 0.021 g.
- Remedy (a) makes the nominal trim biased above 12.97 m/s. Proposition 4(ii) then gives no admissible rate even at nominal parameters.

## 15. Files

| File | What it holds |
|---|---|
| `code_v4/model.py` | model; reads `ident_v4.json`; `trim_sched` with g_hat |
| `code_v4/cert_v4.py` | vertex family, LQR, SDPs, remainder, Proposition 1 check |
| `code_v4/filt_v4.py` | measured-lift rows, Lemma 6 sampling, idleness, feasibility, shortfall parts |
| `code_v4/synth_v4.py` | rules and stages: trim, lmi0, lmibis, volume, verify, region, feas, cor2, cg, prop4, post, report |
| `results/v4/synth_v4.json` | every number of this report, the submitted values with sources, and the paper macros (key `macros`) |
| `results/v4/controller_v4.json` | K, P, c, g_hat, the schedule table, the M1 and M3 gains and thresholds |
| `results/v4/synth_v4_work/` | one JSON and log per stage, matrices in `.npz`, the feasibility rows |
