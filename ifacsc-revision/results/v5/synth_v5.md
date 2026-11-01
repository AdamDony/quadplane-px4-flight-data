# Algorithm 1 on the model class v5

For the major revision of IFACSC-D-26-00899.
Code: `code_v5/synth_v5.py` (all stages and the rules), `code_v5/cert_v5.py` (certificate), `code_v5/filt_v5.py` (filter rows), `code_v5/model.py` (reads `results/v5/ident_v5.json`).
Numbers: `results/v5/synth_v5.json`. Controller for the simulator: `results/v5/controller_v5.json`. Stage files: `results/v5/synth_v5_work/`. This report: `code_v5/synth_v5_md.py`.
Every number below is in `synth_v5.json`. At most 6 processes were used.

Model class v5 (`results/v5/ident_v5.md`): the v4 intervals, except 1/lambda_r in [0.075, 0.225] s (P1) and the lower end of 1/kappa = 0.16 s, so kappa <= 6.25 1/s (P2).

## 1. Result in short

- **Algorithm 1 runs to the end on the v5 intervals.** No remedy was needed.
- Line 2: Assumption 2 holds with the submitted trim rule, g_hat = nominal g = 0.646. The trim pitch rate is 36.9 deg/s, below 40 deg/s. Remedy (a) is not used.
- Line 6: a common P exists at R_u x 1 (the submitted weights). Remedy (b) is not used. alpha_max = 0.25 1/s.
- The verified decay rate with the airspeed remainder is 0.1296 1/s (v4 0.0368, submitted 0.151).
- c* = 1.000, set by c_sat: rotor command saturation (the rate row at g = 1.42 gives the same value). The lift condition allows 2.04 (m_4 = 0) and 1.14 (m_4 = 3 N). The operating level is c = 0.5 c* = 0.500.
- M1 gains: pitch 4.79, angle of attack 12.58, lift 75.44 with threshold 4.98 N, flight path (5.0, 5.07) and (5.0, 5.06), all in 1/s.
- M3 (3 N): lift gain 151.5 1/s and threshold 5.48 N.
- Idleness on 20 000 tube samples: nominal plant 0 (M1) and 0 (M3) failures; random plants 0 and 0 failures above the lift threshold.
- The hard QP is feasible on 58.2 % of 4000 samples of S (v4 35.5 %, submitted 68.3 %). The rate rows alone admit a setpoint only for |theta| <= 8.50 deg. The hard QP is feasible at every trim of the schedule.
- Constraint generation rebuilds the certificate from 45 of the 10240 vertices.
- Nominal-polar rows would need a lift tightening of 41.7 N by Corollary 2. The smallest lift margin at trim is 11.77 N.
- Proposition 4: budget alpha sqrt(c) = 0.0917; nominal residual on the schedule 0.003; admissible reference rate 0.0110 m/s^2.

## 2. Rules

The rules S0 to S12 are written in the header of `code_v5/synth_v5.py` and copied into `synth_v5.json` (key `rules`).
They are the v4 rules of `code_v4/synth_v4.py`, word for word except the file names. No rule, seed, weight or grid was changed.
The only new input is the model class `results/v5/ident_v5.json` (P1 and P2, key `rule_v5`).
Implementation notes (no rule changed):
- As in v4, the volume SDP maximises det(Q)^(1/5) in its semidefinite and power-cone form (same maximiser as log det). Clarabel stops on the exponential-cone form.
- The process pools use at most 5 workers (6 processes with the parent). The work is cut into the same 24 chunks as in v4, so the seeds of S9 are those of v4.

## 3. Line 2: trims and Assumption 2

| Check | g_hat = 0.646 (nominal g, submitted rule) |
|---|---|
| Trim inputs inside U | yes |
| Trim inside S_m for m_4 = 0 and 3 N | yes |
| Trim pitch rate q^t [deg/s] (bound 40) | **36.9**, holds |
| Closed form kappa_max max\|g/g_hat - 1\| max\|theta^t\| [deg/s] | 36.9 |
| max \|g/g_hat - 1\| | 1.199 |
| Smallest pitch setpoint margin [deg] | 22.4 |

- q^t is reached at 15.00 m/s, kappa 6.25, g 1.42. The largest |theta^t| is 4.93 deg.
- Other margins: pusher 3.39 N, rotors 10.0 N, smallest lift margin 11.77 N.
- At 15 m/s the trim pitch is -4.93 deg and the trim setpoint is -7.64 deg.
- With g_hat = nominal g the trim is an equilibrium of the nominal plant at every airspeed. There is no trim bias (v4 had one above the wing-borne speed, from g_hat = 0.81).
- Lemma 1 holds with alpha_l = -15 deg. The smallest ratio in (eq:mono) is 1.76 on [-15, 0] deg and 1.76 on [-15, 15] deg. It is 4.10 on [-5, 5] deg.
- T_r(-15 deg) is at least 54.8 N, above T_idle.
- Wing-borne speed with idle rotors: 12.97 m/s. With zero rotor thrust at alpha = 0: 13.88 m/s.

Trim schedule (0.5 m/s table of `trim.json`, selected rows):

| V [m/s] | alpha [deg] | theta_sp^t [deg] | T_c [N] | T_r [N] | h_4 [N] | q^t [deg/s] |
|---|---|---|---|---|---|---|
| 6 | 0.00 | 0.00 | 3.39 | 63.81 | 11.77 | 0.0 |
| 8 | 0.00 | 0.00 | 6.02 | 52.41 | 11.77 | 0.0 |
| 10 | 0.00 | 0.00 | 9.40 | 37.74 | 11.77 | 0.0 |
| 12 | 0.00 | 0.00 | 13.54 | 19.82 | 11.77 | 0.0 |
| 13 | -0.10 | -0.16 | 15.83 | 10.00 | 11.80 | 0.8 |
| 14 | -2.76 | -4.28 | 16.61 | 10.00 | 12.57 | 20.7 |
| 15 | -4.93 | -7.64 | 17.74 | 10.00 | 13.30 | 36.9 |

## 4. Lines 3 to 6: vertex family, gain, design loop

- The family has 10 airspeeds x 64 loop corners x 16 local aero corners = 10240 vertices.
- Local aero box at the cruise trim: C_L 0.715 to 1.025, C_D 0.068 to 0.404.
- Slowest closed-loop vertex mode at R_u x 1: -0.270 1/s, at 6 m/s (loop corner kappa 6.25, g 0.20, 1/lambda_r 0.225 s).

| R_u scale | Slowest vertex mode [1/s] | Common P at alpha = 0 |
|---|---|---|
| 1 (submitted weights) | -0.270 | **optimal** |

- By rule S2 the smallest scale with a common P is used: 1. No larger scale was solved.
- Bisection at R_u x 1: alpha 0.5 infeasible, alpha 0.25 feasible, alpha 0.375 infeasible, alpha 0.3125 infeasible, alpha 0.28125 infeasible. So alpha_max = 0.25 1/s.
- The rotor command answers 1 deg of flight-path error with 17.50 N (v4 0.74 N, submitted 17.6 N). The pusher answers 1 m/s of airspeed error with 3.994 N (v4 0.375 N, submitted 4.40 N).

K in physical units (rows: pitch setpoint, pusher, rotors; columns V, gamma, theta, T_c, T_r), R_u x 1:

| Row | K |
|---|---|
| theta_sp | 0.00105, 0.1819, 0.1378, -0.0001211, 0.0001777 |
| T_c,cmd | 3.994, -6.838, -8.231, 0.2456, 0.001705 |
| T_r,cmd | 14.9, 1003, 362.3, 0.05114, 0.8933 |

## 5. Line 7: P and Proposition 1

- Pass 1 (alpha_d = 0.125, no remainder, mu_4 = 0): optimal. delta_rho = 0.0169, delta_P = 0.00246. Verified rate 0.105 1/s.
- The pass-1 P gives c_sat = 1.000 and the curvature bound mu_4 = 0.141.
- Pass 2 (alpha_t = 0.125, remainder term, mu_4 = 0.141): optimal. delta_P = 0.00243, eps = 3935. Verified rate **0.1296 1/s**.
- The final P comes from pass2. cond(Pbar) = 20.3. The tightest pair is rate_g1.42.
- Proposition 1 check at alpha = 0.1296: largest eigenvalue of M_i is -0.01354 on all 10240 vertices of the 1 m/s grid and -0.01354 on all 19456 vertices of the 0.5 m/s grid. Failing vertices: 0 and 0.
- Direct check A'P + PA + 2 alpha P < 0 on the 0.1 m/s grid: 93184 vertices, largest eigenvalue -1.4333, 0 failures.

## 6. Line 8: c_sat, c_safe, c*, c

| Quantity | Value | Binding item |
|---|---|---|
| q^t (0.01 m/s grid) | 0.645 rad/s (36.9 deg/s) | |
| c_sat (Lemma 4, rate term (qbar - q^t)^2) | 1.000 | rotor command saturation; rate terms 1.34 and 1.00 |
| mu_4 on T(c_sat) | 0.133 | corner of the Hessian box at T_r = 70.7 N |
| c_safe, m_4 = 0 (Lemma 5 with mu_4 c/2) | 1.000 | lift 2.038, counted up to c_sat (rule S5); the next is angle of attack, 36.55 |
| c_safe, m_4 = 3 N | 1.000 | lift 1.138, counted up to c_sat |
| c* = min(c_sat, c_safe) | **1.000** | c_sat: rotor command saturation |
| c = 0.5 c* | **0.500** | below both c_safe values: yes |

- mu_4 of the final P (0.133) against the value used in its SDP (0.141): below, so Proposition 3 gives c* >= 1. c* = 1.000.
- Half extents at c: V 0.243 m/s, gamma 0.48 deg, theta 0.293 deg, T_c 2.02 N, T_r 4.87 N.

## 7. Lines 9 and 10: gains and thresholds

Lemma 6 at c = 0.500 on 27600 tube samples. h_min is in closed form (Lemma 3, and the Lemma 5 bound for lift).

| Barrier | h_min closed form (sampled) | M | Gain(s) [1/s] |
|---|---|---|---|
| Pitch up | 0.3440 rad (0.3440) | 0.681 | 4.79 (Lemma 6 needs 2.38) |
| Pitch down | 0.1706 rad (0.1708) | 0.681 | 4.79 (Lemma 6 needs 4.79) |
| Angle of attack | 0.0771 rad (0.0771) | 0.808 | 12.58 |
| Lift, M1 | 5.97 N (6.30) | 375.6 N/s | 75.44, threshold 4.98 N |
| Lift, M3 (m_4 = 3 N) | 5.97 N | 375.6 N/s | 151.5, threshold 5.48 N |
| Flight path up | 0.2534 rad (0.2534) | 0.157; 4.96 | (5.0, 5.07) |
| Flight path down | 0.2534 rad (0.2535) | 0.157; 4.96 | (5.0, 5.06) |

- The closed-form h_min is below the sampled one for every barrier: yes.
- Theorem 1 needs a_4 h_4^min >= M_4: 75.44 x 5.97 = 451 >= 376.
- The M3 lift gain times the 20 ms period is 3.03. The M1 value is 1.51.

**Pitch rows (lemma lem:pitch).**
- Closed form: a_1 >= 2.301 (upper row), a_2 >= 3.068 (lower row). Common gain >= 3.068 1/s. Used: 4.79.
- Check on the actual rows (0.05 deg grid): the two pitch rows share a setpoint on all of [-15, 20] deg: yes. The smallest gap is 18.890 deg.
- Remark rem:pitchrate: theta_lo = -8.29 deg, theta_hi = 8.85 deg, theta_q = 8.50 deg. Pitch and rate rows together admit a setpoint on [-8.29, 8.50] deg. The row check gives [-8.25, 8.45] deg on the 0.05 deg grid.
- v4: theta_q = 7.44 deg, joint range [-7.15, 7.44] deg. Submitted: theta_q = 16.6 deg, joint range [-12.76, 13.59] deg.

## 8. Idleness (Lemma 6 check)

20 000 fresh tube samples at c on the interpolated schedule.

| Variant | Nominal plant: failures | Random plants: failures above the threshold | Samples above the threshold | Lift-row activations (all below) | Largest true margin with an active lift row |
|---|---|---|---|---|---|
| M1 | 0 | 0 | 19652 | 27 | 3.09 N |
| M3 | 0 | 0 | 19511 | 114 | 4.34 N |

No pitch, angle-of-attack, flight-path, rate or box row failed on any sample: yes.

## 9. Line 11: hard-QP feasibility of the M1 rows

| Sample | Feasible |
|---|---|
| 4000 samples of S, nominal measured coefficients | 2327 (58.2 %) |
| Same states, a random plant in Theta_a each | 2298 (57.5 %) |
| Same states with theta in [-8.29, 8.50] deg (2379 states) | 97.8 % |
| Same states within 100 c of the schedule (89 states) | 100 % |
| Schedule x^t(rho), 0.01 m/s grid (901 states) | 100 %; u^t meets every row: yes |

Infeasible states (nominal set, 1673):
- 1572 have no solution of the rate rows and the box alone. These are exactly the samples with |theta| > theta_q = 8.50 deg (1572 samples).
- The most common irreducible infeasible sets are {rate, th_lo} (1326), {rate} (111), {al, rate} (88).
- The lift family is in 17 of the sets.
- Every infeasible state is at least 228 c from the schedule in the P metric. The median is 1734 c.
- Where stage 2 is defined, the median t* is 0.14 and the largest is 10.1.

## 10. Corollary 2, nominal-polar rows and Proposition 4

**Thrust-state error for S9.** Along the nominal front and back transitions (Lyapunov command, nominal plant) the largest error between the nominal actuator estimate and the actuator models on the Z grid is 12.06 N for the pusher and 9.59 N for the rotors. The largest x~'P x~ on these runs is 46.69 (front) and 43.13 (back), that is 93.4 c and 86.3 c.

**Shortfall of the lift condition (states: 4000 S samples and 4000 tube samples with random plants).**

| Error | Dh [N] | Dhdot [N/s] |
|---|---|---|
| Accelerometer 0.05 g per axis | 5.33 | 18.40 |
| Thrust states (12.06 N, 9.59 N), H_T | 5.83 | 41.23 |
| Both | 11.16 | 45.44 |

**Meaning of the 3 N of M3 (Corollary 2).**
- Budget a_4 m_4 = 151.5 x 3 = 454.6 N/s.
- It covers an accelerometer error of 0.028 g per axis alone; with the thrust-state error 0.000 g. The thrust part alone is 924 N/s.
- On the tube states alone it covers 0.034 g, or 0.021 g with the thrust-state error.
- Proposition 5 without tightening (M1, 0.05 g): h_4 >= -5.58 N; with the thrust error h_4 >= -11.76 N. For M3: -2.45 N and -8.46 N.

**Nominal-polar rows (response letter).** Shortfall of the nominal-polar lift row against the Theta_a hull: Dh = 35.6 N, Dhdot = 457.1 N/s.
- At the M1 lift gain, Corollary 2 needs m_4 = 41.7 N. On the tube states alone it needs 18.0 N.
- With the gain recomputed by Lemma 6, the fixed point is m_4 = 20.7 N, above h_4^min = 5.97 N, so no gain exists.
- The smallest lift margin at trim is 11.77 N (v4 nominal-polar need 42.3 N; submitted 32.1 N).

**Proposition 4.**
- Budget alpha sqrt(c) = 0.0917. The largest ||dx^t/drho||_P is 8.11, at 12.97 m/s.
- The nominal residual on the interpolated schedule is ||f(x^t, u^t)||_P = 0.0028 (0.03 times the budget). On the exact trim it is 9.10e-11.
- Proposition 4(ii) gives an admissible reference rate of 0.0110 m/s^2.
- Below the wing-borne speed (12.97 m/s): residual 0.0021, admissible rate 0.0210 m/s^2.
- At a corner of the boxes the bias is 1066 times the budget (v4 3970, submitted 446).

## 11. Constraint generation

- Pass-2 SDP at alpha_t = 0.125 with the pass-1 eps and delta_P, started from the nominal model and the 20 one-at-a-time extremes at 15 m/s.
- 9 solves in 4 s. 45 active vertices, 66 matrices in all. 6 of the 45 vertices are at 6 m/s.
- The resulting P passes Proposition 1 on 10240 of 10240 and 19456 of 19456 vertices at the verified rate 0.1296 1/s.
- It differs from the full-family P by 9.8e-07 (relative Frobenius norm).

## 12. Code versus text (EDITOR_ISSUES Section 4)

- Item 5, h_min: every order-one barrier uses the closed form of Lemma 3. Lift uses the Lemma 5 bound. The flight-path h_min is closed form too.
- Item 5, lift inclusion: Lemma 5 and the SDP pairs use m_4 and mu_4 c/2. mu_4 is computed (Section 6).
- Item 5, rate term: c_sat and the SDP pairs use (qbar - q^t)^2.
- Item 4: pass 2 of Proposition 3 carries eps delta^2 Q + eps^-1 E E'.
- Proposition 3 needs delta >= delta_rho for W = P (EDITOR_ISSUES 8.2). The SDP used delta = 0.00246. The final P has delta_P = 0.00243. It holds: yes.
- Proposition 3 says log det. v5 uses log det, in its equivalent det(Q)^(1/5) form, as v4.
- Item 1: stage 2 keeps the rate rows hard only for |theta| <= theta_q = 8.50 deg (v4 7.44, submitted 16.6).
- EDITOR_ISSUES 8.8: at |theta| = theta_q the rate rows leave one setpoint, 10.49 deg. It is inside the 30 deg box: yes. At 0.01 deg above theta_q the rate rows and the box have a common setpoint: no.
- Item 2: the pitch-row lemma has both conditions. The final gain 4.79 meets both.
- Item 3: c = 0.500 is below c_safe = 1.000 (and 1.000 for M3).

## 13. Every certificate number: submitted, v4 and v5

"Code form" marks submitted numbers that were not computed by the lemmas as written. The v4 column is read from `results/v4/synth_v4.json`.

| Quantity | Submitted | v4 | v5 |
|---|---|---|---|
| Model class: 1/kappa [s]; 1/lambda_r [s] | 0.20 to 1.50; 0.075 to 0.225 | 0.14 to 2.26; 0.075 to 1.49 | 0.16 to 2.26; 0.075 to 0.225 |
| Vertices (1 m/s / 0.5 m/s / 0.1 m/s grids) | 10240 / 19456 / not run | 10240 / 19456 / 93184 | 10240 / 19456 / 93184 |
| Trim setpoint gain g_hat | 0.65 | 0.81 (remedy (a)) | 0.646 (nominal g) |
| Trim pitch rate q^t [deg/s] (bound 40) | 13.6 | 26.5 (42.2 with g_hat = nominal g) | 36.9 |
| R_u scale | 1 | 64 | 1 |
| Slowest vertex mode [1/s] | -0.462 | -0.079 | -0.270 |
| alpha_max [1/s] | 0.438 | 0.0625 | 0.2500 |
| Design rate, final pass [1/s] | 0.150 | 0.03125 | 0.12500 |
| delta_rho | 0.0237 | 0.0169 | 0.0169 |
| delta_P | 0.00313 | 0.00219 | 0.00243 |
| eps | 2468 | 3117 | 3935 |
| Verified alpha [1/s] | 0.1512 | 0.0368 | **0.1296** |
| mu_4 | not computed (code form: 10 % of b_4) | 0.993 | 0.133 |
| c_sat | 1.000 (code form: qbar, no q^t) | 19.84 | 1.000 |
| c_safe (m_4 = 3 N) | 2.220 (code form: no m_4, no mu_4) | 1.024 (0.625) | 1.000 (1.000) |
| c* (binding) | 1.000 (rotor command saturation) | 1.024 (c_safe: lift) | **1.000** (c_sat: rotor command saturation) |
| Operating level c | 0.500 | 0.512 | **0.500** |
| Half extents at c: V, gamma, theta, T_c, T_r | 0.362 m/s, 0.48 deg, 0.242 deg, 4.52 N, 4.82 N | 0.288 m/s, 1.95 deg, 0.197 deg, 0.75 N, 2.47 N | 0.243 m/s, 0.48 deg, 0.293 deg, 2.02 N, 4.87 N |
| Pitch gain: closed form, used [1/s] | 1.857, 1.86 | 3.507, 3.51 | 3.068, 4.79 |
| theta_q; joint pitch range [deg] | 16.6; -12.76 to 13.59 | 7.44; -7.15 to 7.44 | 8.50; -8.29 to 8.50 |
| Angle-of-attack gain a_3 [1/s] | 6.64 | 15.10 | 12.58 |
| Lift design margin h_4^min [N] | 6.45 (sampled) | 4.00 (closed form; 4.69 sampled) | 5.97 (closed form; 6.30 sampled) |
| M_4 [N/s] | 241.6 | 255.2 | 375.6 |
| M1 lift gain, threshold | 44.97 1/s, 5.37 N | 76.57 1/s, 3.33 N | 75.44 1/s, 4.98 N |
| M3 lift gain, threshold | 84.10 1/s, 5.87 N | 306.3 1/s, 3.83 N | 151.5 1/s, 5.48 N |
| Flight-path gains (a_1, a_2) up / down [1/s] | (5.0, 5.26) / (5.0, 5.25) | (5.0, 3.71) / (5.0, 3.60) | (5.0, 5.07) / (5.0, 5.06) |
| Idle failures, nominal / random above threshold (M1) | 0 / 0 | 0 / 0 | 0 / 0 |
| Hard QP feasible on 4000 samples of S | 68.3 % | 35.5 % | 58.2 % |
| Constraint generation: active vertices | 72 | 50 | 45 |
| M3 budget a_4 m_4 [N/s] | 252.3 | 918.9 | 454.6 |
| M3 covers, accelerometer alone / with thrust error [g] | 0.032 / 0.012 | 0.028 / 0.000 | 0.028 / 0.000 |
| Nominal-polar lift margin for Corollary 2 [N] | 32.1 | 42.3 | 41.7 |
| Smallest lift margin at trim [N] | 11.77 | 11.77 | 11.77 |
| Prop. 4 budget alpha sqrt(c) | 0.107 | 0.0263 | 0.0917 |
| Prop. 4 admissible reference rate [m/s^2] | 0.0111 | none | 0.0110 |
| Prop. 4 corner bias / budget | 446 | 3970 | 1066 |

The M1 and M3 entries of the submitted column are the old-model values of `results/design/meas_family.md`. The smallest lift margin at trim did not change with the model class (same nominal polar and T_idle).

## 14. What the authors should look at

- The certified rate is 0.130 1/s at R_u x 1 (submitted 0.151, v4 0.0368). The gain is as stiff as the submitted one: the rotor command answers 1 deg of flight-path error with 17.5 N (submitted 17.6 N, v4 0.74 N).
- c* = 1.000 is set by the inputs, not by the safe set: rotor command saturation (1.0000) and the rate row at g = 1.42 (1.0000) give the same level, because the volume SDP makes both pairs tight. The lift condition alone allows 2.04 (1.14 with m_4 = 3 N).
- The pitch gain 4.79 comes from Lemma 6 on the pitch-down row (4.790), not from the pitch-row lemma (3.068). Rule S6 takes the larger one, so the text must name both bounds.
- The rate rows keep the hard QP feasible only for |theta| <= 8.50 deg (submitted 16.6 deg, v4 7.44 deg). On the samples of S the hard QP is feasible on 58.2 %, on 95.8 % of the 2428 samples with |theta| <= theta_q, and on all 89 samples within 100 c of the schedule. The 1572 samples where the rate rows and the box have no solution are exactly those with |theta| > theta_q.
- Proposition 4(ii) now gives an admissible reference rate on the whole schedule: |rho_dot| <= 0.0110 m/s^2 (0.0210 below the wing-borne speed). The trim has no bias because g_hat is the nominal g. A 6 to 15 m/s transition at this rate takes 821 s. The 10 s transitions of the simulations reach x~'P x~ = 46.7 (93 c), so safety during them still rests on Theorem 1(b).
- The 3 N of M3 covers 0.028 g of accelerometer error alone on S, and none with the thrust-state error (12.1 N pusher, 9.6 N rotors). On the tube it covers 0.034 g, or 0.021 g with the thrust-state error.
- The M3 lift gain is 151.5 1/s (3.03 per 20 ms tick; v4 306 1/s). M3 should still be checked in the Monte Carlo before it is shown as the worked case.
- Nominal-polar rows would need m_4 = 41.7 N at the M1 gain; the Lemma 6 fixed point 20.7 N is above h_4^min = 5.97 N, so no gain exists. Both exceed the 11.77 N lift margin at trim. The argument of the response letter holds.
- P1 and P2 are physical bounds, not data bounds. Appendix A must say so (results/v5/ident_v5.md Section 3): the rotor lag is not identifiable from this log and the transition fits give 1.0 to 2.0 s; the lower end of 1/kappa comes from the logged PX4 gains, and the one back-transition fit (0.142 s, R^2 0.15) lies outside it.
- Not run on v5: the final evaluation (code_v5/final_eval.py, rules E0 to E9) and the independent checker (code_v5/check_synth_v5.py, which still checks rules K and L and needs P1 and P2 before use).

## 15. Files

| File | What it holds |
|---|---|
| `code_v5/model.py` | model; reads `ident_v5.json`; `trim_sched` with g_hat |
| `code_v5/cert_v5.py` | vertex family, LQR, SDPs, remainder, Proposition 1 check |
| `code_v5/filt_v5.py` | measured-lift rows, Lemma 6 sampling, idleness, feasibility, shortfall parts |
| `code_v5/synth_v5.py` | rules and stages: trim, lmi0, lmibis, volume, verify, region, feas, cor2, cg, prop4, post, report |
| `code_v5/synth_v5_md.py` | this report, from `synth_v5.json` |
| `code_v5/ident/rule_v5.py` | P1 and P2; builds `results/v5/ident_v5.json` from `results/v4/ident_v4.json` |
| `results/v5/synth_v5.json` | every number of this report, the v4 and submitted values (keys `comparison`, `submitted`), the paper macros (key `macros`) |
| `results/v5/controller_v5.json` | K, P, c, g_hat, the schedule table, the M1 and M3 gains and thresholds |
| `results/v5/synth_v5_work/` | one JSON and log per stage, matrices in `.npz`, the feasibility rows |
