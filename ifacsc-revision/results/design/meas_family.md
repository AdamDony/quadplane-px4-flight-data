# Measured-lift family: exact controller, Lemma 6, tightening and design-set test

Written 31 Oct 2026 for the revision of IFACSC-D-26-00899.
Code: `code/sim3_meas.py` (new file; `sim.py`, `sim2.py`, `model.py`, `montecarlo.py` and the `synth*.json` files are unchanged).
Data: `results/design/meas_family.json`. Work files: `results/design/meas_work/` (gains, per-run summaries, logs).
Every number below comes from these runs.

## Short version

1. **The controller is fully specified.** Lift and drag come from the accelerometer, the airspeed, the attitude, the flight-path angle and the two thrust states. Only the lift-curve slope C_Lα stays interval-valued, together with the loop and actuator parameters ζ. The rows are affine in u and multi-affine in (C_Lα, ζ), so 308 rows at the corners suffice. No bound on C_L0, C_D0 or k is used.
2. **Two identities make the lift row simple.** The lift margin is h_4 = m f_⊥ − T_c sin α − (1 − κ_L) m g cos γ, where f_⊥ is the measured specific force normal to the velocity. The rotor thrust drops out. γ̇ and V̇ are measured directly and need no thrust state.
3. **Pitch-gain rule.** The smallest common pitch gain with a common pitch setpoint on [−15, 20] deg at all loop corners is a_p = κ_max (1 − g_lo/g_hi) max(θ_max, −θ_min)/(θ_max − θ_min) = 13/7 = 1.857 1/s. A bisection on the actual rows gives the same value to 1e-11. We use 1.86.
4. **Lemma 6 for this family.** The pitch, angle-of-attack and flight-path rows are idle on the whole tube. The lift rows are idle wherever the measured lift margin is at least m_4 + M_4/a_4 (5.37 N for M1). On 20 000 tube samples: 0 failures at nominal parameters; 0 failures among the 18 606 random-parameter samples above 5.37 N. Every active lift row had a true margin of at most 2.29 N.
5. **One change to Algorithm 2 makes Theorem 1(b) exact.** The bypass also requires the measured lift margin to be above that threshold. In all M1 and M3 design runs this extra test never fired (0 ticks), so their trajectories are the same as with the plain bypass.
6. **M1 (measured lift, pitch gain 1.86) on the design set: no filter-only violation.** 0 of 200 front and 0 of 200 back runs violate. It prevents all 64 corner violations and all 7 preventable near-boundary violations. The input changes on 4.38% of ticks and stage 2 is used once (the gust onset).
7. **Covering a 0.05 g accelerometer error by Corollary 2 uses most of the lift budget.** The tube design margin is 6.45 N. The accelerometer error alone needs m_4 = 4.63 N. With the thrust-state error implied by Z it needs 6.10 N, and Lemma 6 then needs a lift gain of 829 1/s. That variant (M2) causes 4 filter-only violations and 32 corner violations through stage-2 relaxation. It is not usable.
8. **M3 (3 N lift tightening) behaves like M1 with more lift margin.** No filter-only violation, all 71 preventable violations prevented, corner margin ≥ 2.16 N. By Corollary 2 the 3 N covers an accelerometer error of 0.032 g alone, or 0.012 g together with the thrust-state error.
9. **With the errors injected (bias ±0.05 g, thrust states from the nominal actuator model), M1 and M3 still never cause a violation.** With the dangerous sign they reduce but do not remove the Lyapunov violations: M3 prevents 4 of 7 near-boundary cases (M1: 1 of 7), and every deficit stays inside the Proposition 5 bound.
10. **Recommendation: M3** (Section 6). It ties M1 on the counts and keeps 1.27 to 2.75 N more lift margin in each of the 71 preventable cases, and never more than 1.3e-5 N less in any design run. M1 is the alternative if the smallest change matters more; it saves 0.07 percentage points of input changes.

## 1. The controller

### 1.1 Measurement equation

At each 50 Hz tick the controller reads:
* V, the airspeed;
* θ, the pitch angle;
* γ, the air-relative flight-path angle, and α = θ − γ;
* the body-axis specific force f = (f_x, f_up), with f_x forward and f_up = −f_z in FRD axes;
* the thrust-state estimates T̂_c (pusher) and T̂_r (rotor).

The aerodynamic force in body axes is the specific force times the mass minus the thrust:

  X_a = m f_x − T̂_c,   Z_a = m f_up − T̂_r.

Rotating it into the velocity frame gives lift and drag:

  L̂ = X_a sin α + Z_a cos α,   D̂ = −X_a cos α + Z_a sin α,   ĉ_L = L̂/(q̄S),   ĉ_D = D̂/(q̄S),   q̄ = ½ρV².

With exact data these are the true local coefficients of the plant. The check in `sim3_meas.py test` gives a largest difference of 1.3e-15 on 2000 random states, plants and lift scales.

**Two identities.** Write f_⊥ = f_x sin α + f_up cos α and f_∥ = f_x cos α − f_up sin α (the specific force normal and parallel to the velocity). Then

  h_4 = L + T_r cos α − (1 − κ_L) m g cos γ = m f_⊥ − T_c sin α − (1 − κ_L) m g cos γ,
  γ̇ = (f_⊥ − g cos γ)/V,   V̇ = f_∥ − g sin γ.

So the lift margin is a measured quantity. The rotor thrust estimate does not enter it, and the pusher thrust enters only through T_c sin α. In the closed-loop runs the measured margin equals the true one to 4e-14 N.

### 1.2 Rows (analogue of Proposition 2)

For each barrier j the condition is Φ_j = ḣ_j + a_j h_j (order one) or ψ̇_j + a_{j,2} ψ_j (order two), as in `controller_v2.md` Section 2. Evaluate it with the local triple a = (ĉ_L, ĉ_D, c_Lα).

* **Affine in u.** The input enters only through θ̇ = κ(g θ_sp − θ), Ṫ_c = λ_c(β_c T_c,cmd − T_c) and Ṫ_r = λ_r(β_r T_r,cmd − T_r).
* **Multi-affine in (c_Lα, ζ).** The symbolic check of `gains2.py` shows Φ_j has degree at most one in each of c_L, c_D, c_Lα, κ, g, λ_c, β_c, λ_r, β_r. Fixing c_L and c_D at measured numbers keeps degree at most one in the others.
* **Corners suffice.** A multi-affine function attains its minimum over a box at a vertex. So imposing the rows at c_Lα ∈ {C_Lα⁻, C_Lα⁺} = {2.34, 3.90} and at the loop corners of each family gives Φ_j ≥ 0 for every c_Lα in the interval and every ζ ∈ Z.
* **Rows.** Pitch 2 × 4, angle of attack 4 (c_Lα does not enter it), lift 16 × 2, flight path 2 × 64 × 2, rate 8. Total 308.
* **Model class.** The derivation uses C_L, C_D and C_L′ at the current α only. The rows are therefore exact for any plant whose lift and drag are q̄S C_L(α) and q̄S C_D(α) with a differentiable polar, provided C_L′(α) ∈ [C_Lα⁻, C_Lα⁺]. The intervals of C_L0, C_D0 and k are not used.
* **Scope in the simulation plant.** Its post-stall blend lowers the local slope below 2.34 on part of the ticks: 22% of the front and 35% of the back random-plant ticks of M1, and the gust ticks. No stage-1 tick had a negative true barrier condition, in or out of the class (0 / 0 in every group, Section 4).

### 1.3 Error terms and the tightening (Proposition 5, Corollary 2)

**Error model.**
* Accelerometer: f̂ = f + b + n, with |f̂_x − f_x|, |f̂_up − f_up| ≤ ε_f per axis (bias, noise after filtering, vibration). We use ε_f = 0.05 g = 0.49 m/s².
* Thrust states: |T̂_c − T_c| ≤ ē_c and |T̂_r − T_r| ≤ ē_r.

**Effect on the measured quantities.**
* ĥ_4 − h_4 = m(b_x sin α + b_up cos α) − e_c sin α. At most m ε_f(|sin α| + cos α) + ē_c |sin α|. The rotor error does not enter.
* γ̂̇ − γ̇ = (b_x sin α + b_up cos α)/V, and V̂̇ − V̇ = b_x cos α − b_up sin α.
* The thrust errors also enter the barrier conditions through the thrust rates λ(β u − T) and through the small T sin α terms.

**Thrust-state error implied by Z.** The thrust states are propagated from the commands by the nominal actuator model, T̂ ← u + (T̂ − u) e^(−λ̂ Δt). The true actuator has (λ, β) ∈ Z. Along the commands of all 487 M1 design runs, actuator models at a grid of Z (5 rates × 2 gains per channel) give:

| | Pusher | Rotor |
|---|---|---|
| Worst over the Z grid, all design runs (ē) | **9.02 N** (`near_corner192_front_4s`) | **15.63 N** (`nom_gust`) |
| 95th percentile over runs | 5.48 N | 12.01 N |
| Nominal estimator against each run's own plant | 6.74 N | 13.19 N |
| Static part (1 − 1/β) T_max | 7.74 N (T_c ≤ 27.75 N) | 11.93 N (T_r ≤ 67.58 N) |

**Hypothesis H_T (exact form of "Z covers the propagation error").** The true thrust rate λ_t(β_t u − T) lies in the set {λ(β u − T̂) : (λ, β) ∈ Z} at the applied input. In steady state this holds exactly. On the M1 runs it holds on 98.1% of the rotor ticks (excess at most 17.5 N/s) and 80.7% of the pusher ticks (excess at most 0.46 N/s). Under H_T plus that excess, the thrust rates need no tightening beyond the excess. Without H_T the rotor-rate term λ_r ē_r alone is up to 208 N/s.

**Shortfall bound.** δ̄_j is the largest value of (estimated condition − true condition) over the loop corners, both C_Lα ends, the 8 vertices of the input box, the 16 vertices of the error box plus 4 random interior points, and 52 700 states (the M1 design runs every 8th tick, and 4000 tube samples with random plants). The two single-source columns use every 16th tick (28 350 states). It is split into parts so the gain can be solved for exactly: δ̄ ≤ Dḣ + a Dh (order one) and δ̄ ≤ Dg + (a_1 + a_2) Dḣ (order two). The parts (`gains_meas.json` → `M2`):

| Family | Accelerometer 0.05 g only | Thrust error, H_T + excess | Both, H_T + excess | Both, without H_T |
|---|---|---|---|---|
| Lift: Dh [N], Dḣ [N/s] | 4.53, 16.3 | 1.52, 27.3 | 6.05, 41.5 | 6.05, 228.6 |
| Flight path upper / lower: Dg [rad/s²]; Dḣ [rad/s] | 0.164 / 0.150; 0.086 | 1.02 / 1.02; 0 | 1.23 / 1.15; 0.087 | 5.23 / 5.32; 0.087 |
| Angle of attack: Dḣ [rad/s] | 0.086 | 0 | 0.087 | 0.087 |

**Tightening (Corollary 2).** Enforce the rows for h_j − m_j. The right-hand side shifts by a_j m_j (order one) or a_{j,1} a_{j,2} m_j (order two). If sup δ_j ≤ a_j m_j (order one) or ≤ a_{j,1} a_{j,2} m_j (order two), then h_j stays non-negative. The gain itself comes from Lemma 6 for h_j − m_j, so m_j is a fixed point. It is solved exactly: in closed form for order one, m = (Dh + Dḣ h_0/(1.2 M))/(1 + Dḣ/(1.2 M)), and by bisection for order two.

| Error model | m_α [deg] | m_4 [N] (lift gain) | m_γ upper / lower [deg] |
|---|---|---|---|
| Accelerometer 0.05 g only | 0.64 | **4.63** (160) | 2.08 / 2.06 |
| Thrust error only, H_T + excess | 0 | 1.94 (64) | 1.89 / 1.90 |
| Thrust error only, without H_T | 0 | 3.63 (103) | 6.02 / 6.02 |
| Both, H_T + excess (**M2**) | 0.64 | **6.10** (829) | 3.62 / 3.53 |
| Both, without H_T | 0.64 | 6.22 (1297) | 6.85 / 6.91 |

The tube design margin of the lift barrier is 6.45 N (the smallest nominal-polar lift margin on the tube at c = 0.5). Any m_4 close to it forces a very large gain, because Lemma 6 needs a_4 ≥ 1.2 M_4/(6.45 − m_4) with M_4 = 241.6 N/s.

**Proposition 5 without tightening.** With the errors present and no tightening, the guaranteed lower bounds are (`prop5_bounds` in the JSON):

| Variant | Error model | Lift barrier h_4 ≥ [N] | Flight-path barriers h_5, h_6 ≥ [deg] | Angle-of-attack barrier h_3 ≥ [deg] |
|---|---|---|---|---|
| M1 | 0.05 g only | −4.89 | −2.29 | −0.75 |
| M1 | 0.05 g + thrust (H_T) | −6.97 | −4.63 | −0.75 |
| M3 | 0.05 g only | −1.72 | −2.29 | −0.75 |
| M3 | 0.05 g + thrust (H_T) | −3.54 | −4.63 | −0.75 |

The 3 N of M3 covers, by Corollary 2, an accelerometer error of 0.032 g alone, or 0.012 g together with the thrust-state error (first-order scaling of the parts).

### 1.4 The bypass

Algorithm 2 bypasses the QP when x̃ᵀP x̃ ≤ c. For this family the bypass test becomes

  x̃ᵀP x̃ ≤ c   and   ĥ_4 ≥ m_4 + M_4/a_4,

where ĥ_4 is the measured lift margin of Section 1.1. Reason: Lemma 6 gives idleness of the lift rows only above that margin (Section 2). With the extra test, every bypassed tick satisfies all rows, so Theorem 1(b) needs no hypothesis about the bypass. In all M1 and M3 design runs the extra test refused the bypass on 0 ticks. In M2 it did so on 3 ticks in 2 runs.

## 2. Lemma 6 for this family

### 2.1 Pitch-gain rule (closed form)

The upper and lower pitch rows at loop corner (κ, g) read

  κ g θ_sp ≤ κ θ + a(θ_max − θ)   and   κ g θ_sp ≥ κ θ − a(θ − θ_min).

A common setpoint exists iff every lower bound is below every upper bound.
* For θ < 0 the binding pair is the lower row at (κ_max, g_hi) and the upper row at (κ_max, g_lo). The condition is κ_max |θ| (g_hi − g_lo) ≤ a_lo g_lo (θ − θ_min) + a_hi g_hi (θ_max − θ). It is tightest at θ = θ_min, where it reads a_hi ≥ κ_max (1 − g_lo/g_hi)(−θ_min)/(θ_max − θ_min) = **1.393**.
* For θ > 0 the binding pair is the lower row at (κ_max, g_lo) and the upper row at (κ_max, g_hi). The condition is κ_max θ (g_hi − g_lo) ≤ a_lo g_hi (θ − θ_min) + a_hi g_lo (θ_max − θ). It is tightest at θ = θ_max, where it reads a_lo ≥ κ_max (1 − g_lo/g_hi) θ_max/(θ_max − θ_min) = **1.857**.
* Both left sides grow linearly in |θ| and both right sides are affine, so the endpoints bind. With one common gain:

  a_p = κ_max (1 − g_lo/g_hi) max(θ_max, −θ_min)/(θ_max − θ_min) = 5 · 0.65 · 20/35 = 13/7 = 1.857 1/s.

* **Check on the actual rows** (`pitch.json`, θ grid of 0.05 deg): bisection gives 1.857142857. The smallest gap between the bounds is −2e-12 deg at 13/7, +0.057 deg at 1.86 and +2.86 deg at 2.0.
* With the Lemma-6 gains (0.905, 1.840) the closed form gives no common setpoint for θ < −9.29 deg and θ > 19.65 deg.
* With the rate rows added and a_p = 1.86, the rows are jointly feasible only for θ between about −12.8 and 13.6 deg (grid of 0.05 deg; with 2.0: −12.8 to 13.7 deg).
* a_p = 1.86 is above both Lemma-6 lower bounds (0.905 and 1.840), so idleness is kept.

### 2.2 Gains at c = 0.5

Lemma 6 on the gains2 tube sample (46 airspeeds × 600, exact trim, half on the boundary), maxima over the loop corners and the 8 corners of the aerodynamic hull at each sample's α, inflation 1.2. With m = 0 this reproduces `synth2.json` → `gains_rob` exactly.

| Barrier | h_min | M (M_1, M_2) | M1 | M2 | M3 |
|---|---|---|---|---|---|
| Pitch upper / lower | 0.345 / 0.170 rad | 0.260 | 1.86 / 1.86 (Lemma 6: 0.905 / 1.840) | same | same |
| Angle of attack | 0.0777 rad | 0.430 | 6.64 | 7.76 (m = 0.64 deg) | 6.64 |
| Lift | design 6.45 N (nominal polar) | 241.6 N/s | 44.97 | 829.0 (m = 6.10 N) | 84.10 (m = 3 N) |
| Flight path upper | 0.2535 rad | 0.194, 4.99 | (5.0, 5.26) | (5.0, 7.28) (m = 3.62 deg) | (5.0, 5.26) |
| Flight path lower | 0.2534 rad | 0.194, 4.99 | (5.0, 5.25) | (5.0, 7.20) (m = 3.53 deg) | (5.0, 5.25) |
| Lift idle threshold m_4 + M_4/a_4 | | | **5.37 N** | 6.39 N | 5.87 N |

### 2.3 Exact idleness statement

**Lemma 6 (measured lift).** Let the gains be as in 2.2, with a_4 = 1.2 M_4/(h_4^d − m_4). Let x be on the tube x^t(ρ) + L_P(c) and u = u_des. Let the plant polar lie in Θa, so that the measured (c_L, c_D) lie in the aerodynamic hull at α. Then the pitch, angle-of-attack, flight-path, rate and box rows hold at u_des. The lift rows hold at u_des if the measured lift margin satisfies h_4(x) ≥ m_4 + M_4/a_4.

*Idea.* For order one, Φ_4 ≥ −M_4 + a_4(h_4 − m_4), which is non-negative above the threshold. The other families have h_j − m_j ≥ h_j^min − m_j > M_j/a_j on the whole tube, as in the submitted Lemma 6.

**Check on 20 000 fresh tube samples** (interpolated schedule, as the controller uses it):

| Variant | Nominal plant: failures | Random plants in Θa: failures above the threshold | Samples above the threshold | Lift-row activations (all below) | Largest true margin with an active lift row |
|---|---|---|---|---|---|
| M1 | **0 / 20 000** (closest lift row −0.57) | **0** | 18 606 | 132 | 2.29 N |
| M2 | 0 / 20 000 | 0 | 17 951 | 1876 | 6.26 N |
| M3 | 0 / 20 000 | 0 | 18 320 | 564 | 4.50 N |

No pitch, angle-of-attack, flight-path, rate or box row failed on any sample. The smallest true margin among the random samples was −5.33 N. Below the threshold the filter may act, and should.

## 3. Variants

| Name | Definition |
|---|---|
| M0 | `sim2` prop_meas (Lemma-6 pitch gains 0.905 / 1.840, plain bypass). Reference. |
| M1 | Measured lift, common pitch gain 1.86, bypass with the lift test. |
| M2 | M1 + Corollary-2 tightening for 0.05 g per axis and the thrust error (9.02 N, 15.63 N) under H_T + excess: m = 0.64 deg (α), 6.10 N (lift), 3.62 / 3.53 deg (flight path); gains by Lemma 6 for the tightened barriers. |
| M3 | M1 + 3 N lift tightening, lift gain 84.10 by Lemma 6. |
| M1e±, M2e±, M3e± | The same controllers with the errors injected: accelerometer bias ±0.05 g on both axes, thrust states from the nominal actuator model. |

The variants M0 to M3 use exact measurements. That is the setting of every earlier table. The injected-error runs test the sensor hypothesis.

## 4. Design-set results

Design set: 200 fresh plants (seed 20261101) in both transitions from the true trim; the 64 back-transition worst corners (10 s); the 12 near-boundary cases of `montecarlo.md` Section 4; the nominal front, back and gust cases. Diagnostic: runs 193, 199, 205, 274 of the 500-plant set, both transitions. All barriers on the true plant. "Filter only" means the filter violates and the Lyapunov command does not, on the same plant and start.

### 4.1 Random plants, front transition (Lyapunov: 0 of 200 violate, worst lift 7.74 N)

| | M0 | M1 | M2 | M3 |
|---|---|---|---|---|
| Runs with a violation | 0 | **0** | 0 | 0 |
| Filter only / Lyapunov only | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| Worst lift margin [N] | 7.74 | 7.74 | 7.74 | 7.74 |
| Worst flight path max / min [deg] | 2.11 / −1.22 | 2.10 / −1.22 | 2.10 / −1.22 | 2.10 / −1.22 |
| Pitch range [deg] | −7.5 / 0.1 | −7.5 / 0.1 | −7.5 / 0.1 | −7.5 / 0.1 |
| Input changed [% of ticks] (runs) | 8.10 (49) | 7.95 (46) | 7.95 (46) | 7.95 (46) |
| Runs with stage 2 | 0 | 0 | 0 | 0 |

In the front transition every change comes from the lower pitch row (up to 1.3 deg of pitch setpoint). The 46 plants with a change all have an attitude-loop gain g between 0.35 and 0.65; the others have g from 0.48 to 1.0.

### 4.2 Random plants, back transition (Lyapunov: 0 of 200 violate, worst lift 2.85 N)

| | M0 | M1 | M2 | M3 |
|---|---|---|---|---|
| Runs with a violation | 4 (θ lower) | **0** | 4 (lift) | 0 |
| Filter only / Lyapunov only | 4 / 0 | **0 / 0** | 4 / 0 | 0 / 0 |
| Worst lift margin [N] | 3.15 | 3.14 | −3.42 | 3.50 |
| Worst flight path max [deg] | 2.59 | 2.59 | 9.63 | 2.59 |
| Pitch range [deg] | −21.4 / 0.2 | −8.9 / 0.2 | −8.9 / 3.6 | −8.9 / 0.2 |
| Input changed [% of ticks] (runs) | 3.76 (99) | 1.55 (80) | 2.78 (80) | 1.55 (80) |
| Runs with stage 2 (ticks), max t* | 4 (206), 3.16 | 0 | 9 (877), 66.95 | 0 |
| Stage-3 ticks | 2910 | 0 | 0 | 0 |
| Lift margin vs Lyapunov, mean (min / max) [N] | +0.07 (−0.05 / +4.08) | +0.02 (−0.04 / +0.45) | −0.07 (−6.53 / +2.47) | +0.03 (−0.04 / +0.96) |
| Airspeed RMSE mean / max [m/s] | 1.77 / 9.89 | 1.62 / 2.63 | 1.61 / 2.63 | 1.62 / 2.63 |

M0's 4 violations are the pitch-row runaway of `montecarlo.md` Section 3 (runs 104, 109, 132, 150). M2's 4 are lift violations of 0.42 to 0.94 s after 5 to 7.5 s (runs 50, 62, 98, 172): the lift row with gain 829 is infeasible on 171 to 244 ticks, stage 2 relaxes all barrier rows by up to t* = 67, and the margin drops.

### 4.3 Worst corners, back transition (Lyapunov: 64 of 64 violate, worst lift −1.50 N)

| | M0 | M1 | M2 | M3 |
|---|---|---|---|---|
| Runs with a violation | 0 | **0** | 32 (lift) | 0 |
| Prevented (Lyapunov only) | 64 | **64** | 32 | 64 |
| Worst lift margin [N] | 0.06 | 0.06 | −4.10 | **2.16** |
| Lift margin vs Lyapunov, mean (min / max) [N] | +1.40 (+1.02 / +1.78) | +1.40 (+1.02 / +1.80) | +1.44 (−4.01 / +5.76) | +3.44 (+2.60 / +4.29) |
| Worst flight path max [deg] | 0.60 | 0.60 | 13.37 | 0.60 |
| Input changed [% of ticks] | 0.82 | 0.82 | 22.37 | 1.21 |
| Runs with stage 2 (ticks) | 0 | 0 | 64 (6365) | 0 |

### 4.4 Near-boundary and nominal cases

Minimum true lift margin [N] (time with h_4 < 0 [s]); [ticks with an input change, stage-2 ticks].

| Case | Lyapunov | M0 | M1 | M2 | M3 |
|---|---|---|---|---|---|
| Worst MC run, back (run 237) | +2.24 | +2.34 [5, 0] | +2.32 [5, 0] | +4.90 [8, 3] | +3.25 [8, 0] |
| Worst MC run, front (run 118) | +7.52 | +7.52 [302, 0] | +7.52 [299, 0] | +7.52 [299, 0] | +7.52 [299, 0] |
| Nominal plant, 4 s front | +10.71 | +10.71 [11, 0] | +10.71 [0, 0] | +10.71 [0, 0] | +10.71 [0, 0] |
| Nominal plant, 4 s back | +10.66 | +10.66 [0, 0] | +10.66 [0, 0] | +10.66 [0, 0] | +10.66 [0, 0] |
| Worst corner, back, 10 s | **−1.50 (0.12)** | +0.06 [9, 0] | **+0.06** [8, 0] | +4.17 [15, 6] | +2.79 [12, 0] |
| Worst corner, back, 4 s | **−1.50 (0.12)** | +0.06 [9, 0] | **+0.06** [8, 0] | +4.17 [15, 6] | +2.79 [12, 0] |
| Worst corner for the front, 4 s | +6.43 | +6.43 [584, 0] | +6.43 [583, 0] | +6.43 [583, 0] | +6.43 [583, 0] |
| Back, start in a 4 deg climb | **−0.46 (0.20)** | +1.84 [38, 0] | **+1.84** [37, 0] | +5.36 [59, 10] | +3.56 [47, 0] |
| Back, start in a 6 deg climb | **−4.27 (0.58)** | +1.06 [61, 0] | **+1.06** [59, 0] | +4.48 [113, 25] | +3.32 [69, 0] |
| Back, start in an 8 deg climb | **−8.06 (0.76)** | +0.55 [77, 0] | **+0.55** [76, 0] | +3.99 [134, 32] | +3.30 [85, 0] |
| Back, 6 deg climb, 4 s | **−4.27 (0.58)** | +1.06 [58, 0] | **+1.06** [58, 0] | +4.48 [91, 17] | +3.32 [64, 0] |
| Front, start in a 4 deg climb | **−15.83 (0.20)** | +2.54 [18, 0] | **+2.54** [18, 0] | +4.01 [43, 12] | +4.40 [22, 0] |
| Nominal front | +11.43 | +11.43 [0, 0] | +11.43 [0, 0] | +11.43 [0, 0] | +11.43 [0, 0] |
| Nominal back | +11.52 | +11.52 [0, 0] | +11.52 [0, 0] | +11.52 [0, 0] | +11.52 [0, 0] |
| Gust (33% lift loss, 5 to 7 s) | **−11.93 (0.18)** | −11.93 (0.02) [9, 1] | **−11.93 (0.02)** [9, 1] | −11.93 (0.02) [17, 16] | −11.93 (0.02) [14, 1] |

* No near-boundary or nominal case has a violation of any other barrier, for any variant.
* In the climb starts the flight path never exceeds its initial 4, 6 or 8 deg.
* Gust, M1: stage 2 at the onset tick only (t* = 1.27). The input changes on 9 ticks from 5.00 to 5.16 s, with up to +96.5 N of rotor command. The −11.93 N is the jump at the onset tick, which no controller can prevent because thrust is a state. The plant is outside the class during the gust (slope 0.67 C_Lα = 2.09).

### 4.5 Diagnostic runs 193, 199, 205, 274 (500-plant set), both transitions

| | Lyapunov | M0 | M1 | M2 | M3 |
|---|---|---|---|---|---|
| Runs with a violation (of 8) | 0 | 3 (θ lower, pitch to −20.7 deg) | **0** | 0 | 0 |
| Input changed [% of ticks] | | 37.77 | 0.00 | 0.00 | 0.00 |
| Worst lift margin [N] | 6.85 | 9.25 | 6.85 | 6.85 | 6.85 |

These are the runs where the submitted rows with pitch gain 2 climbed to 74 deg (nominal-aero lift row). The measured-lift rows see the plant's own lift and never act in them.

### 4.6 Measurement errors injected

Subset: the 50 first design plants in both transitions (100 runs), the 64 corners, the 12 near-boundary cases, the 3 nominal cases and the 8 diagnostic runs (187 runs per variant). Errors: accelerometer bias of +0.05 g (e+, the lift looks about 4 N larger than it is) or −0.05 g (e−) on both body axes, and thrust states from the nominal actuator model driven by the applied commands. The columns M1, M2, M3 repeat the exact-measurement runs on the same subset.

| | M1 | M1e+ | M1e− | M2 | M2e+ | M2e− | M3 | M3e+ | M3e− |
|---|---|---|---|---|---|---|---|---|---|
| Random plants (100): violations / filter only | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 2 / **2** | 0 / 0 | 0 / 0 | 0 / 0 |
| Random plants: worst lift [N] | 3.14 | 3.14 | 4.30 | 5.56 | 3.14 | −2.86 | 3.50 | 3.14 | 6.70 |
| Random plants: worst flight path [deg] | 2.29 | 2.29 | 2.29 | 2.29 | 2.29 | 17.18 | 2.29 | 2.29 | 2.29 |
| Random plants: input changed [%] / runs with stage 2 | 6.71 / 0 | 6.71 / 0 | 6.72 / 0 | 6.72 / 1 | 6.71 / 0 | 14.96 / 19 | 6.72 / 0 | 6.71 / 0 | 6.75 / 0 |
| Corners (64): violations / prevented | 0 / 64 | 48 / 16 | 0 / 64 | 32 / 32 | 22 / 42 | 27 / 37 | 0 / 64 | 48 / 16 | 0 / 64 |
| Corners: worst lift [N] (Lyapunov −1.50) | 0.06 | −1.32 | 3.36 | −4.10 | −1.91 | −4.52 | 2.16 | −0.96 | 4.37 |
| Near-boundary (Lyapunov violates 7 of 12): violations / prevented | 0 / 7 | 6 / 1 | 0 / 7 | 0 / 7 | 0 / 7 | 0 / 7 | 0 / 7 | 3 / 4 | 0 / 7 |
| Near-boundary: worst lift [N] | 0.06 | −2.11 | 3.56 | 3.99 | 0.35 | 2.92 | 2.79 | −0.96 | 6.41 |
| Gust: time with h_4 < 0 [s] (Lyapunov 0.18) | 0.02 | 0.18 | 0.02 | 0.02 | 0.02 | 0.02 | 0.02 | 0.16 | 0.02 |
| Filter-only violations, all 187 runs | 0 | **0** | **0** | 0 | 0 | **2** | 0 | **0** | **0** |
| Largest true thrust-estimate error, pusher / rotor [N] | 6.74 / 13.19 | 6.74 / 13.19 | 6.74 / 12.88 | 6.74 / 16.53 | 6.74 / 16.15 | 7.43 / 17.14 | 6.74 / 13.19 | 6.74 / 13.19 | 6.74 / 12.78 |

Near-boundary detail, minimum true lift margin [N] (time below 0 [s]):

| Case | Lyapunov | M1e+ | M1e− | M3e+ | M3e− |
|---|---|---|---|---|---|
| Worst corner, back, 10 s and 4 s | −1.50 (0.12) | −1.32 (0.12) | +3.56 | −0.96 (0.10) | +6.41 |
| Back, 4 deg climb | −0.46 (0.20) | +1.01 | +4.50 | +1.01 | +6.92 |
| Back, 6 deg climb (10 s and 4 s) | −4.27 (0.58) | −1.29 (0.46) | +4.13 | +0.19 | +6.78 |
| Back, 8 deg climb | −8.06 (0.76) | −2.11 (0.78) | +4.10 | −0.20 (0.30) | +6.88 |
| Front, 4 deg climb | −15.83 (0.20) | −1.62 (0.22) | +6.62 | +0.28 | +8.37 |

What this shows.
* **M1 and M3 never cause a violation, with or without the errors.** 0 filter-only violations in all 4 × 187 error runs of M1 and M3 (both signs).
* **With the dangerous bias (e+), they reduce the Lyapunov deficits but do not remove all of them.** Climb start, front: −15.83 N → −1.62 N (M1) and +0.28 N (M3). 8 deg climb, back: −8.06 → −2.11 (M1) and −0.20 N (M3).
* **Every deficit stays inside the Proposition 5 bound of Section 1.3** (M1: −4.89 N for the accelerometer error, −6.97 N with the thrust error; M3: −1.72 N and −3.54 N). The largest observed are −2.11 N (M1e+) and −0.96 N (M3e+).
* **With the conservative bias (e−) both prevent everything.** The worst corner margin is 3.36 N (M1e−) and 4.37 N (M3e−).
* **M2 is not robust.** Under e− it has 2 filter-only violations (back runs 12 and 17: flight path 15.6 and 17.2 deg, and lift −2.87 N in run 12; stage 2 with t* up to 88). Its own commands also drive the rotor-estimate error to 16.5 to 17.1 N, above the 15.63 N it was designed for.
* In these runs the true barrier condition is negative on some stage-1 ticks (M1e+: 283 in class, 13 out of class; M3e+: 143 and 7). That is the shortfall δ that Proposition 5 bounds.

### 4.7 Totals over the design set (479 runs without the diagnostic runs; Lyapunov violates in 72)

| | M0 | M1 | M2 | M3 |
|---|---|---|---|---|
| Runs with a violation | 5 | **1** (gust) | 37 | 1 (gust) |
| Filter only | 4 | **0** | 4 | 0 |
| Lyapunov only (prevented) | 71 | **71** | 39 | 71 |
| Both | 1 | 1 | 33 | 1 |
| Input changed [% of ticks] (runs) | 5.37 (224) | **4.38** (201) | 7.83 (201) | 4.45 (201) |
| Runs with stage 2 (ticks) | 5 (207) | **1 (1)** | 82 (7369) | 1 (1) |
| Worst flight path [deg] | 8.0 (climb-8 start) | 8.0 | 13.37 | 8.0 |

**Theory checks in the runs (M1, M3).** 0 stage-1 ticks with a negative true barrier condition, inside or outside the class. 0 bypassed ticks with a negative true condition. 0 stage-2 ticks without an infeasibility certificate, 0 stage-1 retries, 0 solver failures (same counters as `montecarlo.md`).

## 5. Implementation on PX4

* **Specific force.** `vehicle_acceleration` (field `xyz`, FRD body axes, m/s²). It is the accelerometer output after the estimator's bias correction and the IMU low-pass filter (`IMU_ACCEL_CUTOFF`, default 30 Hz), and it includes the gravity reaction, so it is the specific force f. Set f_x = xyz[0] and f_up = −xyz[2]. Average the samples over each 20 ms tick.
* **Lever arm.** If the IMU is not at the centre of gravity, subtract ω̇ × r + ω × (ω × r), with `vehicle_angular_velocity` (`xyz`, `xyz_derivative`) and the IMU offset r (`EKF2_IMU_POS_X/Y/Z`).
* **Attitude and flight path.** θ from `vehicle_attitude` (`q`). γ from `vehicle_local_position` (`vx`, `vy`, `vz`) minus the wind estimate of the `wind` topic, as the paper already does for the scheduling variable. V from `airspeed_validated`.
* **Thrust states.** Propagate them from `actuator_motors` through the nominal actuator model, as in the submitted paper. If ESC telemetry is available (`esc_status`, `esc_rpm`), a static thrust map from RPM removes the lag mismatch part of the error.
* **Rate.** The controller runs at 50 Hz. The 30 Hz IMU filter adds a few milliseconds of delay. That delay, noise and vibration are part of the stated bound ε_f.
* **Cost.** The rows are built from the same core as the hull rows; the measured-lift QP took 1.57 ms mean in `sim2_timing.json` (308 rows).

## 6. Recommendation by the pre-stated criteria

1. **No filter-only violation.** M1 and M3: 0 on the whole design set and the diagnostic runs, and 0 in all 4 × 187 of their runs with injected errors. M0: 4 + 3 (pitch rows). M2: 4 (stage-2 relaxation of the lift row with gain 829), and 2 more with injected errors.
2. **Prevents the Lyapunov violations as well as possible.** M1 and M3 both prevent all 71 preventable ones (64 corners, 7 near-boundary). The gust onset tick is not preventable. M3 does it with more margin: corners ≥ 2.16 N against 0.06 N, near-boundary ≥ 2.79 N against 0.06 N, and 1.27 to 2.75 N more in each of the 71 cases. With the dangerous accelerometer bias injected, M3 still prevents 4 of the 7 near-boundary violations and M1 only 1, and M3's worst deficit is −0.96 N against −2.11 N. M2 prevents only 39 of 71.
3. **Theory.** M1 and M3 keep Lemma 6 (restated with the lift threshold), Theorem 1(b) (with the gated bypass, C_L′ in the interval and exact measurement) and Proposition 5 / Corollary 2 (bounds in 1.3; every observed deficit with injected errors lies inside them). For M3 the 3 N has an exact meaning by Corollary 2. M2 keeps them formally, but its lift gain of 829 1/s is far beyond what a 50 Hz sampled implementation supports (a·Δt = 16.6), and its own commands exceed the thrust error it was designed for.
4. **Fewest input changes and stage-2 ticks.** M1: 4.38% of ticks, 1 stage-2 tick. M3: 4.45%, 1 tick. M2: 7.83%, 7369 ticks.
5. **Smallest change to the submitted controller.** M1: measured aerodynamics in the rows, pitch gains 1.86, one test added to the bypass. M3: the same plus the 3 N lift tightening that the submitted paper already names (and that `WRITING_GUIDE.md` G.3 keeps for the submitted family).

**Best: M3.** It ties M1 on criteria 1 and 3 and on the count of criterion 2, and it is better on the quality of criterion 2: larger margins in every preventable case and more prevented cases when the sensor error is present. It loses to M1 only on criterion 4, by 0.07 percentage points of input changes with the same single stage-2 tick, and on criterion 5 by the tightening itself. If criterion 2 is read as a count only, M1 and M3 tie and M1 wins on criteria 4 and 5. Covering a full 0.05 g error by Corollary 2 is not possible with this lift budget (M2).

**Exact statements to use in the paper for M3.**
* Rows: Proposition 2 with (c_L, c_D) from the specific force and c_Lα at its two ends, times the corners of Z (Section 1.2).
* Lemma 6: gains of Section 2.2 (pitch 1.86, angle of attack 6.64, lift 84.10 for h_4 − 3 N, flight path (5.0, 5.26) and (5.0, 5.25)). The lift rows are idle at u_des wherever the measured lift margin is at least 5.87 N.
* Algorithm 2: bypass iff x̃ᵀP x̃ ≤ c and the measured lift margin is at least 5.87 N.
* Theorem 1(b) hypotheses: the plant's local lift slope lies in [2.34, 3.90] along the trajectory (no other aerodynamic bound); the specific force and thrust states are exact; the thrust rate satisfies H_T; the hard QP is feasible at every non-bypassed tick (true on all design runs except the gust onset tick).
* Corollary 2: the 3 N lift tightening keeps h_4 ≥ 0 for a lift-condition shortfall up to a_4 · 3 N = 252 N/s. That covers an accelerometer error of 0.032 g per axis, or 0.012 g together with the thrust-state error implied by Z under H_T.
* Proposition 5: for a 0.05 g error (with the thrust error under H_T), the guaranteed bounds are h_4 ≥ −1.72 N (−3.54 N), flight path within 2.29 deg (4.63 deg) of its bound, and α within 0.75 deg of its bound.

## 7. Reproduction

From `ifac-jsc/code`, venv Python, `OPENBLAS_NUM_THREADS=1`, at most 4 worker processes (`MEAS_NPROC`).
1. `python sim3_meas.py test` (measurement identity; M0 reproduces `sim2` prop_meas to 9e-13 in the state and 2e-11 in the input).
2. `python sim3_meas.py pitch` (pitch rule, `pitch.json`).
3. `python sim3_meas.py gains` (Lemma-6 gains of M1 and M3, idleness on 2 × 20 000 samples, `gains_meas.json`).
4. `python sim3_meas.py runs lyap,M0,M1,M3` (design set, about 12 min per filter variant on 4 processes).
5. `python sim3_meas.py margins` (thrust-state error from the M1 runs and the shortfall parts without H_T), then `python sim3_meas.py margins2` (H_T check, parts under H_T, exact fixed points, M2 gains and idleness).
6. `python sim3_meas.py runs M2`, then `python sim3_meas.py runs M1e+,M1e-,M2e+,M2e-,M3e+,M3e- err` (injected errors on the subset).
7. `python sim3_meas.py report` writes `results/design/meas_family.json`; `python sim3_meas.py tables` prints the tables of Sections 4.1 to 4.5; `python sim3_meas_errtable.py` prints the tables of Section 4.6 and writes `meas_work/err_summary.json`.
