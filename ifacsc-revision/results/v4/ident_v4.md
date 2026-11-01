# Table 3 (model class), version 4

For the major revision of IFACSC-D-26-00899.
Code: `code_v4/ident/ident_v4.py` (all computations) and `code_v4/ident/ident_v4_md.py` (this report). One run, 625 s, at most 6 processes.
Numbers: `results/v4/ident_v4.json` and, for the two other readings of Section 5, `results/v4/ident_v4_alt.json`. Every number below is in one of these files. Stage files are in `results/v4/ident_v4_work/`.
The script reads the raw logs, the CSV export and `results/v3/`. It writes only into `results/v4/`.
The code in `code_v4/ident/` is a copy of `code_v3_ident/reident.py`, `code/data.py`, `code/model.py` and `code/archive/` with the paths repointed.

## 1. Result in short

- The script recomputes every v3 fit from the raw log. Wind, aerodynamic fit, hover balance, attitude fits and the window estimates differ from `ident_v3.json` by 0.
- The nominal values are those of v3. The intervals of C_L0, C_D0, C_Lalpha, k, k_c, k_r, g, beta_c, beta_r and 1/lambda_c are those of v3. Recomputed by the rule, they differ from the v3 keys by 0.
- 1/kappa is 0.14 to 2.26 s, so kappa is 0.442 to 7.143 1/s. In v3 it was 0.05 to 2.26 s, with kappa up to 20 1/s.
- The PX4 parameters of the log give an angle gain of 6.00 1/s for the multicopter loop and 1.67 1/s for the fixed-wing loop. The argument of Section 4 then bounds kappa by 6.00 1/s, or 1/kappa by 0.167 s.
- This bound excludes the in-scope back-transition fit (0.142 s). So the stated fallback applies: the lower end is the smallest of 0.2 s and every in-scope point estimate, 0.14 s.
- 1/lambda_r is 0.075 to 1.49 s. In v3 it was 0.075 to 1.00 s (after the rounding correction).
- The joint fit of the lag and the rotor-map gain gives a longer lag, not a shorter one. On the front window it gives 1.489 s, identified (3-sigma interval 0.99 to 1.99 s). It enters R2 (c) and sets the upper end.
- On the back window, the window of the v3 upper end, the joint fit gives 1.814 s. It is in scope but not identified (3-sigma interval 0.56 to 3.07 s), so it does not enter.
- With the joint refit on the back window only, no estimate would enter and 1/lambda_r would stay 0.075 to 0.225 s. Rule L, fixed before the run, refits both windows. This alternative is in `ident_v4_alt.json` and is not used.
- In v3 the rotor-lag interval alone decided whether a common P exists (`results/v3/synth_v3.md` Section 5). Algorithm 1 has not been run on these intervals.
- Assumption 2 holds for the inputs and for the safe set. The rate bound does not hold: the commanded pitch rate at the trim reaches 42.2 deg/s at 15 m/s, against 40.0 deg/s. It exceeds the bound from 14.87 m/s.
- Archive: C_L0 of 7 of the 14 cruise flights and C_D0 of 14 of 14 lie inside Theta_a. These are the v3 counts.

## 2. The rule

The rule was written into the header of `ident_v4.py` before the script computed any number. It is the v3 rule with the verifier's corrections and two new parts, K and L.

- R1. The nominal value is the primary fit on the logged stamps: the cruise for C_L0, C_D0, k_c, kappa and g, and the take-off hover for k_r. Parameters without a primary fit keep their anchor (CFD, or the assumed lag).
- R2. The interval is the smallest interval that contains three things:
  - (a) the nominal value +- 3 HAC standard errors;
  - (b) the 10th to 90th percentile of the same estimator on consecutive windows of the primary segment;
  - (c) every in-scope estimate from the other segments of sess006.
- An estimate is in scope only if it lies strictly inside the admissible domain of its parameter.
- Every output-error segment fit also needs R^2 > 0. This now holds for the transition fits too. There R^2 is pooled over airspeed and flight path: R^2 = 1 - J/2, with J the fit cost.
- A hover segment enters only if it lasts at least 20 s. This is the hover rule of `archive.py`.
- An interval end is bounded by the flight data only if the R2 term that sets it lies inside the domain. Where it does not, rule K or rule L sets it. The domain completion of v3 is removed.
- R3. Aerodynamic entries are symmetric about the nominal value.
- R4. Stated intervals (C_Lalpha and k +-25 %, k_r +-15 %, the assumed lags) are kept and widened where R2 is wider.
- R4 condition for C_Lalpha and k. A flight interval replaces or widens the stated CFD interval only if it excludes zero. A flight interval that contains zero does not identify the parameter.
- R5. beta = k / k_nominal. kappa = 1 / time constant.
- R6. Interval ends set by data are rounded outward. Every time constant is rounded to 0.01 s, the actuator lags included. A stated end is kept as stated.

Rule K (lower end of 1/kappa):

- K1. Read MC_PITCH_P, MC_PITCH_TC, FW_P_TC, MC_PITCHRATE_I and FW_PR_I from the parameter records of the raw log.
- K2. The multicopter angle gain is K_mc = MC_PITCH_P x 0.2 s / MC_PITCH_TC. The fixed-wing angle gain is K_fw = 1 / FW_P_TC. kappa_phys is the larger one.
- K2. Section 4 gives the argument for this bound.
- K3. The bound is used if every parameter is present with one value, both integral gains are positive, and 1/kappa_phys is at most every in-scope point estimate of 1/kappa. Then the lower end is 1/kappa_phys, rounded down.
- K4. Otherwise the lower end is the smallest of 0.2 s (the published lower end) and every in-scope point estimate, rounded down.
- K5. The upper end is the R2 result. It lies inside the domain.
- The in-scope point estimates are the primary cruise fit and the in-scope segment fits of R2 (c). The window estimates enter through their percentiles, as before.

Rule L (1/lambda_r):

- L1. On each validation window, fit the rotor lag and the gain k_r of the rotor map of `model.py` jointly. The map is T_r,cmd = k_r r, with r the normalised mean rotor output. The fit is the output-error fit of Section 2.6.4 with the cost of v3.
- L1. The lag is profiled on the v3 grid, 0.02 to 2.0 s in steps of 0.04 s. At each lag the gain is minimised. A joint least-squares refinement starts from the best profile point.
- L2. In scope: both estimates strictly inside their domains (lag 0.02 to 2.0 s, gain ratio 0.3 to 3.0) and pooled R^2 > 0.
- L3. Identified: the profile minimum lies at an interior grid point, and the lag +- 3 HAC standard errors lies strictly inside the lag domain.
- L4. R2 (c) uses the joint estimates that pass L2 and L3. The interval is the hull of the stated 0.075 to 0.225 s and these estimates.
- L5 and L6. The one-parameter fits of v3 and a fit with a curved rotor map are reported. They are not used.

Why L3 uses the 3-sigma interval. R2 (a) uses 3 HAC errors as its statistical margin. An estimate whose 3-sigma interval leaves the domain does not bound that end. This is the same test that marks the lower end of 1/kappa as not bounded by the data.

## 3. Table 3

| Parameter | Estimate | Interval | Source | Rule |
|---|---|---|---|---|
| m, S | 8.0 kg, 0.584 m^2 | - | scale, CAD | not estimated |
| C_L0 | 1.139 | 1.051 to 1.227 (+-0.088) | cruise lift balance | R2 (a, b), R3; lower end: b; upper end: b |
| C_Lalpha [1/rad] | 3.12 | 2.34 to 3.90 (+-25 %) | CFD and lifting line | R4: flight interval -0.10 to 2.81 contains zero, so the stated interval is kept |
| C_D0 | 0.185 | 0.045 to 0.325 (+-0.140) | airspeed equation, logged pusher | R2 (a, b), R3; lower end: b; upper end: a |
| k | 0.060 | 0.045 to 0.075 (+-25 %) | CFD Oswald factor | R4: flight interval -0.002 to 0.064 contains zero, so the stated interval is kept |
| k_c [N] | 37.4 | 17.7 to 46.7 | airspeed equation, logged pusher; transition fits | R2 (a, b, c); lower end: b; upper end: a |
| k_r [N] | 118.8 | 101.0 to 136.7 (+-15 %) | hover balance (take-off hover); transition fits | R2 (a, b, c), R4; lower end: stated; upper end: stated; final hover 2.3 s, shorter than 20 s, out of scope |
| 1/kappa [s] | 0.55 | 0.14 to 2.26 | attitude fit, cruise; transition segments; PX4 parameters | lower end: rule K4: hull of the published lower end 0.2 s and the in-scope point estimates; upper end: R2 (a) |
| g | 0.65 | 0.20 to 1.42 | attitude fit, cruise; transition segments | R2 (a, b, c); lower end: a; upper end: b |
| 1/lambda_c [s] | 0.5 | 0.25 to 0.75 | assumed | R4: both transition fits at the domain bound, so the stated interval stays |
| 1/lambda_r [s] | 0.15 | 0.075 to 1.490 | assumed; joint transition fits (rule L) | rule L: hull of the stated interval and joint fit, front window |
| beta_c | 1 | 0.474 to 1.246 | from k_c | R5 |
| beta_r | 1 | 0.850 to 1.150 | from k_r | R5 |

Wind (a reconstruction quantity, not in Theta_a): (1.28, -3.77) m/s.

In `model.py` form (keys in `ident_v4.json`, key order of `model.py`):

- HALF: C_L0 0.088, C_Lalpha 0.780, C_D0 0.140, k 0.0151.
- KAPPA_INT (0.442, 7.143); GAIN_INT (0.20, 1.42).
- BETAC_INT (0.474, 1.246); BETAR_INT (0.850, 1.150).
- LAMC_INT (1.333, 4.000); LAMR_INT (0.671, 13.333).
- NOM: C_L0 1.139, C_Lalpha 3.122, C_D0 0.185, k 0.060, k_c 37.4 N, k_r 118.8 N, kappa 1.823 1/s, g 0.646, tau_c 0.5, tau_r 0.15, c_th 0.

## 4. The attitude-loop speed (rule K)

The log holds 1536 parameter records. The firmware tag is `airrails_v2.1.12-beta.3`. Each parameter below has one record.

| Parameter | Value | Meaning |
|---|---|---|
| MC_PITCH_P | 6 | multicopter pitch angle gain [1/s] |
| MC_PITCH_TC | 0.2 | multicopter pitch time constant [s]; 0.2 s leaves the gain unscaled |
| MC_PITCHRATE_P | 0.19 | multicopter pitch-rate P gain |
| MC_PITCHRATE_I | 0.002 | multicopter pitch-rate I gain |
| MC_PITCHRATE_FF | 0 | multicopter pitch-rate feedforward |
| MC_PITCHRATE_MAX | 120 | multicopter pitch-rate limit [deg/s] |
| FW_P_TC | 0.6 | fixed-wing pitch time constant [s] |
| FW_PR_P | 0.08 | fixed-wing pitch-rate P gain |
| FW_PR_I | 0.02 | fixed-wing pitch-rate I gain |
| FW_PR_FF | 0.5 | fixed-wing pitch-rate feedforward |
| FW_P_RMAX_POS | 45 | fixed-wing pitch-rate limit up [deg/s] |
| FW_P_RMAX_NEG | 45 | fixed-wing pitch-rate limit down [deg/s] |
| VT_TYPE | 2 | VTOL type (2: standard) |
| VT_ARSP_BLEND | 6 | airspeed where the blend starts [m/s] |
| VT_ARSP_TRANS | 13 | transition airspeed [m/s] |

So K_mc = 6.00 1/s and K_fw = 1/0.60 s = 1.667 1/s. kappa_phys = 6.00 1/s, and 1/kappa_phys = 0.167 s.

Why the cascade cannot track faster than kappa_phys:

- Each PX4 angle loop is proportional. The pitch-rate setpoint is K (theta_sp - theta).
- Both rate loops have integral action (MC_PITCHRATE_I and FW_PR_I are positive). In steady state the pitch rate equals its setpoint.
- Write the closed rate loop as q = L(s) (theta_sp - theta). Its low-frequency gain is L(0) = K.
- With theta' = q, the pitch response to the setpoint is T(s) = L(s) / (s + L(s)). Its DC gain is one.
- The mean delay of T is the first moment of its impulse response divided by its integral. It equals the derivative of 1/T = 1 + s/L(s) at s = 0, which is 1/L(0) = 1/K.
- This holds for any lag in the rate loop, the actuators and the airframe. Those lags change the higher moments only.
- A pitch stiffness of the airframe lowers L(0). A rate limit lowers the commanded rate. Neither makes the response faster.
- During the blend both controllers act on the pitch. At low frequency their integrators set L(0) to a weighted mean of K_mc and K_fw, with weights from the blend and the integral gains. So L(0) is at most kappa_phys.
- The model theta' = kappa (g theta_sp - theta) has mean delay 1/kappa, for any g. A first-order model with the mean delay of the cascade therefore has kappa <= kappa_phys.
- The argument assumes the cascade structure of stock PX4. The firmware is a fork, and its source was not checked.

Check on the log (K6, not used). The slope of the logged pitch-rate setpoint against the pitch error, at bank below 5 deg:

| Segment | Samples | Slope [1/s] | R^2 |
|---|---|---|---|
| cruise_fw | 368 | 1.67 | 1.00 |
| front_fw | 110 | 1.61 | 0.89 |
| front_mc | 184 | 4.20 | 0.78 |
| back_mc | 67 | 1.77 | 0.14 |

- In cruise the slope is 1.669 1/s. 1/FW_P_TC is 1.667 1/s. The fixed-wing parameter is the gain in use.
- In the multicopter segments the slope is 4.20 1/s on the front (R^2 0.78) and 1.77 1/s on the back (R^2 0.14). Both lie below MC_PITCH_P.
- The multicopter loop acts on a quaternion error, so a slope on the Euler pitch error is only a check.

The fits against the bound:

| In-scope point estimate | 1/kappa [s] | Inside the parameter bound |
|---|---|---|
| cruise_fw (primary) | 0.548 | yes |
| front_fw | 0.544 | yes |
| back_mc | 0.142 | no |

- The back-transition fit gives 0.142 s. That is faster than the bound, 0.167 s. Its R^2 is 0.15.
- The least-squares fit is not a moment match. On a short window it can return a faster rate than the mean delay of the cascade.
- The rule requires the bound to contain every in-scope fit. It does not, so K4 applies.
- K4 gives the smallest of 0.2 s and the point estimates (0.548, 0.544, 0.142 s). That is 0.142 s, rounded down to 0.14 s.
- The upper end, 2.26 s, is the v3 result. It comes from term (a) and lies inside the domain.
- Term (a) alone gives -1.15 to 2.25 s. Its lower end is outside the domain, so the data do not bound the lower end.

## 5. The rotor lag (rule L)

The log has 0 ESC rows and 0 RPM rows. The rotor speed is not logged. The logged motor outputs are the four PWM commands of OUT0. They define r, the input of the map. So the lag cannot be fitted from command to rotor speed.
THR_MDL_FAC is 0. PX4 applies no thrust curve to the rotor outputs.

One-parameter fits of v3, recomputed (L5, not used):

| Window | 1/lambda_r [s] | R^2 V | R^2 gamma | R^2 pooled | In scope under R2 |
|---|---|---|---|---|---|
| front | 0.772 | 0.91 | -0.92 | -0.002 | no |
| back | 0.996 | 0.73 | 0.91 | 0.818 | yes |

Joint fits of the lag and the rotor-map gain (L1 to L4):

| Window | 1/lambda_r [s] | k_r [N] | J (at nominal) | R^2 pooled | lag +- 3 HAC errors [s] | Profile minimum interior | In scope (L2) | Identified (L3) |
|---|---|---|---|---|---|---|---|---|
| front | 1.489 | 106.2 | 0.313 (2.095) | 0.844 | 0.99 to 1.99 | yes | yes | yes |
| back | 1.814 | 150.3 | 0.330 (1.345) | 0.835 | 0.56 to 3.07 | yes | yes | no |

- Front window: the profile cost runs from 0.313 to 1.075 over the lag grid. Its minimum is at 1.50 s. The HAC error of the lag is 0.167 s, the HAC correlation of lag and gain is -0.02.
- Back window: the profile cost runs from 0.330 to 0.885 over the lag grid. Its minimum is at 1.82 s. The HAC error of the lag is 0.419 s, the HAC correlation of lag and gain is 1.00.
- A finite-difference step three times larger gives the 3-sigma intervals 0.99 to 1.99 s (front) and 0.56 to 3.07 s (back). The test outcome is the same.

Curved rotor map (L6, not used). T_r,cmd = k_r [(1 - f) r + f r^2 / r_h], with f between 0 and 1:

| Window | 1/lambda_r [s] | k_r [N] | f | R^2 pooled | lag +- 3 HAC errors [s] |
|---|---|---|---|---|---|
| front | 2.000 | 107.1 | 0.939 | 0.867 | 1.37 to 2.63 |
| back | 1.277 | 163.7 | 1.000 | 0.844 | 0.78 to 1.77 |

What the joint fits show:

- Front window. The gain alone lowers the cost from 2.095 to 0.913 (the v3 gain fit). At the fitted gain the lag lowers it further, to 0.313.
- The front optimum is 1.489 s with k_r = 106.2 N. R^2 is 0.91 for the airspeed and 0.78 for the flight path.
- The front profile cost is 0.924 at 0.14 s, 0.376 at 0.98 s and 0.313 at the optimum. It rises again to 0.358 at 1.98 s.
- The front fit passes L2 and L3. It enters R2 (c).
- Back window. The optimum is 1.814 s with k_r = 150.3 N. The profile is flat above about 1.3 s: 0.336 at 1.34 s and 0.330 at the optimum.
- On the back window lag and gain are almost collinear. Their HAC correlation is 0.999. A slower lag is traded for a higher gain.
- The back fit is in scope but not identified. It does not enter.
- So the suspicion of v3 is not confirmed. The long lag does not come from an error of the map gain. With the gain free, the lag gets longer.
- The curved map does not remove it either. On the back window the curved fit puts f at 1.00 and still needs 1.277 s. On the front window its lag reaches the 2.00 s bound.
- A first-order lag above one second is long for an electric rotor. The fit may absorb a thrust effect that the model does not have, such as the rotor thrust in edgewise flow or the wake of the rotors on the wing. Without rotor speed in the log this cannot be tested.

Result by rule L: 1/lambda_r is 0.075 to 1.49 s. The lower end is the stated 0.075 s. The upper end is the front joint fit, rounded up.

Two other readings of the refit instruction, computed after the run from the stored fits (`ident_v4_alt.json`, not used):

- Joint refit on the back window only, with the identifiability test: no estimate enters. 1/lambda_r stays 0.075 to 0.225 s.
- Back refit used whenever it is in scope, without the identifiability test: 0.075 to 1.82 s.
- Rule L refits both windows because R2 (c) used both windows in v3, and the same estimator must be applied to each. The choice was fixed before any fit was computed.

## 6. Corrections from the check of v3

- Rounding of 1/lambda_r. R6 now rounds every time constant to 0.01 s. In v3 this would have given 1.00 s instead of 0.996 s. Rule L replaces that end.
- R4 condition. The cruise lift balance gives a slope of 0.62 1/rad, with interval -0.10 to 2.81. The three-term airspeed equation gives k = 0.027, with interval -0.002 to 0.064. Both contain zero. So both stated intervals are kept, as the rule now says.
- Hover length. A hover segment needs at least 20 s. The take-off hover lasts 45.7 s under the hover rule of `archive.py`. The final hover lasts 2.3 s and is out of scope. Its estimate would be 162.5 N.
- R^2 of the transition fits. Pooled R^2 is now required. The front lag fit has -0.002 and is out of scope. The front k_c fit has 0.053 and the front k_r fit 0.544. Both stay in scope. No end of k_c or k_r changes.

## 7. Checks at the new nominal values (they change no interval)

### 7.1 Trim schedule

| V [m/s] | alpha [deg] | theta_sp [deg] | T_c [N] | T_r [N] | T_c / k_c | h_4 [N] |
|---|---|---|---|---|---|---|
| 6 | 0.00 | 0.00 | 3.39 | 63.81 | 0.090 | 11.77 |
| 7 | 0.00 | 0.00 | 4.61 | 58.52 | 0.123 | 11.77 |
| 8 | 0.00 | 0.00 | 6.02 | 52.41 | 0.161 | 11.77 |
| 9 | 0.00 | 0.00 | 7.62 | 45.48 | 0.204 | 11.77 |
| 10 | 0.00 | 0.00 | 9.40 | 37.74 | 0.251 | 11.77 |
| 11 | 0.00 | 0.00 | 11.38 | 29.19 | 0.304 | 11.77 |
| 12 | 0.00 | 0.00 | 13.54 | 19.82 | 0.362 | 11.77 |
| 13 | -0.10 | -0.16 | 15.83 | 10.00 | 0.423 | 11.80 |
| 14 | -2.76 | -4.28 | 16.61 | 10.00 | 0.444 | 12.57 |
| 15 | -4.93 | -7.64 | 17.74 | 10.00 | 0.474 | 13.30 |

- The flight path is zero, so theta equals alpha. The rotors reach the idle thrust, 10 N, at 12.97 m/s. The wing alone carries the weight at alpha = 0 at 13.88 m/s.
- The pusher needs at most 0.474 of k_c, at 15.0 m/s. The lower end of beta_c is 0.474.
- The trim residual is at most 8.8e-13. The grid is 6 to 15 m/s, step 0.01 m/s (901 points).

### 7.2 Assumption 2

| Part | Result |
|---|---|
| Trim inputs in the interior of U | yes. Smallest margins: pitch setpoint 22.4 deg, pusher 3.39 N, rotors 10.00 N |
| Trim in the interior of S (m_4 = 0) | yes. Smallest h_4 = 11.77 N at 6.0 m/s |
| Trim in the interior of S_m (m_4 = 3 N) | yes |
| Pitch rate at the trim below 40.0 deg/s at every (kappa, g) corner | no. Largest value 42.2 deg/s |

- Closed form: kappa_max x max|g/g_hat - 1| x max|theta_t| = 7.143 x 1.199 x 4.93 deg = 42.2 deg/s.
- g_hat is 0.646. The largest |theta_t| is at 15.0 m/s.
- The bound fails from 14.87 m/s on. There theta_t is -4.67 deg. The last airspeed that passes is 14.86 m/s.
- On the 1 m/s vertex grid, 1 pair fails (airspeed and kappa-g corner), or 256 of the 10240 vertices. On the 0.5 m/s grid, 1 pair fails.
- Corner values at 15 m/s: kappa=0.4425, g=0.20: 1.5 deg/s; kappa=0.4425, g=1.42: -2.6 deg/s; kappa=7.1429, g=0.20: 24.3 deg/s; kappa=7.1429, g=1.42: -42.2 deg/s.
- For information only: with kappa_max = kappa_phys (6.00 1/s) the closed form would give 35.5 deg/s. The rule does not use that bound, because it excludes the back-transition fit.

### 7.3 Archive coverage

| Box | Parameters for the fit | C_L0 inside | C_D0 inside | Both inside |
|---|---|---|---|---|
| v4 Theta_a | v4 nominal | 7 of 14 | 14 of 14 | 7 of 14 |
| published Theta_a | published values | 12 of 14 | 14 of 14 | 12 of 14 |

- Method of archive.md Section 9, logged pusher command. The ATSP thrust signal gives 7 and 14 of 14.
- The flights give C_L0 from 0.868 to 1.160 and C_D0 from 0.139 to 0.210. Theta_a is 1.051 to 1.227 for C_L0 and 0.045 to 0.325 for C_D0.
- Each per-flight value equals the v3 value exactly. Of the 15 flights, sess021 has no cruise that the method accepts (a cruise segment of at least 15 s and more than 500 samples).

## 8. What changed against the published Table 3

| Parameter | Published | Version 4 | Changed |
|---|---|---|---|
| C_L0 | 0.998 to 1.285 (+-0.143), estimate 1.141 | 1.051 to 1.227 (+-0.088), estimate 1.139 | yes |
| C_Lalpha [1/rad] | 2.34 to 3.90 (+-25 %) | 2.34 to 3.90 (+-25 %), estimate 3.12 | no |
| C_D0 | 0.089 to 0.177 (+-0.044), estimate 0.133 | 0.045 to 0.325 (+-0.140), estimate 0.185 | yes |
| k | 0.045 to 0.075 (+-25 %) | 0.045 to 0.075 (+-25 %), estimate 0.060 | no |
| k_c [N] | 23.7 to 36.9, estimate 30.3 | 17.7 to 46.7, estimate 37.4 | yes |
| k_r [N] | 100.9 to 136.5 (+-15 %), estimate 118.7 | 101.0 to 136.7 (+-15 %), estimate 118.8 | estimate only |
| 1/kappa [s] | 0.20 to 1.50, estimate 0.50 | 0.14 to 2.26, estimate 0.55 | yes |
| g | 0.35 to 1.00, estimate 0.65 | 0.20 to 1.42, estimate 0.65 | yes |
| 1/lambda_c [s] | 0.25 to 0.75 | 0.25 to 0.75, estimate 0.5 | no |
| 1/lambda_r [s] | 0.075 to 0.225 | 0.075 to 1.490, estimate 0.15 | yes |
| beta_c | 0.782 to 1.218 | 0.474 to 1.246, estimate 1 | yes |
| beta_r | 0.850 to 1.150 | 0.850 to 1.150, estimate 1 | no |

In words:

- Every fit now uses the logged time stamps and the logged pusher command. The nominal C_L0, C_D0, k_c, k_r and kappa moved with it. The nominal g stays 0.65.
- C_L0 is narrower and C_D0 wider. The published box used two window standard deviations for C_L0 and two HAC errors for C_D0. The new box uses the window percentiles and 3 HAC errors.
- k_c and beta_c are wider. The lower end comes from the windows.
- g is wider on both sides. 1/kappa is wider on both sides.
- The lower end of 1/kappa moved from 0.20 s to 0.14 s, to contain the back-transition fit. kappa_max moved from 5.00 to 7.14 1/s.
- C_Lalpha, k, 1/lambda_c and beta_r keep their published intervals. k_r keeps its relative width. Its estimate moved.

Against v3, two entries changed:

- 1/kappa: 0.05 to 2.26 s became 0.14 to 2.26 s.
- 1/lambda_r: 0.075 to 0.996 s (0.075 to 1.00 s after the rounding correction) became 0.075 to 1.49 s.

## 9. Files

| File | What it holds |
|---|---|
| `code_v4/ident/ident_v4.py` | All computations. The rule is in its header. |
| `code_v4/ident/ident_v4_md.py` | This report, from the JSON. |
| `code_v4/ident/reident_lib.py`, `data.py`, `px4log.py`, `archive.py`, `model_pub.py`, `ident.json`, `synth.json` | Copies of the v3 and submitted code and data files, paths repointed. `model_pub.py` holds the published Table 3. |
| `results/v4/ident_v4.json` | NOM, HALF, KAPPA_INT, GAIN_INT, BETAC_INT, BETAR_INT, LAMC_INT, LAMR_INT, ACT_INT, `table3`, `rule`; the PX4 parameters; every fit; rules K and L; trim schedule; Assumption 2; archive coverage; the published values. |
| `code_v4/ident/ident_v4_alt.py`, `results/v4/ident_v4_alt.json` | The two other readings of the rotor-lag instruction, from the stored fits. Not used in the main keys. |
| `results/v4/ident_v4_work/` | Stage files and the run log. |

