# Table 3 (model class), version 5

For the major revision of IFACSC-D-26-00899.
Code: `code_v5/ident/rule_v5.py` (the two changes) and `code_v5/ident/ident_v5_md.py` (this report).
Numbers: `results/v5/ident_v5.json`, keys `rule_v5` (the two changes and the data they replace) and `v4_values` (the replaced v4 ends).
The file is `results/v4/ident_v4.json` with two interval ends changed. No fit was recomputed. Every other interval and every nominal value is that of v4 (`results/v4/ident_v4.md`).

## 1. The two changes

The flight log cannot bound these two ends. A physical bound is used instead.

**P1. Rotor lag.** 1/lambda_r is 0.075 to 0.225 s, nominal 0.15 s. This is the interval of the submitted paper. v4 had 0.075 to 1.49 s.

- The log has 0 ESC rows and 0 RPM rows. The rotor speed is not logged.
- So the lag from the rotor command to the thrust cannot be identified from this log.
- The joint fit of rule L gives 1.489 s on the front window. A first-order lag above one second is long for an electric rotor.
- The fit may absorb a thrust effect the model does not have, such as the rotor thrust in edgewise flow or the rotor wake on the wing. Without rotor speed this cannot be tested.
- With the v4 end of 1.49 s, a common P exists only with R_u x 64 (`results/v4/synth_v4.md` Section 4). That gain cannot fly the nominal front transition.

**P2. Attitude-loop speed.** The lower end of 1/kappa is 0.16 s, so kappa <= 6.25 1/s. v4 had 0.14 s (kappa <= 7.14 1/s). The upper end, 2.26 s, is unchanged.

- The PX4 multicopter angle gain is MC_PITCH_P x 0.2 s / MC_PITCH_TC = 6 x 0.2 / 0.2 = 6.00 1/s (rule K2).
- 1/6.00 1/s = 0.167 s. Rounded down to 0.01 s, this is 0.16 s.
- Each PX4 angle loop is proportional and each rate loop has integral action. So the pitch response has a mean delay of at least 1/kappa_phys.
- The model theta' = kappa (g theta_sp - theta) has mean delay 1/kappa. A first-order model with the mean delay of the cascade therefore has kappa <= kappa_phys (ident_v4.md Section 4).
- The one back-transition point estimate, 0.142 s (R^2 0.15), is faster than the cascade allows. It set the v4 end. It is not used.

## 2. Table 3

| Parameter | Estimate | Interval | Source | Rule |
|---|---|---|---|---|
| m, S | 8.0 kg, 0.584 m^2 | - | scale, CAD | not estimated |
| C_L0 | 1.139 | 1.051 to 1.227 (+-0.088) | cruise lift balance | R2 (a, b), R3; lower end: b; upper end: b |
| C_Lalpha [1/rad] | 3.12 | 2.34 to 3.90 (+-25 %) | CFD and lifting line | R4: flight interval -0.10 to 2.81 contains zero, so the stated interval is kept |
| C_D0 | 0.185 | 0.045 to 0.325 (+-0.140) | airspeed equation, logged pusher | R2 (a, b), R3; lower end: b; upper end: a |
| k | 0.060 | 0.045 to 0.075 (+-25 %) | CFD Oswald factor | R4: flight interval -0.002 to 0.064 contains zero, so the stated interval is kept |
| k_c [N] | 37.4 | 17.7 to 46.7 | airspeed equation, logged pusher; transition fits | R2 (a, b, c); lower end: b; upper end: a |
| k_r [N] | 118.8 | 101.0 to 136.7 (+-15 %) | hover balance (take-off hover); transition fits | R2 (a, b, c), R4; lower end: stated; upper end: stated; final hover 2.3 s, shorter than 20 s, out of scope |
| 1/kappa [s] | 0.55 | 0.16 to 2.26 | attitude fit, cruise; transition segments; PX4 parameters of the log (lower end) | lower end: P2, the speed of the PX4 attitude loop, 1/6.00 1/s = 0.167 s rounded down; the back-transition fit 0.142 s is faster than this loop allows and is not used; upper end: R2 (a) |
| g | 0.65 | 0.20 to 1.42 | attitude fit, cruise; transition segments | R2 (a, b, c); lower end: a; upper end: b |
| 1/lambda_c [s] | 0.5 | 0.25 to 0.75 | assumed | R4: both transition fits at the domain bound, so the stated interval stays |
| 1/lambda_r [s] | 0.15 | 0.075 to 0.225 | assumed (rotor speed not logged) | P1: interval of the submitted paper; the log has no rotor speed, so the lag cannot be identified; the joint transition fits (1.49 s front, 1.81 s back) are reported, not used |
| beta_c | 1 | 0.474 to 1.246 | from k_c | R5 |
| beta_r | 1 | 0.850 to 1.150 | from k_r | R5 |

In `model.py` form (keys of `ident_v5.json`):

- KAPPA_INT (0.442, 6.250); GAIN_INT (0.20, 1.42).
- LAMC_INT (1.333, 4.000); LAMR_INT (4.444, 13.333).
- BETAC_INT (0.474, 1.246); BETAR_INT (0.850, 1.150).
- NOM and HALF: those of v4.

## 3. What the data show (for Appendix A)

### 3.1 Rotor lag

- The log has no rotor speed (0 ESC rows, 0 RPM rows). The rotor input of the model is the normalised mean of the four motor PWM commands. THR_MDL_FAC is 0, so PX4 applies no thrust curve.
- The lag can only be fitted from airspeed and flight path on the two transition windows. Such a fit lumps the rotor lag with every thrust effect the model does not have.

| Fit | Window | 1/lambda_r [s] | k_r [N] | Pooled R^2 | Lag +- 3 HAC errors [s] |
|---|---|---|---|---|---|
| one parameter (v3) | front | 0.772 | nominal (not fitted) | -0.002 | - |
| one parameter (v3) | back | 0.996 | nominal (not fitted) | 0.818 | - |
| lag and gain (rule L) | front | 1.489 | 106.2 | 0.844 | 0.99 to 1.99 |
| lag and gain (rule L) | back | 1.814 | 150.3 | 0.835 | 0.56 to 3.07 |
| lag, gain, curved map | front | 2.000 | 107.1 | 0.867 | 1.37 to 2.63 |
| lag, gain, curved map | back | 1.277 | 163.7 | 0.844 | 0.78 to 1.77 |

- The front joint fit is identified. On the back window, lag and gain are almost collinear (HAC correlation 0.999), so the back fit is not identified.
- The front curved-map fit reaches the 2.0 s bound of the lag grid.
- Every fit with pooled R^2 > 0 gives an effective lag of 1.0 to 2.0 s. None is near the stated 0.075 to 0.225 s.
- So the stated interval is an assumption about the electric rotor, not a result of this log. The fits cannot separate the rotor lag from the thrust effects that the model class does not contain.
- Disclosure for Appendix A: the rotor lag is not identifiable from this log; the stated interval is kept; the transition fits and their values are reported.

### 3.2 Attitude-loop speed

| Source | 1/kappa [s] | R^2 | Used for the interval |
|---|---|---|---|
| cruise fit (primary, nominal) | 0.548 | 0.28 | yes (nominal; upper end by 3 HAC errors) |
| front transition, fixed-wing phase | 0.544 | 0.87 | yes (inside) |
| back transition, multicopter phase | 0.142 | 0.15 | no: faster than the PX4 loop allows (P2) |
| front transition, multicopter phase | 10.000 (grid bound) | 0.38 | no: at the domain bound (v4 rule) |
| cruise windows, 10th to 90th percentile | 0.40 to 1.56 | - | yes (inside) |
| PX4 multicopter angle gain | 0.167 | - | yes: lower end (P2) |
| PX4 fixed-wing angle gain, 1/FW_P_TC | 0.600 | - | no |

- In cruise the logged pitch-rate setpoint follows the pitch error with slope 1.669 1/s (R^2 1.000). That is 1/FW_P_TC = 1.667 1/s, so the logged parameters are the gains in use.
- The three-error term alone gives -1.15 to 2.25 s. Its lower end is negative, so the data do not bound the lower end. The PX4 gain does.
- The argument assumes the cascade structure of stock PX4. The firmware is a fork, and its source was not checked.

### 3.3 Effect on Assumption 2 (rate part, g_hat = nominal g)

- Closed form kappa_max x max|g/g_hat - 1| x max|theta^t| = 6.25 x 1.199 x 4.93 deg = 36.9 deg/s, below 40 deg/s. It holds.
- With the v4 interval it was 42.2 deg/s and failed from 14.87 m/s. v4 therefore needed the trim gain remedy (g_hat = 0.81). v5 does not.

## 4. Against v4 and the published Table 3

| Parameter | Published | v4 | v5 |
|---|---|---|---|
| 1/kappa [s] | 0.20 to 1.50 | 0.14 to 2.26 | 0.16 to 2.26 |
| kappa [1/s] | 0.667 to 5.00 | 0.442 to 7.14 | 0.442 to 6.25 |
| 1/lambda_r [s] | 0.075 to 0.225 | 0.075 to 1.49 | 0.075 to 0.225 |
| other entries | see ident_v4.md Section 8 | v4 | same as v4 |
