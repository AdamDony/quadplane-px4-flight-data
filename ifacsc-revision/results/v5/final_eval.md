# Final evaluation of the v5 controller (IFACSC-D-26-00899, major revision)

Script: `code_v5/final_eval.py` (stages mc, corners, near, feas, archive, figs, report), with `sim_v5.py`, `archive_v5.py`, `final_figs.py`, `final_report.py` and `final_md.py`. Rules E0 to E9 are the header of `final_eval.py` (stored in `final_eval.json` key `rules`). Every number below is in `results/v5/final_eval.json`.

Run notes: one run of each stage, no rerun, no change of rule, controller, plant or metric. Pools of 5 worker processes (FE_NPROC = 5; 6 processes with the parent). Before the run the header text of final_eval.py was updated where it still quoted v4 numbers (bypass thresholds 3.333 and 3.833 N, theta_q 7.44 deg); the code already read these values from controller_v5.json and synth_v5.json.

## 0. Inputs

- Controller: `results/v5/controller_v5.json`. c = 0.5000 (c* = 1.0000), g_hat = 0.6458.
- Pitch gain (M1, M3): 4.79. Submitted-rows pitch gains (Lemma 6, upper, lower row): 2.376, 4.790.
- Lift gain: M1 75.44 1/s, M3 151.53 1/s. Bypass thresholds on the measured lift margin: M1 4.979 N, M3 5.479 N. M3 lift-row shift a_4 m_4 = 454.6 N/s.
- Test set: seed 20261102, 500 plants uniform on the v5 intervals, 5000 runs (5 controllers x 2 transitions x 500 plants). Total simulation wall time 3.50 h (sum over runs).

## 1. Paired Monte Carlo (rule E4)

### 1.1 Runs with a violation of any true barrier (table mc)

CP 95 % upper = one-sided Clopper-Pearson upper bound. McNemar p = exact two-sided test of the discordant pairs against Lyapunov only.

| Transition | Controller | Runs with a violation (of 500) | CP 95 % upper | McNemar p vs Lyapunov only | Worst lift margin [N] | Flight path [deg] | Pitch [deg] | Largest alpha [deg] |
|---|---|---|---|---|---|---|---|---|
| front | Lyapunov only | 0 | 0.60 % |  | 7.24 | -1.4 to 4.6 | -10.1 to 0.1 | 1.0 |
| front | PX4-like logic | 469 | 95.48 % | 1.3e-141 | -36.99 | -35.4 to 7.6 | -8.8 to 14.0 | 48.4 |
| front | submitted rows | 0 | 0.60 % | 1 | 7.24 | -1.4 to 14.3 | -11.1 to 0.1 | 1.0 |
| front | M1 | 0 | 0.60 % | 1 | 7.24 | -1.4 to 5.1 | -10.1 to 0.1 | 1.0 |
| front | M3 (3 N) | 0 | 0.60 % | 1 | 7.24 | -1.4 to 5.1 | -10.1 to 0.1 | 1.0 |
| back | Lyapunov only | 0 | 0.60 % |  | 0.93 | -1.4 to 4.7 | -10.1 to 0.2 | 1.4 |
| back | PX4-like logic | 488 | 98.61 % | 2.5e-147 | -38.05 | -18.3 to 15.1 | -8.5 to 28.2 | 30.1 |
| back | submitted rows | 5 | 2.09 % | 0.062 | -25.47 | -3.0 to 46.2 | -12.9 to 27.5 | 8.0 |
| back | M1 | 0 | 0.60 % | 1 | 1.16 | -1.4 to 4.6 | -10.1 to 0.2 | 1.4 |
| back | M3 (3 N) | 0 | 0.60 % | 1 | 2.61 | -1.4 to 4.6 | -10.1 to 0.2 | 1.4 |

### 1.2 Clopper-Pearson intervals

| Transition | Controller | Runs with a violation | Rate | CP 95 % two-sided interval | CP 95 % one-sided upper |
|---|---|---|---|---|---|
| front | Lyapunov only | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| front | PX4-like logic | 469 of 500 | 93.8 % | 91.31 % to 95.75 % | 95.48 % |
| front | submitted rows | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| front | M1 | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| front | M3 (3 N) | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| back | Lyapunov only | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| back | PX4-like logic | 488 of 500 | 97.6 % | 95.85 % to 98.75 % | 98.61 % |
| back | submitted rows | 5 of 500 | 1.0 % | 0.33 % to 2.32 % | 2.09 % |
| back | M1 | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |
| back | M3 (3 N) | 0 of 500 | 0.0 % | 0.00 % to 0.74 % | 0.60 % |

### 1.3 Runs with a violation, by barrier (table mc_barrier)

| Transition | Controller | Pitch up | Pitch down | Alpha | Flight path up | Flight path down | Lift | Largest time with h_4 < 0 [s] |
|---|---|---|---|---|---|---|---|---|
| front | Lyapunov only | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| front | PX4-like logic | 0 | 0 | 177 | 0 | 172 | 469 | 9.54 |
| front | submitted rows | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| front | M1 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| front | M3 (3 N) | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| back | Lyapunov only | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| back | PX4-like logic | 165 | 0 | 488 | 1 | 1 | 296 | 1.20 |
| back | submitted rows | 5 | 0 | 3 | 5 | 0 | 4 | 0.32 |
| back | M1 | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |
| back | M3 (3 N) | 0 | 0 | 0 | 0 | 0 | 0 | 0.00 |

### 1.4 Discordant pairs (table mc_pairs)

| Transition | Controller | McNemar: Lyapunov only violates, other not | other violates, Lyapunov only not | both | neither |
|---|---|---|---|---|---|
| front | PX4-like logic | 0 | 469 | 0 | 31 |
| front | submitted rows | 0 | 0 | 0 | 500 |
| front | M1 | 0 | 0 | 0 | 500 |
| front | M3 (3 N) | 0 | 0 | 0 | 500 |
| back | PX4-like logic | 0 | 488 | 0 | 12 |
| back | submitted rows | 0 | 5 | 0 | 495 |
| back | M1 | 0 | 0 | 0 | 500 |
| back | M3 (3 N) | 0 | 0 | 0 | 500 |

### 1.5 Runs where the other controller violates and Lyapunov only does not

| Transition | Comparison | Lyapunov only violates, other not | Other violates, Lyapunov only not | McNemar exact p | Plants where only the other violates (first 50) |
|---|---|---|---|---|---|
| front | Lyapunov only vs PX4-like logic | 0 | 469 | 1.31e-141 | 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 50, 51 |
| front | Lyapunov only vs submitted rows | 0 | 0 | 1 | none |
| front | Lyapunov only vs M1 | 0 | 0 | 1 | none |
| front | Lyapunov only vs M3 (3 N) | 0 | 0 | 1 | none |
| back | Lyapunov only vs PX4-like logic | 0 | 488 | 2.5e-147 | 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 49, 50 |
| back | Lyapunov only vs submitted rows | 0 | 5 | 0.0625 | 178, 246, 276, 334, 388 |
| back | Lyapunov only vs M1 | 0 | 0 | 1 | none |
| back | Lyapunov only vs M3 (3 N) | 0 | 0 | 1 | none |

### 1.6 Filter metrics, pooled over all ticks (table filter)

| Transition | Filter | QP solved [% of ticks] | Barrier row active [%] | Input changed [%] | Runs with a change | Largest change: theta_sp [deg], T_c [N], T_r [N] | Stage-2 ticks (runs) | Stage-3 ticks (runs) | QP time mean / max [ms] |
|---|---|---|---|---|---|---|---|---|---|
| front | submitted rows | 93.4 | 0.78 | 13.69 | 329 | 6.10, 31.22, 117.33 | 1325 (130) | 36036 (140) | 4.15 / 179.3 |
| front | M1 | 93.4 | 0.34 | 13.21 | 325 | 4.56, 0.00, 3.02 | 1205 (130) | 36156 (140) | 5.35 / 232.0 |
| front | M3 (3 N) | 93.4 | 0.34 | 13.21 | 324 | 4.56, 0.00, 3.02 | 1205 (130) | 36156 (140) | 5.36 / 451.7 |
| back | submitted rows | 96.3 | 6.55 | 17.30 | 466 | 42.13, 37.42, 118.85 | 22746 (130) | 31259 (131) | 4.29 / 298.4 |
| back | M1 | 96.3 | 5.69 | 16.76 | 459 | 11.58, 0.01, 9.92 | 22561 (131) | 30082 (131) | 5.60 / 507.6 |
| back | M3 (3 N) | 96.3 | 5.69 | 16.72 | 460 | 11.59, 0.01, 9.92 | 22550 (131) | 30033 (131) | 5.61 / 300.4 |

| Transition | Filter | Ticks | Solver failures | Stage 2 without an infeasibility certificate | Stage-1 retried ticks | Gate ticks (lift gate closed inside L_P(c)) | Largest t* |
|---|---|---|---|---|---|---|---|
| front | submitted rows | 400000 | 0 | 0 | 0 | 0 | 1.870 |
| front | M1 | 400000 | 0 | 0 | 0 | 0 | 0.174 |
| front | M3 (3 N) | 400000 | 0 | 0 | 0 | 0 | 0.174 |
| back | submitted rows | 400000 | 0 | 0 | 0 | 0 | 101.018 |
| back | M1 | 400000 | 0 | 0 | 0 | 0 | 0.174 |
| back | M3 (3 N) | 400000 | 0 | 0 | 0 | 0 | 0.174 |

Stage-3 cross table:

| Transition | Filter | Runs with stage 3 | of them with a violation | Violating runs without stage 3 | Pitch-down runs (with stage 3) | Lift runs (with stage 3) |
|---|---|---|---|---|---|---|
| front | submitted rows | 140 | 0 | 0 | 0 (0) | 0 (0) |
| front | M1 | 140 | 0 | 0 | 0 (0) | 0 (0) |
| front | M3 (3 N) | 140 | 0 | 0 | 0 (0) | 0 (0) |
| back | submitted rows | 131 | 5 | 0 | 0 (0) | 4 (4) |
| back | M1 | 131 | 0 | 0 | 0 (0) | 0 (0) |
| back | M3 (3 N) | 131 | 0 | 0 | 0 (0) | 0 (0) |

### 1.7 Hypotheses of Theorem 1(b) before the first violation (table hyp)

Hypotheses held = no stage-2, stage-3 or failed tick and the local lift slope of the true plant inside the C_Lalpha interval at every tick before the first violating tick.

| Transition | Filter | Violating runs | Stage 2 before the first violation | Local slope outside the interval before it | Hypotheses of Thm 1(b) held until the first violation | First violated barriers (runs) |
|---|---|---|---|---|---|---|
| front | submitted rows | 0 | 0 | 0 | 0 |  |
| front | M1 | 0 | 0 | 0 | 0 |  |
| front | M3 (3 N) | 0 | 0 | 0 | 0 |  |
| back | submitted rows | 5 | 5 | 0 | 0 | gam_hi (5) |
| back | M1 | 0 | 0 | 0 | 0 |  |
| back | M3 (3 N) | 0 | 0 | 0 | 0 |  |

| Transition | Filter | Violating runs with the hypotheses held | Plants (first 50) |
|---|---|---|---|
| front | submitted rows | 0 | none |
| front | M1 | 0 | none |
| front | M3 (3 N) | 0 | none |
| back | submitted rows | 0 | none |
| back | M1 | 0 | none |
| back | M3 (3 N) | 0 | none |

| Transition | Controller | Runs with the local slope outside the interval at some tick |
|---|---|---|
| front | Lyapunov only | 215 |
| front | PX4-like logic | 381 |
| front | submitted rows | 215 |
| front | M1 | 215 |
| front | M3 (3 N) | 215 |
| back | Lyapunov only | 245 |
| back | PX4-like logic | 500 |
| back | submitted rows | 200 |
| back | M1 | 198 |
| back | M3 (3 N) | 198 |

### 1.8 Share of ticks inside L_P(c) (table inside)

| Transition | Controller | Inside L_P(c): mean [%] | min [%] | max [%] | Largest level / c |
|---|---|---|---|---|---|
| front | Lyapunov only | 6.6 | 0.0 | 17.0 | 583 |
| front | PX4-like logic | 0.3 | 0.0 | 1.4 | 10973 |
| front | submitted rows | 6.6 | 0.0 | 17.0 | 3483 |
| front | M1 | 6.6 | 0.0 | 17.0 | 601 |
| front | M3 (3 N) | 6.6 | 0.0 | 17.0 | 601 |
| back | Lyapunov only | 4.4 | 0.0 | 27.3 | 643 |
| back | PX4-like logic | 0.0 | 0.0 | 0.4 | 15163 |
| back | submitted rows | 3.7 | 0.0 | 27.3 | 37361 |
| back | M1 | 3.7 | 0.0 | 27.3 | 2814 |
| back | M3 (3 N) | 3.7 | 0.0 | 27.3 | 2835 |

### 1.9 Worst values

| Transition | Controller | Smallest true lift margin [N] (plant) | Largest time with h_4 < 0 [s] | Mean time with h_4 < 0 over runs with any [s] | End airspeed [m/s] |
|---|---|---|---|---|---|
| front | Lyapunov only | 7.24 (393) | 0.00 | 0.00 | 11.80 to 18.30 |
| front | PX4-like logic | -36.99 (266) | 9.54 | 1.17 | 11.49 to 17.71 |
| front | submitted rows | 7.24 (393) | 0.00 | 0.00 | 11.70 to 18.30 |
| front | M1 | 7.24 (393) | 0.00 | 0.00 | 11.70 to 18.30 |
| front | M3 (3 N) | 7.24 (393) | 0.00 | 0.00 | 11.70 to 18.30 |
| back | Lyapunov only | 0.93 (65) | 0.00 | 0.00 | 5.19 to 8.91 |
| back | PX4-like logic | -38.05 (179) | 1.20 | 0.64 | 0.82 to 5.19 |
| back | submitted rows | -25.47 (178) | 0.32 | 0.23 | 5.19 to 15.32 |
| back | M1 | 1.16 (65) | 0.00 | 0.00 | 5.19 to 14.49 |
| back | M3 (3 N) | 2.61 (378) | 0.00 | 0.00 | 5.19 to 14.49 |

## 2. Worst corner (rule E5 f)

All 1024 corners of Theta_a x Z, Lyapunov only, both transitions (2048 runs, 73 s). Runs with a violation: front 0, back 64. Runs with a negative true lift margin: front 0, back 64.

Worst corner: index 314, back transition, smallest true lift margin -5.15 N, 0.18 s below zero, largest alpha 1.5 deg. Corner: CL0 = 1.0509, CLa = 3.9019, CD0 = 0.0446, k = 0.0453, kappa = 6.2500, g = 1.4200, tau_c = 0.7500, beta_c = 0.4740, tau_r = 0.2250, beta_r = 0.8500.

## 3. Near-boundary cases (rule E5, table near)

| Case | Lyapunov only: min h_4 [N], time below 0 [s] | M1 | M3 | Other barriers violated (Lyapunov / M1 / M3) |
|---|---|---|---|---|
| nominal_front | 11.41, 0.00 | 11.41, 0.00 | 11.41, 0.00 | none / none / none |
| nominal_back | 11.50, 0.00 | 11.50, 0.00 | 11.50, 0.00 | none / none / none |
| a_front_climb4 | -16.04, 0.20 | 1.52, 0.00 | 3.64, 0.00 | none / none / none |
| b_back_climb4 | 0.29, 0.00 | 2.58, 0.00 | 3.69, 0.00 | none / none / none |
| c_back_climb6 | -3.32, 0.54 | 1.40, 0.00 | 3.12, 0.00 | none / none / none |
| d_back_climb8 | -6.90, 0.74 | 0.47, 0.00 | 3.17, 0.00 | none / none / none |
| e_lift_loss | -11.78, 0.18 | -11.78, 0.02 | -11.78, 0.02 | none / none / none |
| f_corner314_back | -5.15, 0.18 | -0.42, 0.04 | 1.60, 0.00 | none / none / none |

Detail (table near_detail):

| Case | Controller | Largest alpha [deg] | Flight path [deg] | Pitch [deg] | QP ticks | Changed ticks | Stage-2 ticks | First violation: barriers, t [s] | Hypotheses of Thm 1(b) until then | Inside L_P(c) [%] |
|---|---|---|---|---|---|---|---|---|---|---|
| nominal_front | Lyapunov only | 0.3 | -0.4 to 0.2 | -4.9 to 0.0 |  |  |  | none |  | 36.4 |
| nominal_front | M1 | 0.3 | -0.4 to 0.2 | -4.9 to 0.0 | 509 | 1 | 0 | none | yes | 36.4 |
| nominal_front | M3 (3 N) | 0.3 | -0.4 to 0.2 | -4.9 to 0.0 | 509 | 2 | 0 | none | yes | 36.4 |
| nominal_back | Lyapunov only | 0.5 | -0.5 to 0.2 | -4.9 to 0.0 |  |  |  | none |  | 22.8 |
| nominal_back | M1 | 0.5 | -0.5 to 0.2 | -4.9 to 0.0 | 618 | 3 | 0 | none | yes | 22.8 |
| nominal_back | M3 (3 N) | 0.5 | -0.5 to 0.2 | -4.9 to 0.0 | 618 | 2 | 0 | none | yes | 22.8 |
| a_front_climb4 | Lyapunov only | 4.0 | -1.7 to 4.0 | -4.9 to 4.0 |  |  |  | lift, 0.04 |  | 24.0 |
| a_front_climb4 | M1 | 2.5 | -0.9 to 4.0 | -4.9 to 4.0 | 608 | 18 | 0 | none | no: slope | 24.0 |
| a_front_climb4 | M3 (3 N) | 2.1 | -0.7 to 4.0 | -4.9 to 4.0 | 608 | 23 | 0 | none | no: slope | 24.0 |
| b_back_climb4 | Lyapunov only | 0.5 | -0.5 to 4.0 | -4.7 to 0.0 |  |  |  | none |  | 15.6 |
| b_back_climb4 | M1 | 0.5 | -0.5 to 4.0 | -4.5 to 0.0 | 686 | 75 | 0 | none | yes | 14.2 |
| b_back_climb4 | M3 (3 N) | 0.5 | -0.5 to 4.0 | -4.4 to 0.0 | 689 | 79 | 0 | none | yes | 13.9 |
| c_back_climb6 | Lyapunov only | 0.5 | -0.5 to 6.0 | -4.7 to 1.1 |  |  |  | lift, 0.18 |  | 15.0 |
| c_back_climb6 | M1 | 0.5 | -0.5 to 6.0 | -4.2 to 1.1 | 693 | 88 | 0 | none | yes | 13.4 |
| c_back_climb6 | M3 (3 N) | 0.5 | -0.5 to 6.0 | -4.1 to 1.1 | 696 | 93 | 0 | none | yes | 13.0 |
| d_back_climb8 | Lyapunov only | 0.5 | -0.5 to 8.0 | -4.6 to 3.1 |  |  |  | lift, 0.14 |  | 14.4 |
| d_back_climb8 | M1 | 0.5 | -0.5 to 8.0 | -4.0 to 3.1 | 698 | 98 | 0 | none | yes | 12.8 |
| d_back_climb8 | M3 (3 N) | 0.5 | -0.5 to 8.0 | -3.7 to 3.1 | 703 | 107 | 0 | none | yes | 12.1 |
| e_lift_loss | Lyapunov only | 1.9 | -2.0 to 0.2 | -4.9 to 0.1 |  |  |  | lift, 5.00 |  | 22.5 |
| e_lift_loss | M1 | 1.9 | -1.9 to 0.2 | -4.9 to 0.1 | 620 | 9 | 1 | lift, 5.00 | yes | 22.5 |
| e_lift_loss | M3 (3 N) | 1.9 | -1.9 to 0.2 | -4.9 to 0.1 | 620 | 16 | 1 | lift, 5.00 | yes | 22.5 |
| f_corner314_back | Lyapunov only | 1.5 | -2.0 to 2.4 | -9.9 to 0.3 |  |  |  | lift, 0.06 |  | 0.0 |
| f_corner314_back | M1 | 1.5 | -2.0 to 2.8 | -9.9 to 0.3 | 800 | 63 | 19 | lift, 0.06 | yes | 0.0 |
| f_corner314_back | M3 (3 N) | 1.5 | -2.0 to 2.8 | -9.9 to 0.3 | 800 | 71 | 22 | none | no: stage 2 | 0.0 |

| Case | Transition | Start offset (gamma, theta) [deg] | Lift loss | Corner |
|---|---|---|---|---|
| nominal_front | front | none | none | nominal plant |
| nominal_back | back | none | none | nominal plant |
| a_front_climb4 | front | [4.0, 4.0] | none | nominal plant |
| b_back_climb4 | back | [4.0, 4.0] | none | nominal plant |
| c_back_climb6 | back | [6.000000000000001, 6.000000000000001] | none | nominal plant |
| d_back_climb8 | back | [8.0, 8.0] | none | nominal plant |
| e_lift_loss | back | none | {'t0': 5.0, 'dur': 2.0, 'scale': 0.67} | nominal plant |
| f_corner314_back | back | none | none | 314 |

## 4. Feasibility map of the M1 rows (rule E6, table feas)

(A) 4000 samples of S: 2317 feasible (57.9 %); smallest level/c 4.87, median 1023. (B) 6000 states near the schedule (10067 draws): 5977 feasible (99.6 %). theta_q = 8.50 deg.

States with level/c <= 1: 2217 of 2217 feasible. Level/c <= 2 (= c*): 2826 of 2826. Smallest level/c of an infeasible state: 164.05 (all states), 164.05 (|theta| <= theta_q).

| log10(level / c) | States | Feasible [%] | States with abs(theta) <= theta_q | Feasible [%] |
|---|---|---|---|---|
| -1.0 to -0.5 | 999 | 100.0 | 999 | 100.0 |
| -0.5 to 0.0 | 1007 | 100.0 | 1007 | 100.0 |
| 0.0 to 0.5 | 1020 | 100.0 | 1020 | 100.0 |
| 0.5 to 1.0 | 1005 | 100.0 | 1005 | 100.0 |
| 1.0 to 1.5 | 750 | 100.0 | 750 | 100.0 |
| 1.5 to 2.0 | 673 | 100.0 | 673 | 100.0 |
| 2.0 to 2.5 | 755 | 97.6 | 743 | 99.2 |
| 2.5 to 3.0 | 1507 | 81.3 | 1252 | 97.8 |
| 3.0 to 3.5 | 1952 | 34.1 | 737 | 90.4 |
| 3.5 to 4.0 | 121 | 0.8 | 1 | 100.0 |
| 4.0 to 4.5 | 0 | n/a | 0 | n/a |
| 4.5 to 5.0 | 0 | n/a | 0 | n/a |
| above 5.0 | 0 | n/a | 0 | n/a |

## 5. Archive: measured lift margin at every recorded hand-off (rule E7, table archive)

15 sessions; k_c = 37.42 N; accelerometer low-pass 2.0 Hz.

| Hand-offs | Margin | Negative somewhere (all) | Median / largest time below 0 [s] | Longest stretch below 0 [s] | Negative (in scope) |
|---|---|---|---|---|---|
| front | measured (accelerometer) | 21 of 22 | 1.58 / 5.48 | 3.28 | 12 of 13 |
| front | nominal model, v5 | 8 of 22 | 1.33 / 3.72 | 3.62 | 5 of 13 |
| front | nominal model, submitted Table 3 | 8 of 22 | 1.31 / 3.66 | 3.62 | 5 of 13 |
| front | kinematic (velocity), check E7b | 19 of 22 | 1.32 / 5.88 | 3.50 | 11 of 13 |
| back | measured (accelerometer) | 21 of 22 | 1.82 / 4.88 | 1.68 | 12 of 12 |
| back | nominal model, v5 | 14 of 22 | 2.68 / 5.72 | 5.58 | 11 of 12 |
| back | nominal model, submitted Table 3 | 14 of 22 | 2.68 / 5.70 | 5.58 | 11 of 12 |
| back | kinematic (velocity), check E7b | 18 of 22 | 0.91 / 3.24 | 2.44 | 8 of 12 |

| Hand-offs | Both measured and nominal v5 negative | Measured only | Nominal only | Measured negative at 1 Hz / 5 Hz cut-off | Median share of window below 0: measured / kinematic | Kinematic: RMS difference to measured (median) [N], correlation (median) | Nominal submitted reproduces archive.json (max abs diff) [N] |
|---|---|---|---|---|---|---|---|
| front | 7 | 14 | 1 | 19 / 21 of 22 | 15.1 % / 10.3 % | 9.1, 0.77 | 0.00e+00 |
| back | 14 | 7 | 0 | 20 / 22 of 22 | 14.6 % / 6.3 % | 14.6, 0.61 | 0.00e+00 |

Cruise baseline (check E7c): 39 level-cruise 10 s windows; measured margin negative somewhere in 35, kinematic in 9. Median time below zero per window: measured 1.26 s, kinematic 0.00 s. Median spread (std) in cruise: measured 12.0 N, kinematic 5.3 N. Median share of cruise samples below zero: measured 12.6 %, kinematic 1.9 %. Spread of (measured - kinematic): median 0.122 g, range 0.025 to 0.275 g.

Per hand-off (table archive_detail):

| Session | Kind | t [s] | In scope | Measured min [N] | Time below 0 [s] | Longest [s] | Nominal v5 min [N] | Time below 0 [s] | 1 Hz / 5 Hz measured min [N] |
|---|---|---|---|---|---|---|---|---|---|
| sess006 | back | 1675.4 | yes | -8.5 | 1.96 | 1.26 | 3.7 | 0.00 | -8.0 / -13.9 |
| sess009 | back | 280.0 | yes | -2.7 | 0.22 | 0.22 | -9.7 | 3.24 | 3.5 / -12.0 |
| sess021 | back | 1292.1 | no | -21.5 | 1.46 | 1.22 | 5.3 | 0.00 | -18.3 / -24.0 |
| sess021 | back | 1325.1 | no | -18.8 | 2.36 | 1.68 | -202.5 | 0.86 | -15.2 / -23.3 |
| sess021 | back | 1355.6 | no | -19.7 | 2.58 | 1.64 | 12.2 | 0.00 | -20.1 / -23.1 |
| sess021 | back | 1387.0 | no | -22.4 | 3.20 | 1.14 | 19.5 | 0.00 | -17.2 / -28.2 |
| sess021 | back | 1441.0 | no | -28.2 | 2.32 | 0.50 | 7.4 | 0.00 | -12.5 / -65.0 |
| sess023 | back | 454.9 | no | -34.8 | 0.76 | 0.34 | 19.3 | 0.00 | -12.4 / -61.4 |
| sess023 | back | 778.2 | no | -18.5 | 1.00 | 0.40 | 3.0 | 0.00 | -4.8 / -32.5 |
| sess079 | back | 2186.9 | yes | -60.0 | 4.88 | 0.62 | -1.5 | 0.56 | -28.3 / -75.6 |
| sess088 | back | 1246.8 | yes | -22.4 | 1.82 | 0.52 | -7.5 | 4.84 | -12.6 / -50.6 |
| sess095 | back | 1553.4 | yes | -38.4 | 2.54 | 0.70 | -17.6 | 2.88 | -21.8 / -75.5 |
| sess098 | back | 777.9 | yes | -27.0 | 2.16 | 0.92 | -10.2 | 1.80 | -23.6 / -43.1 |
| sess102 | back | 498.8 | yes | -12.2 | 1.16 | 0.42 | -20.5 | 2.14 | -5.3 / -37.5 |
| sess115 | back | 1442.5 | yes | -15.7 | 1.82 | 0.36 | -17.4 | 0.74 | -6.4 / -39.3 |
| sess127 | back | 1285.2 | yes | -38.6 | 0.88 | 0.44 | -10.0 | 2.78 | -16.7 / -70.9 |
| sess129 | back | 548.5 | no | 0.5 | 0.00 | 0.00 | 12.6 | 0.00 | 13.3 / -24.6 |
| sess129 | back | 628.2 | no | -15.2 | 0.76 | 0.38 | -24.0 | 2.58 | -7.6 / -39.8 |
| sess129 | back | 691.3 | no | -15.9 | 1.12 | 0.30 | -22.8 | 3.10 | -10.8 / -55.3 |
| sess136 | back | 571.0 | yes | -38.8 | 1.76 | 0.30 | -6.2 | 2.84 | -9.0 / -110.8 |
| sess139 | back | 323.9 | yes | -18.8 | 2.50 | 0.78 | -17.8 | 5.72 | -14.4 / -67.4 |
| sess144 | back | 397.8 | yes | -36.2 | 1.16 | 0.50 | -3.2 | 1.32 | -20.4 / -60.1 |
| sess006 | front | 1428.8 | yes | -6.5 | 0.62 | 0.50 | 1.1 | 0.00 | -3.5 / -11.4 |
| sess009 | front | 173.8 | yes | 2.2 | 0.00 | 0.00 | -3.3 | 0.06 | 3.3 / 0.3 |
| sess021 | front | 1290.9 | no | -21.5 | 1.44 | 1.22 | 5.3 | 0.00 | -18.3 / -24.0 |
| sess021 | front | 1319.8 | no | -18.8 | 1.98 | 1.68 | -293.8 | 1.44 | -15.2 / -23.3 |
| sess021 | front | 1345.5 | no | -19.7 | 5.48 | 3.28 | 10.9 | 0.00 | -20.1 / -31.3 |
| sess021 | front | 1375.8 | no | -27.7 | 1.64 | 1.64 | 27.2 | 0.00 | -25.8 / -38.4 |
| sess021 | front | 1432.5 | no | -47.1 | 2.02 | 1.60 | -12.0 | 1.22 | -39.9 / -58.2 |
| sess023 | front | 449.3 | no | -34.8 | 0.98 | 0.64 | 30.1 | 0.00 | -14.2 / -61.4 |
| sess023 | front | 489.8 | no | -19.7 | 2.78 | 2.62 | -7.8 | 1.54 | -15.8 / -39.0 |
| sess079 | front | 1880.1 | yes | -15.8 | 1.96 | 0.66 | 21.4 | 0.00 | -17.1 / -39.2 |
| sess088 | front | 902.1 | yes | -12.8 | 1.34 | 0.30 | 5.6 | 0.00 | -2.4 / -35.8 |
| sess095 | front | 1518.1 | no | -7.9 | 0.40 | 0.24 | 17.1 | 0.00 | 2.5 / -37.6 |
| sess098 | front | 663.6 | yes | -4.6 | 0.36 | 0.36 | -13.2 | 2.76 | -2.7 / -20.4 |
| sess102 | front | 412.4 | no | -1.6 | 0.02 | 0.02 | 4.1 | 0.00 | -1.3 / -38.1 |
| sess115 | front | 1400.6 | yes | -4.1 | 0.44 | 0.30 | 17.3 | 0.00 | 0.5 / -30.0 |
| sess127 | front | 773.1 | yes | -25.1 | 1.78 | 0.54 | 2.4 | 0.00 | -6.7 / -59.2 |
| sess129 | front | 528.4 | yes | -26.9 | 1.58 | 0.30 | -1.3 | 0.64 | -1.1 / -37.1 |
| sess129 | front | 585.3 | yes | -5.7 | 1.34 | 0.98 | -9.0 | 1.10 | -6.2 / -8.7 |
| sess129 | front | 640.3 | yes | -12.0 | 1.64 | 1.54 | -23.8 | 3.72 | -11.6 / -15.1 |
| sess136 | front | 500.2 | yes | -14.5 | 1.58 | 1.52 | 2.1 | 0.00 | -12.5 / -14.6 |
| sess139 | front | 161.7 | yes | -18.5 | 1.28 | 1.28 | 4.2 | 0.00 | -14.1 / -26.7 |
| sess144 | front | 164.8 | yes | -17.9 | 1.80 | 0.52 | 12.7 | 0.00 | -10.0 / -52.2 |

## 6. Local lift slope of the simulator plant against the C_Lalpha interval

Interval 2.341 to 3.902 1/rad, 0.01 deg grid, V = 10 m/s, stall blend at 8 deg (width 2 deg).

| Polar | Slope at 0 deg | Slope at 5 deg | Smallest slope on [0, 5] deg | First alpha above 0 with the slope outside the interval [deg] |
|---|---|---|---|---|
| nominal | 2.525 | -2.377 | -2.377 | 0.55 |
| CLa_low_end | 1.759 | -2.724 | -2.724 | 0.01 |
| CLa_high_end | 3.291 | -2.030 | -2.030 | 1.89 |

## 7. Figures (rule E8, figures/v5)

- `figures/v5/fe_archive_measured_lift.pdf`
- `figures/v5/fe_certified_region.pdf`
- `figures/v5/fe_feasibility_map.pdf`
- `figures/v5/fe_lift_loss.pdf`
- `figures/v5/fe_near_back_climb8.pdf`
- `figures/v5/fe_nominal_M1.pdf`
- `figures/v5/validation_v5.pdf`

- Nominal front transition with M1: filter changed the input on 1 ticks; smallest true lift margin 11.41 N; largest alpha 0.32 deg; smallest flight path -0.36 deg; largest level/c 92.
- Nominal back transition with M1: filter changed the input on 3 ticks; smallest true lift margin 11.50 N; largest alpha 0.51 deg; smallest flight path -0.48 deg; largest level/c 92.
- e_lift_loss, Lyapunov only: smallest true lift margin -11.78 N, 0.18 s below zero, largest rotor command 63.7 N, largest change per tick 4.5 N, reversals above 5 N 0.
- e_lift_loss, M1: smallest true lift margin -11.78 N, 0.02 s below zero, largest rotor command 118.8 N, largest change per tick 111.9 N, reversals above 5 N 2.
- e_lift_loss, M3 (3 N): smallest true lift margin -11.78 N, 0.02 s below zero, largest rotor command 118.8 N, largest change per tick 110.6 N, reversals above 5 N 4.
- d_back_climb8, Lyapunov only: smallest true lift margin -6.90 N, 0.74 s below zero, largest rotor command 63.7 N, largest change per tick 2.4 N, reversals above 5 N 0.
- d_back_climb8, M1: smallest true lift margin 0.47 N, 0.00 s below zero, largest rotor command 63.7 N, largest change per tick 1.5 N, reversals above 5 N 0.
- d_back_climb8, M3 (3 N): smallest true lift margin 3.17 N, 0.00 s below zero, largest rotor command 63.7 N, largest change per tick 4.6 N, reversals above 5 N 0.
- Certified region: c = 0.5000, c* = 1.0000; half extents at c: V 0.243 m/s, gamma 0.484 deg, theta 0.293 deg, T_r 4.87 N.
- Archive figure: medians of the share of each window below zero [%]: front_measured 15.1, front_kinematic 10.3, back_measured 14.6, back_kinematic 6.3, level cruise_measured 12.6, level cruise_kinematic 0.0; 39 cruise windows.
