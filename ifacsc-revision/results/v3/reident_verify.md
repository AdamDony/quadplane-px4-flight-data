# Independent check of the re-identification (reident.py, ident_v3.json)

Code: `ifac-jsc/code_v3_ident/verify_reident.py`. One process, 41 s.
Numbers: `results/v3/reident_verify.json`. Corrected model keys: `results/v3/ident_v3_model_keys.json`.
The script reads the raw .px4log with `code/archive/px4log.py` and its own signal code. It does not import `data.py`, `ident_check.py` or `reident.py`.
`ident_v3.json`, `reident.md` and `reident.py` were not changed.

## 1. Result in short

- The estimates are reproduced. C_D0, k_c, their HAC errors and the window estimates differ by less than 1e-6. The attitude fits differ by 0.
- The interval rule was applied as coded in the same way to every parameter. Recomputing every interval from the stored inputs gives 0 difference.
- The nominal values and every in-scope segment estimate lie inside their intervals.
- The names in the JSON match `code/model.py`. The order of the HALF keys differs.
- Nothing outside `results/v3/` and `code_v3_ident/` was written by this job.
- Four places where the code and the written rule disagree. None of them moves an interval end except the rounding of 1/lambda_r (Section 3).
- One new finding. The k_c and C_D0 estimates rest on the first 30 s of cruise (Section 5).

## 2. Re-derivation from the raw log

| Quantity | Own script | ident_v3.json | Difference |
|---|---|---|---|
| Wind (w_N, w_E) [m/s] | 1.281, -3.767 | same | below 2e-8 |
| C_D0 | 0.18463 (HAC 0.0206) | same | 6e-10 |
| k_c [N] | 37.417 (HAC 3.07) | same | 9e-8 |
| R^2 of the airspeed equation | 0.488 | same | |
| Cruise 1/kappa [s], g | 0.548, 0.646 (HAC 0.567, 0.148) | same | 0 |
| Back 1/kappa [s], g | 0.142, 0.364 | same | 0 |
| Front fixed-wing 1/kappa [s], g | 0.544, 1.284 | same | 0 |
| Back fit of 1/lambda_r [s] | 0.996 | same | 2e-9 |
| Transition fits of k_c [N] | 41.45 front, 22.01 back | same | 1e-9 |

Own sensitivity checks (not the paper's method):

- Pusher held between samples instead of interpolated: k_c 37.44 N, C_D0 0.1848.
- Shorter smoothing filters: k_c 37.45 N, C_D0 0.1849.
- Attitude fit on the raw logged samples with their own time steps: cruise 0.563 s and 0.643, back 0.140 s and 0.371.

## 3. The interval rule

Checks that pass:

- (a), (b) and (c) give the stored raw intervals for C_L0, C_D0, k_c, k_r, 1/kappa, g, 1/lambda_c and 1/lambda_r.
- R3 gives HALF 0.088 for C_L0 and 0.140 for C_D0. R5 and R6 give the stored KAPPA_INT, GAIN_INT, BETAC_INT, BETAR_INT and LAMC_INT.
- The excluded windows are the same: 1 for C_D0 and k_c, 1 for 1/kappa, 7 for g.
- The domain bound was used only for the lower end of 1/kappa.

Places where the code and the written rule disagree:

1. Rounding of 1/lambda_r (error, fixed in a new file).
   R6 rounds time constants outward to 0.01 s. The code used 0.001 s for both actuator lags.
   The computed upper end 0.9958 s becomes 1.00 s, so LAMR_INT is (1.0, 13.33) instead of (1.004, 13.33).
   The lower end 0.075 s is the stated value and stays (R4).
2. R4 for C_Lalpha and k (rule text incomplete).
   R4 says stated intervals are widened where R2 is wider. For k_r the code takes this hull. For C_Lalpha and k it does not.
   It keeps the CFD boxes because the flight intervals contain zero. That condition is in the code and the JSON note, not in the rule.
   The rule as written would give C_Lalpha 0 to 3.90 (symmetric 0 to 6.24) and k 0 to 0.075 (symmetric 0 to 0.121).
   The choice in the code is sensible. The rule text should state the condition, and the report should list it as an addition.
3. Scope of the final hover for k_r (rule text incomplete).
   The code drops the final hover because it lasts 2.3 s, under a 5 s minimum. The rule text has no minimum.
   `archive.py` uses only hovers of at least 20 s for a rotor map. That rule also drops it.
   If it were in scope, k_r = 162.5 N would set beta_r to 1.368.
   The rule text should name the 20 s criterion of `archive.py`, or state the 5 s minimum as an addition.
4. R^2 > 0 for output-error segment fits (not applied to the transition fits).
   The code checks R^2 only for the attitude segments.
   The front fit of 1/lambda_r has a pooled R^2 of -0.002, so it is out of scope.
   The front fits of k_c, 1/lambda_c and 1/lambda_r have a negative flight-path R^2 (-0.80 to -0.92). The front fit of k_r has 0.14.
   No end changes. The front fits set no end, and the back fit that sets 1/lambda_r has R^2 0.82.

## 4. Coverage

- The nominal value of every parameter lies inside its interval.
- Every in-scope segment estimate lies inside: k_c 41.45 and 22.01 N, k_r 107.7 and 103.6 N, 1/kappa 0.544 and 0.142 s, g 1.284 and 0.364, 1/lambda_r 0.772 and 0.996 s.
- The three estimates that left the published intervals lie inside: C_D0 0.185, k_c 37.4 N, back 1/kappa 0.142 s.
- Some in-scope windows lie outside, as the 10th to 90th percentile rule allows:
  - C_L0: 3 of 12 (1.045, 1.246, 1.035).
  - C_D0: 1 of 7 (0.0440, just below 0.0446).
  - k_c: 2 of 7 (49.6 and 16.8 N).
  - g: 1 of 4 (1.447).

## 5. Points for the authors

- k_c and C_D0 rest on one window. The first 30 s of cruise holds almost all the pusher variation (standard deviation 0.205, the other windows 0.018 to 0.036).
  Without that window the fit gives k_c = 21.4 N and C_D0 = 0.076. The other seven deletions give 37.6 to 39.2 N.
  21.4 N agrees with the power check (21.3 N at efficiency 0.45). Both values lie inside the new boxes.
  The delete-one-window jackknife error is 14.7 N for k_c and 0.099 for C_D0. The HAC errors are 3.07 N and 0.021.
- The attitude-loop errors depend on the estimator.
  For the cruise 1/kappa the HAC error is 0.567 s, the window jackknife 0.161 s and batch means 0.142 s.
  With the jackknife, term (a) gives 0.064 to 1.03 s, so the domain bound is not needed.
  For g it is the other way round. HAC gives 0.148 and the jackknife 0.341.
  The HAC error of 1/kappa grows with the lag window: 0.10 s at 0 lags, 0.46 s at 25, 0.57 s at 50, 0.64 s at 200.
- These do not change the rule result, which fixes the HAC error with 50 lags. They show that the lower end of 1/kappa and both ends of g are set by the choice of error estimate.

## 6. Key names

- NOM has the 13 keys of `model.NOM`, in the same order.
- HALF has the 4 keys of `model.HALF`. The order is CL0, CD0, CLa, k. `model.py` has CL0, CLa, CD0, k.
- KAPPA_INT, GAIN_INT, BETAC_INT, BETAR_INT, LAMC_INT and LAMR_INT are present, each with two increasing ends.
- ACT_INT has the keys of `synth.py` and agrees with the six intervals.
- `ident_v3_model_keys.json` holds the same keys in the order of `model.py`, with the corrected LAMR_INT.

## 7. Files

- Changed by this check: `code_v3_ident/verify_reident.py`, `results/v3/reident_verify.json`, `results/v3/ident_v3_model_keys.json`, `results/v3/reident_verify.md`. All are new.
- `reident.py` (20:22:43) and `ident_v3.json` (20:24:54) were not changed after the run.
- `reident.py` writes only `results/v3/ident_v3.json`. No bytecode cache was written in `code/`.
- Files changed since 19:50 by the other jobs: `code/sim3_meas.py`, `sim3_sub.py`, `sim3_sub_gains.py`, `sim3_sub_report.py` and files in `results/design/`. `REVIEW_COVERAGE.md` changed at 20:09, before the run.
- `submitted-2026-09-13/`, `cep-quadplane-paper/code/` and the raw log are unchanged.
