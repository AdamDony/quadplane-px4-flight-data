"""Writes results/v5/final_eval.md from results/v5/final_eval.json and the tables of final_report.tables().
Every number is read from final_eval.json (rule E9).  No file other than final_eval.md is written."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, numpy as np

RES5 = IFAC + "results/v5/"
CN = dict(lyap="Lyapunov only", stock="PX4-like logic", sub="submitted rows", M1="M1", M3="M3 (3 N)")

def f(v, n=2):
    if v is None: return "n/a"
    if isinstance(v, bool): return "yes" if v else "no"
    if isinstance(v, (int, np.integer)): return str(v)
    return f"{v:.{n}f}"

def pct(k, n): return f"{100 * k / n:.1f} %"

def write(J, T):
    MC = J["monte_carlo"]; C, PR = MC["cells"], MC["paired"]; CI = J["controller_inputs"]; L = []
    L += ["# Final evaluation of the v5 controller (IFACSC-D-26-00899, major revision)", "",
          "Script: `code_v5/final_eval.py` (stages mc, corners, near, feas, archive, figs, report), with `sim_v5.py`, `archive_v5.py`, "
          "`final_figs.py`, `final_report.py` and `final_md.py`. Rules E0 to E9 are the header of `final_eval.py` (stored in `final_eval.json` key `rules`). "
          "Every number below is in `results/v5/final_eval.json`.", "",
          "Run notes: one run of each stage, no rerun, no change of rule, controller, plant or metric. Pools of 5 worker processes "
          "(FE_NPROC = 5; 6 processes with the parent). Before the run the header text of final_eval.py was updated where it still quoted v4 "
          "numbers (bypass thresholds 3.333 and 3.833 N, theta_q 7.44 deg); the code already read these values from controller_v5.json and synth_v5.json.", "",
          "## 0. Inputs", "",
          f"- Controller: `{CI['source']}`. c = {f(CI['c'], 4)} (c* = {f(CI['c_star'], 4)}), g_hat = {f(CI['g_hat'], 4)}.",
          f"- Pitch gain (M1, M3): {f(CI['pitch_gain_M1'])}. Submitted-rows pitch gains (Lemma 6, upper, lower row): {f(CI['pitch_gains_sub'][0], 3)}, {f(CI['pitch_gains_sub'][1], 3)}.",
          f"- Lift gain: M1 {f(CI['lift_gain_M1'])} 1/s, M3 {f(CI['lift_gain_M3'])} 1/s. Bypass thresholds on the measured lift margin: M1 {f(CI['lift_threshold_M1'], 3)} N, M3 {f(CI['lift_threshold_M3'], 3)} N. M3 lift-row shift a_4 m_4 = {f(CI['lift_shift_M3'], 1)} N/s.",
          f"- Test set: seed {MC['seed']}, {MC['n_plants']} plants uniform on the v5 intervals, {MC['n_runs']} runs (5 controllers x 2 transitions x 500 plants). Total simulation wall time {f(MC['wall_s_total'] / 3600, 2)} h (sum over runs).", ""]
    L += ["## 1. Paired Monte Carlo (rule E4)", "", "### 1.1 Runs with a violation of any true barrier (table mc)", "",
          "CP 95 % upper = one-sided Clopper-Pearson upper bound. McNemar p = exact two-sided test of the discordant pairs against Lyapunov only.", "", T["mc"], ""]
    t = ["| Transition | Controller | Runs with a violation | Rate | CP 95 % two-sided interval | CP 95 % one-sided upper |", "|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in CN:
            x = C[f"{mode}_{c}"]; lo, hi = x["cp95_two_sided"]
            t.append(f"| {mode} | {CN[c]} | {x['runs_with_violation']} of {x['n']} | {pct(x['runs_with_violation'], x['n'])} | {100 * lo:.2f} % to {100 * hi:.2f} % | {100 * x['cp95_upper_one_sided']:.2f} % |")
    L += ["### 1.2 Clopper-Pearson intervals", "", "\n".join(t), ""]
    L += ["### 1.3 Runs with a violation, by barrier (table mc_barrier)", "", T["mc_barrier"], ""]
    L += ["### 1.4 Discordant pairs (table mc_pairs)", "", T["mc_pairs"], ""]
    t = ["| Transition | Comparison | Lyapunov only violates, other not | Other violates, Lyapunov only not | McNemar exact p | Plants where only the other violates (first 50) |", "|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in list(CN)[1:]:
            p = PR[f"{mode}_lyap_vs_{c}"]; t.append(f"| {mode} | Lyapunov only vs {CN[c]} | {p['lyap_only']} | {p['other_only']} | {p['mcnemar_exact_p']:.3g} | {', '.join(map(str, p['plants_other_only'])) or 'none'} |")
    L += ["### 1.5 Runs where the other controller violates and Lyapunov only does not", "", "\n".join(t), ""]
    L += ["### 1.6 Filter metrics, pooled over all ticks (table filter)", "", T["filter"], ""]
    t = ["| Transition | Filter | Ticks | Solver failures | Stage 2 without an infeasibility certificate | Stage-1 retried ticks | Gate ticks (lift gate closed inside L_P(c)) | Largest t* |", "|---|---|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in ("sub", "M1", "M3"):
            x = C[f"{mode}_{c}"]; t.append(f"| {mode} | {CN[c]} | {x['ticks']} | {x['solver_fail_ticks']} | {x['stage2_without_certificate']} | {x['stage1_retried_ticks']} | {x['gate_ticks']} | {f(x['tstar_max'], 3)} |")
    L += ["\n".join(t), ""]
    t = ["| Transition | Filter | Runs with stage 3 | of them with a violation | Violating runs without stage 3 | Pitch-down runs (with stage 3) | Lift runs (with stage 3) |", "|---|---|---|---|---|---|---|"]
    for k, x in MC["stage3_crosstab"].items():
        mode, c = k.split("_", 1); t.append(f"| {mode} | {CN[c]} | {x['stage3_runs']} | {x['stage3_runs_with_violation']} | {x['violating_runs_without_stage3']} | {x['pitch_down_runs']} ({x['pitch_down_runs_with_stage3']}) | {x['lift_runs']} ({x['lift_runs_with_stage3']}) |")
    L += ["Stage-3 cross table:", "", "\n".join(t), ""]
    L += ["### 1.7 Hypotheses of Theorem 1(b) before the first violation (table hyp)", "",
          "Hypotheses held = no stage-2, stage-3 or failed tick and the local lift slope of the true plant inside the C_Lalpha interval at every tick before the first violating tick.", "", T["hyp"], ""]
    t = ["| Transition | Filter | Violating runs with the hypotheses held | Plants (first 50) |", "|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in ("sub", "M1", "M3"):
            x = C[f"{mode}_{c}"]; t.append(f"| {mode} | {CN[c]} | {x['violating_runs_with_hypotheses_held']} | {', '.join(map(str, x['plants_violating_with_hypotheses_held'])) or 'none'} |")
    L += ["\n".join(t), ""]
    t = ["| Transition | Controller | Runs with the local slope outside the interval at some tick |", "|---|---|---|"]
    for mode in ("front", "back"):
        for c in CN: t.append(f"| {mode} | {CN[c]} | {C[f'{mode}_{c}']['runs_slope_outside_interval']} |")
    L += ["\n".join(t), ""]
    L += ["### 1.8 Share of ticks inside L_P(c) (table inside)", "", T["inside"], ""]
    t = ["| Transition | Controller | Smallest true lift margin [N] (plant) | Largest time with h_4 < 0 [s] | Mean time with h_4 < 0 over runs with any [s] | End airspeed [m/s] |", "|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in CN:
            x = C[f"{mode}_{c}"]; t.append(f"| {mode} | {CN[c]} | {f(x['worst_lift_margin'])} ({x['worst_lift_plant']}) | {f(x['lift_neg_s_max'])} | {f(x['lift_neg_s_mean_over_runs_with_any'])} | {f(x['V_end_min'])} to {f(x['V_end_max'])} |")
    L += ["### 1.9 Worst values", "", "\n".join(t), ""]
    if "corners" in J:
        Co = J["corners"]; W = Co["worst"]
        L += ["## 2. Worst corner (rule E5 f)", "",
              f"All 1024 corners of Theta_a x Z, Lyapunov only, both transitions ({Co['n_runs']} runs, {f(Co['time_s'], 0)} s). Runs with a violation: front {Co['runs_with_violation']['front']}, back {Co['runs_with_violation']['back']}. "
              f"Runs with a negative true lift margin: front {Co['lift_negative']['front']}, back {Co['lift_negative']['back']}.", "",
              f"Worst corner: index {W['j']}, {W['mode']} transition, smallest true lift margin {f(W['lift_min'])} N, {f(W['lift_neg_s'])} s below zero, largest alpha {f(W['alpha_max_deg'], 1)} deg. "
              "Corner: " + ", ".join(f"{k} = {f(v, 4)}" for k, v in W["corner"].items() if not isinstance(v, str)) + ".", ""]
    if "near" in J:
        L += ["## 3. Near-boundary cases (rule E5, table near)", "", T["near"], "", "Detail (table near_detail):", "", T["near_detail"], ""]
        cs = J["near"]["cases"]
        t = ["| Case | Transition | Start offset (gamma, theta) [deg] | Lift loss | Corner |", "|---|---|---|---|---|"]
        for n, v in cs.items(): t.append(f"| {n} | {v['mode']} | {v['offset_deg'] or 'none'} | {v['gust'] or 'none'} | {v['corner'] if v['corner'] is not None else 'nominal plant'} |")
        L += ["\n".join(t), ""]
    if "feasibility" in J:
        Fz = J["feasibility"]
        L += ["## 4. Feasibility map of the M1 rows (rule E6, table feas)", "",
              f"(A) {Fz['n_A']} samples of S: {Fz['A']['feasible']} feasible ({100 * Fz['A']['frac']:.1f} %); smallest level/c {f(Fz['A']['level_c_min'], 2)}, median {f(Fz['A']['level_c_median'], 0)}. "
              f"(B) {Fz['n_B']} states near the schedule ({Fz['shell_draws']} draws): {Fz['B']['feasible']} feasible ({100 * Fz['B']['frac']:.1f} %). theta_q = {f(Fz['theta_q_deg'], 2)} deg.", "",
              f"States with level/c <= 1: {Fz['level_c_le_1']['feasible']} of {Fz['level_c_le_1']['n']} feasible. Level/c <= 2 (= c*): {Fz['level_c_le_2']['feasible']} of {Fz['level_c_le_2']['n']}. "
              f"Smallest level/c of an infeasible state: {f(Fz['smallest_infeasible_level_c'], 2)} (all states), {f(Fz['smallest_infeasible_level_c_theta_q'], 2)} (|theta| <= theta_q).", "", T["feas"], ""]
    if "archive" in J:
        A = J["archive"]; S = A["summary"]
        L += ["## 5. Archive: measured lift margin at every recorded hand-off (rule E7, table archive)", "",
              f"{A['n_sessions']} sessions; k_c = {f(A['k_c'], 2)} N; accelerometer low-pass {A['filter_hz']} Hz.", "", T["archive"], ""]
        t = ["| Hand-offs | Both measured and nominal v5 negative | Measured only | Nominal only | Measured negative at 1 Hz / 5 Hz cut-off | Median share of window below 0: measured / kinematic | Kinematic: RMS difference to measured (median) [N], correlation (median) | Nominal submitted reproduces archive.json (max abs diff) [N] |", "|---|---|---|---|---|---|---|---|"]
        for kind in ("front", "back"):
            s = S[kind]; k = s["kinematic_check"]
            t.append(f"| {kind} | {s['both_negative']} | {s['measured_only']} | {s['nominal_only']} | {s['measured_1Hz']['negative']} / {s['measured_5Hz']['negative']} of {s['measured_1Hz']['n']} | "
                     f"{100 * s['frac_time_below_0']['measured_median']:.1f} % / {100 * s['frac_time_below_0']['kinematic_median']:.1f} % | {f(k['rms_diff_median'], 1)}, {f(k['corr_median'], 2)} | {s['reproduces_archive_json_max_abs_N']:.2e} |")
        L += ["\n".join(t), ""]
        cb = S["cruise_baseline"]
        L += [f"Cruise baseline (check E7c): {cb['windows']} level-cruise 10 s windows; measured margin negative somewhere in {cb['measured_neg']}, kinematic in {cb['kinematic_neg']}. "
              f"Median time below zero per window: measured {f(cb['measured_time_neg_median'])} s, kinematic {f(cb['kinematic_time_neg_median'])} s. "
              f"Median spread (std) in cruise: measured {f(cb['measured_std_median'], 1)} N, kinematic {f(cb['kinematic_std_median'], 1)} N. "
              f"Median share of cruise samples below zero: measured {100 * cb['measured_frac_below_0_median']:.1f} %, kinematic {100 * cb['kinematic_frac_below_0_median']:.1f} %. "
              f"Spread of (measured - kinematic): median {f(cb['diff_std_g_median'], 3)} g, range {f(cb['diff_std_g_range'][0], 3)} to {f(cb['diff_std_g_range'][1], 3)} g.", "",
              "Per hand-off (table archive_detail):", "", T["archive_detail"], ""]
    if "plant_slope" in J:
        ps = J["plant_slope"]
        t = ["| Polar | Slope at 0 deg | Slope at 5 deg | Smallest slope on [0, 5] deg | First alpha above 0 with the slope outside the interval [deg] |", "|---|---|---|---|---|"]
        for k in ("nominal", "CLa_low_end", "CLa_high_end"):
            x = ps[k]; t.append(f"| {k} | {f(x['slope_at_0'], 3)} | {f(x['slope_at_5deg'], 3)} | {f(x['min_slope_on_0_to_5deg'], 3)} | {f(x['alpha_first_outside_above_0_deg'], 2)} |")
        L += ["## 6. Local lift slope of the simulator plant against the C_Lalpha interval", "", f"Interval {f(ps['interval'][0], 3)} to {f(ps['interval'][1], 3)} 1/rad, 0.01 deg grid, V = 10 m/s, stall blend at 8 deg (width 2 deg).", "", "\n".join(t), ""]
    if "figures" in J:
        Fg = J["figures"]; L += ["## 7. Figures (rule E8, figures/v5)", ""] + [f"- `figures/v5/{x}`" for x in J["figure_files"]] + [""]
        if "nominal_front" in Fg:
            for mode in ("front", "back"):
                x = Fg[f"nominal_{mode}"]; L.append(f"- Nominal {mode} transition with M1: filter changed the input on {x['changed_ticks']} ticks; smallest true lift margin {f(x['lift_min'])} N; largest alpha {f(x['alpha_max_deg'], 2)} deg; smallest flight path {f(x['gam_min_deg'], 2)} deg; largest level/c {f(x['Vc_max'], 0)}.")
        for nm in ("e_lift_loss", "d_back_climb8"):
            if nm in Fg:
                for c in ("lyap", "M1", "M3"):
                    x = Fg[nm][c]; L.append(f"- {nm}, {CN[c]}: smallest true lift margin {f(x['lift_min'])} N, {f(x['lift_neg_s'])} s below zero, largest rotor command {f(x['Tr_cmd_max'], 1)} N, largest change per tick {f(x['Tr_cmd_largest_tick_change'], 1)} N, reversals above 5 N {x['Tr_cmd_reversals_over_5N']}.")
        if "region" in Fg:
            x = Fg["region"]; L.append(f"- Certified region: c = {f(x['c'], 4)}, c* = {f(x['c_star'], 4)}; half extents at c: V {f(x['half_extent_V'], 3)} m/s, gamma {f(x['half_extent_gamma_deg'], 3)} deg, theta {f(x['half_extent_theta_deg'], 3)} deg, T_r {f(x['half_extent_Tr'], 2)} N.")
        if "archive" in Fg: L.append(f"- Archive figure: medians of the share of each window below zero [%]: " + ", ".join(f"{k} {f(v, 1)}" for k, v in Fg["archive"]["medians_percent"].items()) + f"; {Fg['archive']['n_cruise_windows']} cruise windows.")
        L.append("")
    open(RES5 + "final_eval.md", "w").write("\n".join(L))
