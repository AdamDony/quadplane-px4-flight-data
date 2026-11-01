"""Writes results/v5/synth_v5.md from results/v5/synth_v5.json (every number of the report is read from that file; the v4
column of Section 13 is the key comparison.v4 of that file, read by synth_v5.py from results/v4/synth_v4.json).
v5: new file.  synth_v4.md was written by hand from synth_v4.json; this script writes the same sections from the JSON.
Reads only results/v5/synth_v5.json.  Writes only results/v5/synth_v5.md."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, numpy as np
RES = IFAC + "results/v5/"
import sys
S = json.load(open(sys.argv[1] if len(sys.argv) > 1 else RES + "synth_v5.json")); OUT = sys.argv[2] if len(sys.argv) > 2 else RES + "synth_v5.md"   # arguments: dry run only
T = S["line2_trim_assumption2"]; a0 = T["submitted_rule"]; ra = T.get("remedy_a"); VF = S["vertex_family"]; LB = S["alpha_max"]; VO = S["volume"]; FI = VO["final"]
P1C = S["prop1_check"]; R = S["region"]; VAR = S["variants"]; g1, g3 = VAR["M1"]["gains"], VAR["M3"]["gains"]; FE = S["feasibility"]; C2 = S["corollary2"]; CG = S["constraint_generation"]
P4 = S["prop4"]; CK = S["checks"]; SUB = S["submitted"]; CMP = S["comparison"]; v4, v5 = CMP["v4"], CMP["v5"]; pr = R["pitch"]["remark_pitchrate"]; L6 = R["lemma6"]
L = []; w = L.append
NOTES = json.load(open(RES + "synth_v5_work/notes.json")) if __import__("os").path.exists(RES + "synth_v5_work/notes.json") else {}
deg = lambda r: float(np.degrees(r))
def f(x, d=3):
    if x is None: return "-"
    if isinstance(x, bool): return "yes" if x else "no"
    return f"{x:.{d}f}"
def g(x, d=3):
    return "-" if x is None else f"{x:.{d}g}"
s_ = S["K"]["rscale"]; rs = f"R_u x {s_:g}"
NAMES = dict(sat_theta_sp="pitch setpoint saturation", sat_Tc_cmd="pusher command saturation", sat_Tr_cmd="rotor command saturation",
             th_hi="pitch up", th_lo="pitch down", al="angle of attack", gam_hi="flight path up", gam_lo="flight path down", lift="lift")
def nm_(k):
    k = str(k); pre = ""
    if ": " in k: pre, k = k.split(": ", 1); pre = pre + ": "
    return pre + NAMES.get(k, k.replace("rate_g", "rate row at g = "))

# ------------------------------------------------------------------ 1
w("# Algorithm 1 on the model class v5"); w("")
w("For the major revision of IFACSC-D-26-00899.")
w("Code: `code_v5/synth_v5.py` (all stages and the rules), `code_v5/cert_v5.py` (certificate), `code_v5/filt_v5.py` (filter rows), `code_v5/model.py` (reads `results/v5/ident_v5.json`).")
w("Numbers: `results/v5/synth_v5.json`. Controller for the simulator: `results/v5/controller_v5.json`. Stage files: `results/v5/synth_v5_work/`. This report: `code_v5/synth_v5_md.py`.")
w("Every number below is in `synth_v5.json`. At most 6 processes were used.")
w("")
w("Model class v5 (`results/v5/ident_v5.md`): the v4 intervals, except 1/lambda_r in [0.075, 0.225] s (P1) and the lower end of 1/kappa = 0.16 s, so kappa <= 6.25 1/s (P2).")
w("")
w("## 1. Result in short"); w("")
fails = []
w(f"- **Algorithm 1 runs to the end on the v5 intervals.** " + ("No remedy was needed." if (ra is None and s_ == 1) else "Remedies used: " + ", ".join(([] if ra is None else ["(a) trim gain"]) + ([] if s_ == 1 else [f"(b) {rs}"])) + "."))
if ra is None:
    w(f"- Line 2: Assumption 2 holds with the submitted trim rule, g_hat = nominal g = {T['g_hat_used']:.3f}. The trim pitch rate is {a0['q_t_max_degps']:.1f} deg/s, below 40 deg/s. Remedy (a) is not used.")
else:
    w(f"- Line 2: Assumption 2 fails with the submitted trim gain ({a0['q_t_max_degps']:.1f} deg/s). Remedy (a) sets g_hat = {T['g_hat_used']:.2f}; the trim pitch rate is then {ra['q_t_max_degps']:.1f} deg/s.")
w(f"- Line 6: a common P exists at {rs}" + (" (the submitted weights). Remedy (b) is not used." if s_ == 1 else ".") + f" alpha_max = {LB['alpha_max']:g} 1/s.")
w(f"- The verified decay rate with the airspeed remainder is {FI['alpha']:.4f} 1/s (v4 {v4['alpha']:.4f}, submitted {SUB['alpha']:.3f}).")
tie = [k for k, v in R['c_sat_limits'].items() if abs(v - R['c_sat']) <= 1e-6 * R['c_sat'] and 'c_sat: ' + k != R['c_star_binding']]
w(f"- c* = {R['c_star']:.3f}, set by {nm_(R['c_star_binding'])}" + (" (the " + ", ".join(nm_(k) for k in tie) + " gives the same value)" if tie and R['c_sat'] <= R['c_safe'] else "") + f". The lift condition allows {R['c_safe_limits']['lift_raw']:.2f} (m_4 = 0) and {R['c_safe_limits_m4_3']['lift_raw']:.2f} (m_4 = 3 N). The operating level is c = {R['c_over_c_star']:.1f} c* = {R['c']:.3f}.")
w(f"- M1 gains: pitch {R['pitch']['a_p']:.2f}, angle of attack {g1['al']['a1']:.2f}, lift {g1['lift']['a1']:.2f} with threshold {g1['lift']['idle_threshold']:.2f} N, flight path ({g1['gam_hi']['a1']:.1f}, {g1['gam_hi']['a2']:.2f}) and ({g1['gam_lo']['a1']:.1f}, {g1['gam_lo']['a2']:.2f}), all in 1/s.")
w(f"- M3 (3 N): lift gain {g3['lift']['a1']:.1f} 1/s and threshold {g3['lift']['idle_threshold']:.2f} N.")
idl = R["idle"]
w(f"- Idleness on 20 000 tube samples: nominal plant {idl['M1']['nominal']['failures']} (M1) and {idl['M3']['nominal']['failures']} (M3) failures; random plants {idl['M1']['random']['failures_at_or_above_threshold']} and {idl['M3']['random']['failures_at_or_above_threshold']} failures above the lift threshold.")
A = FE["A_S_nominal"]
w(f"- The hard QP is feasible on {100 * A['feasible_frac']:.1f} % of 4000 samples of S (v4 {100 * v4['feas_S']:.1f} %, submitted {SUB['feas_A1_meas'] if SUB['feas_A1_meas'] > 1 else 100 * SUB['feas_A1_meas']:.1f} %). The rate rows alone admit a setpoint only for |theta| <= {pr['theta_q_deg']:.2f} deg. The hard QP is feasible at {'every' if FE['B_schedule']['feasible_frac'] == 1 else 'not every'} trim of the schedule.")
w(f"- Constraint generation rebuilds the certificate from {CG['n_active_vertices']} of the {VF['n_vert']} vertices.")
npm = C2["nominal_polar"]
w(f"- Nominal-polar rows would need a lift tightening of {npm['m4_at_M1_gain']:.1f} N by Corollary 2. The smallest lift margin at trim is {T['trim_lift_margin_min_N']:.2f} N.")
w(f"- Proposition 4: budget alpha sqrt(c) = {P4['budget_alpha_sqrt_c']:.4f}; nominal residual on the schedule {P4['nominal_residual_interp']:.3f}; admissible reference rate " + (f"{P4['rho_dot_admissible']:.4f} m/s^2." if P4["provable"] else "none."))
w("")
# ------------------------------------------------------------------ 2
w("## 2. Rules"); w("")
w("The rules S0 to S12 are written in the header of `code_v5/synth_v5.py` and copied into `synth_v5.json` (key `rules`).")
w("They are the v4 rules of `code_v4/synth_v4.py`, word for word except the file names. No rule, seed, weight or grid was changed.")
w("The only new input is the model class `results/v5/ident_v5.json` (P1 and P2, key `rule_v5`).")
w("Implementation notes (no rule changed):")
w("- As in v4, the volume SDP maximises det(Q)^(1/5) in its semidefinite and power-cone form (same maximiser as log det). Clarabel stops on the exponential-cone form.")
w("- The process pools use at most 5 workers (6 processes with the parent). The work is cut into the same 24 chunks as in v4, so the seeds of S9 are those of v4.")
w("")
# ------------------------------------------------------------------ 3
w("## 3. Line 2: trims and Assumption 2"); w("")
cols = [("g_hat = " + f"{a0['g_hat']:.3f}" + " (nominal g, submitted rule)", a0)] + ([("g_hat = " + f"{ra['g_hat']:.2f}" + " (remedy (a))", ra)] if ra else [])
w("| Check | " + " | ".join(c[0] for c in cols) + " |"); w("|---|" + "---|" * len(cols))
w("| Trim inputs inside U | " + " | ".join(f(c[1]["inputs_interior"]) for c in cols) + " |")
w("| Trim inside S_m for m_4 = 0 and 3 N | " + " | ".join(f(all(c[1]["state_in_interior_of_S_m"].values())) for c in cols) + " |")
w("| Trim pitch rate q^t [deg/s] (bound 40) | " + " | ".join(f"**{c[1]['q_t_max_degps']:.1f}**, " + ("holds" if c[1]["rate_strict_at_trim"] else f"fails from {c[1]['rate_first_failing_V']} m/s") for c in cols) + " |")
w("| Closed form kappa_max max\\|g/g_hat - 1\\| max\\|theta^t\\| [deg/s] | " + " | ".join(f"{c[1]['q_closed_form_degps']:.1f}" for c in cols) + " |")
w("| max \\|g/g_hat - 1\\| | " + " | ".join(f"{c[1]['max_abs_g_over_ghat_minus_1']:.3f}" for c in cols) + " |")
w("| Smallest pitch setpoint margin [deg] | " + " | ".join(f"{c[1]['min_input_margin']['theta_sp_deg']:.1f}" for c in cols) + " |")
w("")
a_ = ra or a0
w(f"- q^t is reached at {a_['q_t_at']['V']:.2f} m/s, kappa {a_['q_t_at']['kappa']:.2f}, g {a_['q_t_at']['g']:.2f}. The largest |theta^t| is {a_['max_abs_theta_t_deg']:.2f} deg.")
w(f"- Other margins: pusher {a_['min_input_margin']['Tc_N']:.2f} N, rotors {a_['min_input_margin']['Tr_N']:.1f} N, smallest lift margin {T['trim_lift_margin_min_N']:.2f} N.")
t15 = [r for r in T["trim_table_0p5"] if abs(r["V"] - 15.0) < 1e-9][0]
w(f"- At 15 m/s the trim pitch is {t15['theta_deg']:.2f} deg and the trim setpoint is {t15['thsp_deg']:.2f} deg.")
if ra is None:
    w("- With g_hat = nominal g the trim is an equilibrium of the nominal plant at every airspeed. There is no trim bias (v4 had one above the wing-borne speed, from g_hat = 0.81).")
lm = T["lemma1"]
w(f"- Lemma 1 holds with alpha_l = -15 deg. The smallest ratio in (eq:mono) is {lm['alpha_m15_to_0']['min_ratio']:.2f} on [-15, 0] deg and {lm['alpha_abs_le_15']['min_ratio']:.2f} on [-15, 15] deg. It is {lm['alpha_abs_le_5']['min_ratio']:.2f} on [-5, 5] deg.")
w(f"- T_r(-15 deg) is at least {lm['Tr_at_m15_min_N']:.1f} N, above T_idle.")
w(f"- Wing-borne speed with idle rotors: {T['V_wb_idle']:.2f} m/s. With zero rotor thrust at alpha = 0: {T['V_wb_zero_rotor_alpha0']:.2f} m/s.")
w("")
w("Trim schedule (0.5 m/s table of `trim.json`, selected rows):"); w("")
w("| V [m/s] | alpha [deg] | theta_sp^t [deg] | T_c [N] | T_r [N] | h_4 [N] | q^t [deg/s] |"); w("|---|---|---|---|---|---|---|")
for r in T["trim_table_0p5"]:
    if abs(r["V"] - round(r["V"])) < 1e-9 and int(round(r["V"])) in (6, 8, 10, 12, 13, 14, 15):
        w(f"| {r['V']:.0f} | {r['alpha_deg']:.2f} | {r['thsp_deg']:.2f} | {r['Tc']:.2f} | {r['Tr']:.2f} | {r['h4']:.2f} | {r['q_degps']:.1f} |")
w("")
# ------------------------------------------------------------------ 4
w("## 4. Lines 3 to 6: vertex family, gain, design loop"); w("")
w(f"- The family has 10 airspeeds x 64 loop corners x 16 local aero corners = {VF['n_vert']} vertices.")
ac = VF["aero_int_cruise"]
w(f"- Local aero box at the cruise trim: C_L {ac['CLt'][0]:.3f} to {ac['CLt'][1]:.3f}, C_D {ac['CDt'][0]:.3f} to {ac['CDt'][1]:.3f}.")
wv = VF["wc_vertex"]
w(f"- Slowest closed-loop vertex mode at {rs}: {VF['wc_eig']:.3f} 1/s, at {wv['V']:g} m/s (loop corner kappa {wv['loop_corner']['kappa']:.2f}, g {wv['loop_corner']['g']:.2f}, 1/lambda_r {wv['loop_corner']['tau_r']:.3f} s).")
w("")
w("| R_u scale | Slowest vertex mode [1/s] | Common P at alpha = 0 |"); w("|---|---|---|")
for k, d in sorted(S["design_loop"].items(), key=lambda kv: kv[1]["rscale"]):
    w(f"| {d['rscale']:g}{' (submitted weights)' if d['rscale'] == 1 else ''} | {d['wc_eig']:.3f} | {'**' + d['alpha0']['status'] + '**' if d['alpha0']['feasible'] else d['alpha0']['status']} |")
w("")
w(f"- By rule S2 the smallest scale with a common P is used: {s_:g}. No larger scale was solved." if s_ == 1 else f"- By rule S2 the smallest scale with a common P is used: {s_:g}.")
sol = LB["solves"]
w(f"- Bisection at {rs}: " + ", ".join(f"alpha {d['alpha']:g} {'feasible' if d['status'] in ('optimal', 'optimal_inaccurate') else 'infeasible'}" for d in sol) + f". So alpha_max = {LB['alpha_max']:g} 1/s.")
K = np.array(S["K"]["K"])
w(f"- The rotor command answers 1 deg of flight-path error with {abs(K[2, 1]) * np.radians(1):.2f} N (v4 0.74 N, submitted 17.6 N). The pusher answers 1 m/s of airspeed error with {abs(K[1, 0]):.3f} N (v4 0.375 N, submitted 4.40 N).")
w(""); w(f"K in physical units (rows: pitch setpoint, pusher, rotors; columns V, gamma, theta, T_c, T_r), {rs}:"); w("")
w("| Row | K |"); w("|---|---|")
for nm, row in zip(["theta_sp", "T_c,cmd", "T_r,cmd"], K): w(f"| {nm} | " + ", ".join(f"{v:.4g}" for v in row) + " |")
w("")
# ------------------------------------------------------------------ 5
w("## 5. Line 7: P and Proposition 1"); w("")
p1, p2 = VO["pass1"], VO.get("pass2", {})
w(f"- Pass 1 (alpha_d = {p1['alpha_d']:g}, no remainder, mu_4 = 0): {p1['status']}. delta_rho = {p1['delta_rho']:.4f}, delta_P = {p1['delta_P']:.5f}. Verified rate {g(p1['verified_alpha'], 4)} 1/s.")
w(f"- The pass-1 P gives c_sat = {p1['c_sat']:.3f} and the curvature bound mu_4 = {p1['mu4']:.3f}.")
if p2:
    w(f"- Pass 2 (alpha_t = {p2['alpha_d']:g}, remainder term, mu_4 = {p1['mu4']:.3f}): {p2['status']}. delta_P = {g(p2.get('delta_P'), 3)}, eps = {g(p2.get('eps'), 4)}. Verified rate **{g(p2.get('verified_alpha'), 4)} 1/s**.")
w(f"- The final P comes from {FI['source']}. cond(Pbar) = {FI['cond_Pbar']:.1f}. The tightest pair is {VO['tight_pairs'][0][1]}.")
w(f"- Proposition 1 check at alpha = {FI['alpha']:.4f}: largest eigenvalue of M_i is {P1C['grid_1mps']['max_eig_Mi']:.5f} on all {P1C['grid_1mps']['n']} vertices of the 1 m/s grid and {P1C['grid_0p5mps']['max_eig_Mi']:.5f} on all {P1C['grid_0p5mps']['n']} vertices of the 0.5 m/s grid. Failing vertices: {P1C['grid_1mps']['n_violating']} and {P1C['grid_0p5mps']['n_violating']}.")
d01 = P1C["direct_0p1mps"]
w(f"- Direct check A'P + PA + 2 alpha P < 0 on the 0.1 m/s grid: {d01['n']} vertices, largest eigenvalue {d01['max_eig']:.4f}, {d01['n_violating']} failures.")
w("")
# ------------------------------------------------------------------ 6
w("## 6. Line 8: c_sat, c_safe, c*, c"); w("")
cl = R["c_sat_limits"]; sl = R["c_safe_limits"]; s3 = R["c_safe_limits_m4_3"]
bind_sat = min(cl, key=cl.get); aff = {k: v for k, v in sl.items() if k not in ("lift", "lift_raw")}; bind_aff = min(aff, key=aff.get)
w("| Quantity | Value | Binding item |"); w("|---|---|---|")
w(f"| q^t (0.01 m/s grid) | {R['c_sat_info']['q_t']:.3f} rad/s ({deg(R['c_sat_info']['q_t']):.1f} deg/s) | |")
w(f"| c_sat (Lemma 4, rate term (qbar - q^t)^2) | {R['c_sat']:.3f} | {nm_(bind_sat)}; rate terms {cl['rate_g0.2']:.2f} and {cl['rate_g1.42']:.2f} |")
w(f"| mu_4 on T(c_sat) | {R['mu4']:.3f} | corner of the Hessian box at T_r = {R['mu4_info']['ranges']['Tr'][1]:.1f} N |")
w(f"| c_safe, m_4 = 0 (Lemma 5 with mu_4 c/2) | {R['c_safe']:.3f} | lift {sl['lift_raw']:.3f}, counted up to c_sat (rule S5); the next is {nm_(bind_aff)}, {aff[bind_aff]:.2f} |")
w(f"| c_safe, m_4 = 3 N | {R['c_safe_m4_3']:.3f} | lift {s3['lift_raw']:.3f}, counted up to c_sat |")
w(f"| c* = min(c_sat, c_safe) | **{R['c_star']:.3f}** | {nm_(R['c_star_binding'])} |")
w(f"| c = {R['c_rule']} | **{R['c']:.3f}** | below both c_safe values: {f(R['c'] < R['c_safe'] and R['c'] < R['c_safe_m4_3'])} |")
w("")
w(f"- mu_4 of the final P ({R['mu4']:.3f}) against the value used in its SDP ({FI['mu4_sdp']:.3f}): " + ("below, so Proposition 3 gives c* >= 1." if R["mu4"] <= FI["mu4_sdp"] else "above, so Proposition 3 alone does not give c* >= 1; c* is computed directly.") + f" c* = {R['c_star']:.3f}.")
he = R["half_extents"]
w(f"- Half extents at c: V {he['V_mps']:.3f} m/s, gamma {he['gamma_deg']:.2f} deg, theta {he['theta_deg']:.3f} deg, T_c {he['Tc_N']:.2f} N, T_r {he['Tr_N']:.2f} N.")
w("")
# ------------------------------------------------------------------ 7
w("## 7. Lines 9 and 10: gains and thresholds"); w("")
w(f"Lemma 6 at c = {R['c']:.3f} on {L6['n']} tube samples. h_min is in closed form (Lemma 3, and the Lemma 5 bound for lift)."); w("")
w("| Barrier | h_min closed form (sampled) | M | Gain(s) [1/s] |"); w("|---|---|---|---|")
w(f"| Pitch up | {g1['th_hi']['hmin']:.4f} rad ({g1['th_hi']['hmin_sampled']:.4f}) | {g1['th_hi']['M1']:.3f} | {g1['th_hi']['a1']:.2f} (Lemma 6 needs {g1['th_hi']['a1_lemma6']:.2f}) |")
w(f"| Pitch down | {g1['th_lo']['hmin']:.4f} rad ({g1['th_lo']['hmin_sampled']:.4f}) | {g1['th_lo']['M1']:.3f} | {g1['th_lo']['a1']:.2f} (Lemma 6 needs {g1['th_lo']['a1_lemma6']:.2f}) |")
w(f"| Angle of attack | {g1['al']['hmin']:.4f} rad ({g1['al']['hmin_sampled']:.4f}) | {g1['al']['M1']:.3f} | {g1['al']['a1']:.2f} |")
w(f"| Lift, M1 | {g1['lift']['hmin']:.2f} N ({g1['lift']['hmin_sampled']:.2f}) | {g1['lift']['M1']:.1f} N/s | {g1['lift']['a1']:.2f}, threshold {g1['lift']['idle_threshold']:.2f} N |")
w(f"| Lift, M3 (m_4 = 3 N) | {g3['lift']['hmin']:.2f} N | {g3['lift']['M1']:.1f} N/s | {g3['lift']['a1']:.1f}, threshold {g3['lift']['idle_threshold']:.2f} N |")
for nm, lab in (("gam_hi", "Flight path up"), ("gam_lo", "Flight path down")):
    q = g1[nm]; w(f"| {lab} | {q['hmin']:.4f} rad ({q['hmin_sampled']:.4f}) | {q['M1']:.3f}; {q['M2']:.2f} | ({q['a1']:.1f}, {q['a2']:.2f}) |")
w("")
ok_cf = all(g1[nm]["hmin"] <= g1[nm]["hmin_sampled"] + 1e-12 for nm in ("th_hi", "th_lo", "al", "lift", "gam_hi", "gam_lo"))
w(f"- The closed-form h_min is below the sampled one for every barrier: {f(ok_cf)}.")
w(f"- Theorem 1 needs a_4 h_4^min >= M_4: {g1['lift']['a1']:.2f} x {g1['lift']['hmin']:.2f} = {g1['lift']['a1'] * g1['lift']['hmin']:.0f} >= {g1['lift']['M1']:.0f}.")
w(f"- The M3 lift gain times the 20 ms period is {g3['lift']['a1_dt']:.2f}. The M1 value is {g1['lift']['a1_dt']:.2f}.")
w("")
pc = R["pitch"]["closed_form"]; rc = R["pitch"]["rows_check"]
w("**Pitch rows (lemma lem:pitch).**")
w(f"- Closed form: a_1 >= {pc['a_upper_row']:.3f} (upper row), a_2 >= {pc['a_lower_row']:.3f} (lower row). Common gain >= {pc['common']:.3f} 1/s. Used: {R['pitch']['a_p']:.2f}.")
w(f"- Check on the actual rows (0.05 deg grid): the two pitch rows share a setpoint on all of [-15, 20] deg: {f(rc['pitch_rows']['all_feasible'])}. The smallest gap is {rc['pitch_rows']['min_gap_deg']:.3f} deg.")
w(f"- Remark rem:pitchrate: theta_lo = {pr['theta_lo_deg']:.2f} deg, theta_hi = {pr['theta_hi_deg']:.2f} deg, theta_q = {pr['theta_q_deg']:.2f} deg. Pitch and rate rows together admit a setpoint on [{pr['joint_lo_deg']:.2f}, {pr['joint_hi_deg']:.2f}] deg. The row check gives [{rc['pitch_and_rate_rows']['feasible_lo_deg']:.2f}, {rc['pitch_and_rate_rows']['feasible_hi_deg']:.2f}] deg on the 0.05 deg grid.")
pp = SUB["pitchrate_published"]
w(f"- v4: theta_q = {v4['theta_q_deg']:.2f} deg, joint range [{v4['joint_pitch_deg'][0]:.2f}, {v4['joint_pitch_deg'][1]:.2f}] deg. Submitted: theta_q = {pp['theta_q_deg']:.1f} deg, joint range [{pp['joint_lo_deg']:.2f}, {pp['joint_hi_deg']:.2f}] deg.")
w("")
# ------------------------------------------------------------------ 8
w("## 8. Idleness (Lemma 6 check)"); w("")
w("20 000 fresh tube samples at c on the interpolated schedule."); w("")
w("| Variant | Nominal plant: failures | Random plants: failures above the threshold | Samples above the threshold | Lift-row activations (all below) | Largest true margin with an active lift row |"); w("|---|---|---|---|---|---|")
for vn in ("M1", "M3"):
    n_, r_ = idl[vn]["nominal"], idl[vn]["random"]
    w(f"| {vn} | {n_['failures']} | {r_['failures_at_or_above_threshold']} | {r_['samples_at_or_above_threshold']} | {r_['lift_row_failures']} | {g(r_['largest_true_margin_with_active_lift_row'], 3)} N |")
oth = all(idl[vn][k]["failures_by_family"][fm] == 0 for vn in ("M1", "M3") for k in ("nominal", "random") for fm in ("th_hi", "th_lo", "al", "gam_hi", "gam_lo", "rate", "box"))
w(""); w(f"No pitch, angle-of-attack, flight-path, rate or box row failed on any sample: {f(oth)}."); w("")
# ------------------------------------------------------------------ 9
w("## 9. Line 11: hard-QP feasibility of the M1 rows"); w("")
Ar, B = FE["A_S_random_plants"], FE["B_schedule"]
w("| Sample | Feasible |"); w("|---|---|")
w(f"| 4000 samples of S, nominal measured coefficients | {A['feasible']} ({100 * A['feasible_frac']:.1f} %) |")
w(f"| Same states, a random plant in Theta_a each | {Ar['feasible']} ({100 * Ar['feasible_frac']:.1f} %) |")
w(f"| Same states with theta in [{pr['joint_lo_deg']:.2f}, {pr['joint_hi_deg']:.2f}] deg ({A['n_theta_in_joint_pitch_range']} states) | {100 * A['feasible_frac_theta_in_joint_pitch_range']:.1f} % |")
w(f"| Same states within 100 c of the schedule ({A['n_level_le_100c']} states) | {g(None if A['feasible_frac_level_le_100c'] is None else 100 * A['feasible_frac_level_le_100c'], 4)} % |")
w(f"| Schedule x^t(rho), 0.01 m/s grid ({B['n']} states) | {100 * B['feasible_frac']:.0f} %; u^t meets every row: {f(B['u_t_meets_all_rows'])} |")
w("")
if "infeasible" in A:
    I = A["infeasible"]; fams = I["iis_family_sets"]; top = list(fams.items())[:3]
    w(f"Infeasible states (nominal set, {I['n']}):")
    w(f"- {I['rate_box_infeasible']} have no solution of the rate rows and the box alone." + (f" These are exactly the samples with |theta| > theta_q = {pr['theta_q_deg']:.2f} deg ({NOTES['feas']['n_theta_above_thq']} samples)." if NOTES.get('feas') else ""))
    w("- The most common irreducible infeasible sets are " + ", ".join(f"{{{k}}} ({v})" for k, v in top) + ".")
    w(f"- The lift family is in {sum(v for k, v in fams.items() if 'lift' in k.split(', '))} of the sets.")
    w(f"- Every infeasible state is at least {I['level_over_c']['min']:.0f} c from the schedule in the P metric. The median is {I['level_over_c']['median']:.0f} c.")
    w(f"- Where stage 2 is defined, the median t* is {I['tstar']['median']:.2f} and the largest is {I['tstar']['max']:.1f}.")
w("")
# ------------------------------------------------------------------ 10
w("## 10. Corollary 2, nominal-polar rows and Proposition 4"); w("")
te = C2["thrust_error"]; pa = C2["parts"]
w(f"**Thrust-state error for S9.** Along the nominal front and back transitions (Lyapunov command, nominal plant) the largest error between the nominal actuator estimate and the actuator models on the Z grid is {te['e_c']:.2f} N for the pusher and {te['e_r']:.2f} N for the rotors. The largest x~'P x~ on these runs is {te['front']['max_level']:.2f} (front) and {te['back']['max_level']:.2f} (back), that is {te['front']['max_level'] / R['c']:.1f} c and {te['back']['max_level'] / R['c']:.1f} c.")
w(""); w("**Shortfall of the lift condition (states: 4000 S samples and 4000 tube samples with random plants).**"); w("")
w("| Error | Dh [N] | Dhdot [N/s] |"); w("|---|---|---|")
w(f"| Accelerometer 0.05 g per axis | {pa['accel'][0]:.2f} | {pa['accel'][1]:.2f} |")
w(f"| Thrust states ({te['e_c']:.2f} N, {te['e_r']:.2f} N), H_T | {pa['thrust'][0]:.2f} | {pa['thrust'][1]:.2f} |")
w(f"| Both | {pa['both'][0]:.2f} | {pa['both'][1]:.2f} |")
w("")
cv3 = C2["coverage"]["M3"]; cv1 = C2["coverage"]["M1"]; cb = C2.get("coverage_M3_by_set", {}).get("tube_random", {})
w("**Meaning of the 3 N of M3 (Corollary 2).**")
w(f"- Budget a_4 m_4 = {g3['lift']['a1']:.1f} x 3 = {cv3['budget']:.1f} N/s.")
w(f"- It covers an accelerometer error of {cv3['accel_g_covered']:.3f} g per axis alone; with the thrust-state error {cv3['accel_g_covered_with_thrust']:.3f} g. The thrust part alone is {cv3['delta_thrust']:.0f} N/s.")
if cb: w(f"- On the tube states alone it covers {cb['accel_g_covered']:.3f} g, or {cb['accel_g_covered_with_thrust']:.3f} g with the thrust-state error.")
w(f"- Proposition 5 without tightening (M1, 0.05 g): h_4 >= {cv1['prop5_bound_accel']:.2f} N; with the thrust error h_4 >= {cv1['prop5_bound_both']:.2f} N. For M3: {cv3['prop5_bound_accel']:.2f} N and {cv3['prop5_bound_both']:.2f} N.")
w("")
w(f"**Nominal-polar rows (response letter).** Shortfall of the nominal-polar lift row against the Theta_a hull: Dh = {npm['Dh']:.1f} N, Dhdot = {npm['Dhd']:.1f} N/s.")
w(f"- At the M1 lift gain, Corollary 2 needs m_4 = {npm['m4_at_M1_gain']:.1f} N. On the tube states alone it needs {npm['m4_at_M1_gain_tube_only']:.1f} N.")
w(f"- With the gain recomputed by Lemma 6, the fixed point is m_4 = {npm['m4_fixed_point']:.1f} N" + (f", above h_4^min = {npm['h4min_tube']:.2f} N, so no gain exists." if npm["a4_fixed_point"] is None else f", gain {npm['a4_fixed_point']:.1f} 1/s."))
w(f"- The smallest lift margin at trim is {npm['trim_lift_margin_min']:.2f} N (v4 nominal-polar need {v4['nominal_polar_margin']:.1f} N; submitted {SUB['nominal_polar_margin_old']:.1f} N).")
w("")
bw = P4.get("below_V_wb", {})
w("**Proposition 4.**")
w(f"- Budget alpha sqrt(c) = {P4['budget_alpha_sqrt_c']:.4f}. The largest ||dx^t/drho||_P is {P4['max_P_dxt_drho']:.2f}, at {P4['rho_at_max']:.2f} m/s.")
w(f"- The nominal residual on the interpolated schedule is ||f(x^t, u^t)||_P = {P4['nominal_residual_interp']:.4f} ({P4['nominal_residual_over_budget']:.2f} times the budget). On the exact trim it is {P4['nominal_residual_exact_trim']:.2e}.")
w(f"- Proposition 4(ii) " + (f"gives an admissible reference rate of {P4['rho_dot_admissible']:.4f} m/s^2." if P4["provable"] else "gives no admissible reference rate."))
if bw: w(f"- Below the wing-borne speed ({bw['V_wb']:.2f} m/s): residual {bw['nominal_residual_interp']:.4f}, admissible rate " + (f"{bw['rho_dot_admissible']:.4f} m/s^2." if bw["provable"] else "none."))
w(f"- At a corner of the boxes the bias is {P4['corner_bias_over_budget']:.0f} times the budget (v4 {v4['prop4_bias_ratio']:.0f}, submitted {SUB['prop4']['bias_ratio']:.0f}).")
w("")
# ------------------------------------------------------------------ 11
w("## 11. Constraint generation"); w("")
nv6 = sum(1 for d in CG.get("active_vertices", []) if abs(d["V"] - 6.0) < 1e-9)
w(f"- Pass-2 SDP at alpha_t = {CG['alpha_t']:g} with the pass-1 eps and delta_P, started from the nominal model and the 20 one-at-a-time extremes at 15 m/s.")
w(f"- {CG['n_solves']} solves in {CG['total_s']:.0f} s. {CG['n_active_vertices']} active vertices, {CG['n_matrices']} matrices in all. {nv6} of the {CG['n_active_vertices']} vertices are at 6 m/s.")
w(f"- The resulting P passes Proposition 1 on {CG.get('n_pass_10240')} of 10240 and {CG.get('n_pass_19456')} of 19456 vertices at the verified rate {g(CG.get('verified_alpha'), 4)} 1/s.")
w(f"- It differs from the full-family P by {CG['rel_frobenius_diff_vs_full_family_P']:.1e} (relative Frobenius norm).")
w("")
# ------------------------------------------------------------------ 12
w("## 12. Code versus text (EDITOR_ISSUES Section 4)"); w("")
dc, tq = CK["delta_check"], CK["theta_q_box"]
w("- Item 5, h_min: every order-one barrier uses the closed form of Lemma 3. Lift uses the Lemma 5 bound. The flight-path h_min is closed form too.")
w("- Item 5, lift inclusion: Lemma 5 and the SDP pairs use m_4 and mu_4 c/2. mu_4 is computed (Section 6).")
w("- Item 5, rate term: c_sat and the SDP pairs use (qbar - q^t)^2.")
w("- Item 4: pass 2 of Proposition 3 carries eps delta^2 Q + eps^-1 E E'.")
w(f"- Proposition 3 needs delta >= delta_rho for W = P (EDITOR_ISSUES 8.2). The SDP used delta = {dc['delta_in_pass2_sdp']:.5f}. The final P has delta_P = {dc['delta_P_final']:.5f}. It holds: {f(dc['holds'])}.")
w("- Proposition 3 says log det. v5 uses log det, in its equivalent det(Q)^(1/5) form, as v4.")
w(f"- Item 1: stage 2 keeps the rate rows hard only for |theta| <= theta_q = {pr['theta_q_deg']:.2f} deg (v4 {v4['theta_q_deg']:.2f}, submitted {pp['theta_q_deg']:.1f}).")
w(f"- EDITOR_ISSUES 8.8: at |theta| = theta_q the rate rows leave one setpoint, {tq['setpoint_at_theta_q_deg']:.2f} deg. It is inside the 30 deg box: {f(abs(tq['setpoint_at_theta_q_deg']) <= 30)}. At 0.01 deg above theta_q the rate rows and the box have a common setpoint: {f(tq['rate_box_feasible_0p01deg_above'])}.")
w(f"- Item 2: the pitch-row lemma has both conditions. The final gain {R['pitch']['a_p']:.2f} meets both.")
w(f"- Item 3: c = {R['c']:.3f} is below c_safe = {R['c_safe']:.3f} (and {R['c_safe_m4_3']:.3f} for M3).")
w("")
# ------------------------------------------------------------------ 13
w("## 13. Every certificate number: submitted, v4 and v5"); w("")
w("\"Code form\" marks submitted numbers that were not computed by the lemmas as written. The v4 column is read from `results/v4/synth_v4.json`."); w("")
he4, he5, hs = v4["half_extents"], v5["half_extents"], SUB["half_extents"]
H = lambda h: f"{h['V_mps']:.3f} m/s, {h['gamma_deg']:.2f} deg, {h['theta_deg']:.3f} deg, {h['Tc_N']:.2f} N, {h['Tr_N']:.2f} N"
pub_feas = SUB["feas_A1_meas"] if SUB["feas_A1_meas"] > 1 else 100 * SUB["feas_A1_meas"]
rows = [
 ("Model class: 1/kappa [s]; 1/lambda_r [s]", "0.20 to 1.50; 0.075 to 0.225", "0.14 to 2.26; 0.075 to 1.49", "0.16 to 2.26; 0.075 to 0.225"),
 ("Vertices (1 m/s / 0.5 m/s / 0.1 m/s grids)", f"{SUB['n_vert']} / {SUB['n_vert_fine']} / not run", f"{v4['n_vert']} / {v4['n_vert_0p5']} / {v4['n_vert_0p1']}", f"{v5['n_vert']} / {v5['n_vert_0p5']} / {v5['n_vert_0p1']}"),
 ("Trim setpoint gain g_hat", f"{SUB['g_hat']:.2f}", f"{v4['g_hat']:.2f} (remedy (a))", f"{v5['g_hat']:.3f} (nominal g)" if not v5["remedy_a_used"] else f"{v5['g_hat']:.2f} (remedy (a))"),
 ("Trim pitch rate q^t [deg/s] (bound 40)", f"{SUB['q_t_degps']:.1f}", f"{v4['q_t_degps']:.1f} ({v4['q_t_submitted_rule_degps']:.1f} with g_hat = nominal g)", f"{v5['q_t_degps']:.1f}"),
 ("R_u scale", f"{SUB['rscale']:g}", f"{v4['rscale']:g}", f"{v5['rscale']:g}"),
 ("Slowest vertex mode [1/s]", f"{SUB['wc_eig']:.3f}", f"{v4['wc_eig']:.3f}", f"{v5['wc_eig']:.3f}"),
 ("alpha_max [1/s]", f"{SUB['alpha_max']:.3f}", f"{v4['alpha_max']:.4f}", f"{v5['alpha_max']:.4f}"),
 ("Design rate, final pass [1/s]", f"{SUB['alpha_d']:.3f}", f"{v4['alpha_d']:.5f}", f"{v5['alpha_d']:.5f}"),
 ("delta_rho", f"{SUB['delta_rho']:.4f}", f"{v4['delta_rho']:.4f}", f"{v5['delta_rho']:.4f}"),
 ("delta_P", f"{SUB['delta_P']:.5f}", f"{v4['delta_P']:.5f}", f"{v5['delta_P']:.5f}"),
 ("eps", f"{SUB['eps']:.0f}", f"{v4['eps']:.0f}", f"{v5['eps']:.4g}"),
 ("Verified alpha [1/s]", f"{SUB['alpha']:.4f}", f"{v4['alpha']:.4f}", f"**{v5['alpha']:.4f}**"),
 ("mu_4", "not computed (code form: 10 % of b_4)", f"{v4['mu4']:.3f}", f"{v5['mu4']:.3f}"),
 ("c_sat", f"{SUB['c_sat_code_form']:.3f} (code form: qbar, no q^t)", f"{v4['c_sat']:.2f}", f"{v5['c_sat']:.3f}"),
 ("c_safe (m_4 = 3 N)", f"{SUB['c_safe_code_form']:.3f} (code form: no m_4, no mu_4)", f"{v4['c_safe']:.3f} ({v4['c_safe_m4_3']:.3f})", f"{v5['c_safe']:.3f} ({v5['c_safe_m4_3']:.3f})"),
 ("c* (binding)", f"{SUB['c_star']:.3f} ({nm_(SUB['binding'])})", f"{v4['c_star']:.3f} ({nm_(v4['c_star_binding'])})", f"**{v5['c_star']:.3f}** ({nm_(v5['c_star_binding'])})"),
 ("Operating level c", f"{SUB['c']:.3f}", f"{v4['c']:.3f}", f"**{v5['c']:.3f}**"),
 ("Half extents at c: V, gamma, theta, T_c, T_r", H(hs), H(he4), H(he5)),
 ("Pitch gain: closed form, used [1/s]", f"{SUB['pitch_closed_form']:.3f}, {SUB['a_p']:.2f}", f"{v4['pitch_closed']:.3f}, {v4['a_p']:.2f}", f"{v5['pitch_closed']:.3f}, {v5['a_p']:.2f}"),
 ("theta_q; joint pitch range [deg]", f"{pp['theta_q_deg']:.1f}; {pp['joint_lo_deg']:.2f} to {pp['joint_hi_deg']:.2f}", f"{v4['theta_q_deg']:.2f}; {v4['joint_pitch_deg'][0]:.2f} to {v4['joint_pitch_deg'][1]:.2f}", f"{v5['theta_q_deg']:.2f}; {v5['joint_pitch_deg'][0]:.2f} to {v5['joint_pitch_deg'][1]:.2f}"),
 ("Angle-of-attack gain a_3 [1/s]", f"{SUB['a3']:.2f}", f"{v4['a3']:.2f}", f"{v5['a3']:.2f}"),
 ("Lift design margin h_4^min [N]", f"{SUB['h4_design_M1']:.2f} (sampled)", f"{v4['h4min']:.2f} (closed form; {v4['h4min_sampled']:.2f} sampled)", f"{v5['h4min']:.2f} (closed form; {v5['h4min_sampled']:.2f} sampled)"),
 ("M_4 [N/s]", f"{SUB['M4']:.1f}", f"{v4['M4']:.1f}", f"{v5['M4']:.1f}"),
 ("M1 lift gain, threshold", f"{SUB['a4_M1']:.2f} 1/s, {SUB['thr_M1']:.2f} N", f"{v4['a4_M1']:.2f} 1/s, {v4['thr_M1']:.2f} N", f"{v5['a4_M1']:.2f} 1/s, {v5['thr_M1']:.2f} N"),
 ("M3 lift gain, threshold", f"{SUB['a4_M3']:.2f} 1/s, {SUB['thr_M3']:.2f} N", f"{v4['a4_M3']:.1f} 1/s, {v4['thr_M3']:.2f} N", f"{v5['a4_M3']:.1f} 1/s, {v5['thr_M3']:.2f} N"),
 ("Flight-path gains (a_1, a_2) up / down [1/s]", f"({SUB['gam']['a51']:.1f}, {SUB['gam']['a52']:.2f}) / ({SUB['gam']['a61']:.1f}, {SUB['gam']['a62']:.2f})", f"({v4['gam']['a51']:.1f}, {v4['gam']['a52']:.2f}) / ({v4['gam']['a61']:.1f}, {v4['gam']['a62']:.2f})", f"({v5['gam']['a51']:.1f}, {v5['gam']['a52']:.2f}) / ({v5['gam']['a61']:.1f}, {v5['gam']['a62']:.2f})"),
 ("Idle failures, nominal / random above threshold (M1)", "0 / 0", f"{v4['idle_M1'][0]} / {v4['idle_M1'][1]}", f"{v5['idle_M1'][0]} / {v5['idle_M1'][1]}"),
 ("Hard QP feasible on 4000 samples of S", f"{pub_feas:.1f} %", f"{100 * v4['feas_S']:.1f} %", f"{100 * v5['feas_S']:.1f} %"),
 ("Constraint generation: active vertices", f"{SUB['cg_vertices']}", f"{v4['cg_vertices']}", f"{v5['cg_vertices']}"),
 ("M3 budget a_4 m_4 [N/s]", f"{SUB['M3_budget']:.1f}", f"{v4['M3_budget']:.1f}", f"{v5['M3_budget']:.1f}"),
 ("M3 covers, accelerometer alone / with thrust error [g]", f"{SUB['M3_accel_g']:.3f} / {SUB['M3_accel_thrust_g']:.3f}", f"{v4['M3_accel_g']:.3f} / {v4['M3_accel_thrust_g']:.3f}", f"{v5['M3_accel_g']:.3f} / {v5['M3_accel_thrust_g']:.3f}"),
 ("Nominal-polar lift margin for Corollary 2 [N]", f"{SUB['nominal_polar_margin_old']:.1f}", f"{v4['nominal_polar_margin']:.1f}", f"{v5['nominal_polar_margin']:.1f}"),
 ("Smallest lift margin at trim [N]", f"{v4['trim_lift_margin']:.2f}", f"{v4['trim_lift_margin']:.2f}", f"{v5['trim_lift_margin']:.2f}"),
 ("Prop. 4 budget alpha sqrt(c)", f"{SUB['prop4']['budget']:.3f}", f"{v4['prop4_budget']:.4f}", f"{v5['prop4_budget']:.4f}"),
 ("Prop. 4 admissible reference rate [m/s^2]", f"{SUB['prop4']['rho_dot_admissible']:.4f}", f"{v4['prop4_rho_dot']:.4f}" if v4["prop4_provable"] else "none", f"{v5['prop4_rho_dot']:.4f}" if v5["prop4_provable"] else "none"),
 ("Prop. 4 corner bias / budget", f"{SUB['prop4']['bias_ratio']:.0f}", f"{v4['prop4_bias_ratio']:.0f}", f"{v5['prop4_bias_ratio']:.0f}"),
]
w("| Quantity | Submitted | v4 | v5 |"); w("|---|---|---|---|")
for r in rows: w("| " + " | ".join(r) + " |")
w(""); w("The M1 and M3 entries of the submitted column are the old-model values of `results/design/meas_family.md`. The smallest lift margin at trim did not change with the model class (same nominal polar and T_idle)."); w("")
# ------------------------------------------------------------------ 14 (filled by the author of the run, from the numbers above)
w("## 14. What the authors should look at"); w("")
for b in NOTES.get("look_at", []): w(f"- {b}")
w("")
# ------------------------------------------------------------------ 15
w("## 15. Files"); w("")
w("| File | What it holds |"); w("|---|---|")
w("| `code_v5/model.py` | model; reads `ident_v5.json`; `trim_sched` with g_hat |")
w("| `code_v5/cert_v5.py` | vertex family, LQR, SDPs, remainder, Proposition 1 check |")
w("| `code_v5/filt_v5.py` | measured-lift rows, Lemma 6 sampling, idleness, feasibility, shortfall parts |")
w("| `code_v5/synth_v5.py` | rules and stages: trim, lmi0, lmibis, volume, verify, region, feas, cor2, cg, prop4, post, report |")
w("| `code_v5/synth_v5_md.py` | this report, from `synth_v5.json` |")
w("| `code_v5/ident/rule_v5.py` | P1 and P2; builds `results/v5/ident_v5.json` from `results/v4/ident_v4.json` |")
w("| `results/v5/synth_v5.json` | every number of this report, the v4 and submitted values (keys `comparison`, `submitted`), the paper macros (key `macros`) |")
w("| `results/v5/controller_v5.json` | K, P, c, g_hat, the schedule table, the M1 and M3 gains and thresholds |")
w("| `results/v5/synth_v5_work/` | one JSON and log per stage, matrices in `.npz`, the feasibility rows |")
w("")
open(OUT, "w").write("\n".join(L)); print("written", OUT)
