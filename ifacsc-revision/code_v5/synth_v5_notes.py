"""Section 14 of synth_v5.md ("What the authors should look at") and two counts on the feasibility rows.
Reads results/v5/synth_v5.json and results/v5/synth_v5_work/feas_rows.json.  Writes only results/v5/synth_v5_work/notes.json.
Run after synth_v5.py report and before synth_v5_md.py."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, numpy as np
RES = IFAC + "results/v5/"; WORK = RES + "synth_v5_work/"
S = json.load(open(RES + "synth_v5.json")); FR = json.load(open(WORK + "feas_rows.json"))
v4, v5, SUB = S["comparison"]["v4"], S["comparison"]["v5"], S["submitted"]; R = S["region"]; P4 = S["prop4"]; C2 = S["corollary2"]
thq = R["pitch"]["remark_pitchrate"]["theta_q_deg"]; A = FR["A"]
bad = [r for r in A if not r["feas"]]; rb = [r for r in bad if not r["rate_box_feas"]]
above = [r for r in A if abs(r["th_deg"]) > thq]; inside = [r for r in A if abs(r["th_deg"]) <= thq]
feas = dict(n_theta_above_thq=len(above), n_rate_box_infeasible=len(rb), rate_box_infeasible_equals_theta_above_thq=bool(len(rb) == len(above) and all(abs(r["th_deg"]) > thq for r in rb)),
            n_theta_le_thq=len(inside), feasible_frac_theta_le_thq=float(np.mean([r["feas"] for r in inside])), n_lift_in_iis=sum("lift" in r["iis_fams"] for r in bad))
K = np.array(S["K"]["K"]); te = C2["thrust_error"]; npm = C2["nominal_polar"]; cov = C2["coverage"]["M3"]; cb = C2["coverage_M3_by_set"]["tube_random"]
lim = R["c_sat_limits"]; g1, g3 = S["variants"]["M1"]["gains"], S["variants"]["M3"]["gains"]; bw = P4["below_V_wb"]
look = [
 f"The certified rate is {v5['alpha']:.3f} 1/s at R_u x {v5['rscale']:g} (submitted {SUB['alpha']:.3f}, v4 {v4['alpha']:.4f}). The gain is as stiff as the submitted one: the rotor command answers 1 deg of flight-path error with {abs(K[2, 1]) * np.pi / 180:.1f} N (submitted 17.6 N, v4 0.74 N).",
 f"c* = {R['c_star']:.3f} is set by the inputs, not by the safe set: rotor command saturation ({lim['sat_Tr_cmd']:.4f}) and the rate row at g = 1.42 ({lim['rate_g1.42']:.4f}) give the same level, because the volume SDP makes both pairs tight. The lift condition alone allows {R['c_safe_limits']['lift_raw']:.2f} ({R['c_safe_limits_m4_3']['lift_raw']:.2f} with m_4 = 3 N).",
 f"The pitch gain {R['pitch']['a_p']:.2f} comes from Lemma 6 on the pitch-down row ({g1['th_lo']['a1_lemma6']:.3f}), not from the pitch-row lemma ({R['pitch']['closed_form']['common']:.3f}). Rule S6 takes the larger one, so the text must name both bounds.",
 f"The rate rows keep the hard QP feasible only for |theta| <= {thq:.2f} deg (submitted 16.6 deg, v4 7.44 deg). On the samples of S the hard QP is feasible on {100 * v5['feas_S']:.1f} %, on {100 * feas['feasible_frac_theta_le_thq']:.1f} % of the {feas['n_theta_le_thq']} samples with |theta| <= theta_q, and on all {S['feasibility']['A_S_nominal']['n_level_le_100c']} samples within 100 c of the schedule. The {feas['n_rate_box_infeasible']} samples where the rate rows and the box have no solution are exactly those with |theta| > theta_q.",
 f"Proposition 4(ii) now gives an admissible reference rate on the whole schedule: |rho_dot| <= {P4['rho_dot_admissible']:.4f} m/s^2 ({bw['rho_dot_admissible']:.4f} below the wing-borne speed). The trim has no bias because g_hat is the nominal g. A 6 to 15 m/s transition at this rate takes {9.0 / P4['rho_dot_admissible']:.0f} s. The 10 s transitions of the simulations reach x~'P x~ = {te['front']['max_level']:.1f} ({te['front']['max_level'] / R['c']:.0f} c), so safety during them still rests on Theorem 1(b).",
 f"The 3 N of M3 covers {cov['accel_g_covered']:.3f} g of accelerometer error alone on S, and none with the thrust-state error ({te['e_c']:.1f} N pusher, {te['e_r']:.1f} N rotors). On the tube it covers {cb['accel_g_covered']:.3f} g, or {cb['accel_g_covered_with_thrust']:.3f} g with the thrust-state error.",
 f"The M3 lift gain is {g3['lift']['a1']:.1f} 1/s ({g3['lift']['a1_dt']:.2f} per 20 ms tick; v4 306 1/s). M3 should still be checked in the Monte Carlo before it is shown as the worked case.",
 f"Nominal-polar rows would need m_4 = {npm['m4_at_M1_gain']:.1f} N at the M1 gain; the Lemma 6 fixed point {npm['m4_fixed_point']:.1f} N is above h_4^min = {npm['h4min_tube']:.2f} N, so no gain exists. Both exceed the {npm['trim_lift_margin_min']:.2f} N lift margin at trim. The argument of the response letter holds.",
 "P1 and P2 are physical bounds, not data bounds. Appendix A must say so (results/v5/ident_v5.md Section 3): the rotor lag is not identifiable from this log and the transition fits give 1.0 to 2.0 s; the lower end of 1/kappa comes from the logged PX4 gains, and the one back-transition fit (0.142 s, R^2 0.15) lies outside it.",
 "Not run on v5: the final evaluation (code_v5/final_eval.py, rules E0 to E9) and the independent checker (code_v5/check_synth_v5.py, which still checks rules K and L and needs P1 and P2 before use).",
]
json.dump(dict(feas=feas, look_at=look, source="code_v5/synth_v5_notes.py"), open(WORK + "notes.json", "w"), indent=1)
print(json.dumps(feas, indent=1)); print("\n".join(look))
