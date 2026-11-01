"""Model class v5 for the major revision of IFACSC-D-26-00899.

v5 = the v4 rule result (code_v4/ident/ident_v4.py, results/v4/ident_v4.json) with two interval ends replaced, P1 and P2.
The flight log cannot bound these two ends, so a physical bound is used instead.  Every other interval, every nominal
value and every fit are those of v4.

RULE (v5).  Decided by the authors before Algorithm 1 was run on v5.
 P1 Rotor lag.  1/lambda_r in [0.075, 0.225] s, nominal 0.15 s: the stated interval of the submitted paper.
    Reason: the log has no ESC rows and no RPM rows, so the rotor speed is not logged and the lag from the command to
    the thrust cannot be identified.  The joint fits of rule L (lag and rotor-map gain) give 1.489 s on the front
    window and 1.814 s on the back window.  A first-order lag above one second is long for an electric rotor; the fit may
    absorb a thrust effect the model does not have (thrust in edgewise flow, rotor wake on the wing).
 P2 Attitude-loop speed.  Lower end of 1/kappa = 1/kappa_phys rounded down to 0.01 s, with kappa_phys the PX4
    multicopter angle gain MC_PITCH_P x 0.2 s / MC_PITCH_TC of the logged parameters (rule K2).  Reason: the argument
    of rule K shows that a first-order model with the mean delay of the PX4 cascade has kappa <= kappa_phys.  The one
    back-transition point estimate (0.142 s, R^2 0.15) is faster than the cascade allows.  The upper end of 1/kappa
    and every other interval are unchanged.

Function apply_v5(J) changes a v4-rule dictionary in place.  code_v5/ident/ident_v5.py calls it before it writes
results/v5/ident_v5.json.  Run as a script, this file reads results/v4/ident_v4.json (read only) and writes
results/v5/ident_v5.json, without recomputing the fits.
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys, os, json, copy, itertools
import numpy as np

BASE = IFAC + ""
SRC = BASE + "results/v4/ident_v4.json"            # read only
OUTD = BASE + "results/v5/"; OUTF = OUTD + "ident_v5.json"
HERE = os.path.dirname(os.path.abspath(__file__))

P1_TAU_R = [0.075, 0.225]                           # stated interval of the submitted paper [s]
QBAR_DEG = 40.0


def floor2(x):
    """round down to 0.01 (rule R6 rounds time constants to 0.01 s; a lower end is rounded down)."""
    return float(np.floor(100.0 * x + 1e-9) / 100.0)


def _assumption2_rate(J, KAPPA_INT, GAIN_INT):
    """rate part of Assumption 2 recomputed with the v5 kappa interval (same code as ident_v4.py Section 6)."""
    sys.path.insert(0, HERE)
    import model_pub as Mo
    NOM = J["NOM"]; corners = list(itertools.product(KAPPA_INT, GAIN_INT)); ghat = NOM["g"]
    fine = []
    for Vv in np.round(np.arange(6.0, 15.0001, 0.01), 2):
        xt, ut = Mo.trim(Vv, NOM); q = [float(np.degrees(k * (g * ut[0] - xt[2]))) for k, g in corners]
        fine.append(dict(V=float(Vv), th=float(xt[2]), q=q, qmax=max(abs(v) for v in q)))
    th_max = max(abs(r["th"]) for r in fine); r_th = max(fine, key=lambda r: abs(r["th"]))
    gdev = max(abs(GAIN_INT[0] / ghat - 1), abs(GAIN_INT[1] / ghat - 1))
    fail = [r for r in fine if r["qmax"] >= QBAR_DEG]
    def grid_pairs(step):
        Vs = np.round(np.arange(6.0, 15.0001, step), 2); out = []
        for Vv in Vs:
            r = next(x for x in fine if abs(x["V"] - Vv) < 1e-9)
            for (k, g), q in zip(corners, r["q"]):
                if abs(q) >= QBAR_DEG: out.append(dict(V=float(Vv), kappa=k, g=g, q_deg_s=q))
        return dict(n_airspeeds=len(Vs), failing_pairs=out, n_failing_pairs=len(out), n_failing_vertices=256 * len(out), n_vertices=len(Vs) * 64 * 16)
    r15 = fine[-1]
    rate = dict(qbar_deg_s=QBAR_DEG, corners=[dict(kappa=k, g=g) for k, g in corners], g_hat=ghat, kappa_max=KAPPA_INT[1],
                max_abs_g_over_ghat_minus_1=gdev, max_abs_theta_t_deg=float(np.degrees(th_max)), theta_t_max_at_V=r_th["V"],
                q_closed_form_deg_s=float(np.degrees(KAPPA_INT[1] * gdev * th_max)), q_grid_max_deg_s=max(r["qmax"] for r in fine),
                holds_strictly=bool(not fail), first_failing_V=(fail[0]["V"] if fail else None),
                corner_values_at_15={f"kappa={k:.4f},g={g:.2f}": q for (k, g), q in zip(corners, r15["q"])},
                grid_1ms=grid_pairs(1.0), grid_05ms=grid_pairs(0.5),
                note="g_hat = nominal g (submitted trim rule); recomputed by rule_v5.py with the v5 kappa interval; synth_v5 stage trim repeats this check")
    by_V = {r["V"]: r for r in fine}
    return rate, by_V, corners


def apply_v5(J):
    """P1 and P2 applied in place to a dictionary with the keys of results/v4/ident_v4.json."""
    v4 = dict(LAMR_INT=list(J["LAMR_INT"]), KAPPA_INT=list(J["KAPPA_INT"]), ACT_INT=copy.deepcopy(J["ACT_INT"]),
              interval_ends=dict(inv_kappa=list(J["interval_ends"]["inv_kappa"]), tau_r=list(J["interval_ends"]["tau_r"])),
              table3_rows={r["parameter"]: dict(r) for r in J["table3"] if r["parameter"] in ("1/kappa [s]", "1/lambda_r [s]")},
              assumption2_rate=copy.deepcopy(J["assumption2"]["rate"]),
              note="the v4 values that P1 and P2 replace (rule K4 lower end of 1/kappa; rule L upper end of 1/lambda_r)")
    ra = J["rule_application"]; px = J["px4_parameters"]; rk = ra["tau"]["rule_K"]; tr = ra["tau_r"]
    jf = tr["joint_fits"]; jfF, jfB = jf["J1|front"], jf["J1|back"]
    one = {e["label"]: e for e in tr["one_parameter_fits_v3_recomputed"]}
    back_k = next(e for e in rk["in_scope_point_estimates"] if e["label"] == "back_mc")
    # ---- P1
    tau_r = list(P1_TAU_R); LAMR_INT = [1.0 / tau_r[1], 1.0 / tau_r[0]]
    # ---- P2
    k_mc = float(px["K_mc_per_s"]); inv_lo = floor2(1.0 / k_mc); inv_hi = float(J["interval_ends"]["inv_kappa"][1])
    KAPPA_INT = [1.0 / inv_hi, 1.0 / inv_lo]
    J["LAMR_INT"] = LAMR_INT; J["KAPPA_INT"] = KAPPA_INT
    J["ACT_INT"]["tau_r"] = [tau_r[1], tau_r[0]]; J["ACT_INT"]["kappa"] = KAPPA_INT
    J["interval_ends"]["tau_r"] = tau_r; J["interval_ends"]["inv_kappa"] = [inv_lo, inv_hi]
    for r in J["table3"]:
        if r["parameter"] == "1/kappa [s]":
            r["interval"] = f"{inv_lo:.2f} to {inv_hi:.2f}"
            r["source"] = "attitude fit, cruise; transition segments; PX4 parameters of the log (lower end)"
            r["rule"] = (f"lower end: P2, the speed of the PX4 attitude loop, 1/{k_mc:.2f} 1/s = {1 / k_mc:.3f} s rounded down; "
                         f"the back-transition fit {back_k['value']:.3f} s is faster than this loop allows and is not used; upper end: R2 ({ra['tau']['set_by']['hi']})")
            r["changed"] = "yes"
        if r["parameter"] == "1/lambda_r [s]":
            r["interval"] = f"{tau_r[0]:.3f} to {tau_r[1]:.3f}"
            r["source"] = "assumed (rotor speed not logged)"
            r["rule"] = (f"P1: interval of the submitted paper; the log has no rotor speed, so the lag cannot be identified; "
                         f"the joint transition fits ({jfF['lag']:.2f} s front, {jfB['lag']:.2f} s back) are reported, not used")
            r["changed"] = "no"
    J["rule_v5"] = dict(
        text=__doc__.split("RULE (v5).")[1].split("Function apply_v5")[0].strip(),
        P1=dict(parameter="1/lambda_r [s]", interval=tau_r, nominal=0.15, LAMR_INT=LAMR_INT, source="stated interval of the submitted paper (Table 3 as published)",
                reason=["the log has 0 ESC rows and 0 RPM rows: the rotor speed is not logged",
                        "so the lag from the rotor command to the thrust cannot be identified from this log",
                        f"the joint fit of rule L gives {jfF['lag']:.3f} s on the front window; a first-order lag above one second is long for an electric rotor",
                        "the fit may absorb a thrust effect the model does not have (thrust in edgewise flow, rotor wake on the wing); this cannot be tested without rotor speed",
                        "with the v4 end (1.49 s) a common P exists only with R_u x 64 (results/v4/synth_v4.md Section 4), and that gain cannot fly the nominal front transition"],
                data_values_replaced=dict(
                    joint_fit_front=dict(lag_s=jfF["lag"], k_r_N=jfF["k_r"], R2_pooled=jfF["R2_pooled"], lag_3se_s=jfF["lag_3se"], in_scope=jfF["in_scope_L2"], identified=jfF["identified_L3"], entered_v4=jfF["enters_R2c"]),
                    joint_fit_back=dict(lag_s=jfB["lag"], k_r_N=jfB["k_r"], R2_pooled=jfB["R2_pooled"], lag_3se_s=jfB["lag_3se"], in_scope=jfB["in_scope_L2"], identified=jfB["identified_L3"], entered_v4=jfB["enters_R2c"],
                                        lag_gain_corr_hac=jfB["sandwich"]["corr_hac"][0][1]),
                    one_parameter_fit_front=dict(lag_s=one["front transition fit"]["value"], R2_pooled=one["front transition fit"]["R2_pooled"], in_scope=one["front transition fit"]["in_scope"]),
                    one_parameter_fit_back=dict(lag_s=one["back transition fit"]["value"], R2_pooled=one["back transition fit"]["R2_pooled"], in_scope=one["back transition fit"]["in_scope"]),
                    esc_rows=px["ESC_rows"], rpm_rows=px["RPM_rows"]),
                v4_end_replaced=v4["interval_ends"]["tau_r"]),
        P2=dict(parameter="1/kappa [s]", interval=[inv_lo, inv_hi], KAPPA_INT=KAPPA_INT, kappa_phys=k_mc, inv_kappa_phys=1.0 / k_mc,
                formula="kappa_phys = MC_PITCH_P x 0.2 s / MC_PITCH_TC (rule K2); lower end of 1/kappa = 1/kappa_phys rounded down to 0.01 s",
                MC_PITCH_P=px["parameters"]["MC_PITCH_P"]["values"][0], MC_PITCH_TC=px["parameters"]["MC_PITCH_TC"]["values"][0], K_fw_per_s=px["K_fw_per_s"],
                reason=["each PX4 angle loop is proportional and each rate loop has integral action, so the mean delay of the pitch response is 1/L(0) with L(0) at most kappa_phys",
                        "the model theta' = kappa (g theta_sp - theta) has mean delay 1/kappa, so a first-order model with the mean delay of the cascade has kappa <= kappa_phys",
                        f"the one back-transition point estimate {back_k['value']:.3f} s is faster than the cascade allows (rule K, ident_v4.md Section 4)"],
                data_values_replaced=dict(back_transition_fit_inv_kappa_s=back_k["value"], back_transition_fit_R2=next(e["r2"] for e in ra["tau"]["c_estimates"] if e["label"] == "back_mc"),
                                          v4_branch=rk["branch"], term_a=rk["term_a"], window_p10_p90=ra["tau"]["b_p10_p90"],
                                          in_scope_point_estimates=rk["in_scope_point_estimates"]),
                v4_end_replaced=v4["interval_ends"]["inv_kappa"], upper_end_unchanged=inv_hi))
    J["v4_values"] = v4
    for k in ("tau", "tau_r"):
        ra[k]["superseded_by_rule_v5"] = "P2: lower end of 1/kappa replaced (rule_v5)" if k == "tau" else "P1: interval replaced by the stated 0.075 to 0.225 s (rule_v5)"
    J["changes_vs_v3"]["inv_kappa"]["v5"] = [inv_lo, inv_hi]; J["changes_vs_v3"]["tau_r"]["v5"] = tau_r
    # Assumption 2 (rate part) and the trim-table rates depend on KAPPA_INT
    rate, by_V, corners = _assumption2_rate(J, KAPPA_INT, J["GAIN_INT"])
    J["assumption2"]["rate"] = rate
    for r in J["trim_schedule"]:
        f = by_V[round(r["V"], 2)]; r["q_corners_deg_s"] = f["q"]; r["q_max_deg_s"] = f["qmax"]
    J["key_note"] = J["key_note"] + " v5: KAPPA_INT, LAMR_INT, ACT_INT (kappa, tau_r), interval_ends (inv_kappa, tau_r), table3 and assumption2.rate follow rule_v5 (P1, P2); the v4 values are in v4_values."
    return J


def main():
    J = json.load(open(SRC))
    J["script_v4"] = J["script"]
    J["script"] = "code_v5/ident/rule_v5.py: P1 and P2 applied to results/v4/ident_v4.json (code_v4/ident/ident_v4.py); no fit recomputed"
    apply_v5(J)
    os.makedirs(OUTD, exist_ok=True)
    json.dump(J, open(OUTF, "w"), indent=1, default=float); print("written", OUTF)
    print("KAPPA_INT", J["KAPPA_INT"], "LAMR_INT", J["LAMR_INT"], "ACT_INT", J["ACT_INT"])
    print("Assumption 2 rate:", {k: J["assumption2"]["rate"][k] for k in ("q_closed_form_deg_s", "q_grid_max_deg_s", "holds_strictly", "first_failing_V")})


if __name__ == "__main__":
    main()
