"""Alternative reading of the 1/lambda_r instruction, computed after the main run from its stored fits. Reported, not used.

The task text asked to refit the back-transition window jointly (lag and rotor-map gain) and to keep the stated interval
plus the in-scope estimates that pass the fit-quality test if the refit is not identifiable. Rule L of ident_v5.py (fixed
before the run) applies the joint fit to both validation windows, as R2 (c) applied the one-parameter fits to both
windows in v3. This script evaluates the narrower reading: joint refit on the back window only; the front estimate stays
the v3 one-parameter fit with the R^2 > 0 test. Nothing in ident_v5.json is changed.
Reads results/v5/ident_v5.json. Writes only results/v5/ident_v5_alt.json.
v5: copy of code_v4/ident/ident_v4_alt.py. In v5 the rotor-lag interval is P1 (rule_v5.py), not rule L; the rule L result
is read from the key v4_values of ident_v5.json. Not run for v5 (P1 makes the rule L readings moot).
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys
sys.dont_write_bytecode = True
import json, numpy as np
BASE = IFAC + ""
J = json.load(open(BASE + "results/v5/ident_v5.json"))
OUTF = BASE + "results/v5/ident_v5_alt.json"
LF = J["joint_lag_fits"]; F1 = J["transition_fits_one_parameter"]
DOM = (0.02, 2.0); tol = 1e-3 * (DOM[1] - DOM[0])
inside = lambda x: DOM[0] + tol < x < DOM[1] - tol
ce = lambda x, q: float(round(np.ceil(round(x / q, 6)) * q, 10))

back = LF["J1|back"]
front1 = F1["tau_r|front"]
front_ok = bool((not front1["grid_end_hit"]) and inside(front1["best"]) and front1["R2_pooled"] > 0)
back_enters = bool(back["in_scope_L2"] and back["identified_L3"])
est = ([dict(label="back joint fit", value=back["lag"])] if back_enters else []) + ([dict(label="front one-parameter fit", value=front1["value"])] if front_ok else [])
raw = [min([0.075] + [e["value"] for e in est]), max([0.225] + [e["value"] for e in est])]
hi = 0.225 if raw[1] == 0.225 else ce(raw[1], 0.01); lo = 0.075
# the literal first sentence alone (use the back refit whenever it is in scope, without the identifiability test)
raw_b = [0.075, max(0.225, back["lag"])] if back["in_scope_L2"] else [0.075, 0.225]
hi_b = 0.225 if raw_b[1] == 0.225 else ce(raw_b[1], 0.01)
act = dict(J["ACT_INT"]); act_alt = dict(act, tau_r=[hi, lo])
OUT = dict(script="code_v5/ident/ident_v5_alt.py", computed_after_main_run=True, used_in_main_keys=False,
           back_window_only=dict(description="joint refit on the back window only; front stays the v3 one-parameter fit with R^2 > 0; an estimate enters if in scope and identified (rule L2, L3)",
                                 back_joint=dict(lag=back["lag"], in_scope=back["in_scope_L2"], identified=back["identified_L3"], lag_3se=back["lag_3se"], enters=back_enters),
                                 front_one_parameter=dict(lag=front1["value"], R2_pooled=front1["R2_pooled"], in_scope=front_ok),
                                 entered=est, interval=[lo, hi], LAMR_INT=[1.0 / hi, 1.0 / lo], ACT_INT=act_alt),
           back_refit_used_whenever_in_scope=dict(description="back joint refit used because it is in scope, without the identifiability test",
                                                  interval=[0.075, hi_b], LAMR_INT=[1.0 / hi_b, 1.0 / 0.075]),
           main_rule_L_result=dict(interval=J["v4_values"]["interval_ends"]["tau_r"], LAMR_INT=J["v4_values"]["LAMR_INT"]), v5_interval_P1=J["interval_ends"]["tau_r"])
json.dump(OUT, open(OUTF, "w"), indent=1, default=float)
print(json.dumps(OUT, indent=1, default=float))
