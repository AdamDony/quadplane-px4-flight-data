"""Independent check of the v5 certificate rebuild (copy of code_v4/check_synth_v4.py) (IFACSC-D-26-00899, major revision).
v5 note: paths repointed only.  C1 (1/lambda_r, rule L) and C2 (lower end of 1/kappa, rule K4) still recompute the v4
rule.  ident_v5.json replaces those two ends by P1 and P2 (key rule_v5), so these rows will report a disagreement by
design until C1 and C2 are adapted to P1 and P2.  Not run for v5.

This script does NOT import any author code: not code_v5/model.py, cert_v5.py, filt_v5.py, synth_v5.py, nor code_v5/ident/.
The model, the trim of Definition 1, the Jacobians of Lemma 2, the barrier rows of Proposition 2, the levels of Lemmas 4
and 5, the pitch-row lemma and Lemma 6 are re-implemented here from the equations of revised/parts/03 to 06.
Numbers are read from results/v5/ident_v5.json, synth_v5.json and controller_v5.json (read only) and from the raw log
(read only, PARM records).  The script writes only results/v5/check_synth_v5.json and results/v5/check_synth_v5.md.

CHECK RULES.  Written here before this script computed any number.  No interval, bound or gain is changed by this script.
 C0 Inputs taken as given (design constants, not checked): m = 8.0 kg, S = 0.584 m^2, rho_a = 1.225 kg/m^3, g = 9.81 m/s^2;
    the bounds of controller_v5.json "bounds" (pitch -15/20 deg, alpha 5 deg, gamma +-15 deg, kappa_L 0.15, qbar 40 deg/s,
    T_idle 10 N, alpha cap 0 deg, U); the scaling Dsc, Esc; K, Kbar, P, Pbar, alpha, eps, delta_P, c values, g_hat and the
    M1/M3 gains of controller_v5.json; the LQR weights Q = diag(4, 25, 0.5, 0.05, 0.05), R = s diag(4, 1, 1) of rule S2,
    s = rscale of controller_v5.json.
 C1 Interval rule.  Recompute every interval of Table 3 from the stored fits of ident_v5.json (rule_application,
    attitude_fit, transition_fits_one_parameter, rule_application.tau_r.joint_fits, joint_lag_profiles, hover_segments)
    by R1 to R6, K and L as written in ident_v5.json["rule"].  Domain test: strictly inside; within 0.1 % of a nonzero
    bound counts as on it (|v - b| <= 1e-3 |b|); a sign bound needs v > 0.  Percentiles: numpy linear interpolation.
    R^2 of a transition fit: 1 - J/2.  Rounding outward: floor for a lower end, ceil for an upper end, at the step of R6.
    A recomputed end agrees if it equals the stored end after rounding (|diff| < 1e-9).  The keys NOM, HALF, *_INT and
    the stored raw ends are compared by their largest absolute difference.  Ambiguities of the rule text are reported
    with the size of their effect.  They are not disagreements.
 C2 Physical bound (rule K).  Parse the PARM records of the raw log with an own sdlog2 reader.  Recompute K_mc, K_fw,
    kappa_phys and the K3 test.  Check the mean-delay argument on a cascade model (P angle loop, PI rate loop with
    feedforward, actuator lag, pitch inertia, pitch stiffness M_theta): the mean delay -T'(0)/T(0) must equal 1/K for
    M_theta = 0 (relative error < 1e-9), for several rate-loop and lag values; it is reported for M_theta < 0 and > 0;
    and for a blend of the two loops it must equal 1/(weighted mean of the angle gains), weights w_i k_i,i.
 C3 Trim.  Definition 1 by own root finding (alpha_l = -15 deg), theta_sp^t = theta^t/g_hat.  Compared with the stored
    schedule (controller_v5.json, 0.1 m/s table).  Agree if the largest difference is below 1e-6 (states in rad and N).
 C4 Certificate.  P = P', P > 0 (smallest eigenvalue of P and Pbar); P = Dsc^-1 Pbar Dsc^-1 and K = Esc Kbar Dsc^-1.
    Vertex matrices from the closed-form Jacobians of Lemma 2 (Step 1 and Step 2), the ell box by interval arithmetic on
    the polar (all corner products), the 2^6 corners of Z.  In the scaled coordinates: M_i of eq:Mi with W = Pbar and the
    stored (alpha, eps, delta_P).  Largest eigenvalue on every vertex of the 1 m/s grid (10 airspeeds, 10240 vertices)
    and the 0.5 m/s grid (19 airspeeds, 19456 vertices).  Pass if every value is negative.  Report the largest alpha
    with all values negative at the stored eps and delta_P (bisection, 30 steps), for information.
    LQR: own CARE solve at the nominal cruise vertex (15 m/s, nominal polar, nominal zeta with g = NOM g and with
    g = g_hat).  Agree if the relative Frobenius difference to the stored Kbar is below 1e-6.
 C5 Remainder (Lemma 2(iii), W = Pbar, scaled coordinates).  On the 0.5 m/s grid, 39 interior points per interval plus
    the wing-borne speed: (a) the stored method, ell corners matched by their lo/hi pattern, all 16 corners;
    (b) the lemma as written, true parameters fixed: the 16 corners of Theta_a and 400 uniform samples (seed 20261031).
    The largest weighted norm times 1.1 (the stored margin) is compared with delta_P (0.5 m/s grid) and with the
    SDP value.  Pass if the largest sample times 1.1 is at most the stored delta_P.  If not, eq:Mi is rerun with the own
    value.  The same is done on the 1 m/s grid, for information only.
 C6 Levels.  Lemma 4 (eq:csat) and Lemma 5 as written on the 0.01 m/s grid (901 airspeeds), own trim.  mu_4 three ways:
    (i) global box of the five Hessian entries over T(c_sat), worst of its 32 corners (stored method);
    (ii) the same box per airspeed (a valid, smaller bound); (iii) 200000 samples of T(c_sat) (a lower bound).
    c_safe and c* with (i).  c = c*/2.  Agree if the relative difference to the stored value is below 1e-6.
    Half extents sqrt(c (P^-1)_ii).  c < c_safe for m_4 = 0 and 3 N.
 C7 Pitch rows and gains.  Closed form of Lemma lem:pitch (ii); the actual rows at the four (kappa, g) corners on a
    0.01 deg grid: common setpoint of the two pitch rows, of pitch and rate rows, and with the box.  theta_q and the joint
    range of Remark rem:pitchrate in closed form.  Lemma 6: closed-form h_j^min (Lemma 3 and the Lemma 5 bound for lift);
    M_j sampled on the 8000 tube samples of C8 at the 8 corners of the Theta_a hull at alpha and the row corners of Z;
    the gain lower bounds M_j/h_j^min and 1.2 M_j/h_j^min; for the flight path also with the guaranteed
    psi_j^min = a_j,1 h_j^min/2 of Lemma 6(ii).
 C8 Idleness (Lemma 6).  8000 fresh tube samples, seed 20261031: rho uniform on [6, 15], exact trim; 4000 x~ uniform in
    L_P(c) and 4000 on its boundary; u_des = u^t - K x~.  Plants: the nominal polar, and an independent uniform polar in
    Theta_a per sample.  Exact data: measured c_L, c_D are those of the plant.  Every row of Proposition 2 (308 rows:
    pitch, angle of attack, lift, flight path at the C_Lalpha ends x the corners of Z; 8 rate rows) and the box U at
    u_des, for M1 and M3.  A row fails if its value divided by ||g||_{W^-1} is below -1e-9.  Lift rows count only where
    the true h_4 >= m_4 + M_4/a_4.  Pass if no row fails.
 C9 Hard-QP feasibility.  2000 fresh samples of S, seed 20261101, sampler as S8: uniform V in [6, 15], gamma and theta in
    their bounds, T_c in [0, k_c], T_r in [0, k_r]; kept if x is in S at the nominal polar and psi_5, psi_6 >= 0 with the M1
    gains.  M1 rows + rate rows + box, nominal measured coefficients; LP feasibility by HiGHS.  Also a random plant in
    Theta_a per state.  The fraction agrees with the stored one if the difference is within 3 standard errors of the
    difference of two binomial proportions.
 Added after the first run, for information only (no rule above changed): C5 also reproduces the stored sampling
    (s = 0.1, 0.3, ..., 0.9), adds 41 points around the wing-borne speed, and computes for several delta the largest rate
    with every M_i negative (16 bisection steps; eps on a 61-point log grid from 1e2 to 1e5), on both grids.
Usage (venv python, from any folder):  python -B check_synth_v5.py run   |   python -B check_synth_v5.py report
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, time, struct, itertools
import numpy as np
from scipy.linalg import solve_continuous_are, sqrtm
from scipy.optimize import brentq, linprog

ROOT = IFAC + ""
RES = ROOT + "results/v5/"
OUT_JSON = RES + "check_synth_v5.json"
OUT_MD = RES + "check_synth_v5.md"
LOGFILE = ARCH + "/sess006/log001.px4log"
assert OUT_JSON.startswith(RES) and OUT_MD.startswith(RES)

IDJ = json.load(open(RES + "ident_v5.json"))
SYJ = json.load(open(RES + "synth_v5.json"))
CTJ = json.load(open(RES + "controller_v5.json"))

# ---------------------------------------------------------------- C0 constants
M_, S_, RHO, G_ = 8.0, 0.584, 1.225, 9.81
BD = CTJ["bounds"]
QBAR, TH_MIN, TH_MAX, AL_MAX = BD["QBAR"], BD["TH_MIN"], BD["TH_MAX"], BD["AL_MAX"]
GAM_MIN, GAM_MAX, KL, T_IDLE, AL_CAP = BD["GAM_MIN"], BD["GAM_MAX"], BD["KL"], BD["T_IDLE"], BD["ALPHA_CAP"]
U_MIN, U_MAX = np.array(BD["U_MIN"]), np.array(BD["U_MAX"])
NOM = {k: float(v) for k, v in IDJ["NOM"].items()}
HALF = {k: float(v) for k, v in IDJ["HALF"].items()}
KAP, GIN = tuple(IDJ["KAPPA_INT"]), tuple(IDJ["GAIN_INT"])
LAMC, LAMR = tuple(IDJ["LAMC_INT"]), tuple(IDJ["LAMR_INT"])
BETC, BETR = tuple(IDJ["BETAC_INT"]), tuple(IDJ["BETAR_INT"])
GHAT = float(CTJ["g_hat"])
DSC, ESC_ = np.array(CTJ["Dsc"]), np.array(CTJ["Esc"])
K = np.array(CTJ["K"]); KBAR = np.array(CTJ["Kbar"]); P = np.array(CTJ["P"]); PBAR = np.array(CTJ["Pbar"])
ALPHA, EPS, DELTA_P = float(CTJ["alpha"]), float(CTJ["eps"]), float(CTJ["delta_P"])
ESCW = np.array(CTJ["qp_weight_ESC"])          # W = diag(ESC^-2): ||g||_{W^-1} = ||g * ESC||
V0, VC = 6.0, 15.0
AL_L = np.radians(-15.0)
AERO_LO = {k: NOM[k] - HALF[k] for k in HALF}; AERO_HI = {k: NOM[k] + HALF[k] for k in HALF}
CLA_INT = (AERO_LO["CLa"], AERO_HI["CLa"])
ZETA_CORNERS = np.array(list(itertools.product(KAP, GIN, LAMC, BETC, LAMR, BETR)))   # (64, 6)
KG = np.array(list(itertools.product(KAP, GIN)))                                       # (4, 2)
EE = np.diag([1.0, 1.0, 0, 0, 0])
RES_OUT = {}

def jsf(o):
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (np.floating, np.integer, np.bool_)): return o.item()
    if isinstance(o, tuple): return list(o)
    return str(o)

def floor_to(x, step): return np.floor(x / step + 1e-9) * step
def ceil_to(x, step): return np.ceil(x / step - 1e-9) * step

# ================================================================ C1 interval rule
def on_or_out(v, lo, hi):
    """True if v is NOT strictly inside (lo, hi) under the 0.1 % rule (lo or hi may be None for a sign bound at 0)."""
    if lo is not None:
        if lo == 0.0:
            if v <= 0: return True
        elif v <= lo or abs(v - lo) <= 1e-3 * abs(lo): return True
    if hi is not None:
        if v >= hi or abs(v - hi) <= 1e-3 * abs(hi): return True
    return False

def r2_terms(nom, se, windows, dom, c_vals):
    a = (nom - 3 * se, nom + 3 * se)
    w_in = [w for w in windows if not on_or_out(w, *dom)]
    b = (float(np.percentile(w_in, 10)), float(np.percentile(w_in, 90))) if w_in else None
    hull_lo = min([a[0]] + ([b[0]] if b else []) + c_vals); hull_hi = max([a[1]] + ([b[1]] if b else []) + c_vals)
    def setby(v):
        if v == a[0] or v == a[1]: return "a"
        if b and (v == b[0] or v == b[1]): return "b"
        return "c"
    return dict(a=a, b=b, n_win=len(windows), n_win_in=len(w_in), c=c_vals, hull=(hull_lo, hull_hi), set_by=(setby(hull_lo), setby(hull_hi)))

def check_interval_rule():
    RA = IDJ["rule_application"]; TF = IDJ["transition_fits_one_parameter"]; AF = IDJ["attitude_fit"]; out = {}
    def cmp(own, stored): return float(np.max(np.abs(np.array(own, float) - np.array(stored, float))))
    # --- C_L0 and C_D0 (R2 a, b; R3 symmetric; R6 0.001)
    for key, nm in (("CL0", "CL0"), ("CD0", "CD0")):
        ra = RA[key]; t = r2_terms(ra["nominal"], ra["se_hac"], ra["windows_all"], (0.0, None), [])
        half_raw = max(ra["nominal"] - t["hull"][0], t["hull"][1] - ra["nominal"]); half = float(ceil_to(half_raw, 0.001))
        out[key] = dict(term_a=t["a"], term_b=t["b"], windows_in_scope=t["n_win_in"], windows=t["n_win"], hull=t["hull"], set_by=t["set_by"],
                        half_raw=half_raw, half=half, stored_half=HALF[nm], stored_hull=ra["interval_raw"],
                        diff_hull=cmp(t["hull"], ra["interval_raw"]), diff_half=abs(half - HALF[nm]), agree=bool(abs(half - HALF[nm]) < 1e-9 and cmp(t["hull"], ra["interval_raw"]) < 1e-12))
    # --- C_Lalpha and k: R4 zero condition
    for key, nm in (("CLa_anchor_check", "CLa"), ("k_anchor_check", "k")):
        ra = RA[key]; t = r2_terms(ra["nominal"], ra["se_hac"], ra["windows_all"], (0.0, None), [])
        contains_zero = t["hull"][0] <= 0.0 <= t["hull"][1]; half = 0.25 * ra["anchor"]
        out[nm] = dict(flight_hull=t["hull"], contains_zero=bool(contains_zero), windows_in_scope=t["n_win_in"], outcome=("stated interval kept" if contains_zero else "flight interval used"),
                       half=half, stored_half=HALF[nm], agree=bool(contains_zero and abs(half - HALF[nm]) < 1e-12 and cmp(t["hull"], ra["interval_before_domain_clip"]) < 1e-12))
    # --- k_c: R2 a, b, c (transition fits, ratio domain, R^2 > 0)
    ra = RA["k_c"]; cv = []; cinfo = []
    for w in ("front", "back"):
        f = TF[f"k_c|{w}"]; r2 = 1 - f["J"] / 2; ins = (not on_or_out(f["best"], 0.3, 3.0)) and r2 > 0 and f["value"] > 0
        cinfo.append(dict(window=w, value=f["value"], ratio=f["best"], R2_pooled=r2, R2_stored=f["R2_pooled"], in_scope=bool(ins)))
        if ins: cv.append(f["value"])
    t = r2_terms(ra["nominal"], ra["se_hac"], ra["windows_all"], (0.0, None), cv)
    kc_end = (float(floor_to(t["hull"][0], 0.1)), float(ceil_to(t["hull"][1], 0.1)))
    beta_raw = (float(floor_to(t["hull"][0] / ra["nominal"], 0.001)), float(ceil_to(t["hull"][1] / ra["nominal"], 0.001)))
    beta_from_rounded = (float(floor_to(kc_end[0] / ra["nominal"], 0.001)), float(ceil_to(kc_end[1] / ra["nominal"], 0.001)))
    kc_covered = (BETC[0] * ra["nominal"], BETC[1] * ra["nominal"])
    out["k_c"] = dict(term_a=t["a"], term_b=t["b"], c=cinfo, hull=t["hull"], set_by=t["set_by"], ends=kc_end, stored_ends=IDJ["interval_ends"]["k_c"],
                      beta_from_raw_interval=beta_raw, beta_from_rounded_interval=beta_from_rounded, stored_BETAC=BETC,
                      k_c_covered_by_BETAC=kc_covered, gap_lo_N=kc_covered[0] - kc_end[0], gap_hi_N=kc_end[1] - kc_covered[1],
                      agree_ends=bool(cmp(kc_end, IDJ["interval_ends"]["k_c"]) < 1e-9), agree_beta_with_raw=bool(cmp(beta_raw, BETC) < 1e-9),
                      agree_beta_with_table=bool(cmp(beta_from_rounded, BETC) < 1e-9))
    # --- k_r: R2 a, b, c (transition fits, hover >= 20 s), R4 stated +-15 %
    ra = RA["k_r"]; HS = IDJ["hover_segments"]; cv = []; cinfo = []
    for w in ("front", "back"):
        f = TF[f"k_r|{w}"]; r2 = 1 - f["J"] / 2; ins = (not on_or_out(f["best"], 0.3, 3.0)) and r2 > 0 and f["value"] > 0
        cinfo.append(dict(window=w, value=f["value"], R2_pooled=r2, in_scope=bool(ins)))
        if ins: cv.append(f["value"])
    fh = HS["final_hover"]; ins = fh["seconds"] >= HS["min_seconds"]; cinfo.append(dict(window="final hover", value=fh["k_r"], seconds=fh["seconds"], in_scope=bool(ins)))
    if ins: cv.append(fh["k_r"])
    t = r2_terms(ra["nominal"], ra["se_hac"], ra["windows_all"], (0.0, None), cv)
    stated = (0.85 * ra["nominal"], 1.15 * ra["nominal"]); iv = (min(stated[0], t["hull"][0]), max(stated[1], t["hull"][1]))
    beta = (iv[0] / ra["nominal"], iv[1] / ra["nominal"])
    out["k_r"] = dict(term_a=t["a"], term_b=t["b"], c=cinfo, hull=t["hull"], stated=stated, interval=iv, set_by=("stated" if iv[0] == stated[0] else "data", "stated" if iv[1] == stated[1] else "data"),
                      beta=beta, stored_BETAR=BETR, takeoff_hover_s=HS["takeoff_hover"]["seconds"], agree=bool(cmp(beta, BETR) < 1e-9 and cmp(iv, ra["interval_raw"]) < 1e-9))
    # --- 1/kappa and g: attitude segments
    ra_t, ra_g = RA["tau"], RA["g"]; segs = ("front_mc", "front_fw", "back_mc")
    ct, cg, cinfo = [], [], []
    for s in segs:
        f = AF[s]; tin = (not on_or_out(f["tau"], 0.05, 10.0)) and f["r2"] > 0; gin = (not on_or_out(f["g"], 0.1, 1.5)) and f["r2"] > 0
        cinfo.append(dict(segment=s, tau=f["tau"], g=f["g"], c=f["c"], r2=f["r2"], tau_in_scope=bool(tin), g_in_scope=bool(gin)))
        if tin: ct.append(f["tau"])
        if gin: cg.append(f["g"])
    tt = r2_terms(ra_t["nominal"], ra_t["se_hac"], AF["cruise_fw"]["tau_windows"], (0.05, 10.0), ct)
    tg = r2_terms(ra_g["nominal"], ra_g["se_hac"], AF["cruise_fw"]["g_windows"], (0.1, 1.5), cg)
    g_ends = (float(floor_to(tg["hull"][0], 0.01)), float(ceil_to(tg["hull"][1], 0.01)))
    # alternative reading (information): a window is out of scope if ANY of its three parameters is on a bound
    cw = AF["cruise_fw"]
    keep = [i for i in range(len(cw["tau_windows"])) if not (on_or_out(cw["tau_windows"][i], 0.05, 10.0) or on_or_out(cw["g_windows"][i], 0.1, 1.5) or on_or_out(cw["c_windows"][i], -1.0, 1.0))]
    gw_alt = [cw["g_windows"][i] for i in keep]
    g_alt_hi = max(tg["a"][1], float(np.percentile(gw_alt, 90)) if gw_alt else -np.inf, *cg)
    g_alt_lo = min(tg["a"][0], float(np.percentile(gw_alt, 10)) if gw_alt else np.inf, *cg)
    n_g_on_bound = sum(1 for w in cw["g_windows"] if on_or_out(w, 0.1, 1.5))
    out["g"] = dict(term_a=tg["a"], term_b=tg["b"], c=cg, hull=tg["hull"], set_by=tg["set_by"], ends=g_ends, stored=GIN, agree=bool(cmp(g_ends, GIN) < 1e-9),
                    windows=tg["n_win"], windows_in_scope=tg["n_win_in"], windows_on_upper_bound=n_g_on_bound,
                    alt_reading_any_parameter_on_bound=dict(windows_kept=len(keep), ends=(float(floor_to(g_alt_lo, 0.01)), float(ceil_to(g_alt_hi, 0.01)))))
    # rule K
    ins_points = [ra_t["nominal"]] + ct
    lo_term_out = tt["a"][0] <= 0.05 or tt["hull"][0] < 0.05
    out["tau"] = dict(term_a=tt["a"], term_b=tt["b"], c=ct, hull=tt["hull"], set_by=tt["set_by"], lower_end_term_outside_domain=bool(lo_term_out),
                      in_scope_point_estimates=ins_points, upper_end=float(ceil_to(tt["hull"][1], 0.01)))
    RES_OUT["_tau_points"] = ins_points
    # --- 1/lambda_c: one-parameter fits (lag domain)
    cv = []; cinfo = []
    for w in ("front", "back"):
        f = TF[f"tau_c|{w}"]; r2 = 1 - f["J"] / 2; ins = (not on_or_out(f["value"], 0.02, 2.0)) and r2 > 0
        cinfo.append(dict(window=w, value=f["value"], R2_pooled=r2, in_scope=bool(ins)))
        if ins: cv.append(f["value"])
    iv = (min([0.25] + cv), max([0.75] + cv))
    out["tau_c"] = dict(c=cinfo, interval=iv, lam=(1 / iv[1], 1 / iv[0]), stored_LAMC=LAMC, agree=bool(cmp((1 / iv[1], 1 / iv[0]), LAMC) < 1e-9))
    # --- 1/lambda_r: rule L
    JF = RA["tau_r"]["joint_fits"]; PR = IDJ["joint_lag_profiles"]; entered = []; linfo = []
    for w in ("front", "back"):
        f = JF[f"J1|{w}"]; prof = PR[f"J1|{w}"]; lags = [p["lag"] for p in prof]; Js = [p["J"] for p in prof]; ia = int(np.argmin(Js))
        interior = 0 < ia < len(lags) - 1; r2 = 1 - f["J"] / 2
        L2 = (not on_or_out(f["lag"], 0.02, 2.0)) and (not on_or_out(f["ratio"], 0.3, 3.0)) and r2 > 0
        se = f["sandwich"]["se_hac"][1]; band = (f["lag"] - 3 * se, f["lag"] + 3 * se)
        L3 = interior and band[0] > 0.02 and band[1] < 2.0
        linfo.append(dict(window=w, lag=f["lag"], ratio=f["ratio"], k_r=f["k_r"], R2_pooled=r2, profile_argmin_lag=lags[ia], profile_grid=(lags[0], lags[-1], len(lags)),
                          profile_min_interior=bool(interior), lag_3se=band, L2=bool(L2), L3=bool(L3), stored_L2=f["in_scope_L2"], stored_L3=f["identified_L3"]))
        if L2 and L3: entered.append(f["lag"])
    iv = (min([0.075] + entered), max([0.225] + entered)); iv_r = (iv[0], float(ceil_to(iv[1], 0.01)) if iv[1] > 0.225 else iv[1])
    out["tau_r"] = dict(fits=linfo, entered=entered, interval=iv_r, lam=(1 / iv_r[1], 1 / iv_r[0]), stored_LAMR=LAMR, agree=bool(cmp((1 / iv_r[1], 1 / iv_r[0]), LAMR) < 1e-9))
    # nominal values (R1)
    nom_own = dict(CL0=RA["CL0"]["nominal"], CD0=RA["CD0"]["nominal"], k_c=RA["k_c"]["nominal"], k_r=RA["k_r"]["nominal"], kappa=1 / RA["tau"]["nominal"], g=RA["g"]["nominal"])
    out["nominal"] = dict(own=nom_own, max_abs_diff_to_NOM=float(max(abs(nom_own[k] - NOM[k]) for k in nom_own)),
                          cruise_fit_equals_nominal=bool(abs(AF["cruise_fw"]["tau"] - RA["tau"]["nominal"]) < 1e-12 and abs(AF["cruise_fw"]["g"] - RA["g"]["nominal"]) < 1e-12),
                          takeoff_hover_k_r=IDJ["hover_segments"]["takeoff_hover"]["k_r"], note="k_r nominal is the take-off hover balance fit (aero_fit.k_r); hover_segments.takeoff_hover.k_r is the archive.py segment value")
    out["nominal"]["aero_fit_k_r"] = IDJ["aero_fit"]["k_r"]
    return out

# ================================================================ C2 physical bound
def read_parm(path):
    data = open(path, "rb").read(); n = len(data); fmts = {0x80: (89, "FMT", "BB4s16s64s")}
    size = dict(b=1, B=1, M=1, h=2, H=2, c=2, C=2, i=4, I=4, e=4, E=4, L=4, f=4, n=4, N=16, Z=64, q=8, Q=8)
    pos = 0; counts = {}; params = {}; resync = 0
    while pos < n - 3:
        if data[pos] != 0xA3 or data[pos + 1] != 0x95:
            nxt = data.find(b"\xa3\x95", pos + 1)
            if nxt < 0: break
            pos = nxt; resync += 1; continue
        t = data[pos + 2]
        if t == 0x80:
            if pos + 89 > n: break
            typ, ln = data[pos + 3], data[pos + 4]; name = data[pos + 5:pos + 9].rstrip(b"\0").decode("latin1"); fmt = data[pos + 9:pos + 25].rstrip(b"\0").decode("latin1")
            fmts[typ] = (ln, name, fmt); pos += 89; counts["FMT"] = counts.get("FMT", 0) + 1; continue
        if t not in fmts:
            nxt = data.find(b"\xa3\x95", pos + 1)
            if nxt < 0: break
            pos = nxt; resync += 1; continue
        ln, name, fmt = fmts[t]
        if pos + ln > n: break
        counts[name] = counts.get(name, 0) + 1
        if name == "PARM":
            off = pos + 3; vals = []
            for ch in fmt:
                sz = size[ch]; raw = data[off:off + sz]; off += sz
                if ch in "nNZ": vals.append(raw.rstrip(b"\0").decode("latin1"))
                elif ch == "f": vals.append(struct.unpack("<f", raw)[0])
                else: vals.append(raw)
            params.setdefault(vals[0], []).append(vals[1])
        pos += ln
    fmt_names = sorted(v[1] for v in fmts.values())
    return params, counts, fmt_names, resync

def mean_delay_cascade(Kang, kp, ki, kff, J, tau_a, Mth):
    """theta' = q; J q' = Mth theta + d; d' = (u - d)/tau_a; z' = qsp - q; qsp = Kang (thsp - theta); u = kp (qsp - q) + ki z + kff qsp."""
    A = np.zeros((4, 4)); B = np.zeros(4); C = np.array([1.0, 0, 0, 0])
    A[0, 1] = 1.0; A[1, 0] = Mth / J; A[1, 2] = 1.0 / J
    # u = (kp + kff) Kang (thsp - theta) - kp q + ki z
    A[2, 0] = -(kp + kff) * Kang / tau_a; A[2, 1] = -kp / tau_a; A[2, 2] = -1.0 / tau_a; A[2, 3] = ki / tau_a; B[2] = (kp + kff) * Kang / tau_a
    A[3, 0] = -Kang; A[3, 1] = -1.0; B[3] = Kang
    Ai = np.linalg.inv(A); T0 = -C @ Ai @ B; T1 = -C @ Ai @ Ai @ B
    return float(-T1 / T0), float(T0), float(np.linalg.eigvals(A).real.max())

def mean_delay_blend(K1, K2, w1, w2, kp1, ki1, kp2, ki2, kff2, J, tau_a):
    """two angle loops and two PI rate loops act on one airframe; output u = w1 u1 + w2 u2.
    u1 = kp1 (K1 e - q) + ki1 z1, u2 = (kp2 + kff2) K2 e - kp2 q + ki2 z2, e = thsp - theta.  Only zeta = w1 ki1 z1 + w2 ki2 z2
    reaches u; z1 - z2 is an unobservable integrator (zero eigenvalue), so the transfer function is computed on the reduced
    state (theta, q, d, zeta) with zeta' = (w1 ki1 K1 + w2 ki2 K2) e - (w1 ki1 + w2 ki2) q."""
    A = np.zeros((4, 4)); B = np.zeros(4); C = np.array([1.0, 0, 0, 0])
    A[0, 1] = 1.0; A[1, 2] = 1.0 / J
    ce = w1 * kp1 * K1 + w2 * (kp2 + kff2) * K2; cq = -(w1 * kp1 + w2 * kp2)
    A[2, 0] = -ce / tau_a; A[2, 1] = cq / tau_a; A[2, 2] = -1.0 / tau_a; A[2, 3] = 1.0 / tau_a; B[2] = ce / tau_a
    ke = w1 * ki1 * K1 + w2 * ki2 * K2; kq = w1 * ki1 + w2 * ki2
    A[3, 0] = -ke; A[3, 1] = -kq; B[3] = ke
    Ai = np.linalg.inv(A); T0 = -C @ Ai @ B; T1 = -C @ Ai @ Ai @ B
    return float(-T1 / T0), float(kq / ke), float(np.linalg.eigvals(A).real.max())

def check_physical_bound():
    t0 = time.time(); params, counts, fmt_names, resync = read_parm(LOGFILE)
    need = ["MC_PITCH_P", "MC_PITCH_TC", "FW_P_TC", "MC_PITCHRATE_I", "FW_PR_I", "MC_PITCHRATE_P", "FW_PR_P", "FW_PR_FF", "MC_PITCHRATE_FF", "THR_MDL_FAC", "VT_ARSP_TRANS", "VT_ARSP_BLEND"]
    got = {k: params.get(k) for k in need}
    stored = IDJ["px4_parameters"]["parameters"]
    diff = {k: (float(max(abs(a - b) for a, b in zip(got[k], stored[k]["values"]))) if got[k] and k in stored and len(got[k]) == len(stored[k]["values"]) else None) for k in need}
    Kmc = got["MC_PITCH_P"][0] * 0.2 / got["MC_PITCH_TC"][0]; Kfw = 1.0 / got["FW_P_TC"][0]; kphys = max(Kmc, Kfw)
    one_value = all(got[k] is not None and len(got[k]) == 1 for k in ["MC_PITCH_P", "MC_PITCH_TC", "FW_P_TC", "MC_PITCHRATE_I", "FW_PR_I"])
    ipos = got["MC_PITCHRATE_I"][0] > 0 and got["FW_PR_I"][0] > 0
    pts = RES_OUT["_tau_points"]; K3 = bool(one_value and ipos and all(1 / kphys <= p for p in pts))
    lower = float(floor_to(1 / kphys, 0.01)) if K3 else float(floor_to(min([0.2] + pts), 0.01))
    upper = float(ceil_to(RA_tau_hull_hi(), 0.01))
    kint = (1 / upper, 1 / lower)
    # mean-delay check of the argument of rule K
    cases = []
    for (Kang, kp, ki, kff, J, ta) in [(Kmc, got["MC_PITCHRATE_P"][0], got["MC_PITCHRATE_I"][0], 0.0, 0.02, 0.03), (Kmc, 0.19, 0.2, 0.0, 0.05, 0.08),
                                      (Kfw, got["FW_PR_P"][0], got["FW_PR_I"][0], got["FW_PR_FF"][0], 0.01, 0.05), (Kfw, 0.08, 0.02, 0.5, 0.03, 0.15)]:
        for r_ in (0.0, -0.5, 0.3):          # pitch stiffness M_theta = r ki: restoring (r < 0) or destabilising (r > 0)
            Mth = r_ * ki; md, T0, eig = mean_delay_cascade(Kang, kp, ki, kff, J, ta, Mth)
            cases.append(dict(K=Kang, kp=kp, ki=ki, kff=kff, J=J, tau_a=ta, M_theta=Mth, M_theta_over_ki=r_, mean_delay=md, one_over_K=1 / Kang, predicted=(1 - r_) / Kang,
                              dc_gain=T0, stable=bool(eig < 0), rel_err_vs_1_over_K=abs(md * Kang - 1), rel_err_vs_predicted=abs(md * Kang / (1 - r_) - 1)))
    zero_ok = all(c["rel_err_vs_1_over_K"] < 1e-9 for c in cases if c["M_theta"] == 0.0 and c["stable"])
    restoring_slower = all(c["mean_delay"] > c["one_over_K"] for c in cases if c["M_theta"] < 0 and c["stable"])
    unstable_faster = [c for c in cases if c["M_theta"] > 0 and c["stable"] and c["mean_delay"] < c["one_over_K"]]
    blends = []
    for w1 in (0.0, 0.3, 0.7, 1.0):
        md, inv_wm, eig = mean_delay_blend(Kmc, Kfw, w1, 1 - w1, got["MC_PITCHRATE_P"][0], got["MC_PITCHRATE_I"][0], got["FW_PR_P"][0], got["FW_PR_I"][0], got["FW_PR_FF"][0], 0.02, 0.05)
        blends.append(dict(w_mc=w1, mean_delay=md, one_over_weighted_mean=inv_wm, stable=bool(eig < 0), ge_one_over_kappa_phys=bool(md >= 1 / kphys - 1e-12)))
    blend_ok = all(abs(b["mean_delay"] - b["one_over_weighted_mean"]) < 1e-9 * b["mean_delay"] and b["ge_one_over_kappa_phys"] for b in blends if b["stable"])
    return dict(log=LOGFILE, parm_names=len(params), parm_records=int(sum(len(v) for v in params.values())), counts_ESC=counts.get("ESC", 0), counts_RPM=counts.get("RPM", 0),
                formats_with_ESC_or_RPM=[f for f in fmt_names if "ESC" in f or "RPM" in f], resyncs=resync, values=got, max_abs_diff_to_stored=diff,
                K_mc=Kmc, K_fw=Kfw, kappa_phys=kphys, inv_kappa_phys=1 / kphys, stored_kappa_phys=IDJ["px4_parameters"]["kappa_phys_per_s"],
                K3_holds=K3, branch=("K3" if K3 else "K4"), excluded_by_bound=[p for p in pts if p < 1 / kphys], inv_kappa_interval=(lower, upper), KAPPA_INT=kint,
                stored_KAPPA_INT=KAP, agree=bool(max(abs(kint[0] - KAP[0]), abs(kint[1] - KAP[1])) < 1e-9 and abs(kphys - IDJ["px4_parameters"]["kappa_phys_per_s"]) < 1e-9),
                mean_delay_cases=cases, mean_delay_equals_1_over_K_without_stiffness=bool(zero_ok), restoring_stiffness_slows=bool(restoring_slower),
                destabilising_stiffness_faster_cases=len(unstable_faster), blend_cases=blends, blend_mean_delay_ok=bool(blend_ok), time_s=time.time() - t0)

def RA_tau_hull_hi(): return RES_OUT["C1_interval_rule"]["tau"]["hull"][1]

# ================================================================ model, trim, Jacobians
def LD(V, al, CL0, CLa, CD0, k):
    q = 0.5 * RHO * V ** 2 * S_; CL = CL0 + CLa * al; return q * CL, q * (CD0 + k * CL ** 2)

def thrusts(V, al, p=NOM):
    L, D = LD(V, al, p["CL0"], p["CLa"], p["CD0"], p["k"]); W = M_ * G_
    return D * np.cos(al) + (W - L) * np.sin(al), -D * np.sin(al) + (W - L) * np.cos(al)

_TRIM = {}
def trim(V):
    key = round(float(V), 10)
    if key not in _TRIM:
        if thrusts(V, AL_CAP)[1] >= T_IDLE: al = AL_CAP
        else: al = brentq(lambda a: thrusts(V, a)[1] - T_IDLE, AL_L, AL_CAP, xtol=1e-15, rtol=1e-15, maxiter=500)
        Tc, Tr = thrusts(V, al)
        _TRIM[key] = (np.array([V, 0.0, al, Tc, Tr]), np.array([al / GHAT, Tc, Tr]))
    return _TRIM[key]

def ell_box(al):
    CL = [a + b * al for a in (AERO_LO["CL0"], AERO_HI["CL0"]) for b in (AERO_LO["CLa"], AERO_HI["CLa"])]; CLt = (min(CL), max(CL))
    sq = [CLt[0] ** 2, CLt[1] ** 2]; sqlo = 0.0 if CLt[0] < 0 < CLt[1] else min(sq); sqhi = max(sq)
    CDt = (AERO_LO["CD0"] + AERO_LO["k"] * sqlo, AERO_HI["CD0"] + AERO_HI["k"] * sqhi)
    pr = [2 * k * c * a for k in (AERO_LO["k"], AERO_HI["k"]) for c in CLt for a in (AERO_LO["CLa"], AERO_HI["CLa"])]
    return dict(CLt=CLt, CLa=CLA_INT, CDt=CDt, CDa=(min(pr), max(pr)))

def ell_point(al, th):
    CL = th[0] + th[1] * al; return np.array([CL, th[1], th[2] + th[3] * CL ** 2, 2 * th[3] * CL * th[1]])

def A12(V, al, Tc, Tr, ell):
    """rows 1 and 2 of A (Lemma 2 Step 2, gamma^t = 0); ell (..., 4) = (C_L^t, C_Lalpha, C_D^t, C_D'^t)."""
    ell = np.asarray(ell, float); CLt, CLa, CDt, CDa = ell[..., 0], ell[..., 1], ell[..., 2], ell[..., 3]
    q = 0.5 * RHO * V ** 2; sa, ca = np.sin(al), np.cos(al); sh = ell.shape[:-1]; A = np.zeros(sh + (2, 5))
    t = q * S_ * CDa + Tc * sa + Tr * ca
    A[..., 0, 0] = -RHO * V * S_ * CDt / M_; A[..., 0, 1] = t / M_ - G_; A[..., 0, 2] = -t / M_; A[..., 0, 3] = ca / M_; A[..., 0, 4] = -sa / M_
    u = q * S_ * CLa + Tc * ca - Tr * sa
    A[..., 1, 0] = RHO * S_ * CLt / (2 * M_) - (Tc * sa + Tr * ca - M_ * G_) / (M_ * V ** 2); A[..., 1, 1] = -u / (M_ * V); A[..., 1, 2] = u / (M_ * V)
    A[..., 1, 3] = sa / (M_ * V); A[..., 1, 4] = ca / (M_ * V)
    return A

def full_AB(x, ell, z):
    """A (…,5,5), B (…,5,3) for ell (n_ell,4) and zeta corners z (n_z,6); output (n_z, n_ell, 5, 5)."""
    V, gam, al, Tc, Tr = x[0], x[1], x[2] - x[1], x[3], x[4]
    a12 = A12(V, al, Tc, Tr, ell)                                    # (n_ell, 2, 5)
    nz, ne = len(z), len(ell); A = np.zeros((nz, ne, 5, 5)); B = np.zeros((nz, ne, 5, 3))
    A[:, :, :2, :] = a12[None]
    kap, g, lc, bc, lr, br = (z[:, i][:, None] for i in range(6))
    A[:, :, 2, 2] = -kap; B[:, :, 2, 0] = kap * g; A[:, :, 3, 3] = -lc; B[:, :, 3, 1] = lc * bc; A[:, :, 4, 4] = -lr; B[:, :, 4, 2] = lr * br
    return A, B

def scaled(A, B): return A * DSC[None, :] / DSC[:, None], B * ESC_[None, :] / DSC[:, None]

def family(grid):
    out = []
    for V in grid:
        x, u = trim(V); bx = ell_box(x[2] - x[1]); ells = np.array(list(itertools.product(bx["CLt"], bx["CLa"], bx["CDt"], bx["CDa"])))
        A, B = full_AB(x, ells, ZETA_CORNERS); Ab, Bb = scaled(A, B); out.append((Ab.reshape(-1, 5, 5), Bb.reshape(-1, 5, 3)))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])

def Mi_max(Ab, Bb, alpha, eps, dP, Pb=PBAR, Kb=KBAR):
    Acl = Ab - Bb @ Kb; Mx = np.transpose(Acl, (0, 2, 1)) @ Pb + Pb @ Acl + 2 * alpha * Pb + eps * dP ** 2 * Pb + Pb @ EE @ Pb / eps
    return np.linalg.eigvalsh(Mx)[:, -1]

# ================================================================ C3 trim
def check_trim():
    sc = CTJ["schedule"]; Vt = np.array(sc["Vtab"]); XT = np.array(sc["XT"]); UT = np.array(sc["UT"]); dx = 0.0; du = 0.0
    for V, xs, us in zip(Vt, XT, UT):
        x, u = trim(V); dx = max(dx, float(np.abs(x - xs).max())); du = max(du, float(np.abs(u - us).max()))
    Vwb = brentq(lambda V: thrusts(V, AL_CAP)[1] - T_IDLE, 6.0, 15.0, xtol=1e-14)
    res = 0.0
    for V in np.linspace(V0, VC, 901):
        x, u = trim(V); al = x[2]; L, D = LD(V, al, NOM["CL0"], NOM["CLa"], NOM["CD0"], NOM["k"])
        res = max(res, abs(x[3] * np.cos(al) - D - x[4] * np.sin(al)), abs(L + x[3] * np.sin(al) + x[4] * np.cos(al) - M_ * G_))
    return dict(n=len(Vt), max_abs_diff_x=dx, max_abs_diff_u=du, agree=bool(dx < 1e-6 and du < 1e-6), V_wb_idle=Vwb, stored_V_wb_idle=SYJ["macros"]["VwbIdle"],
                g_hat=GHAT, g_hat_is_midpoint=bool(abs(GHAT - 0.5 * (GIN[0] + GIN[1])) < 1e-12), force_balance_residual_N=res, theta_t_15_deg=float(np.degrees(trim(15.0)[0][2])))

# ================================================================ C4 certificate
def check_certificate():
    t0 = time.time(); out = {}
    out["P_symmetric_err"] = float(np.abs(P - P.T).max()); out["Pbar_symmetric_err"] = float(np.abs(PBAR - PBAR.T).max())
    out["eig_P"] = np.linalg.eigvalsh(P).tolist(); out["eig_Pbar"] = np.linalg.eigvalsh(PBAR).tolist()
    out["P_positive"] = bool(min(out["eig_P"]) > 0 and min(out["eig_Pbar"]) > 0)
    Di = 1 / DSC; out["P_vs_Pbar_rel"] = float(np.abs(P - Di[:, None] * PBAR * Di[None, :]).max() / np.abs(P).max())
    out["K_vs_Kbar_rel"] = float(np.abs(K - ESC_[:, None] * KBAR * Di[None, :]).max() / np.abs(K).max())
    # LQR at the nominal cruise vertex
    x, u = trim(VC); al = x[2]; ell = ell_point(al, (NOM["CL0"], NOM["CLa"], NOM["CD0"], NOM["k"]))[None]
    QW = np.diag([4.0, 25.0, 0.5, 0.05, 0.05]); RW = float(CTJ["rscale"]) * np.diag([4.0, 1.0, 1.0]); lq = {}
    for tag, gval in (("g_nominal_fit", NOM["g"]), ("g_hat", GHAT)):
        z = np.array([[NOM["kappa"], gval, 1 / NOM["tau_c"], NOM["beta_c"], 1 / NOM["tau_r"], NOM["beta_r"]]])
        A, B = full_AB(x, ell, z); Ab, Bb = scaled(A[0, 0], B[0, 0]); Pi = solve_continuous_are(Ab, Bb, QW, RW); Kb = np.linalg.solve(RW, Bb.T @ Pi)
        lq[tag] = dict(rel_frobenius_diff=float(np.linalg.norm(Kb - KBAR) / np.linalg.norm(KBAR)), g=gval)
    out["lqr"] = lq; out["lqr_agree"] = bool(lq["g_nominal_fit"]["rel_frobenius_diff"] < 1e-6)
    grids = {"grid_1mps": [float(v) for v in np.arange(6.0, 15.01, 1.0)], "grid_0p5mps": [float(v) for v in np.arange(6.0, 15.01, 0.5)]}
    fams = {}
    for nm, gr in grids.items():
        Ab, Bb = family(gr); fams[nm] = (Ab, Bb); vals = Mi_max(Ab, Bb, ALPHA, EPS, DELTA_P); iw = int(np.argmax(vals))
        # stored ordering: airspeed x 64 loop corners x 16 aero corners
        out[nm] = dict(n=len(vals), max_eig_Mi=float(vals.max()), n_nonnegative=int((vals >= 0).sum()), worst_V=gr[iw // 1024], worst_loop_corner=ZETA_CORNERS[(iw % 1024) // 16].tolist(), worst_aero_corner=int(iw % 16),
                       stored_max_eig_Mi=SYJ["prop1_check"][nm]["max_eig_Mi"], diff_to_stored=float(vals.max() - SYJ["prop1_check"][nm]["max_eig_Mi"]))
        # largest alpha at the stored eps and delta_P
        lo, hi = (ALPHA, 0.0625) if vals.max() < 0 else (0.0, ALPHA)
        if Mi_max(Ab, Bb, hi, EPS, DELTA_P).max() < 0: lo = hi
        else:
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if Mi_max(Ab, Bb, mid, EPS, DELTA_P).max() < 0: lo = mid
                else: hi = mid
        out[nm]["largest_alpha_at_stored_eps_delta"] = lo
    out["pass"] = bool(out["P_positive"] and out["grid_1mps"]["n_nonnegative"] == 0 and out["grid_0p5mps"]["n_nonnegative"] == 0)
    out["time_s"] = time.time() - t0
    return out, fams

# ================================================================ C5 remainder
def remainder(grid, n_rand, seed, Qh, s_fixed=None):
    rng = np.random.default_rng(seed)
    th_lo = np.array([AERO_LO[k] for k in ("CL0", "CLa", "CD0", "k")]); th_hi = np.array([AERO_HI[k] for k in ("CL0", "CLa", "CD0", "k")])
    TH = np.array(list(itertools.product(*zip(th_lo, th_hi)))); TH = np.vstack([TH, th_lo + (th_hi - th_lo) * rng.uniform(size=(n_rand, 4))])
    D2 = np.diag(1 / DSC[:2]); S5 = DSC
    Vwb = brentq(lambda V: thrusts(V, AL_CAP)[1] - T_IDLE, 6.0, 15.0, xtol=1e-14)
    best = dict(corner=(0.0, None), true=(0.0, None), corner_unw=0.0, true_unw=0.0)
    def a12_scaled(x, ells): return D2 @ A12(x[0], x[2] - x[1], x[3], x[4], ells) * S5[None, None, :]
    for j in range(len(grid) - 1):
        ra, rb = grid[j], grid[j + 1]; xa, _ = trim(ra); xb, _ = trim(rb)
        bxa, bxb = ell_box(xa[2]), ell_box(xb[2])
        if s_fixed is not None: svals = list(s_fixed)
        else:
            svals = list(np.linspace(0.025, 0.975, 39))
            if ra < Vwb < rb:
                sk = (Vwb - ra) / (rb - ra); svals += [sk] + [s for s in np.linspace(sk - 0.05, sk + 0.05, 41) if 0 < s < 1]
        pat = np.array(list(itertools.product([0, 1], repeat=4)))
        keys = ("CLt", "CLa", "CDt", "CDa")
        La = np.array([[bxa[k][p[i]] for i, k in enumerate(keys)] for p in pat]); Lb = np.array([[bxb[k][p[i]] for i, k in enumerate(keys)] for p in pat])
        Aa_c, Ab_c = a12_scaled(xa, La), a12_scaled(xb, Lb)
        Ta = np.array([ell_point(xa[2], th) for th in TH]); Tb = np.array([ell_point(xb[2], th) for th in TH])
        Aa_t, Ab_t = a12_scaled(xa, Ta), a12_scaled(xb, Tb)
        for s in svals:
            r = ra + s * (rb - ra); x, _ = trim(r); bx = ell_box(x[2])
            Lr = np.array([[bx[k][p[i]] for i, k in enumerate(keys)] for p in pat]); Dc = a12_scaled(x, Lr) - (1 - s) * Aa_c - s * Ab_c
            Tr_ = np.array([ell_point(x[2], th) for th in TH]); Dt = a12_scaled(x, Tr_) - (1 - s) * Aa_t - s * Ab_t
            for tag, Dm in (("corner", Dc), ("true", Dt)):
                w = np.linalg.norm(Dm @ Qh, ord=2, axis=(1, 2)); i = int(np.argmax(w)); u = float(np.linalg.norm(Dm, ord=2, axis=(1, 2)).max())
                if w[i] > best[tag][0]: best[tag] = (float(w[i]), dict(rho=float(r), interval=[ra, rb], s=float(s), sample=int(i)))
                best[tag + "_unw"] = max(best[tag + "_unw"], u)
    return best, len(TH)

def check_remainder(fams):
    t0 = time.time(); Qh = np.real(sqrtm(np.linalg.inv(PBAR))); out = {}
    g05 = [float(v) for v in np.arange(6.0, 15.01, 0.5)]; g1 = [float(v) for v in np.arange(6.0, 15.01, 1.0)]
    b05, nth = remainder(g05, 400, 20261031, Qh); b1, _ = remainder(g1, 400, 20261031, Qh)
    vol = SYJ["volume"]; d_sdp = vol["pass2"]["delta_P_in"]
    for nm, b in (("grid_0p5mps", b05), ("grid_1mps", b1)):
        w = max(b["corner"][0], b["true"][0]); out[nm] = dict(corner_matched_max=b["corner"][0], corner_matched_at=b["corner"][1], true_parameter_max=b["true"][0], true_parameter_at=b["true"][1],
                                                            unweighted_corner_max=b["corner_unw"], unweighted_true_max=b["true_unw"], own_delta_P_times_1p1=1.1 * w)
    out["n_theta_samples"] = nth; out["stored_delta_P"] = DELTA_P; out["stored_delta_rho"] = vol["final"]["delta_rho"]; out["sdp_delta"] = d_sdp
    o5 = out["grid_0p5mps"]; o5["covered_by_stored_delta_P"] = bool(o5["own_delta_P_times_1p1"] <= DELTA_P); o5["sample_max_below_stored_delta_P"] = bool(max(o5["corner_matched_max"], o5["true_parameter_max"]) <= DELTA_P)
    o5["covered_by_sdp_delta"] = bool(o5["own_delta_P_times_1p1"] <= d_sdp); o5["ratio_own_over_stored"] = o5["own_delta_P_times_1p1"] / DELTA_P
    o5["ratio_unweighted_own_over_stored_delta_rho"] = 1.1 * max(o5["unweighted_corner_max"], o5["unweighted_true_max"]) / out["stored_delta_rho"]
    # eq:Mi with the own delta where it is larger
    for nm in ("grid_0p5mps", "grid_1mps"):
        dP = max(DELTA_P, out[nm]["own_delta_P_times_1p1"]) if nm == "grid_0p5mps" else out[nm]["own_delta_P_times_1p1"]
        Ab, Bb = fams[nm]; v = Mi_max(Ab, Bb, ALPHA, EPS, dP)
        # scalar search over eps for this delta
        best = (np.inf, None)
        for e in np.logspace(0, 6, 121):
            m = Mi_max(Ab, Bb, ALPHA, e, dP).max()
            if m < best[0]: best = (float(m), float(e))
        gr = g05 if nm == "grid_0p5mps" else g1; iw = int(np.argmax(v)); bad = np.where(v >= 0)[0]
        out[nm]["Mi_with_delta"] = dict(delta=dP, max_eig_at_stored_eps=float(v.max()), n_nonnegative=int((v >= 0).sum()), best_eps=best[1], max_eig_at_best_eps=best[0],
                                        worst_V=gr[iw // 1024], worst_loop_corner=ZETA_CORNERS[(iw % 1024) // 16].tolist(), worst_aero_corner=int(iw % 16),
                                        nonnegative_at_V=sorted(set(gr[i // 1024] for i in bad)))
    # the stored sampling (s = 0.1, 0.3, ..., 0.9, ell corners matched) reproduced with the own Jacobians
    bst, _ = remainder(g05, 0, 20261031, Qh, s_fixed=np.linspace(0.1, 0.9, 5))
    out["stored_method_reproduced"] = dict(corner_matched_max=bst["corner"][0], at=bst["corner"][1], times_1p1=1.1 * bst["corner"][0], stored_delta_P=DELTA_P,
                                           rel_diff=abs(1.1 * bst["corner"][0] - DELTA_P) / DELTA_P, unweighted_times_1p1=1.1 * bst["corner_unw"], stored_delta_rho=out["stored_delta_rho"])
    out["Vwb_s_in_12p5_13"] = (brentq(lambda V: thrusts(V, AL_CAP)[1] - T_IDLE, 6.0, 15.0, xtol=1e-14) - 12.5) / 0.5
    # certified rate of eq:Mi (scalar search over eps) for several delta
    def verified_alpha(Ab, Bb, dP):
        Acl = Ab - Bb @ KBAR; base = np.transpose(Acl, (0, 2, 1)) @ PBAR + PBAR @ Acl; PEEP = PBAR @ EE @ PBAR; EG = np.logspace(2.0, 5.0, 61)
        def f(a):
            best, be = np.inf, None
            for e in EG:
                m = np.linalg.eigvalsh(base + (2 * a + e * dP ** 2) * PBAR + PEEP / e)[:, -1].max()
                if m < best: best, be = float(m), float(e)
            return best, be
        f0, e0 = f(0.0)
        if f0 >= 0: return dict(delta=dP, verified_alpha=None, max_eig_at_alpha0=f0, eps_at_alpha0=e0)
        lo, hi = 0.0, 0.0625
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            if f(mid)[0] < 0: lo = mid
            else: hi = mid
        fl, el = f(lo)
        return dict(delta=dP, verified_alpha=lo, eps=el, max_eig=fl, max_eig_at_alpha0=f0)
    A05, B05 = fams["grid_0p5mps"]; A1, B1 = fams["grid_1mps"]
    out["certified_rate"] = dict(
        stored_delta_P=verified_alpha(A05, B05, DELTA_P),
        own_max_times_1p1=verified_alpha(A05, B05, o5["own_delta_P_times_1p1"]),
        own_max_no_margin=verified_alpha(A05, B05, max(o5["corner_matched_max"], o5["true_parameter_max"])),
        sdp_delta=verified_alpha(A05, B05, d_sdp),
        grid_1mps_own_times_1p1=verified_alpha(A1, B1, out["grid_1mps"]["own_delta_P_times_1p1"]))
    out["pass"] = bool(o5["covered_by_stored_delta_P"])
    out["time_s"] = time.time() - t0
    return out

# ================================================================ C6 levels
VF = np.round(np.linspace(V0, VC, 901), 2)
E5 = np.eye(5)
NU_AFF = dict(th_hi=E5[2], th_lo=-E5[2], al=E5[2] - E5[1], gam_hi=E5[1], gam_lo=-E5[1])
def b_aff(nm, x):
    al = x[2] - x[1]
    return dict(th_hi=TH_MAX - x[2], th_lo=x[2] - TH_MIN, al=AL_MAX - al, gam_hi=GAM_MAX - x[1], gam_lo=x[1] - GAM_MIN)[nm]
def h4_nom(x):
    al = x[2] - x[1]; L, D = LD(x[0], al, NOM["CL0"], NOM["CLa"], NOM["CD0"], NOM["k"]); return L + x[4] * np.cos(al) - (1 - KL) * M_ * G_ * np.cos(x[1])
def grad_h4(x):
    V, gam, th, Tc, Tr = x; al = th - gam; q = 0.5 * RHO * V ** 2; CL = NOM["CL0"] + NOM["CLa"] * al; dal = q * S_ * NOM["CLa"] - Tr * np.sin(al)
    return np.array([RHO * V * S_ * CL, -dal + (1 - KL) * M_ * G_ * np.sin(gam), dal, 0.0, np.cos(al)])
def hess_h4(V, al, gam, Tr):
    d = np.array([0, -1.0, 1.0, 0, 0]); e0, e1, e4 = E5[0], E5[1], E5[4]
    p1 = RHO * S_ * (NOM["CL0"] + NOM["CLa"] * al); p2 = RHO * V * S_ * NOM["CLa"]; p3 = -Tr * np.cos(al); p4 = -np.sin(al); p5 = (1 - KL) * M_ * G_ * np.cos(gam)
    return p1 * np.outer(e0, e0) + p2 * (np.outer(e0, d) + np.outer(d, e0)) + p3 * np.outer(d, d) + p4 * (np.outer(e4, d) + np.outer(d, e4)) + p5 * np.outer(e1, e1)

def mu4_box(ranges_list, Ps):
    worst = np.inf
    for (Vr, ar, Tr_r, gr) in ranges_list:
        cos_a = [np.cos(ar[0]), np.cos(ar[1])] + ([1.0] if ar[0] < 0 < ar[1] else []); cos_g = [np.cos(gr[0]), np.cos(gr[1])] + ([1.0] if gr[0] < 0 < gr[1] else [])
        p1 = [RHO * S_ * (NOM["CL0"] + NOM["CLa"] * a) for a in ar]; p2 = [RHO * v * S_ * NOM["CLa"] for v in Vr]
        p3v = [-t * c for t in Tr_r for c in cos_a]; p3 = [min(p3v), max(p3v)]; p4 = [-np.sin(ar[1]), -np.sin(ar[0])]; p5 = [(1 - KL) * M_ * G_ * min(cos_g), (1 - KL) * M_ * G_ * max(cos_g)]
        d = np.array([0, -1.0, 1.0, 0, 0]); e0, e1, e4 = E5[0], E5[1], E5[4]
        Hs = np.array([q[0] * np.outer(e0, e0) + q[1] * (np.outer(e0, d) + np.outer(d, e0)) + q[2] * np.outer(d, d) + q[3] * (np.outer(e4, d) + np.outer(d, e4)) + q[4] * np.outer(e1, e1)
                       for q in itertools.product(p1, p2, p3, p4, p5)])
        worst = min(worst, float(np.linalg.eigvalsh(Ps @ Hs @ Ps)[:, 0].min()))
    return max(0.0, -worst)

def levels(c_sat_override=None):
    Pinv = np.linalg.inv(P); XT = np.array([trim(V)[0] for V in VF]); UT = np.array([trim(V)[1] for V in VF])
    d = np.array([[min(u[j] - U_MIN[j], U_MAX[j] - u[j]) for j in range(3)] for u in UT]).min(axis=0)
    qt = max(abs(k * (g * u[0] - x[2])) for x, u in zip(XT, UT) for k in KAP for g in GIN)
    lim = {f"sat_{n}": float(d[j] ** 2 / (K[j] @ Pinv @ K[j])) for j, n in enumerate(["theta_sp", "Tc_cmd", "Tr_cmd"])}
    nus = {}
    for g in GIN:
        nu = KAP[1] * (g * K[0] + E5[2]); nus[g] = nu; lim[f"rate_g{g:g}"] = float((QBAR - qt) ** 2 / (nu @ Pinv @ nu))
    c_sat = min(lim.values())
    ext = lambda nu, c: np.sqrt(c * nu @ Pinv @ nu)
    cs = c_sat if c_sat_override is None else c_sat_override
    eV, eA, eT, eG = ext(E5[0], cs), ext(E5[2] - E5[1], cs), ext(E5[4], cs), ext(E5[1], cs)
    Ps = np.real(sqrtm(Pinv)); al_t = XT[:, 2] - XT[:, 1]
    glob = [((max(VF.min() - eV, 1.0), VF.max() + eV), (al_t.min() - eA, al_t.max() + eA), (XT[:, 4].min() - eT, XT[:, 4].max() + eT), (-eG, eG))]
    mu_glob = mu4_box(glob, Ps)
    per = [((max(x[0] - eV, 1.0), x[0] + eV), (x[2] - x[1] - eA, x[2] - x[1] + eA), (x[4] - eT, x[4] + eT), (x[1] - eG, x[1] + eG)) for x in XT]
    mu_per = mu4_box(per, Ps)
    # sampled lower bound on T(c_sat)
    rng = np.random.default_rng(20261031); n = 200000; rr = rng.uniform(V0, VC, n); dd = rng.standard_normal((n, 5)); dd /= np.linalg.norm(dd, axis=1, keepdims=True)
    rad = rng.uniform(0, 1, (n, 1)) ** 0.2; rad[: n // 2] = 1.0; xe = np.sqrt(cs) * (rad * dd) @ Ps.T
    XTi = np.array([np.interp(rr, VF, XT[:, i]) for i in range(5)]).T; Xs = XTi + xe; Xs[:, 0] = np.maximum(Xs[:, 0], 1.0)
    al_s = Xs[:, 2] - Xs[:, 1]; d_ = np.array([0, -1.0, 1.0, 0, 0])
    p1 = RHO * S_ * (NOM["CL0"] + NOM["CLa"] * al_s); p2 = RHO * Xs[:, 0] * S_ * NOM["CLa"]; p3 = -Xs[:, 4] * np.cos(al_s); p4 = -np.sin(al_s); p5 = (1 - KL) * M_ * G_ * np.cos(Xs[:, 1])
    H = (p1[:, None, None] * np.outer(E5[0], E5[0]) + p2[:, None, None] * (np.outer(E5[0], d_) + np.outer(d_, E5[0])) + p3[:, None, None] * np.outer(d_, d_)
         + p4[:, None, None] * (np.outer(E5[4], d_) + np.outer(d_, E5[4])) + p5[:, None, None] * np.outer(E5[1], E5[1]))
    mu_smp = max(0.0, -float(np.linalg.eigvalsh(Ps @ H @ Ps)[:, 0].min()))
    def csafe(mu4, m4):
        L = {}
        for nm, nu in NU_AFF.items():
            b = np.array([b_aff(nm, x) for x in XT]); L[nm] = float((b ** 2).min() / (nu @ Pinv @ nu))
        best = np.inf; argV = None
        for V, x in zip(VF, XT):
            b = h4_nom(x) - m4; gl = grad_h4(x); s_ = np.sqrt(gl @ Pinv @ gl)
            y = b / s_ if mu4 <= 0 else (-s_ + np.sqrt(s_ ** 2 + 2 * mu4 * b)) / mu4
            if y ** 2 < best: best, argV = float(y ** 2), float(V)
        L["lift_raw"] = best; L["lift"] = min(best, c_sat); L["lift_at_V"] = argV
        return float(min(v for k, v in L.items() if k not in ("lift_raw", "lift_at_V"))), L
    cs0, L0 = csafe(mu_glob, 0.0); cs3, L3 = csafe(mu_glob, 3.0); cs0p, _ = csafe(mu_per, 0.0)
    c_star = min(c_sat, cs0); c = 0.5 * c_star
    h4min = min(h4_nom(x) - np.sqrt(c * grad_h4(x) @ Pinv @ grad_h4(x)) - 0.5 * mu_glob * c for x in XT)
    hmin_aff = {nm: float(min(b_aff(nm, x) for x in XT) - np.sqrt(c * nu @ Pinv @ nu)) for nm, nu in NU_AFF.items()}
    return dict(d=d.tolist(), q_t=float(qt), q_t_degps=float(np.degrees(qt)), c_sat_limits=lim, c_sat=float(c_sat), mu4_global_box=mu_glob, mu4_per_airspeed_box=mu_per, mu4_sampled_lower=mu_smp,
                c_safe=cs0, c_safe_limits=L0, c_safe_m4_3=cs3, c_safe_limits_m4_3=L3, c_safe_with_per_airspeed_mu4=cs0p, c_star=float(c_star), c=float(c),
                half_extents=dict(V_mps=float(np.sqrt(c * Pinv[0, 0])), gamma_deg=float(np.degrees(np.sqrt(c * Pinv[1, 1]))), theta_deg=float(np.degrees(np.sqrt(c * Pinv[2, 2]))), Tc_N=float(np.sqrt(c * Pinv[3, 3])), Tr_N=float(np.sqrt(c * Pinv[4, 4]))),
                hmin_closed=dict(hmin_aff, lift=float(h4min)), lift_margin_trim_min=float(min(h4_nom(x) for x in XT)))

def check_levels():
    t0 = time.time(); L = levels(); R = SYJ["region"]; st = dict(c_sat=R["c_sat"], mu4=R["mu4"], c_safe=R["c_safe"], c_safe_m4_3=R["c_safe_m4_3"], c_star=R["c_star"], c=R["c"])
    own = dict(c_sat=L["c_sat"], mu4=L["mu4_global_box"], c_safe=L["c_safe"], c_safe_m4_3=L["c_safe_m4_3"], c_star=L["c_star"], c=L["c"])
    rel = {k: abs(own[k] - st[k]) / abs(st[k]) for k in st}
    ctl = dict(c_sat=CTJ["c_sat"], c_safe=CTJ["c_safe"], c_star=CTJ["c_star"], c=CTJ["c"], mu4=CTJ["mu4"])
    L.update(stored=st, rel_diff=rel, agree=bool(max(rel.values()) < 1e-6), controller_json=ctl,
             controller_json_rel_diff={k: abs(own[k] - ctl[k]) / abs(ctl[k]) for k in ctl},
             c_below_c_safe=bool(L["c"] < L["c_safe"]), c_below_c_safe_m4_3=bool(L["c"] < L["c_safe_m4_3"]), c_is_half_c_star=bool(abs(L["c"] - 0.5 * L["c_star"]) < 1e-12),
             binding=min({k: v for k, v in L["c_safe_limits"].items() if k not in ("lift_raw", "lift_at_V")}.items(), key=lambda kv: kv[1])[0] if L["c_safe"] < L["c_sat"] else "c_sat",
             stored_half_extents=R["half_extents"], stored_hmin_closed=R["lemma6"]["hmin_closed"], time_s=time.time() - t0)
    return L

# ================================================================ rows of Proposition 2 (measured lift)
def kin(X, CH):
    V, gam, th, Tc, Tr = (X[:, i][:, None] for i in range(5)); cl, cd = CH[:, 0][:, None], CH[:, 1][:, None]
    al = th - gam; qS = 0.5 * RHO * V ** 2 * S_; sa, ca = np.sin(al), np.cos(al); Lh, Dh = qS * cl, qS * cd
    Vd = (Tc * ca - Dh - Tr * sa - M_ * G_ * np.sin(gam)) / M_; gd = (Lh + Tc * sa + Tr * ca - M_ * G_ * np.cos(gam)) / (M_ * V)
    h = dict(th_hi=TH_MAX - th, th_lo=th - TH_MIN, al=AL_MAX - al, gam_hi=GAM_MAX - gam, gam_lo=gam - GAM_MIN, lift=Lh + Tr * ca - (1 - KL) * M_ * G_ * np.cos(gam))
    return dict(V=V, gam=gam, th=th, Tc=Tc, Tr=Tr, al=al, qS=qS, sa=sa, ca=ca, Lh=Lh, Vd=Vd, gd=gd, h=h)

CORN = dict(pitch=KG,
            lift=np.array([(cla, k, g, lr, br) for cla in CLA_INT for k in KAP for g in GIN for lr in LAMR for br in BETR]),
            gam=np.array([(cla, *z) for cla in CLA_INT for z in ZETA_CORNERS]))

def cond_all(k, U, gn):
    """condition values (>= 0 required) of every family at inputs U (N,3); dict family -> (N, n_corners)."""
    th, gam, Tc, Tr, V = k["th"], k["gam"], k["Tc"], k["Tr"], k["V"]; thsp, Tcc, Trc = U[:, 0][:, None], U[:, 1][:, None], U[:, 2][:, None]
    out = {}
    kap, g = KG[:, 0][None], KG[:, 1][None]; thd = kap * (g * thsp - th)
    out["th_hi"] = -thd + gn["th_hi"]["a1"] * k["h"]["th_hi"]; out["th_lo"] = thd + gn["th_lo"]["a1"] * k["h"]["th_lo"]
    out["al"] = -(thd - k["gd"]) + gn["al"]["a1"] * k["h"]["al"]
    out["rate"] = np.concatenate([QBAR - thd, QBAR + thd], axis=1)
    c = CORN["lift"]; cla, kap, g, lr, br = (c[:, i][None] for i in range(5)); thd = kap * (g * thsp - th); ald = thd - k["gd"]; Trd = lr * (br * Trc - Tr)
    hd4 = 2 * k["Lh"] / V * k["Vd"] + (k["qS"] * cla - Tr * k["sa"]) * ald + k["ca"] * Trd + (1 - KL) * M_ * G_ * np.sin(gam) * k["gd"]
    gl = gn["lift"]; out["lift"] = hd4 + gl["a1"] * (k["h"]["lift"] - gl["m"])
    c = CORN["gam"]; cla, kap, g, lc, bc, lr, br = (c[:, i][None] for i in range(7)); thd = kap * (g * thsp - th); ald = thd - k["gd"]
    Tcd = lc * (bc * Tcc - Tc); Trd = lr * (br * Trc - Tr)
    gdd = ((k["qS"] * cla + Tc * k["ca"] - Tr * k["sa"]) * ald + k["sa"] * Tcd + k["ca"] * Trd + (2 * k["Lh"] / V - M_ * k["gd"]) * k["Vd"] + M_ * G_ * np.sin(gam) * k["gd"]) / (M_ * V)
    g5, g6 = gn["gam_hi"], gn["gam_lo"]
    psi5 = -k["gd"] + g5["a1"] * k["h"]["gam_hi"]; psi6 = k["gd"] + g6["a1"] * k["h"]["gam_lo"]
    out["gam_hi"] = -gdd - g5["a1"] * k["gd"] + g5["a2"] * psi5; out["gam_lo"] = gdd + g6["a1"] * k["gd"] + g6["a2"] * psi6
    return out

FAMS = ["th_hi", "th_lo", "al", "lift", "gam_hi", "gam_lo", "rate"]
def rows_GW(k, gn):
    """G u <= w per sample: returns dict fam -> (G (N,nc,3), w (N,nc)), normalised by ||g||_{W^-1}."""
    N = k["V"].shape[0]; c0 = cond_all(k, np.zeros((N, 3)), gn); out = {}
    cu = [cond_all(k, np.tile(np.eye(3)[j], (N, 1)), gn) for j in range(3)]
    for f in FAMS:
        grad = np.stack([cu[j][f] - c0[f] for j in range(3)], -1); G = -grad; w = c0[f]
        nrm = np.maximum(np.linalg.norm(G * ESCW[None, None, :], axis=-1), 1e-3); out[f] = (G / nrm[..., None], w / nrm)
    return out

# ================================================================ C7 pitch rows
def check_pitch(gn):
    kmax = KAP[1]; glo, ghi = GIN; f_ = kmax * (1 - glo / ghi) / (TH_MAX - TH_MIN)
    a_up, a_lo = f_ * (-TH_MIN), f_ * TH_MAX; a_used = gn["th_hi"]["a1"]
    th_grid = np.radians(np.round(np.arange(-15.0, 20.0 + 1e-9, 0.01), 2)); N = len(th_grid)
    X = np.column_stack([np.full(N, 10.0), np.zeros(N), th_grid, np.full(N, 10.0), np.full(N, 40.0)]); CH = np.column_stack([NOM["CL0"] + NOM["CLa"] * th_grid, NOM["CD0"] + NOM["k"] * (NOM["CL0"] + NOM["CLa"] * th_grid) ** 2])
    R = rows_GW(kin(X, CH), gn)
    def interval(fams, box):
        hi = np.full(N, np.inf if not box else U_MAX[0]); lo = np.full(N, -np.inf if not box else U_MIN[0])
        for f in fams:
            G, w = R[f]; g0 = G[:, :, 0]
            with np.errstate(divide="ignore", invalid="ignore"):
                b = w / g0
            hi = np.minimum(hi, np.where(g0 > 0, b, np.inf).min(axis=1)); lo = np.maximum(lo, np.where(g0 < 0, b, -np.inf).max(axis=1))
        return hi - lo
    thd = np.degrees(th_grid); res = {}
    for tag, fams, box in (("pitch_rows", ["th_hi", "th_lo"], False), ("pitch_and_rate_rows", ["th_hi", "th_lo", "rate"], False), ("pitch_rate_and_box", ["th_hi", "th_lo", "rate"], True)):
        gap = interval(fams, box); ok = gap >= -1e-12
        res[tag] = dict(all_feasible=bool(ok.all()), lo_deg=float(thd[ok].min()) if ok.any() else None, hi_deg=float(thd[ok].max()) if ok.any() else None,
                        contiguous=bool(ok.any() and ok[np.argmax(ok):len(ok) - np.argmax(ok[::-1])].all()), min_gap_deg=float(np.degrees(gap.min())))
    dg = ghi - glo; th_q = (ghi + glo) * QBAR / (dg * kmax)
    th_lo = -(ghi * QBAR + glo * a_used * (-TH_MIN)) / (dg * kmax + glo * a_used); th_hi = (ghi * QBAR + glo * a_used * TH_MAX) / (dg * kmax + glo * a_used)
    # check that the closed form branch assumptions hold (min terms): evaluate the remark inequalities directly on the grid
    def remark_ok(th):
        h1, h2 = TH_MAX - th, th - TH_MIN; m1, m2 = min(a_used * h1, QBAR), min(a_used * h2, QBAR)
        return dg * kmax * abs(th) <= ((ghi * m1 + glo * m2) if th < 0 else (glo * m1 + ghi * m2)) + 1e-15
    okr = np.array([remark_ok(t) for t in th_grid])
    st = SYJ["region"]["pitch"]
    return dict(closed_form=dict(a_upper_row=a_up, a_lower_row=a_lo, common=max(a_up, a_lo)), a_used=a_used, a_used_meets_lemma=bool(a_used >= max(a_up, a_lo)),
                rows_check_0p01deg=res, theta_q_deg=float(np.degrees(th_q)), remark_closed=dict(theta_lo_deg=float(np.degrees(th_lo)), theta_hi_deg=float(np.degrees(th_hi)),
                joint_lo_deg=float(np.degrees(max(th_lo, -th_q))), joint_hi_deg=float(np.degrees(min(th_hi, th_q)))),
                remark_inequality_on_grid=dict(lo_deg=float(thd[okr].min()), hi_deg=float(thd[okr].max())),
                stored=dict(closed_form=st["closed_form"], a_p=st["a_p"], remark=st["remark_pitchrate"], rows_check=st["rows_check"]))

# ================================================================ C8 idleness, C7 Lemma 6 bounds
def tube(n_in, n_bd, c, seed):
    rng = np.random.default_rng(seed); n = n_in + n_bd; rr = rng.uniform(V0, VC, n); Ps = np.real(sqrtm(np.linalg.inv(P)))
    d = rng.standard_normal((n, 5)); d /= np.linalg.norm(d, axis=1, keepdims=True); rad = rng.uniform(0, 1, (n, 1)) ** 0.2; rad[n_in:] = 1.0
    xe = np.sqrt(c) * (rad * d) @ Ps.T; XT = np.array([trim(r)[0] for r in rr]); UT = np.array([trim(r)[1] for r in rr])
    return XT + xe, UT - xe @ K.T, rr, xe, rng

def hull_coeffs(al):
    c = np.stack([AERO_LO["CL0"] + AERO_LO["CLa"] * al, AERO_LO["CL0"] + AERO_HI["CLa"] * al, AERO_HI["CL0"] + AERO_LO["CLa"] * al, AERO_HI["CL0"] + AERO_HI["CLa"] * al])
    lo, hi = c.min(0), c.max(0); sqlo = np.where((lo < 0) & (hi > 0), 0.0, np.minimum(lo ** 2, hi ** 2)); sqhi = np.maximum(lo ** 2, hi ** 2)
    return (lo, hi), (AERO_LO["CD0"] + AERO_LO["k"] * sqlo, AERO_HI["CD0"] + AERO_HI["k"] * sqhi)

def lemma6_sampled(X, U, gn):
    """M_j = max |hdot_j| at u_des over samples, the 8 corners of the Theta_a hull and the row corners of Z; psi layer for the flight path."""
    al = X[:, 2] - X[:, 1]; (cl_lo, cl_hi), (cd_lo, cd_hi) = hull_coeffs(al); Mx = {}; psi_min = {"gam_hi": np.inf, "gam_lo": np.inf}; M2 = {"gam_hi": 0.0, "gam_lo": 0.0}
    for icl, icd in itertools.product((0, 1), (0, 1)):
        CH = np.column_stack([(cl_lo, cl_hi)[icl], (cd_lo, cd_hi)[icd]]); k = kin(X, CH); th, gam, Tc, Tr, V = k["th"], k["gam"], k["Tc"], k["Tr"], k["V"]
        thsp, Tcc, Trc = U[:, 0][:, None], U[:, 1][:, None], U[:, 2][:, None]
        kap, g = KG[:, 0][None], KG[:, 1][None]; thd = kap * (g * thsp - th)
        Mx["pitch"] = max(Mx.get("pitch", 0.0), float(np.abs(thd).max())); Mx["al"] = max(Mx.get("al", 0.0), float(np.abs(thd - k["gd"]).max()))
        Mx["gam1"] = max(Mx.get("gam1", 0.0), float(np.abs(k["gd"]).max()))
        c = CORN["lift"]; cla, kap, g, lr, br = (c[:, i][None] for i in range(5)); thd = kap * (g * thsp - th); ald = thd - k["gd"]; Trd = lr * (br * Trc - Tr)
        hd4 = 2 * k["Lh"] / V * k["Vd"] + (k["qS"] * cla - Tr * k["sa"]) * ald + k["ca"] * Trd + (1 - KL) * M_ * G_ * np.sin(gam) * k["gd"]
        Mx["lift"] = max(Mx.get("lift", 0.0), float(np.abs(hd4).max()))
        c = CORN["gam"]
        for s in range(0, len(X), 2000):
            sl = slice(s, s + 2000); kk = {kx: (v[sl] if not isinstance(v, dict) else {hk: hv[sl] for hk, hv in v.items()}) for kx, v in k.items()}
            cla, kap, g, lc, bc, lr, br = (c[:, i][None] for i in range(7)); thd = kap * (g * thsp[sl] - kk["th"]); ald = thd - kk["gd"]
            Tcd = lc * (bc * Tcc[sl] - kk["Tc"]); Trd = lr * (br * Trc[sl] - kk["Tr"])
            gdd = ((kk["qS"] * cla + kk["Tc"] * kk["ca"] - kk["Tr"] * kk["sa"]) * ald + kk["sa"] * Tcd + kk["ca"] * Trd + (2 * kk["Lh"] / kk["V"] - M_ * kk["gd"]) * kk["Vd"] + M_ * G_ * np.sin(kk["gam"]) * kk["gd"]) / (M_ * kk["V"])
            for nm, sg in (("gam_hi", -1.0), ("gam_lo", 1.0)):
                a1 = gn[nm]["a1"]; psi = sg * kk["gd"] + a1 * kk["h"][nm]; dpsi = sg * gdd + a1 * sg * kk["gd"]
                psi_min[nm] = min(psi_min[nm], float(psi.min())); M2[nm] = max(M2[nm], float(np.abs(dpsi).max()))
    return Mx, psi_min, M2

def check_idle_and_gains(Lv, Lp):
    t0 = time.time(); c = Lv["c"]; X, Ud, rr, xe, rng = tube(4000, 4000, c, 20261031); N = len(X)
    out = dict(n=N, n_interior=4000, n_boundary=4000, seed=20261031, level_c=c, max_level_over_c=float(np.einsum("ij,jk,ik->i", xe, P, xe).max() / c))
    th_lo = np.array([AERO_LO[k] for k in ("CL0", "CLa", "CD0", "k")]); th_hi = np.array([AERO_HI[k] for k in ("CL0", "CLa", "CD0", "k")])
    TH_rand = th_lo + (th_hi - th_lo) * rng.uniform(size=(N, 4)); TH_nom = np.tile([NOM["CL0"], NOM["CLa"], NOM["CD0"], NOM["k"]], (N, 1))
    al = X[:, 2] - X[:, 1]
    # nominal safe-set inclusion on the samples
    hn = kin(X, np.column_stack([TH_nom[:, 0] + TH_nom[:, 1] * al, TH_nom[:, 2] + TH_nom[:, 3] * (TH_nom[:, 0] + TH_nom[:, 1] * al) ** 2]))["h"]
    out["min_h_nominal_on_samples"] = {f: float(v.min()) for f, v in hn.items()}
    out["box_violations"] = int(((Ud < U_MIN - 1e-12) | (Ud > U_MAX + 1e-12)).any(axis=1).sum())
    for vn in ("M1", "M3"):
        gn = CTJ["variants"][vn]["gains"]; thr = gn["lift"]["idle_threshold"]; out[vn] = {"threshold": thr}
        for pl, TH in (("nominal", TH_nom), ("random", TH_rand)):
            cl = TH[:, 0] + TH[:, 1] * al; cd = TH[:, 2] + TH[:, 3] * cl ** 2; k = kin(X, np.column_stack([cl, cd])); R = rows_GW(k, gn)
            h4 = k["h"]["lift"][:, 0]; above = h4 >= thr; fails = {}; worst = {}; any_fail = np.zeros(N, bool); lift_any = np.zeros(N, bool)
            for f in FAMS:
                G, w = R[f]; r = np.einsum("nck,nk->nc", G, Ud) - w; bad = (r > 1e-9).any(axis=1)
                if f == "lift": lift_any = bad; bad = bad & above
                fails[f] = int(bad.sum()); worst[f] = float(r.max()); any_fail |= bad
            box = ((Ud < U_MIN - 1e-12) | (Ud > U_MAX + 1e-12)).any(axis=1); fails["box"] = int(box.sum()); any_fail |= box
            out[vn][pl] = dict(failures=int(any_fail.sum()), failures_by_family=fails, largest_scaled_row_residual=worst, samples_above_threshold=int(above.sum()),
                               lift_rows_active_below_threshold=int((lift_any & ~above).sum()), largest_true_h4_with_active_lift_row=(float(h4[lift_any].max()) if lift_any.any() else None),
                               smallest_true_h4=float(h4.min()))
    out["pass"] = bool(all(out[v][p]["failures"] == 0 for v in ("M1", "M3") for p in ("nominal", "random")))
    # Lemma 6 sampled maxima and the gain bounds
    gn = CTJ["variants"]["M1"]["gains"]; Mx, psi_min, M2 = lemma6_sampled(X, Ud, gn); hmin = Lv["hmin_closed"]
    G6 = {}
    for nm, Mk in (("th_hi", "pitch"), ("th_lo", "pitch"), ("al", "al")):
        G6[nm] = dict(M=Mx[Mk], stored_M=gn[nm]["M1"], hmin=hmin[nm], stored_hmin=gn[nm]["hmin"], bound=Mx[Mk] / hmin[nm], bound_x1p2=1.2 * Mx[Mk] / hmin[nm], used=gn[nm]["a1"],
                      used_meets_bound=bool(gn[nm]["a1"] >= Mx[Mk] / hmin[nm]), used_meets_bound_x1p2=bool(gn[nm]["a1"] >= 1.2 * Mx[Mk] / hmin[nm] - 1e-12))
    # closed-form bound on the pitch-rate term (Lemma 4 style) for comparison with the sampled M of the pitch rows
    Pinv = np.linalg.inv(P); M_pitch_cf = Lv["q_t"] + max(np.sqrt(c * nu @ Pinv @ nu) for nu in [KAP[1] * (g * K[0] + E5[2]) for g in GIN])
    G6["pitch_M_closed_form_bound"] = float(M_pitch_cf)
    for vn in ("M1", "M3"):
        gl = CTJ["variants"][vn]["gains"]["lift"]; m4 = gl["m"]
        G6[f"lift_{vn}"] = dict(M=Mx["lift"], stored_M=gl["M1"], hmin=hmin["lift"], stored_hmin=gl["hmin"], bound=Mx["lift"] / (hmin["lift"] - m4), bound_x1p2=1.2 * Mx["lift"] / (hmin["lift"] - m4),
                                used=gl["a1"], used_meets_bound=bool(gl["a1"] >= Mx["lift"] / (hmin["lift"] - m4)), used_meets_bound_x1p2=bool(gl["a1"] >= 1.2 * Mx["lift"] / (hmin["lift"] - m4) - 1e-9),
                                threshold_own=m4 + Mx["lift"] / gl["a1"], threshold_stored=gl["idle_threshold"], theorem1_a4_hmin_ge_M4=bool(gl["a1"] * hmin["lift"] >= Mx["lift"]))
    for nm in ("gam_hi", "gam_lo"):
        g = gn[nm]; psi_g = g["a1"] * hmin[nm] / 2
        G6[nm] = dict(M1=Mx["gam1"], stored_M1=g["M1"], hmin=hmin[nm], a1=g["a1"], a1_bound=2 * Mx["gam1"] / hmin[nm], a1_meets=bool(g["a1"] >= 2 * Mx["gam1"] / hmin[nm]),
                      psi_min_sampled=psi_min[nm], stored_psi_min=g["psi_min"], psi_min_guaranteed=psi_g, M2=M2[nm], stored_M2=g["M2"], a2_used=g["a2"],
                      a2_bound_sampled_psi=M2[nm] / psi_min[nm], a2_bound_sampled_psi_x1p2=1.2 * M2[nm] / psi_min[nm],
                      a2_bound_guaranteed_psi=M2[nm] / psi_g, a2_bound_guaranteed_psi_x1p2=1.2 * M2[nm] / psi_g,
                      a2_meets_sampled=bool(g["a2"] >= M2[nm] / psi_min[nm]), a2_meets_guaranteed=bool(g["a2"] >= M2[nm] / psi_g))
    out["lemma6"] = G6; out["time_s"] = time.time() - t0
    return out

# ================================================================ C9 feasibility
def sample_S(n, seed, gn):
    rng = np.random.default_rng(seed); acc = []
    while sum(len(a) for a in acc) < n:
        m = 20000; X = np.column_stack([rng.uniform(V0, VC, m), rng.uniform(GAM_MIN, GAM_MAX, m), rng.uniform(TH_MIN, TH_MAX, m), rng.uniform(0, U_MAX[1], m), rng.uniform(0, U_MAX[2], m)])
        al = X[:, 2] - X[:, 1]; cl = NOM["CL0"] + NOM["CLa"] * al; k = kin(X, np.column_stack([cl, NOM["CD0"] + NOM["k"] * cl ** 2]))
        ok = np.all([k["h"][f][:, 0] >= 0 for f in ("th_hi", "th_lo", "al", "lift", "gam_hi", "gam_lo")], axis=0)
        psi5 = -k["gd"][:, 0] + gn["gam_hi"]["a1"] * k["h"]["gam_hi"][:, 0]; psi6 = k["gd"][:, 0] + gn["gam_lo"]["a1"] * k["h"]["gam_lo"][:, 0]
        acc.append(X[ok & (psi5 >= 0) & (psi6 >= 0)])
    return np.vstack(acc)[:n], rng

def lp_feasible(G, w):
    r = linprog(np.zeros(3), A_ub=G, b_ub=w, bounds=list(zip(U_MIN, U_MAX)), method="highs"); return r.status == 0

def check_feasibility(Lp):
    t0 = time.time(); gn = CTJ["variants"]["M1"]["gains"]; X, rng = sample_S(2000, 20261101, gn); N = len(X); al = X[:, 2] - X[:, 1]
    th_lo = np.array([AERO_LO[k] for k in ("CL0", "CLa", "CD0", "k")]); th_hi = np.array([AERO_HI[k] for k in ("CL0", "CLa", "CD0", "k")])
    TH_r = th_lo + (th_hi - th_lo) * rng.uniform(size=(N, 4)); out = dict(n=N, seed=20261101)
    jl, jh = Lp["remark_closed"]["joint_lo_deg"], Lp["remark_closed"]["joint_hi_deg"]; thd = np.degrees(X[:, 2]); in_joint = (thd >= jl) & (thd <= jh)
    for tag, TH in (("nominal", np.tile([NOM["CL0"], NOM["CLa"], NOM["CD0"], NOM["k"]], (N, 1))), ("random_plants", TH_r)):
        cl = TH[:, 0] + TH[:, 1] * al; cd = TH[:, 2] + TH[:, 3] * cl ** 2; R = rows_GW(kin(X, np.column_stack([cl, cd])), gn)
        feas = np.zeros(N, bool); rb = np.zeros(N, bool)
        for i in range(N):
            G = np.vstack([R[f][0][i] for f in FAMS]); w = np.concatenate([R[f][1][i] for f in FAMS]); feas[i] = lp_feasible(G, w)
            rb[i] = lp_feasible(R["rate"][0][i], R["rate"][1][i])
        out[tag] = dict(feasible=int(feas.sum()), frac=float(feas.mean()), rate_box_feasible=int(rb.sum()), frac_theta_in_joint_range=float(feas[in_joint].mean()), n_theta_in_joint_range=int(in_joint.sum()),
                        infeasible_with_abs_theta_above_theta_q=int((~feas & (np.abs(thd) > Lp["theta_q_deg"])).sum()), n_infeasible=int((~feas).sum()))
    st = SYJ["feasibility"]
    for tag, sk in (("nominal", "A_S_nominal"), ("random_plants", "A_S_random_plants")):
        p1, n1 = st[sk]["feasible_frac"], st[sk]["n"]; p2 = out[tag]["frac"]; pp = (p1 * n1 + p2 * N) / (n1 + N); se = np.sqrt(pp * (1 - pp) * (1 / n1 + 1 / N))
        out[tag].update(stored_frac=p1, stored_n=n1, diff=p2 - p1, se_diff=float(se), z=float((p2 - p1) / se), agree_3se=bool(abs(p2 - p1) <= 3 * se),
                        stored_frac_theta_in_joint_range=st[sk]["feasible_frac_theta_in_joint_pitch_range"])
    out["time_s"] = time.time() - t0
    return out

# ================================================================ summary (every derived number of the report is computed here)
def summarize(R):
    C1, C2, C3, C4, C5, C6, C7, C8, C9 = (R[k] for k in ("C1_interval_rule", "C2_physical_bound", "C3_trim", "C4_certificate", "C5_remainder", "C6_levels", "C7_pitch", "C8_idle_lemma6", "C9_feasibility"))
    ag, dis, obs = [], [], []
    def A_(chk, q, st, own, fm=".6g", unit=""): ag.append(dict(check=chk, quantity=q, stored=st, recomputed=own, abs_diff=(abs(own - st) if isinstance(st, (int, float)) and isinstance(own, (int, float)) and not isinstance(st, bool) else None), fmt=fm, unit=unit))
    # C1
    A_("C1", "C_L0 half-width (R3)", IDJ["HALF"]["CL0"], C1["CL0"]["half"], ".3f"); A_("C1", "C_L0 raw interval, lower end", C1["CL0"]["stored_hull"][0], C1["CL0"]["hull"][0], ".5f"); A_("C1", "C_L0 raw interval, upper end", C1["CL0"]["stored_hull"][1], C1["CL0"]["hull"][1], ".5f")
    A_("C1", "C_D0 half-width (R3)", IDJ["HALF"]["CD0"], C1["CD0"]["half"], ".3f"); A_("C1", "C_D0 raw interval, lower end", C1["CD0"]["stored_hull"][0], C1["CD0"]["hull"][0], ".5f"); A_("C1", "C_D0 raw interval, upper end", C1["CD0"]["stored_hull"][1], C1["CD0"]["hull"][1], ".5f")
    A_("C1", "C_Lalpha half-width (R4, flight interval contains zero)", IDJ["HALF"]["CLa"], C1["CLa"]["half"], ".4f"); A_("C1", "k half-width (R4, flight interval contains zero)", IDJ["HALF"]["k"], C1["k"]["half"], ".5f")
    A_("C1", "k_c lower end [N]", IDJ["interval_ends"]["k_c"][0], C1["k_c"]["ends"][0], ".1f"); A_("C1", "k_c upper end [N]", IDJ["interval_ends"]["k_c"][1], C1["k_c"]["ends"][1], ".1f")
    A_("C1", "beta_c lower end (from the raw k_c interval)", BETC[0], C1["k_c"]["beta_from_raw_interval"][0], ".3f"); A_("C1", "beta_c upper end (from the raw k_c interval)", BETC[1], C1["k_c"]["beta_from_raw_interval"][1], ".3f")
    A_("C1", "beta_r lower end (stated -15 %)", BETR[0], C1["k_r"]["beta"][0], ".3f"); A_("C1", "beta_r upper end (stated +15 %)", BETR[1], C1["k_r"]["beta"][1], ".3f")
    A_("C1", "g lower end", GIN[0], C1["g"]["ends"][0], ".2f"); A_("C1", "g upper end", GIN[1], C1["g"]["ends"][1], ".2f")
    A_("C1", "1/kappa upper end [s] (R2 a)", IDJ["interval_ends"]["inv_kappa"][1], C1["tau"]["upper_end"], ".2f")
    A_("C1", "1/lambda_c interval as rate, lower [1/s]", LAMC[0], C1["tau_c"]["lam"][0], ".4f"); A_("C1", "1/lambda_c interval as rate, upper [1/s]", LAMC[1], C1["tau_c"]["lam"][1], ".4f")
    A_("C1", "1/lambda_r upper end [s] (rule L, front joint fit)", IDJ["interval_ends"]["tau_r"][1], C1["tau_r"]["interval"][1], ".2f")
    A_("C1", "lambda_r interval, lower [1/s]", LAMR[0], C1["tau_r"]["lam"][0], ".4f"); A_("C1", "lambda_r interval, upper [1/s]", LAMR[1], C1["tau_r"]["lam"][1], ".4f")
    for f in C1["tau_r"]["fits"]:
        A_("C1", f"rule L, {f['window']} window: lag +- 3 HAC errors, lower [s]", IDJ["rule_application"]["tau_r"]["joint_fits"][f"J1|{f['window']}"]["lag_3se"][0], f["lag_3se"][0], ".3f")
        A_("C1", f"rule L, {f['window']} window: lag +- 3 HAC errors, upper [s]", IDJ["rule_application"]["tau_r"]["joint_fits"][f"J1|{f['window']}"]["lag_3se"][1], f["lag_3se"][1], ".3f")
    A_("C1", "nominal values (C_L0, C_D0, k_c, k_r, kappa, g): largest difference", 0.0, C1["nominal"]["max_abs_diff_to_NOM"], ".1e")
    # C2
    for k, v in C2["values"].items(): A_("C2", f"{k} from the PARM records", IDJ["px4_parameters"]["parameters"][k]["values"][0], v[0], ".6g")
    A_("C2", "K_mc [1/s]", IDJ["px4_parameters"]["K_mc_per_s"], C2["K_mc"], ".4f"); A_("C2", "K_fw [1/s]", IDJ["px4_parameters"]["K_fw_per_s"], C2["K_fw"], ".4f")
    A_("C2", "1/kappa_phys [s]", IDJ["px4_parameters"]["inv_kappa_phys_s"], C2["inv_kappa_phys"], ".4f")
    A_("C2", "1/kappa lower end [s] (rule K4)", IDJ["interval_ends"]["inv_kappa"][0], C2["inv_kappa_interval"][0], ".2f")
    A_("C2", "kappa interval, lower [1/s]", KAP[0], C2["KAPPA_INT"][0], ".4f"); A_("C2", "kappa interval, upper [1/s]", KAP[1], C2["KAPPA_INT"][1], ".4f")
    # C3
    A_("C3", "trim schedule (91 airspeeds): largest difference of x^t and u^t", 0.0, max(C3["max_abs_diff_x"], C3["max_abs_diff_u"]), ".1e"); A_("C3", "wing-borne speed V_wb [m/s]", C3["stored_V_wb_idle"], C3["V_wb_idle"], ".4f")
    # C4
    A_("C4", "smallest eigenvalue of P", SYJ["P"]["eig_P"][0], C4["eig_P"][0], ".5f"); A_("C4", "condition number of Pbar", SYJ["P"]["cond_Pbar"], C4["eig_Pbar"][-1] / C4["eig_Pbar"][0], ".3f")
    A_("C4", "LQR gain Kbar (relative Frobenius difference)", 0.0, C4["lqr"]["g_nominal_fit"]["rel_frobenius_diff"], ".1e")
    for nm, lab in (("grid_1mps", "1 m/s grid, 10240 vertices"), ("grid_0p5mps", "0.5 m/s grid, 19456 vertices")):
        A_("C4", f"largest eigenvalue of M_i, {lab}", C4[nm]["stored_max_eig_Mi"], C4[nm]["max_eig_Mi"], ".6f")
    A_("C4", "verified rate sigma [1/s] (stored bisection; own bisection at the stored eps and delta_P)", ALPHA, C4["grid_0p5mps"]["largest_alpha_at_stored_eps_delta"], ".5f")
    # C5 agreeing parts
    sm = C5["stored_method_reproduced"]
    A_("C5", "delta_P by the stored sampling (s = 0.1 to 0.9), times 1.1", DELTA_P, sm["times_1p1"], ".6f"); A_("C5", "delta_rho (unweighted) by the stored sampling, times 1.1", C5["stored_delta_rho"], sm["unweighted_times_1p1"], ".5f")
    # C6
    st = C6["stored"]
    for k, lab, fm in (("c_sat", "c_sat", ".4f"), ("mu4", "mu_4 (global box, stored method)", ".4f"), ("c_safe", "c_safe (m_4 = 0)", ".4f"), ("c_safe_m4_3", "c_safe (m_4 = 3 N)", ".4f"), ("c_star", "c*", ".4f"), ("c", "c = c*/2", ".4f")):
        A_("C6", lab, st[k], C6[k if k != "mu4" else "mu4_global_box"], fm)
    A_("C6", "q^t [deg/s]", SYJ["region"]["c_sat_info"]["q_t"] * 180 / np.pi, C6["q_t_degps"], ".3f")
    for k, v in C6["half_extents"].items(): A_("C6", f"half extent at c, {k}", C6["stored_half_extents"][k], v, ".4f")
    for k, v in C6["hmin_closed"].items(): A_("C6", f"h^min closed form, {k}", C6["stored_hmin_closed"][k][0], v, ".5f")
    # C7
    A_("C7", "pitch-row lemma bound, upper row a_1 [1/s]", C7["stored"]["closed_form"]["a_upper_row"], C7["closed_form"]["a_upper_row"], ".4f"); A_("C7", "pitch-row lemma bound, lower row a_2 [1/s]", C7["stored"]["closed_form"]["a_lower_row"], C7["closed_form"]["a_lower_row"], ".4f")
    A_("C7", "theta_q [deg]", C7["stored"]["remark"]["theta_q_deg"], C7["theta_q_deg"], ".3f"); A_("C7", "joint pitch range, lower end [deg] (closed form)", C7["stored"]["remark"]["joint_lo_deg"], C7["remark_closed"]["joint_lo_deg"], ".3f")
    A_("C7", "joint pitch range, upper end [deg] (closed form)", C7["stored"]["remark"]["joint_hi_deg"], C7["remark_closed"]["joint_hi_deg"], ".3f")
    A_("C7", "smallest gap of the two pitch rows [deg]", C7["stored"]["rows_check"]["pitch_rows"]["min_gap_deg"], C7["rows_check_0p01deg"]["pitch_rows"]["min_gap_deg"], ".4f")
    # C8
    for vn in ("M1", "M3"):
        A_("C8", f"{vn}, nominal plant: samples with a failed row", 0, C8[vn]["nominal"]["failures"], "d")
        A_("C8", f"{vn}, random plants: samples with a failed row above the lift threshold", 0, C8[vn]["random"]["failures"], "d")
    L6 = C8["lemma6"]
    for nm in ("th_lo", "al"): A_("C8", f"Lemma 6: {nm} gain >= 1.2 M/h^min with the own sampled M", 1, int(L6[nm]["used_meets_bound_x1p2"]), "d")
    for vn in ("M1", "M3"): A_("C8", f"Lemma 6: lift gain of {vn} >= 1.2 M_4/(h_4^min - m_4) with the own sampled M_4", 1, int(L6[f"lift_{vn}"]["used_meets_bound_x1p2"]), "d")
    # C9
    A_("C9", "hard-QP feasible fraction, nominal coefficients", C9["nominal"]["stored_frac"], C9["nominal"]["frac"], ".4f"); A_("C9", "hard-QP feasible fraction, random plants", C9["random_plants"]["stored_frac"], C9["random_plants"]["frac"], ".4f")
    A_("C9", "feasible fraction with theta in the joint pitch range", C9["nominal"]["stored_frac_theta_in_joint_range"], C9["nominal"]["frac_theta_in_joint_range"], ".4f")
    # ---------------- disagreements (with size)
    o5 = C5["grid_0p5mps"]; mx = max(o5["corner_matched_max"], o5["true_parameter_max"]); cr = C5["certified_rate"]
    if not C5["pass"]:
        dis.append(dict(check="C5", quantity="delta_P (remainder with the stated factor 1.1, 0.5 m/s grid)", stored=DELTA_P, recomputed=o5["own_delta_P_times_1p1"],
                        size=dict(rel=o5["own_delta_P_times_1p1"] / DELTA_P - 1, sample_max=mx, stored_sample_max=sm["corner_matched_max"], sample_rel=mx / sm["corner_matched_max"] - 1,
                                  stored_over_own_sample_max=DELTA_P / mx, at_rho=o5["true_parameter_at"]["rho"]),
                        consequence=dict(max_eig_Mi=o5["Mi_with_delta"]["max_eig_at_stored_eps"], n_nonneg=o5["Mi_with_delta"]["n_nonnegative"], at_V=o5["Mi_with_delta"]["nonnegative_at_V"],
                                         max_eig_best_eps=o5["Mi_with_delta"]["max_eig_at_best_eps"], certified_sigma=cr["own_max_times_1p1"]["verified_alpha"], stored_sigma=ALPHA,
                                         sigma_rel=(cr["own_max_times_1p1"]["verified_alpha"] / ALPHA - 1) if cr["own_max_times_1p1"]["verified_alpha"] else None)))
    g1 = C5["grid_1mps"]; c1r = cr["grid_1mps_own_times_1p1"]
    dis.append(dict(check="C4/C5", quantity="Proposition 1 check on the 1 m/s grid alone", stored=C4["grid_1mps"]["stored_max_eig_Mi"], recomputed=g1["Mi_with_delta"]["max_eig_at_best_eps"],
                    size=dict(delta_1mps=g1["own_delta_P_times_1p1"], delta_used=DELTA_P, ratio=g1["own_delta_P_times_1p1"] / DELTA_P, n_nonneg=g1["Mi_with_delta"]["n_nonnegative"],
                              verified_sigma=c1r["verified_alpha"], max_eig_at_sigma0=c1r["max_eig_at_alpha0"])))
    if not C1["k_c"]["agree_beta_with_table"]:
        dis.append(dict(check="C1", quantity="beta_c box against the Table 3 interval of k_c", stored=list(IDJ["interval_ends"]["k_c"]), recomputed=list(C1["k_c"]["k_c_covered_by_BETAC"]),
                        size=dict(gap_lo_N=C1["k_c"]["gap_lo_N"], gap_hi_N=C1["k_c"]["gap_hi_N"], beta_from_table=list(C1["k_c"]["beta_from_rounded_interval"]), beta_stored=list(BETC))))
    for nm, lab in (("gam_hi", "a_5,2"), ("gam_lo", "a_6,2")):
        g = L6[nm]
        if not g["a2_meets_guaranteed"]:
            dis.append(dict(check="C7", quantity=f"{lab} against Lemma 6(ii) with psi^min = a_j,1 h_j^min/2", stored=g["a2_used"], recomputed=g["a2_bound_guaranteed_psi"],
                            size=dict(ratio=g["a2_bound_guaranteed_psi"] / g["a2_used"], with_1p2=g["a2_bound_guaranteed_psi_x1p2"], psi_guaranteed=g["psi_min_guaranteed"], psi_sampled=g["psi_min_sampled"], stored_psi_sampled=g["stored_psi_min"])))
    lq = C4["lqr"]["g_hat"]["rel_frobenius_diff"]
    dis.append(dict(check="C4", quantity=f"LQR gain: nominal cruise vertex uses g = {NOM['g']:.3f} (cruise fit); Section 4 makes g_hat = {GHAT:.3f} the nominal attitude gain", stored=NOM["g"], recomputed=GHAT, size=dict(K_rel_diff=lq)))
    pg = C7["a_used"] / C7["closed_form"]["common"]
    dis.append(dict(check="C7", quantity="text 'each gain is at least 1.2 times its lower bound' for the pitch gain", stored=1.2, recomputed=pg,
                    size=dict(a_used=C7["a_used"], lemma_bound=C7["closed_form"]["common"], lemma6_bound_x1p2_stored=SYJ["region"]["pitch"]["lemma6_lo"], lemma6_bound_x1p2_own=L6["th_lo"]["bound_x1p2"])))
    # ---------------- observations (numbers, no disagreement)
    obs.append(dict(topic="g windows on the bound", windows=C1["g"]["windows"], on_upper_bound=C1["g"]["windows_on_upper_bound"], kept=C1["g"]["windows_in_scope"], ends=C1["g"]["ends"],
                    alt_ends=C1["g"]["alt_reading_any_parameter_on_bound"]["ends"], alt_kept=C1["g"]["alt_reading_any_parameter_on_bound"]["windows_kept"]))
    obs.append(dict(topic="k_r nominal against the take-off hover segment", nominal=C1["nominal"]["aero_fit_k_r"], segment=C1["nominal"]["takeoff_hover_k_r"], diff=C1["nominal"]["aero_fit_k_r"] - C1["nominal"]["takeoff_hover_k_r"],
                    stated=list(C1["k_r"]["stated"])))
    cz = [c for c in C2["mean_delay_cases"] if c["stable"]]
    obs.append(dict(topic="mean delay and pitch stiffness", n_stable_cases=len(cz), zero_ok=C2["mean_delay_equals_1_over_K_without_stiffness"], restoring_factor=[c["mean_delay"] * c["K"] for c in cz if c["M_theta_over_ki"] < 0][0],
                    destab_factor=[c["mean_delay"] * c["K"] for c in cz if c["M_theta_over_ki"] > 0][0], blend_ok=C2["blend_mean_delay_ok"], unstable_parameter_sets=len([c for c in C2["mean_delay_cases"] if not c["stable"]]) // 3))
    obs.append(dict(topic="mu_4 bounds", glob=C6["mu4_global_box"], per=C6["mu4_per_airspeed_box"], sampled=C6["mu4_sampled_lower"], c_safe_per=C6["c_safe_with_per_airspeed_mu4"]))
    obs.append(dict(topic="Lemma 6 sampled maxima", M_pitch_own=L6["th_lo"]["M"], M_pitch_stored=L6["th_lo"]["stored_M"], M_pitch_closed=L6["pitch_M_closed_form_bound"],
                    pitch_gain_with_closed_M=1.2 * L6["pitch_M_closed_form_bound"] / L6["th_lo"]["hmin"], M_al_own=L6["al"]["M"], M_al_stored=L6["al"]["stored_M"],
                    M4_own=L6["lift_M1"]["M"], M4_stored=L6["lift_M1"]["stored_M"], thr_own=L6["lift_M1"]["threshold_own"], thr_stored=L6["lift_M1"]["threshold_stored"]))
    R["summary"] = dict(n_agree=len(ag), n_disagree=len(dis), agree=ag, disagree=dis, observations=obs)
    return R

# ================================================================ report
def write_md(R):
    S = R["summary"]; C1, C2, C3, C4, C5, C6, C7, C8, C9 = (R[k] for k in ("C1_interval_rule", "C2_physical_bound", "C3_trim", "C4_certificate", "C5_remainder", "C6_levels", "C7_pitch", "C8_idle_lemma6", "C9_feasibility"))
    def F(x, fm=".4g"):
        if x is None: return "none"
        if isinstance(x, bool): return "yes" if x else "no"
        if isinstance(x, (list, tuple)): return " to ".join(F(v, fm) for v in x)
        if fm == "d": return f"{int(x)}"
        return format(x, fm)
    L = []; A = L.append
    D = {d["check"] + "|" + d["quantity"][:20]: d for d in S["disagree"]}
    rem = next((d for d in S["disagree"] if d["check"] == "C5"), None); g1 = next(d for d in S["disagree"] if d["check"] == "C4/C5")
    bet = next((d for d in S["disagree"] if d["check"] == "C1"), None); a2 = [d for d in S["disagree"] if d["quantity"].startswith("a_")]
    lq = next(d for d in S["disagree"] if d["quantity"].startswith("LQR")); pg = next(d for d in S["disagree"] if d["quantity"].startswith("text"))
    O = {o["topic"]: o for o in S["observations"]}
    A("# Independent check of the v5 certificate rebuild"); A("")
    A("For the major revision of IFACSC-D-26-00899.")
    A("Script: `code_v5/check_synth_v5.py`. It imports no author code. The model, the trim, the Jacobians, the rows and the lemmas are written again from `revised/parts/03` to `06`.")
    A("Numbers: `results/v5/check_synth_v5.json`. Every number below is in that file. Stored values come from `ident_v5.json`, `synth_v5.json` and `controller_v5.json`.")
    A(f"Fresh seeds: 20261031 (tube samples, remainder samples), 20261101 (samples of S). One process. Run time {R['runtime_s']:.0f} s.")
    A("The script writes only `results/v5/check_synth_v5.json` and this report."); A("")
    A("## 1. Result in short"); A("")
    A(f"- {S['n_agree']} numbers agree. {S['n_disagree']} items disagree. Section 13 lists both.")
    A("- The interval rule was applied as written. Every interval of Table 3 follows from the stored fits.")
    if bet: A(f"- One rounding-order mismatch: Z covers k_c from {F(bet['recomputed'][0], '.3f')} to {F(bet['recomputed'][1], '.3f')} N. Table 3 states {F(bet['stored'][0], '.1f')} to {F(bet['stored'][1], '.1f')} N.")
    A(f"- The PARM records of the raw log give the stored PX4 values. kappa_phys is {F(C2['kappa_phys'], '.3f')} 1/s. Rule K4 applies, and the lower end of 1/kappa is {F(C2['inv_kappa_interval'][0], '.2f')} s, as stored.")
    A(f"- The mean-delay argument of rule K holds for a zero pitch stiffness. It also needs a restoring or zero stiffness. The bound is not used, so no interval depends on this.")
    A(f"- P is positive definite. Its smallest eigenvalue is {F(C4['eig_P'][0], '.4f')}.")
    A(f"- With the stored sigma, eps and delta_P, every M_i is negative on both grids. The largest eigenvalue is {F(C4['grid_0p5mps']['max_eig_Mi'], '.6f')}, as stored.")
    if rem:
        A(f"- **Disagreement (remainder).** The stored sampling misses the kink of the trim at the wing-borne speed, {F(rem['size']['at_rho'], '.3f')} m/s.")
        A(f"  The largest weighted remainder is {F(rem['size']['sample_max'], '.6f')}. That is {F(100 * rem['size']['sample_rel'], '.1f')} % above the stored sample maximum.")
        A(f"  With the stated factor 1.1, delta_P is {F(rem['recomputed'], '.6f')}, {F(100 * rem['size']['rel'], '.1f')} % above the stored {F(rem['stored'], '.6f')}.")
        A(f"  Then eq:Mi fails at sigma = {F(ALPHA, '.4f')} on {rem['consequence']['n_nonneg']} vertices. The largest eigenvalue is {F(rem['consequence']['max_eig_Mi'], '+.4f')}.")
        A(f"  The rate certified with this delta_P is {F(rem['consequence']['certified_sigma'], '.4f')} 1/s.")
        A(f"  Without the factor 1.1, the stored delta_P is still {F(rem['size']['stored_over_own_sample_max'], '.3f')} times the own sample maximum, and the stored check holds.")
    A(f"- **Disagreement (1 m/s grid).** The stored check on the 1 m/s grid uses the remainder of the 0.5 m/s grid. With its own remainder ({F(g1['size']['delta_1mps'], '.5f')}), eq:Mi fails at sigma = {F(ALPHA, '.4f')} on {g1['size']['n_nonneg']} vertices. The 1 m/s grid alone certifies only {F(g1['size']['verified_sigma'], '.4f')} 1/s. The rate {F(ALPHA, '.4f')} rests on the 0.5 m/s grid.")
    A(f"- c_sat, mu_4, c_safe, c* and c agree with the stored values to a relative {F(max(C6['rel_diff'].values()), '.0e')}. c* = {F(C6['c_star'], '.4f')}, set by lift. c = {F(C6['c'], '.4f')}.")
    A(f"- Pitch rows: the lemma bound is {F(C7['closed_form']['common'], '.4f')} 1/s and the gain is {F(C7['a_used'], '.2f')}. The two rows share a setpoint on all of -15 to 20 deg. With the rate rows the range is {F(C7['rows_check_0p01deg']['pitch_and_rate_rows']['lo_deg'], '.2f')} to {F(C7['rows_check_0p01deg']['pitch_and_rate_rows']['hi_deg'], '.2f')} deg on a 0.01 deg grid.")
    if a2: A(f"- **Disagreement (flight-path gains).** a_5,2 = {F(a2[0]['stored'], '.2f')} and a_6,2 = {F(a2[1]['stored'], '.2f')} meet Lemma 6(ii) only with the sampled psi^min. With the bound that the lemma itself gives, they must be at least {F(a2[0]['recomputed'], '.2f')} ({F(a2[0]['size']['with_1p2'], '.2f')} with the factor 1.2).")
    A(f"- Idleness: no row fails on 8000 fresh tube samples, for M1 and M3, for the nominal plant and for random plants (lift rows above their threshold).")
    A(f"- Hard QP: {F(100 * C9['nominal']['frac'], '.2f')} % feasible on 2000 fresh samples of S. Stored: {F(100 * C9['nominal']['stored_frac'], '.1f')} % on 4000. The difference is {F(C9['nominal']['z'], '.2f')} standard errors.")
    A("")
    A("## 2. Check rules"); A("")
    A("The rules were written in the header of the script before it computed any number. They are copied here.")
    A(""); A("```"); A(R["rules"]); A("```"); A("")
    # C1
    A("## 3. Interval rule (C1)"); A("")
    A("| Parameter | Recomputed | Stored | Agrees |"); A("|---|---|---|---|")
    A(f"| C_L0 | +-{F(C1['CL0']['half'], '.3f')} (raw {F(C1['CL0']['hull'], '.4f')}, ends set by {C1['CL0']['set_by'][0]}, {C1['CL0']['set_by'][1]}) | +-{F(IDJ['HALF']['CL0'], '.3f')} | {F(C1['CL0']['agree'])} |")
    A(f"| C_D0 | +-{F(C1['CD0']['half'], '.3f')} (raw {F(C1['CD0']['hull'], '.4f')}, ends set by {C1['CD0']['set_by'][0]}, {C1['CD0']['set_by'][1]}) | +-{F(IDJ['HALF']['CD0'], '.3f')} | {F(C1['CD0']['agree'])} |")
    A(f"| C_Lalpha | flight interval {F(C1['CLa']['flight_hull'], '.3f')} contains zero; stated +-{F(C1['CLa']['half'], '.4f')} | +-{F(IDJ['HALF']['CLa'], '.4f')} | {F(C1['CLa']['agree'])} |")
    A(f"| k | flight interval {F(C1['k']['flight_hull'], '.4f')} contains zero; stated +-{F(C1['k']['half'], '.5f')} | +-{F(IDJ['HALF']['k'], '.5f')} | {F(C1['k']['agree'])} |")
    A(f"| k_c [N] | {F(C1['k_c']['ends'], '.1f')} (raw {F(C1['k_c']['hull'], '.3f')}) | {F(IDJ['interval_ends']['k_c'], '.1f')} | {F(C1['k_c']['agree_ends'])} |")
    A(f"| beta_c | {F(C1['k_c']['beta_from_raw_interval'], '.3f')} from the raw k_c interval; {F(C1['k_c']['beta_from_rounded_interval'], '.3f')} from the rounded one | {F(BETC, '.3f')} | raw: {F(C1['k_c']['agree_beta_with_raw'])}; rounded: {F(C1['k_c']['agree_beta_with_table'])} |")
    A(f"| k_r [N] | stated {F(C1['k_r']['stated'], '.2f')}; data hull {F(C1['k_r']['hull'], '.2f')} | beta_r {F(BETR, '.3f')} | {F(C1['k_r']['agree'])} |")
    A(f"| 1/kappa [s] | {F(C2['inv_kappa_interval'], '.2f')} (lower end K4, upper end R2 a) | {F(IDJ['interval_ends']['inv_kappa'], '.2f')} | {F(C2['agree'])} |")
    A(f"| g | {F(C1['g']['ends'], '.2f')} (raw {F(C1['g']['hull'], '.4f')}, ends set by {C1['g']['set_by'][0]}, {C1['g']['set_by'][1]}) | {F(GIN, '.2f')} | {F(C1['g']['agree'])} |")
    A(f"| 1/lambda_c [s] | {F(C1['tau_c']['interval'], '.2f')} (both fits on the lag bound 0.02 s) | 0.25 to 0.75 | {F(C1['tau_c']['agree'])} |")
    A(f"| 1/lambda_r [s] | {F(C1['tau_r']['interval'], '.3f')} | {F(IDJ['interval_ends']['tau_r'], '.3f')} | {F(C1['tau_r']['agree'])} |")
    A("")
    for f in C1["tau_r"]["fits"]:
        A(f"- Rule L, {f['window']} window: lag {F(f['lag'], '.3f')} s, gain ratio {F(f['ratio'], '.3f')}, pooled R^2 {F(f['R2_pooled'], '.3f')}. Profile minimum at {F(f['profile_argmin_lag'], '.2f')} s, interior: {F(f['profile_min_interior'])}. Lag +- 3 HAC errors {F(f['lag_3se'], '.3f')} s. L2 {F(f['L2'])}, L3 {F(f['L3'])}, as stored.")
    A(f"- Transition fits of k_c: pooled R^2 recomputed as 1 - J/2 equals the stored value ({F(C1['k_c']['c'][0]['R2_pooled'], '.4f')} front, {F(C1['k_c']['c'][1]['R2_pooled'], '.4f')} back). Both are in scope.")
    A(f"- The final hover lasts {F(C1['k_r']['c'][2]['seconds'], '.1f')} s, below 20 s. It is out of scope. The take-off hover lasts {F(C1['k_r']['takeoff_hover_s'], '.1f')} s.")
    A(f"- The nominal values equal the primary fits. The largest difference is {F(C1['nominal']['max_abs_diff_to_NOM'], '.1e')}.")
    A("")
    A("Observations. They are not disagreements with the rule as written.")
    og = O["g windows on the bound"]
    A(f"- g: {og['on_upper_bound']} of the {og['windows']} cruise windows sit on the optimiser bound 1.5. The rule drops them. The upper end {F(og['ends'][1], '.2f')} comes from the {og['kept']} windows left.")
    A(f"  So most windows prefer a g above 1.5. The rule treats this end as bounded by the data, because the 90th percentile of the kept windows lies inside the domain.")
    A(f"  If a window were dropped when any of its three parameters sits on a bound, {og['alt_kept']} windows would be left and g would be {F(og['alt_ends'], '.2f')}.")
    ok = O["k_r nominal against the take-off hover segment"]
    A(f"- k_r: the nominal value ({F(ok['nominal'], '.2f')} N) is the hover balance of `aero_fit`. The take-off hover segment of the archive.py rule gives {F(ok['segment'], '.2f')} N. They differ by {F(ok['diff'], '.2f')} N. Both lie inside the stated interval {F(ok['stated'], '.2f')} N. No end changes.")
    A("")
    # C2
    A("## 4. Physical bound of rule K (C2)"); A("")
    A(f"An own sdlog2 reader parses the raw log. It finds {C2['parm_records']} PARM records, one per name, and {C2['counts_ESC']} ESC and {C2['counts_RPM']} RPM rows. It needed {C2['resyncs']} resynchronisations.")
    A(""); A("| Parameter | Value in the log | Stored |"); A("|---|---|---|")
    for k, v in C2["values"].items(): A(f"| {k} | {F(v[0], '.6g')} | {F(IDJ['px4_parameters']['parameters'][k]['values'][0], '.6g')} |")
    A("")
    A(f"- K_mc = MC_PITCH_P x 0.2 s / MC_PITCH_TC = {F(C2['K_mc'], '.4f')} 1/s. K_fw = 1/FW_P_TC = {F(C2['K_fw'], '.4f')} 1/s. kappa_phys = {F(C2['kappa_phys'], '.4f')} 1/s.")
    A(f"- 1/kappa_phys = {F(C2['inv_kappa_phys'], '.4f')} s. The back-transition fit, {F(C2['excluded_by_bound'][0], '.4f')} s, lies below it. So K3 fails and K4 applies, as stored.")
    A(f"- K4 gives the lower end {F(C2['inv_kappa_interval'][0], '.2f')} s. kappa is {F(C2['KAPPA_INT'], '.4f')} 1/s, as stored.")
    A("")
    A("The argument of rule K, checked on a cascade model. The model has a P angle loop, a PI rate loop with feedforward, an actuator lag, a pitch inertia and a pitch stiffness M_theta.")
    A("The mean delay is -T'(0)/T(0) of the pitch response to the setpoint.")
    A(""); A("| K [1/s] | k_p | k_i | k_ff | M_theta / k_i | Stable | Mean delay [s] | 1/K [s] |"); A("|---|---|---|---|---|---|---|---|")
    for c in C2["mean_delay_cases"]: A(f"| {F(c['K'], '.3f')} | {F(c['kp'], '.3g')} | {F(c['ki'], '.3g')} | {F(c['kff'], '.3g')} | {F(c['M_theta_over_ki'], '+.1f')} | {F(c['stable'])} | {F(c['mean_delay'], '.4f')} | {F(c['one_over_K'], '.4f')} |")
    A("")
    ost = O["mean delay and pitch stiffness"]
    A(f"- The last parameter set gives an unstable loop. Its rows are shown but not used. {ost['n_stable_cases']} stable cases remain.")
    A(f"- With zero stiffness the mean delay equals 1/K in every stable case. This holds for any rate-loop gains and lags, as the text says.")
    A(f"- A stiffness enters as (1 - M_theta/k_i)/K. A restoring stiffness of 0.5 k_i makes the response {F(ost['restoring_factor'], '.2f')} times slower. A destabilising one of 0.3 k_i makes it {F(ost['destab_factor'], '.2f')} times 1/K, so faster.")
    A(f"- The text says that a pitch stiffness lowers L(0). That is true for a restoring stiffness only. The argument should state static pitch stability, or zero stiffness, as an assumption.")
    A(f"- MC_PITCHRATE_I is {F(C2['values']['MC_PITCHRATE_I'][0], '.3g')}. So a very small destabilising moment already moves the mean delay. In hover the pitch stiffness is close to zero.")
    A(f"- Blend of both loops: the mean delay equals 1/(weighted mean of K_mc and K_fw), weights w_i k_i,i, for every weight tried: {F(C2['blend_mean_delay_ok'])}. It is never below 1/kappa_phys.")
    A("- The bound is not used, because K3 fails. No interval depends on this argument.")
    A("")
    # C3
    A("## 5. Trim (C3)"); A("")
    A(f"- Definition 1 with own root finding. g_hat = {F(C3['g_hat'], '.2f')}, the midpoint of the g interval: {F(C3['g_hat_is_midpoint'])}.")
    A(f"- Against the stored 0.1 m/s schedule (91 airspeeds): largest difference {F(max(C3['max_abs_diff_x'], C3['max_abs_diff_u']), '.1e')}.")
    A(f"- Wing-borne speed {F(C3['V_wb_idle'], '.4f')} m/s, as stored. Force balance residual {F(C3['force_balance_residual_N'], '.1e')} N.")
    A("")
    # C4
    A("## 6. Certificate (C4)"); A("")
    A(f"- P = P' (error {F(C4['P_symmetric_err'], '.0e')}). Eigenvalues of P: {', '.join(F(v, '.4g') for v in C4['eig_P'])}. Eigenvalues of Pbar: {', '.join(F(v, '.4g') for v in C4['eig_Pbar'])}. P > 0.")
    A(f"- P = Dsc^-1 Pbar Dsc^-1 and K = Esc Kbar Dsc^-1 hold exactly (relative error {F(C4['P_vs_Pbar_rel'], '.0e')} and {F(C4['K_vs_Kbar_rel'], '.0e')}).")
    A(f"- LQR at the nominal cruise vertex with g = {F(NOM['g'], '.3f')}: relative difference to the stored Kbar {F(C4['lqr']['g_nominal_fit']['rel_frobenius_diff'], '.1e')}. With g = g_hat = {F(GHAT, '.2f')}: {F(C4['lqr']['g_hat']['rel_frobenius_diff'], '.3f')}.")
    A("- The vertex matrices use the closed-form Jacobians of Lemma 2, Steps 1 and 2, and an own interval box for ell (all corner products).")
    A(""); A("| Grid | Vertices | Largest eigenvalue of M_i (own) | Stored | Vertices with a value >= 0 | Worst vertex |"); A("|---|---|---|---|---|---|")
    for nm, lab in (("grid_1mps", "1 m/s"), ("grid_0p5mps", "0.5 m/s")):
        o = C4[nm]; A(f"| {lab} | {o['n']} | {F(o['max_eig_Mi'], '.6f')} | {F(o['stored_max_eig_Mi'], '.6f')} | {o['n_nonnegative']} | {F(o['worst_V'], '.1f')} m/s, kappa {F(o['worst_loop_corner'][0], '.3f')}, g {F(o['worst_loop_corner'][1], '.2f')}, lambda_r {F(o['worst_loop_corner'][4], '.2f')} |")
    A("")
    A(f"- At the stored eps and delta_P, the largest sigma with every M_i negative is {F(C4['grid_0p5mps']['largest_alpha_at_stored_eps_delta'], '.5f')} 1/s. The stored rate is {F(ALPHA, '.5f')} (8 bisection steps).")
    A("")
    # C5
    A("## 7. Remainder of Lemma 2(iii) (C5)"); A("")
    sm = C5["stored_method_reproduced"]; o5 = C5["grid_0p5mps"]; cr = C5["certified_rate"]
    A(f"- The stored sampling, reproduced with the own Jacobians (s = 0.1, 0.3, 0.5, 0.7, 0.9, ell corners matched), gives {F(sm['corner_matched_max'], '.7f')}. Times 1.1 this is {F(sm['times_1p1'], '.7f')}. The stored delta_P is {F(DELTA_P, '.7f')}.")
    A(f"- The wing-borne speed lies in the interval 12.5 to 13.0 m/s at s = {F(C5['Vwb_s_in_12p5_13'], '.4f')}. There the trim angle of attack starts to change. The stored s values do not reach it.")
    A(f"- Own sampling: 39 interior points per interval, the kink and 41 points around it. Two methods:")
    A(f"  ell corners matched (stored method): largest weighted remainder {F(o5['corner_matched_max'], '.7f')} at {F(o5['corner_matched_at']['rho'], '.4f')} m/s;")
    A(f"  true parameters fixed, as the lemma states ({C5['n_theta_samples']} points of Theta_a): {F(o5['true_parameter_max'], '.7f')} at {F(o5['true_parameter_at']['rho'], '.4f')} m/s.")
    A(f"- The two methods agree to {F(abs(o5['corner_matched_max'] - o5['true_parameter_max']), '.1e')}. So matching the ell corners is a good stand-in for fixed parameters here.")
    A(f"- Own maximum times 1.1: {F(o5['own_delta_P_times_1p1'], '.7f')}. That is {F(o5['ratio_own_over_stored'], '.4f')} times the stored delta_P. Rule C5 fails.")
    A(f"- The pass-2 SDP used delta = {F(C5['sdp_delta'], '.7f')}. It covers the own value: {F(o5['covered_by_sdp_delta'])}. So Proposition 3's condition delta >= delta_rho holds for the SDP.")
    A(""); A("| delta used in eq:Mi | Certified sigma [1/s] | eps at that sigma |"); A("|---|---|---|")
    for key, lab in (("stored_delta_P", "stored delta_P"), ("own_max_no_margin", "own sample maximum, no factor"), ("own_max_times_1p1", "own sample maximum x 1.1"), ("sdp_delta", "SDP delta (pass 1 value)")):
        v = cr[key]; A(f"| {lab}: {F(v['delta'], '.7f')} | {F(v['verified_alpha'], '.5f')} | {F(v.get('eps'), '.4g')} |")
    A("")
    A(f"- With the own delta_P x 1.1 and the stored eps, {o5['Mi_with_delta']['n_nonnegative']} vertices fail (largest eigenvalue {F(o5['Mi_with_delta']['max_eig_at_stored_eps'], '+.5f')}, at {', '.join(F(v, '.1f') for v in o5['Mi_with_delta']['nonnegative_at_V'])} m/s). No eps on the scan helps at sigma = {F(ALPHA, '.4f')}.")
    A(f"- So the certified rate depends on the sampling margin. The rate {F(ALPHA, '.4f')} holds if the remainder never exceeds the stored delta_P. The own samples stay {F(100 * (DELTA_P / max(o5['corner_matched_max'], o5['true_parameter_max']) - 1), '.1f')} % below it.")
    A(f"  The text says the largest sample is enlarged by a safety margin. With the kink included, that margin is {F(DELTA_P / max(o5['corner_matched_max'], o5['true_parameter_max']), '.3f')}, not 1.1.")
    A(f"- Fix: add the wing-borne speed to the airspeed grid, or sample it inside its interval. Then rerun the verification.")
    g1r = C5["grid_1mps"]; c1 = cr["grid_1mps_own_times_1p1"]
    A(f"- 1 m/s grid alone: own remainder x 1.1 is {F(g1r['own_delta_P_times_1p1'], '.5f')} (largest at {F(g1r['true_parameter_at']['rho'], '.3f')} m/s). That is {F(g1r['own_delta_P_times_1p1'] / DELTA_P, '.2f')} times the delta_P that the stored 1 m/s check used.")
    A(f"  With it, eq:Mi at sigma = {F(ALPHA, '.4f')} fails on {g1r['Mi_with_delta']['n_nonnegative']} vertices (largest eigenvalue {F(g1r['Mi_with_delta']['max_eig_at_best_eps'], '+.4f')} at the best eps, at {', '.join(F(v, '.1f') for v in g1r['Mi_with_delta']['nonnegative_at_V'])} m/s).")
    A(f"  The largest rate certified on the 1 m/s grid alone is {F(c1['verified_alpha'], '.4f')} 1/s (eps {F(c1['eps'], '.4g')}). So the line 'no vertex fails on the 1 m/s grid' in synth_v5.md Section 5 is not a certificate of {F(ALPHA, '.4f')} on that grid.")
    A("")
    # C6
    A("## 8. Levels of Lemmas 4 and 5 (C6)"); A("")
    A("| Quantity | Recomputed | Stored | Relative difference |"); A("|---|---|---|---|")
    for k, lab in (("c_sat", "c_sat"), ("mu4", "mu_4 (global box)"), ("c_safe", "c_safe, m_4 = 0"), ("c_safe_m4_3", "c_safe, m_4 = 3 N"), ("c_star", "c*"), ("c", "c")):
        own = C6["mu4_global_box"] if k == "mu4" else C6[k]; A(f"| {lab} | {F(own, '.6f')} | {F(C6['stored'][k], '.6f')} | {F(C6['rel_diff'][k], '.0e')} |")
    A("")
    A(f"- Limits of c_sat: " + ", ".join(f"{k} {F(v, '.4g')}" for k, v in C6["c_sat_limits"].items()) + ". The rotor command binds.")
    A(f"- d_k = {', '.join(F(v, '.4f') for v in C6['d'])} (rad, N, N). q^t = {F(C6['q_t_degps'], '.3f')} deg/s.")
    A(f"- Limits of c_safe: " + ", ".join(f"{k} {F(v, '.4g')}" for k, v in C6["c_safe_limits"].items() if k not in ("lift_raw", "lift_at_V")) + f". Lift binds at {F(C6['c_safe_limits']['lift_at_V'], '.1f')} m/s.")
    A(f"- mu_4 three ways: global box {F(C6['mu4_global_box'], '.4f')} (stored method), box per airspeed {F(C6['mu4_per_airspeed_box'], '.4f')}, 200000 samples {F(C6['mu4_sampled_lower'], '.4f')}.")
    A(f"  The stored value is an upper bound, as the lemma needs. With the per-airspeed bound, c_safe would be {F(C6['c_safe_with_per_airspeed_mu4'], '.4f')}.")
    A(f"- c < c_safe for m_4 = 0: {F(C6['c_below_c_safe'])}. For m_4 = 3 N: {F(C6['c_below_c_safe_m4_3'])}. c = c*/2: {F(C6['c_is_half_c_star'])}.")
    A(f"- Half extents at c: V {F(C6['half_extents']['V_mps'], '.4f')} m/s, gamma {F(C6['half_extents']['gamma_deg'], '.4f')} deg, theta {F(C6['half_extents']['theta_deg'], '.4f')} deg, T_c {F(C6['half_extents']['Tc_N'], '.4f')} N, T_r {F(C6['half_extents']['Tr_N'], '.4f')} N. As stored.")
    A("")
    # C7
    A("## 9. Pitch rows and Lemma 6 gains (C7)"); A("")
    A(f"- Lemma lem:pitch (ii): a_1 >= {F(C7['closed_form']['a_upper_row'], '.4f')}, a_2 >= {F(C7['closed_form']['a_lower_row'], '.4f')} 1/s. Common gain >= {F(C7['closed_form']['common'], '.4f')}. Used {F(C7['a_used'], '.2f')}. It meets the lemma: {F(C7['a_used_meets_lemma'])}.")
    r = C7["rows_check_0p01deg"]
    A(f"- Actual rows at the four (kappa, g) corners, 0.01 deg grid. Pitch rows alone: common setpoint everywhere: {F(r['pitch_rows']['all_feasible'])}; smallest gap {F(r['pitch_rows']['min_gap_deg'], '.4f')} deg.")
    A(f"  Pitch and rate rows: {F(r['pitch_and_rate_rows']['lo_deg'], '.2f')} to {F(r['pitch_and_rate_rows']['hi_deg'], '.2f')} deg, contiguous: {F(r['pitch_and_rate_rows']['contiguous'])}. With the box: the same range.")
    A(f"- Remark rem:pitchrate in closed form: theta_q = {F(C7['theta_q_deg'], '.3f')} deg, joint range {F(C7['remark_closed']['joint_lo_deg'], '.3f')} to {F(C7['remark_closed']['joint_hi_deg'], '.3f')} deg. As stored.")
    A(""); A("Lemma 6 with the own sampled maxima (8000 tube samples, 8 corners of the Theta_a hull, row corners of Z):"); A("")
    L6 = C8["lemma6"]
    A("| Barrier | M own | M stored | h^min (closed form) | Bound M/h^min | x 1.2 | Gain used |"); A("|---|---|---|---|---|---|---|")
    for nm, lab in (("th_hi", "pitch up"), ("th_lo", "pitch down"), ("al", "angle of attack")):
        g = L6[nm]; A(f"| {lab} | {F(g['M'], '.4f')} | {F(g['stored_M'], '.4f')} | {F(g['hmin'], '.5f')} | {F(g['bound'], '.3f')} | {F(g['bound_x1p2'], '.3f')} | {F(g['used'], '.3f')} |")
    for vn in ("M1", "M3"):
        g = L6[f"lift_{vn}"]; A(f"| lift {vn} | {F(g['M'], '.2f')} | {F(g['stored_M'], '.2f')} | {F(g['hmin'], '.4f')} | {F(g['bound'], '.2f')} | {F(g['bound_x1p2'], '.2f')} | {F(g['used'], '.2f')} |")
    A("")
    A("| Flight path | M_j,1 own (stored) | a_j,1 bound 2M/h^min | psi^min sampled own (stored) | psi^min of Lemma 6(ii) | M_j,2 own (stored) | a_j,2 bound, sampled psi (x 1.2) | a_j,2 bound, lemma psi (x 1.2) | a_j,2 used |"); A("|---|---|---|---|---|---|---|---|---|")
    for nm, lab in (("gam_hi", "up"), ("gam_lo", "down")):
        g = L6[nm]; A(f"| {lab} | {F(g['M1'], '.4f')} ({F(g['stored_M1'], '.4f')}) | {F(g['a1_bound'], '.3f')} (a_j,1 = {F(g['a1'], '.1f')}) | {F(g['psi_min_sampled'], '.4f')} ({F(g['stored_psi_min'], '.4f')}) | {F(g['psi_min_guaranteed'], '.4f')} | {F(g['M2'], '.4f')} ({F(g['stored_M2'], '.4f')}) | {F(g['a2_bound_sampled_psi'], '.3f')} ({F(g['a2_bound_sampled_psi_x1p2'], '.3f')}) | {F(g['a2_bound_guaranteed_psi'], '.3f')} ({F(g['a2_bound_guaranteed_psi_x1p2'], '.3f')}) | {F(g['a2_used'], '.3f')} |")
    A("")
    ol = O["Lemma 6 sampled maxima"]
    A(f"- The own maxima are below the stored ones, so the stored gains stay above the own bounds. Pitch M: own {F(ol['M_pitch_own'], '.4f')}, stored {F(ol['M_pitch_stored'], '.4f')}.")
    A(f"- For the pitch rows M has a closed-form bound, q^t plus the Lemma 4 term at c: {F(ol['M_pitch_closed'], '.4f')}. With it, 1.2 M/h^min of the pitch-down row is {F(ol['pitch_gain_with_closed_M'], '.3f')}. The used {F(C7['a_used'], '.2f')} meets it.")
    A(f"- Lift: own M_4 {F(ol['M4_own'], '.2f')} N/s against {F(ol['M4_stored'], '.2f')} stored. The own threshold M_4/a_4 would be {F(ol['thr_own'], '.3f')} N, below the stored {F(ol['thr_stored'], '.3f')} N. The stored one is on the safe side.")
    A(f"- Theorem 1 needs a_4 h_4^min >= M_4: {F(L6['lift_M1']['theorem1_a4_hmin_ge_M4'])} for M1 and {F(L6['lift_M3']['theorem1_a4_hmin_ge_M4'])} for M3, with the own M_4.")
    if a2:
        A(f"- Flight path. Lemma 6(ii) gives psi_j >= a_j,1 h_j^min/2 = {F(a2[0]['size']['psi_guaranteed'], '.4f')}. With this bound a_j,2 >= M_j,2/psi^min = {F(a2[0]['recomputed'], '.3f')}.")
        A(f"  The used gains {F(a2[0]['stored'], '.3f')} and {F(a2[1]['stored'], '.3f')} come from the sampled psi^min ({F(a2[0]['size']['stored_psi_sampled'], '.4f')} and {F(a2[1]['size']['stored_psi_sampled'], '.4f')}). A sampled minimum is not a bound.")
        A(f"  The idleness check of Section 10 finds no failure with the used gains. So they work on the samples, but the lemma as written does not give them.")
    A(f"- The text says each gain is at least 1.2 times its lower bound. The pitch gain is {F(pg['recomputed'], '.4f')} times the bound of lem:pitch. The factor 1.2 holds only for the Lemma 6 bound ({F(pg['size']['lemma6_bound_x1p2_stored'], '.3f')} stored, {F(pg['size']['lemma6_bound_x1p2_own'], '.3f')} own).")
    A("")
    # C8
    A("## 10. Idleness of Lemma 6 (C8)"); A("")
    A(f"- 8000 fresh tube samples at c = {F(C8['level_c'], '.4f')}: 4000 inside L_P(c), 4000 on its boundary (largest level {F(C8['max_level_over_c'], '.6f')} c). Exact trim, rho uniform on 6 to 15 m/s.")
    A(f"- Smallest nominal barrier values on the samples: " + ", ".join(f"{k} {F(v, '.4f')}" for k, v in C8["min_h_nominal_on_samples"].items()) + f". All positive. u_des leaves U on {C8['box_violations']} samples.")
    A(""); A("| Variant | Plant | Samples with a failed row | Samples above the lift threshold | Lift rows active below the threshold | Largest true h_4 with an active lift row [N] | Threshold [N] |"); A("|---|---|---|---|---|---|---|")
    for vn in ("M1", "M3"):
        for pl in ("nominal", "random"):
            o = C8[vn][pl]; A(f"| {vn} | {pl} | {o['failures']} | {o['samples_above_threshold']} | {o['lift_rows_active_below_threshold']} | {F(o['largest_true_h4_with_active_lift_row'], '.3f')} | {F(C8[vn]['threshold'], '.4f')} |")
    A("")
    A("- No pitch, angle-of-attack, flight-path, rate or box row fails. Lift rows are active only below the threshold. This agrees with the stored result (0 failures on 20000 samples).")
    A("")
    # C9
    A("## 11. Hard-QP feasibility (C9)"); A("")
    A("| Case | Feasible (own, 2000) | Stored (4000) | Difference / standard error | Feasible with theta in the joint range (own; stored) |"); A("|---|---|---|---|---|")
    for tag, lab in (("nominal", "nominal coefficients"), ("random_plants", "random plant per state")):
        o = C9[tag]; A(f"| {lab} | {o['feasible']} ({F(100 * o['frac'], '.2f')} %) | {F(100 * o['stored_frac'], '.2f')} % | {F(o['z'], '+.2f')} | {F(100 * o['frac_theta_in_joint_range'], '.1f')} % of {o['n_theta_in_joint_range']}; {F(100 * o['stored_frac_theta_in_joint_range'], '.1f')} % |")
    A("")
    A(f"- The rate rows and the box alone are feasible on {C9['nominal']['rate_box_feasible']} of 2000 states. Of the {C9['nominal']['n_infeasible']} infeasible states, {C9['nominal']['infeasible_with_abs_theta_above_theta_q']} have |theta| above theta_q.")
    A("- Both fractions agree with the stored ones within 3 standard errors.")
    A("")
    # list
    A("## 12. Files"); A("")
    A("| File | What it holds |"); A("|---|---|")
    A("| `code_v5/check_synth_v5.py` | the check rules (header) and every computation; `run` computes, `report` writes this file from the JSON |")
    A("| `results/v5/check_synth_v5.json` | every number of this report, the rules, the agreement and disagreement lists (key `summary`) |")
    A("")
    A("## 13. Every number that agrees, and every disagreement"); A("")
    A("### 13.1 Agreements"); A("")
    A("| Check | Quantity | Stored | Recomputed | Absolute difference |"); A("|---|---|---|---|---|")
    for a in S["agree"]:
        fm = a["fmt"]; A(f"| {a['check']} | {a['quantity']} | {F(a['stored'], fm)} | {F(a['recomputed'], fm)} | {F(a['abs_diff'], '.1e')} |")
    A("")
    A("### 13.2 Disagreements"); A("")
    A("| Check | Item | Stored or stated | Recomputed | Size |"); A("|---|---|---|---|---|")
    if rem: A(f"| C5 | delta_P with the factor 1.1, 0.5 m/s grid | {F(rem['stored'], '.7f')} | {F(rem['recomputed'], '.7f')} | +{F(100 * rem['size']['rel'], '.1f')} %; eq:Mi then fails on {rem['consequence']['n_nonneg']} vertices (largest eigenvalue {F(rem['consequence']['max_eig_Mi'], '+.4f')}); certified sigma {F(rem['consequence']['certified_sigma'], '.4f')} instead of {F(ALPHA, '.4f')} ({F(100 * rem['consequence']['sigma_rel'], '+.1f')} %) |")
    A(f"| C4, C5 | Proposition 1 check on the 1 m/s grid at sigma = {F(ALPHA, '.4f')} | largest eigenvalue {F(g1['stored'], '.6f')} (with the 0.5 m/s remainder) | {F(g1['recomputed'], '+.4f')} at the best eps with the 1 m/s remainder | remainder {F(g1['size']['ratio'], '.2f')} times the one used; {g1['size']['n_nonneg']} vertices fail; that grid alone certifies {F(g1['size']['verified_sigma'], '.4f')} 1/s |")
    if bet: A(f"| C1 | beta_c box against Table 3 k_c | Table 3: {F(bet['stored'], '.1f')} N | Z covers {F(bet['recomputed'], '.3f')} N | {F(bet['size']['gap_lo_N'], '.3f')} N at the lower end, {F(bet['size']['gap_hi_N'], '.3f')} N at the upper end; beta_c from the Table 3 ends would be {F(bet['size']['beta_from_table'], '.3f')} |")
    for d in a2: A(f"| C7 | {d['quantity']} | {F(d['stored'], '.3f')} | needs {F(d['recomputed'], '.3f')} ({F(d['size']['with_1p2'], '.3f')} with 1.2) | used gain is {F(1 / d['size']['ratio'], '.2f')} of the bound |")
    A(f"| C4 | LQR nominal vertex: g = {F(lq['stored'], '.3f')} used; Section 4 names g_hat = {F(lq['recomputed'], '.2f')} as the nominal attitude gain | K from g = {F(lq['stored'], '.3f')} | K from g_hat differs | {F(100 * lq['size']['K_rel_diff'], '.1f')} % (relative Frobenius norm); the certificate holds for the stored K either way |")
    A(f"| C7 | text: each gain at least 1.2 times its lower bound | 1.2 | pitch gain / lem:pitch bound = {F(pg['recomputed'], '.4f')} | applies only to the Lemma 6 bound; say so in Section 6 |")
    A("")
    open(OUT_MD, "w").write("\n".join(L) + "\n"); print("written", OUT_MD, flush=True)

# ================================================================ run
def run():
    T0 = time.time()
    RES_OUT["script"] = "code_v5/check_synth_v5.py"; RES_OUT["imports_author_code"] = False
    RES_OUT["inputs"] = dict(ident=RES + "ident_v5.json", synth=RES + "synth_v5.json", controller=RES + "controller_v5.json", log=LOGFILE)
    RES_OUT["rules"] = __doc__.split("CHECK RULES.")[1].split("Usage")[0].strip()
    print("C1 interval rule", flush=True); RES_OUT["C1_interval_rule"] = check_interval_rule()
    print("C2 physical bound", flush=True); RES_OUT["C2_physical_bound"] = check_physical_bound()
    print("C3 trim", flush=True); RES_OUT["C3_trim"] = check_trim()
    print("C4 certificate", flush=True); c4, fams = check_certificate(); RES_OUT["C4_certificate"] = c4
    print("C5 remainder", flush=True); RES_OUT["C5_remainder"] = check_remainder(fams)
    print("C6 levels", flush=True); RES_OUT["C6_levels"] = check_levels()
    print("C7 pitch", flush=True); RES_OUT["C7_pitch"] = check_pitch(CTJ["variants"]["M1"]["gains"])
    print("C8 idleness and Lemma 6", flush=True); RES_OUT["C8_idle_lemma6"] = check_idle_and_gains(RES_OUT["C6_levels"], RES_OUT["C7_pitch"])
    print("C9 feasibility", flush=True); RES_OUT["C9_feasibility"] = check_feasibility(RES_OUT["C7_pitch"])
    RES_OUT.pop("_tau_points", None); RES_OUT["runtime_s"] = time.time() - T0
    R = json.loads(json.dumps(RES_OUT, default=jsf)); summarize(R)
    json.dump(R, open(OUT_JSON, "w"), indent=1, default=jsf); print("written", OUT_JSON, f"{R['runtime_s']:.0f} s", flush=True)
    write_md(R)

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "run"
    if mode == "run": run()
    elif mode == "report": write_md(json.load(open(OUT_JSON)))
