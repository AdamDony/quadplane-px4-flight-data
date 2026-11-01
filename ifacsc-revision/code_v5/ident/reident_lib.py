# code_v5 copy of code_v3_ident/reident.py, used as a library by ident_v5.py. Paths repointed: code -> code_v5/ident, model -> model_pub.
# Only its functions are imported. Its main() is not run. It writes nothing when imported.
"""Re-identification of the Table 3 model on the logged time stamps of sess006 (major revision of IFACSC-D-26-00899).

Same as Section 2.6 of the submitted paper
  model structure of code/model.py; estimators: wind (data.wind_fit), C_L0 (cruise lift balance), C_D0 and k_c (airspeed
  equation, OLS with k fixed, iterated with C_L0, HAC errors, ident3.py), k_r (hover balance), attitude loop (output-error
  fit of theta' = kappa (g theta_sp - theta) + c on consecutive windows, ident_att.py); C_Lalpha and k from the CFD anchor;
  the windows of the submitted code, placed on the log through the six rotor switches (as code/ident_check.py).
Changed
  every topic on the TIME stamps of the raw .px4log; no shift of any topic (no position shift, no setpoint shift);
  the logged pusher command (actuator group 1 thrust, 84 Hz) instead of the ATSP thrust setpoint and the fitted ramp.

INTERVAL RULE. Fixed before any number of this script was computed. Applied in the same way to every parameter.
 R1 Nominal value = the primary fit on the logged time base: the cruise segment for C_L0, C_D0, k_c, kappa and g; the
    take-off hover for k_r. Parameters without a primary fit keep their anchor (CFD for C_Lalpha and k, assumed lags).
 R2 Interval = the smallest interval that contains
    (a) nominal +- 3 standard errors (Newey-West HAC, Bartlett kernel, 50 samples, as in the paper; sandwich form for
        the nonlinear least-squares fits);
    (b) the 10th to 90th percentile of the same estimator on consecutive windows of the primary segment
        (20 s for C_L0, C_Lalpha and the cruise attitude loop; 30 s for C_D0, k_c and k; 10 s for the hover; 60 s for wind;
        a last partial window is kept as in the submitted code, except for the wind, where it would hold one or two
        airspeed samples: this exception was added after the first run);
    (c) every in-scope point estimate from the other segments of sess006 on the logged time base:
        attitude loop: front-transition multicopter part, front-transition fixed-wing part, back-transition multicopter
        part (the three single-phase segments of ident_att.py; the pooled fit of two phases is reported, not used);
        thrust gains k_c, k_r and actuator lags 1/lambda_c, 1/lambda_r: one-parameter output-error fit of the
        Section 2.6.4 integration on each of the two validation windows (front, back), the other parameters at the new
        nominal, cost = sum over V and gamma of the mean squared error divided by the variance of the measured signal;
        k_r: hover balance on the final hover (hover rule of archive.py, after the back transition).
        The aerodynamic coefficients are not fitted on the transitions. The transitions stay their validation data.
    An estimate of a parameter (window or segment) is in scope only if it lies strictly inside the admissible domain of
    that parameter: the optimiser bounds (1/kappa 0.05 to 10 s, g 0.1 to 1.5, c -1 to 1 rad/s, gain ratio 0.3 to 3.0,
    lag 0.02 to 2.0 s; within 0.1 % of a bound counts as on it) or the physical sign (C_L0, C_Lalpha, C_D0, k, k_c,
    k_r > 0). An output-error segment fit also needs R^2 > 0. Estimates out of scope are counted and reported.
    Completion of R2, added after the first run (term (a) gave a negative lower end for 1/kappa, which no rule can use):
    an interval end outside the admissible domain is set to the domain bound. No other interval reached its domain.
 R3 Aerodynamic entries are symmetric about the nominal (model.HALF): half-width = the larger one-sided extent of R2.
 R4 Stated intervals (C_Lalpha and k +-25 %, k_r +-15 %, the assumed lags) are kept, and widened where R2 is wider.
    An anchor (CFD value, assumed lag) is replaced only if R2 is defined from flight data and excludes it.
 R5 Gain errors beta = k_true / k_nominal: BETA interval = interval of k / nominal k. kappa = 1 / time constant.
 R6 Interval ends are rounded outward: C_L0, C_D0, k 0.001; C_Lalpha 0.01; k_c, k_r 0.1 N; time constants and g 0.01;
    beta 0.001.
Why: the HAC error measures noise only and was too small by a factor of 4.5 for k_c, so the window percentiles add the
drift of the estimate across the flight, and 3 sigma keeps a statistical margin where the windows agree. Covering every
in-scope estimate of the other flight phases makes the boxes hold in the phases where the certificate is used, which is
what Assumption 1 states.

Checks after the rule: trim at the new nominal (Assumption 2), validation on sess006 (Section 2.6.4 protocol), the
15-flight archive (archive.md Section 9 cruise C_L0 and C_D0, Section 8 validation RMSE), power bound on k_c.
Output: results/v3/ident_v3.json. Reads code/ and results/ only. At most 4 processes. Nothing else is written.
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys
sys.dont_write_bytecode = True
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
import json, time, itertools, numpy as np, pandas as pd
CODE = IFAC + "code_v5/ident/"
sys.path.insert(0, CODE)
from scipy.optimize import least_squares, minimize_scalar
from scipy.signal import savgol_filter
from scipy.integrate import solve_ivp
import data as Dm
import px4log
import archive as A
RES = IFAC + "results/"   # read only
OUTF = RES + "v5/reident_lib_main_unused.json"   # main() of this copy is not run
LOGF = ARCH + "/sess006/log001.px4log"
G, RHO, M = 9.81, 1.225, 8.0; S = 2.0 * 0.292; AR = 4.0 / S
NPROC = 4
a_panel, e_cfd, AR_panel = 2.64, 0.77, 3.48
A0 = a_panel / (1 - a_panel / (np.pi * e_cfd * AR_panel)); CLA = A0 / (1 + A0 / (np.pi * e_cfd * AR)); K_IND = 1 / (np.pi * e_cfd * AR)
T0 = time.time()
def say(*a): print(f"[{time.time() - T0:6.1f} s]", *a, flush=True)

# ============================================================== admissible domains (R2) and rounding (R6)
DOM = dict(CL0=(0.0, np.inf), CLa=(0.0, np.inf), CD0=(0.0, np.inf), k=(0.0, np.inf), k_c=(0.0, np.inf), k_r=(0.0, np.inf),
           tau=(0.05, 10.0), g=(0.1, 1.5), c=(-1.0, 1.0), ratio=(0.3, 3.0), lag=(0.02, 2.0), wN=(-np.inf, np.inf), wE=(-np.inf, np.inf))
def inside(name, x):
    lo, hi = DOM[name]
    if not np.isfinite(x): return False
    tol = 1e-3 * (hi - lo) if np.isfinite(hi - lo) else 0.0
    return bool(lo + tol < x < hi - tol)
QR = dict(CL0=0.001, CD0=0.001, k=0.001, CLa=0.01, k_c=0.1, k_r=0.1, tau=0.01, g=0.01, beta=0.001, lag=0.01, wN=0.01, wE=0.01)
def fl(x, q): return float(round(np.floor(round(x / q, 6)) * q, 10))
def ce(x, q): return float(round(np.ceil(round(x / q, 6)) * q, 10))

# ============================================================== statistics
def hac_meat(Gs, L=50):
    Sg = Gs.T @ Gs
    for l in range(1, min(L, len(Gs) - 1) + 1):
        w = 1 - l / (L + 1); Gl = Gs[l:].T @ Gs[:-l]; Sg += w * (Gl + Gl.T)
    return Sg
def ols_hac(X, y, L=50):
    """OLS with Newey-West HAC covariance (ident3.py, L = 50 samples)"""
    XtX_inv = np.linalg.inv(X.T @ X); b = XtX_inv @ X.T @ y; e = y - X @ b
    return b, XtX_inv @ hac_meat(X * e[:, None], L) @ XtX_inv, e, 1 - e.var() / y.var()
def nls_hac(J, r, L=50):
    """sandwich covariance of a nonlinear least-squares estimate: (J'J)^-1 HAC(J_i r_i) (J'J)^-1"""
    Bi = np.linalg.pinv(J.T @ J); return Bi @ hac_meat(J * r[:, None], L) @ Bi

def rule(name, est, se, windows, others, dom, stated=None):
    """R2: hull of (a) est +- 3 se, (b) P10..P90 of in-scope windows, (c) in-scope other estimates; plus R4 stated interval"""
    w_in = [float(w) for w in windows if inside(dom, w)]
    a = [est - 3 * se, est + 3 * se] if (se is not None and np.isfinite(se)) else None
    b = [float(np.percentile(w_in, 10)), float(np.percentile(w_in, 90))] if len(w_in) >= 2 else None
    c_in = [o for o in others if o["in_scope"]]
    parts = ([a] if a else []) + ([b] if b else []) + [[o["value"], o["value"]] for o in c_in]
    lo = min(p[0] for p in parts); hi = max(p[1] for p in parts)
    if stated is not None: lo, hi = min(lo, stated[0]), max(hi, stated[1])
    before = [float(lo), float(hi)]; dlo, dhi = DOM[dom]; clipped = dict(lo=bool(lo < dlo), hi=bool(hi > dhi)); lo, hi = max(lo, dlo), min(hi, dhi)
    drv = dict(lo="a" if a and lo == a[0] else ("b" if b and lo == b[0] else ("stated" if stated is not None and lo == stated[0] else "c")),
               hi="a" if a and hi == a[1] else ("b" if b and hi == b[1] else ("stated" if stated is not None and hi == stated[1] else "c")))
    for side, v in (("lo", lo), ("hi", hi)):
        if drv[side] == "c": drv[side] = "c: " + ", ".join(o["label"] for o in c_in if o["value"] == v)
        if clipped[side]: drv[side] = "domain bound (term " + ("a" if a and before[0 if side == "lo" else 1] == a[0 if side == "lo" else 1] else "?") + " outside the domain)"
    return dict(parameter=name, nominal=float(est), se_hac=None if se is None else float(se), a_3se=a, windows_all=[float(w) for w in windows],
                windows_in_scope=w_in, n_windows=len(windows), n_windows_excluded=len(windows) - len(w_in), b_p10_p90=b,
                c_estimates=others, stated=stated, interval_before_domain_clip=before, clipped_to_domain=clipped, interval_raw=[float(lo), float(hi)], set_by=drv,
                window_std=float(np.std(w_in)) if len(w_in) >= 2 else None)

# ============================================================== loaders (as code/ident_check.py)
TOPICS = ["ATT", "ATSP", "ARSP", "LPOS", "OUT0", "OUT1", "ATC1", "AIRS", "BATT", "VTOL"]
def log_tops():
    L = px4log.read(LOGF, set(TOPICS)); tops = {}
    for k in TOPICS:
        d = L[k]; t = np.asarray(d["t"], float); ok = np.isfinite(t)
        df = pd.DataFrame({f"{k}_{c}": np.asarray(v, float)[ok] for c, v in d.items() if c != "t" and not isinstance(v, list)}); df["t"] = t[ok]
        assert np.all(np.diff(df.t.values) > 0), k
        tops[k] = df
    return tops
def rotor_switches(out):
    on = out[[f"OUT0_Out{i}" for i in range(4)]].values.max(1) > 1200; seg = np.diff(on.astype(int)); t = out.t.values
    return t[1:][seg != 0], seg[seg != 0]
def make_map(xa, ya):
    xa, ya = np.asarray(xa, float), np.asarray(ya, float)
    def f(t):
        t = np.asarray(t, float); y = np.interp(t, xa, ya)
        y = np.where(t < xa[0], t + (ya[0] - xa[0]), y); y = np.where(t > xa[-1], t + (ya[-1] - xa[-1]), y)
        return float(y) if y.ndim == 0 else y
    return f

# ============================================================== B. wind
def wind_block(tops, m):
    t0, t1 = m(1165), m(1405); lp, ai = tops["LPOS"], tops["AIRS"]
    def fit(a, b):
        mm = (ai.t > a) & (ai.t < b) & (ai.AIRS_IndSpeed > 6); ta = ai.t.values[mm]; va = ai.AIRS_TrueSpeed.values[mm]
        vn, ve, vd = (Dm.interp(lp, f"LPOS_V{c}", ta) for c in "XYZ")
        r = least_squares(lambda p: np.sqrt((vn - p[0]) ** 2 + (ve - p[1]) ** 2 + vd ** 2) - va, [0.0, 0.0])
        return r, vn, ve, vd, va
    r, vn, ve, vd, va = fit(t0, t1); C = nls_hac(r.jac, r.fun); se = np.sqrt(np.diag(C))
    ref = Dm.wind_fit(tops, t0, t1)
    wins = [fit(a, a + 60.0)[0].x for a in np.arange(t0, t1 - 60.0 + 1e-9, 60.0)]          # full 60 s windows only
    out = dict(wN=float(r.x[0]), wE=float(r.x[1]), magnitude=float(np.hypot(*r.x)), rms=float(np.sqrt(np.mean(r.fun ** 2))),
               rms_no_wind=float(np.sqrt(np.mean((np.sqrt(vn ** 2 + ve ** 2 + vd ** 2) - va) ** 2))), n=int(len(va)), window=[float(t0), float(t1)],
               se_hac=se.tolist(), windows_60s=[w.tolist() for w in wins], same_as_data_wind_fit=bool(np.allclose(ref[0], r.x, atol=1e-6)))
    out["rule"] = {k: rule(k, r.x[i], se[i], [w[i] for w in wins], [], k) for i, k in enumerate(("wN", "wE"))}
    return out

# ============================================================== C/D. cruise aerodynamics and pusher map, hover map
def aero_fit(tops, m, wind):
    tg = np.arange(m(1084.0), m(1438.0), 0.02); d = Dm.build(tg, tops, wind)
    u = np.clip(Dm.interp(tops["ATC1"], "ATC1_Thrust", tg), 0, 1)              # logged pusher command
    V = savgol_filter(d["V"], 25, 3); gam = savgol_filter(d["gam"], 25, 3); gdot = savgol_filter(d["gam"], 25, 3, deriv=1, delta=0.02)
    Vdot = savgol_filter(d["V"], 51, 3, deriv=1, delta=0.02); al = d["th"] - d["gam"]; qb = 0.5 * RHO * V ** 2
    mc = (tg > m(1170)) & (tg < m(1400)) & ~d["rotors_on"]; k_c = 25.0
    for it in range(4):
        CLreq = (M * V * gdot + M * G * np.cos(gam) - k_c * u * np.sin(al)) / (np.cos(d["phi"]) * qb * S)
        CL0 = np.mean(CLreq[mc] - CLA * al[mc]); CLm = CL0 + CLA * al
        X = np.column_stack([u[mc] * np.cos(al[mc]), -qb[mc] * S]); y = (M * Vdot + M * G * np.sin(gam) + qb * S * K_IND * CLm ** 2)[mc]
        b, C, e, r2 = ols_hac(X, y); k_c, CD0 = b
    c0 = CLreq - CLA * al
    _, Cm, _, _ = ols_hac(np.ones((mc.sum(), 1)), c0[mc]); se_CL0 = float(np.sqrt(Cm[0, 0]))
    w20 = [mc & (tg >= a) & (tg < a + 20) for a in np.arange(m(1170), m(1400), 20)]; w20 = [w for w in w20 if w.sum() > 0]
    w30 = [mc & (tg >= a) & (tg < a + 30) for a in np.arange(m(1170), m(1390), 30)]
    winsCL = [float(np.mean(c0[w])) for w in w20]
    ysD = M * Vdot + M * G * np.sin(gam) + qb * S * K_IND * CLm ** 2
    winsD = np.array([np.linalg.lstsq(np.column_stack([u[w] * np.cos(al[w]), -qb[w] * S]), ysD[w], rcond=None)[0] for w in w30])
    # data check of the CFD anchors: C_Lalpha from the lift balance, k from the three-term airspeed equation (ident.py form)
    bA, CA_, _, r2A = ols_hac(np.column_stack([np.ones(mc.sum()), al[mc]]), CLreq[mc])
    winsA = [float(np.linalg.lstsq(np.column_stack([np.ones(w.sum()), al[w]]), CLreq[w], rcond=None)[0][1]) for w in w20]
    Xk = lambda w: np.column_stack([u[w] * np.cos(al[w]), -qb[w] * S, -qb[w] * S * CLreq[w] ** 2]); yk = M * Vdot + M * G * np.sin(gam)
    bK, CK, _, r2K = ols_hac(Xk(mc), yk[mc]); winsK = [float(np.linalg.lstsq(Xk(w), yk[w], rcond=None)[0][2]) for w in w30]
    # hover map (take-off hover) and power
    mh = (tg > m(1100)) & (tg < m(1155)) & d["rotors_on"]; rot_h = float(d["rot"][mh].mean())
    _, Ch, _, _ = ols_hac(np.ones((mh.sum(), 1)), d["rot"][mh]); se_rot = float(np.sqrt(Ch[0, 0]))
    w10 = [mh & (tg >= a) & (tg < a + 10) for a in np.arange(m(1100), m(1155), 10)]; w10 = [w for w in w10 if w.sum() > 0]
    Pel = Dm.interp(tops["BATT"], "BATT_VFilt", tg) * Dm.interp(tops["BATT"], "BATT_CFilt", tg); P_cr = float(Pel[mc].mean()); P_hv = float(Pel[mh].mean())
    CLc = float(np.mean(CLreq[mc])); Vm = float(V[mc].mean()); um = float(u[mc].mean())
    return dict(CL0=float(CL0), se_CL0=se_CL0, winsCL0=winsCL, CD0=float(CD0), se_CD0=float(np.sqrt(C[1, 1])), k_c=float(k_c), se_k_c=float(np.sqrt(C[0, 0])),
                corr_kc_CD0=float(C[0, 1] / np.sqrt(C[0, 0] * C[1, 1])), r2D=float(r2), winsCD0=winsD[:, 1].tolist(), winsKc=winsD[:, 0].tolist(),
                corr_windows_kc_CD0=float(np.corrcoef(winsD[:, 0], winsD[:, 1])[0, 1]),
                CLa_flight=float(bA[1]), se_CLa_flight=float(np.sqrt(CA_[1, 1])), r2_CLa=float(r2A), winsCLa=winsA,
                k_flight=float(bK[2]), se_k_flight=float(np.sqrt(CK[2, 2])), r2_k=float(r2K), winsK=winsK, k_c_3term=float(bK[0]), CD0_3term=float(bK[1]),
                CLa_cfd=float(CLA), k_cfd=float(K_IND), a0_cfd=float(A0),
                CL_cruise_mean=CLc, alpha_cruise_mean_deg=float(np.degrees(al[mc].mean())), V_cruise_mean=Vm, pusher_cruise_mean=um,
                cruise_thrust_N=float(k_c * um), cruise_drag_N=float(qb[mc].mean() * S * (CD0 + K_IND * CLc ** 2)),
                implied_propulsive_efficiency=float(k_c * um * Vm / P_cr), P_cruise_W=P_cr, P_hover_W=P_hv,
                k_c_from_power={str(eta): float(eta * P_cr / Vm / um) for eta in (0.45, 0.55, 0.65)},
                hover_throttle=rot_h, se_hover_throttle=se_rot, k_r=float(M * G / rot_h), se_k_r=float(M * G / rot_h ** 2 * se_rot),
                winsKr=[float(M * G / d["rot"][w].mean()) for w in w10], n_cruise=int(mc.sum()), n_hover=int(mh.sum()),
                cruise_window=[float(m(1170)), float(m(1400))], hover_window=[float(m(1100)), float(m(1155))],
                n_windows=dict(CL0_20s=len(w20), D_30s=len(w30), hover_10s=len(w10)))

# ============================================================== attitude loop (ident_att.py, as code/ident_check.py att_fit)
def att_fit(th, thsp, dt, idx, win_s):
    th = th[idx]; thsp = thsp[idx]; n = int(win_s / dt); starts = list(range(0, len(th) - n + 1, n))
    def sim(p, s):
        tau, g, c = p; x = np.empty(n); x[0] = th[s]
        for i in range(1, n): x[i] = x[i - 1] + dt * ((g * thsp[s + i - 1] - x[i - 1]) / tau + c)
        return x
    lb = [0.05, 0.1, -1]; ub = [10, 1.5, 1]; p0 = [0.5, 0.8, 0.0]
    resid = lambda p: np.concatenate([sim(p, s) - th[s:s + n] for s in starts])
    sol = least_squares(resid, p0, bounds=(lb, ub)); r = sol.fun; th_all = np.concatenate([th[s:s + n] for s in starts]); r2 = 1 - r.var() / th_all.var()
    Cv = nls_hac(sol.jac, r); se = np.sqrt(np.diag(Cv))
    s2 = float(r @ r / (len(r) - 3)); se_cl = np.sqrt(np.diag(s2 * np.linalg.pinv(sol.jac.T @ sol.jac)))
    wins = np.array([least_squares(lambda p: sim(p, s) - th[s:s + n], sol.x, bounds=(lb, ub)).x for s in starts])
    kap, se_kap = 1.0 / sol.x[0], se[0] / sol.x[0] ** 2
    return dict(tau=float(sol.x[0]), g=float(sol.x[1]), c=float(sol.x[2]), se_tau=float(se[0]), se_g=float(se[1]), se_c=float(se[2]),
                se_classic=dict(tau=float(se_cl[0]), g=float(se_cl[1]), c=float(se_cl[2])), corr_hac=(Cv / np.outer(se, se)).tolist(),
                kappa=float(kap), se_kappa_hac=float(se_kap), wald_3se_kappa=[float(kap - 3 * se_kap), float(kap + 3 * se_kap)], r2=float(r2),
                rms_deg=float(np.degrees(r.std())), n=int(len(th)), n_windows=len(starts), win_s=win_s,
                tau_windows=wins[:, 0].tolist(), g_windows=wins[:, 1].tolist(), c_windows=wins[:, 2].tolist(), thsp_std_deg=float(np.degrees(np.std(thsp))))
ATT_SEG = dict(cruise_fw=((1170.0, 1400.0), 20.0, True), front_mc=((1152.0, 1161.7), 4.5, False), front_fw=((1161.7, 1180.0), 6.0, False),
               back_mc=((1406.9, 1425.0), 6.0, False), mc_all_pooled=([(1152.0, 1161.7), (1406.9, 1425.0)], 4.5, False))

# ============================================================== Section 2.6.4 integration (validate.py, logged pusher; as ident_check.py)
def model_f(t, x, u, P):
    V, gam, Tc, Tr = x; th, tauc, rot = u(t); al = th - gam; Vs = max(V, 1.0); qb = 0.5 * RHO * Vs ** 2; CL = P["CL0"] + P["CLa"] * al
    L = qb * S * CL; D = qb * S * (P["CD0"] + P["k"] * CL ** 2)
    return [(Tc * np.cos(al) - D - Tr * np.sin(al) - M * G * np.sin(gam)) / M, (L + Tc * np.sin(al) + Tr * np.cos(al) - M * G * np.cos(gam)) / (M * Vs),
            (P["k_c"] * tauc - Tc) / P["tau_c"], (P["k_r"] * rot - Tr) / P["tau_r"]]
def val_setup(tops, m, wind):
    tg = np.arange(m(1084.0), m(1438.0), 0.02); d = Dm.build(tg, tops, wind); th_s = savgol_filter(d["th"], 11, 3)
    pc = np.clip(Dm.interp(tops["ATC1"], "ATC1_Thrust", tg), 0, 1); b0 = m(1404.0)
    al_all = np.degrees(th_s - d["gam"]); tb_end = float(tg[(tg > b0) & (al_all > 10.0)][0])
    return dict(tg=tg, d=d, th_s=th_s, pc=pc, win=dict(front=(m(1157.0), m(1175.0)), back=(b0, tb_end)))
def val_run(VS, P, name):
    tg, d, th_s, pc = VS["tg"], VS["d"], VS["th_s"], VS["pc"]; t0, t1 = VS["win"][name]; mm = (tg >= t0) & (tg <= t1)
    u = lambda t: (np.interp(t, tg, th_s), float(np.interp(t, tg, pc)), np.interp(t, tg, d["rot"]))
    x0 = [d["V"][mm][0], d["gam"][mm][0], P["k_c"] * float(np.interp(t0, tg, pc)), P["k_r"] * d["rot"][mm][0]]
    sol = solve_ivp(model_f, (t0, t1), x0, t_eval=tg[mm], args=(u, P), max_step=0.02)
    ok = bool(sol.success and len(sol.t) == mm.sum()); n = len(sol.t)
    eV = sol.y[0] - d["V"][mm][:n]; eg = sol.y[1] - d["gam"][mm][:n]
    return dict(V_rmse=float(np.sqrt(np.mean(eV ** 2))), gamma_rmse_deg=float(np.degrees(np.sqrt(np.mean(eg ** 2)))), V_range=float(np.ptp(d["V"][mm])),
                gamma_range_deg=float(np.degrees(np.ptp(d["gam"][mm]))), completed=ok, window=[float(t0), float(t1)],
                J=float(np.mean(eV ** 2) / np.var(d["V"][mm]) + np.mean(eg ** 2) / np.var(d["gam"][mm])) if ok else 1e6,
                J_V=float(np.mean(eV ** 2)) if ok else 1e6)
def fit1(VS, P, name, key, mode, cost="J"):
    """one-parameter output-error fit on a validation window: coarse grid, then bounded Brent around the best grid point"""
    if mode == "ratio": grid = np.round(np.arange(0.30, 3.0001, 0.05), 2); dom = "ratio"; setp = lambda s: dict(P, **{key: P[key] * s})
    else: grid = np.round(np.arange(0.02, 2.0001, 0.04), 2); dom = "lag"; setp = lambda s: dict(P, **{key: s})
    Jg = np.array([val_run(VS, setp(s), name)[cost] for s in grid]); k = int(np.argmin(Jg))
    if 0 < k < len(grid) - 1:
        r = minimize_scalar(lambda s: val_run(VS, setp(s), name)[cost], bounds=(grid[k - 1], grid[k + 1]), method="bounded", options=dict(xatol=1e-3))
        best = float(r.x) if r.fun <= Jg[k] else float(grid[k])
    else: best = float(grid[k])
    res = val_run(VS, setp(best), name)
    return dict(parameter=key, window=name, mode=mode, cost=cost, best=best, value=float(P[key] * best) if mode == "ratio" else best,
                grid_end_hit=bool(k in (0, len(grid) - 1)), in_domain=inside(dom, best), V_rmse=res["V_rmse"], gamma_rmse_deg=res["gamma_rmse_deg"],
                J=res[cost], J_at_nominal=val_run(VS, P, name)[cost], grid=grid.tolist(), J_grid=Jg.tolist())

# ============================================================== archive worker (archive.md Sections 8 and 9), one session per process
def cruise_aero(d, mc, P, sig):
    """archive.cruise_aero (Section 9 method) with k_c, C_Lalpha, k from P and a choice of pusher signal"""
    tg = d["t"]; DT = A.DT; V = savgol_filter(d["V"], 25, 3); gam = savgol_filter(d["gam"], 25, 3); gdot = savgol_filter(d["gam"], 25, 3, deriv=1, delta=DT)
    Vdot = savgol_filter(d["V"], 51, 3, deriv=1, delta=DT); th, phi = d["th"], d["phi"]; u = d["tsp"] if sig == "tsp" else d["pusher"]
    al = th - gam; qb = 0.5 * RHO * V ** 2; kc, CLa, k = P["k_c"], P["CLa"], P["k"]
    CLreq = (M * V * gdot + M * G * np.cos(gam) - kc * u * np.sin(al)) / (np.cos(phi) * qb * S); c0 = CLreq - CLa * al
    CL0 = float(np.mean(c0[mc])); CLm = CL0 + CLa * al
    cd = (kc * u * np.cos(al) - M * Vdot - M * G * np.sin(gam)) / (qb * S) - k * CLm ** 2; CD0 = float(np.mean(cd[mc]))
    wcl, wcd = [], []
    for a0 in np.arange(tg[mc][0], tg[mc][-1], 20.0):
        mm = mc & (tg >= a0) & (tg < a0 + 20.0)
        if mm.sum() > 300: wcl.append(float(np.mean(c0[mm]))); wcd.append(float(np.mean(cd[mm])))
    return dict(CL0=CL0, CD0=CD0, CL0_win_std=float(np.std(wcl, ddof=1)) if len(wcl) > 1 else None, CD0_win_std=float(np.std(wcd, ddof=1)) if len(wcd) > 1 else None,
                n_win=len(wcl), cruise_s=float(mc.sum() * DT), V_cruise=float(V[mc].mean()), pusher_cruise=float(u[mc].mean()))
def archive_worker(args):
    sess, kr_B, Psets = args
    d = A.load(sess); cfg = A.CFG(sess); W, mc = A.wind_fit(d); A.states(d, W["w"]); d["th_s"] = savgol_filter(d["th"], 11, 3)
    tg = d["t"]; idx = lambda t: int(np.clip(np.searchsorted(tg, t), 0, len(tg) - 1))
    out = dict(session=sess, config=cfg, wind=W, aero={}, transitions=[])
    if mc.sum() > 500 and W["basis"].startswith("cruise"):
        for nm, P in Psets.items():
            for sig in ("pusher", "tsp"): out["aero"][f"{nm}|{sig}"] = cruise_aero(d, mc, P, sig)
    for kind, ta, tb in d["events"]:
        if kind not in ("front", "back"): continue
        i_a = idx(ta)
        if kind == "front":
            m_all = (tg >= ta - 2.0) & (tg <= tb + 10.0)
            if d["landed"][i_a] or d["V"][m_all].max() < 8.0: continue
            i0, i1 = idx(ta - 0.5), idx(tb + 13.0)
        else:
            if d["landed"][i_a] or d["V"][(tg >= ta - 2) & (tg <= ta + 0.5)].max() < 8.0: continue
            i0 = idx(ta - 3.0); later = (tg > ta) & (tg <= ta + 12.0) & (((d["al"] > np.radians(10)) & (d["V"] >= A.V_MIN_AERO)) | (d["V"] < A.V_MIN_AERO))
            i1 = idx(tg[later][0]) if later.any() else idx(ta + 12.0)
        rec = dict(kind=kind, t_start=float(ta), t_end=float(tb))
        if i1 - i0 > 50:
            for nm, P in Psets.items():
                kr = P["k_r"] if cfg == "A" else kr_B
                rec[nm] = A.simulate(d, i0, i1, kr, P)[0]
        out["transitions"].append(rec)
    return out

# ============================================================== main
def main():
    OUT = dict(script="code_v3_ident/reident.py", log=LOGF, rule=__doc__.split("INTERVAL RULE.")[1].split("Checks after the rule")[0].strip())
    I = json.load(open(CODE + "ident.json")); P_PUB = dict(I["params"]); IC = json.load(open(RES + "ident_check.json"))
    import model_pub as Mo
    tc, _ = Dm.load_all(); tl = log_tops(); say("CSV and log loaded")
    dt_att = tc["ATT"].t.values[1] - tc["ATT"].t.values[0]
    sw_c, sg_c = rotor_switches(tc["OUT0"]); sw_l, sg_l = rotor_switches(tl["OUT0"]); assert len(sw_c) == len(sw_l) == 6 and np.all(sg_c == sg_l)
    m = make_map(sw_c, sw_l); T_FW_L, T_BK_L = float(sw_l[3]), float(sw_l[4])
    OUT["time_base"] = dict(rotor_switches_log=sw_l.tolist(), rotor_switches_csv=sw_c.tolist(), t_cut_log=T_FW_L, t_rotors_on_log=T_BK_L, attitude_grid_step_s=float(dt_att),
                            window_map="windows of the submitted code (CSV seconds) placed on the log by the piecewise-linear map through the six rotor switches (code/ident_check.py)",
                            shifts="none: every topic on its logged TIME stamps")

    # ---------------------------------------------------------- wind
    WB = wind_block(tl, m); W = [WB["wN"], WB["wE"]]; OUT["wind"] = WB
    say("wind", round(W[0], 4), round(W[1], 4), "se", np.round(WB["se_hac"], 4), "rms", round(WB["rms"], 3))

    # ---------------------------------------------------------- aero, pusher, hover
    AE = aero_fit(tl, m, W); OUT["aero_fit"] = AE
    say("aero", {k: round(AE[k], 4) for k in ("CL0", "se_CL0", "CD0", "se_CD0", "k_c", "se_k_c", "r2D", "CLa_flight", "se_CLa_flight", "k_flight", "se_k_flight", "k_r", "se_k_r")})
    # wind sensitivity of the aerodynamic fit (reported; not part of the rule)
    wr = WB["rule"]; ws = []
    for wn, we in itertools.product(wr["wN"]["interval_raw"], wr["wE"]["interval_raw"]):
        a = aero_fit(tl, m, [wn, we]); ws.append(dict(wind=[wn, we], CL0=a["CL0"], CD0=a["CD0"], k_c=a["k_c"]))
    OUT["wind_sensitivity_of_aero"] = dict(corners=ws, CL0_range=[min(x["CL0"] for x in ws), max(x["CL0"] for x in ws)],
                                           CD0_range=[min(x["CD0"] for x in ws), max(x["CD0"] for x in ws)], k_c_range=[min(x["k_c"] for x in ws), max(x["k_c"] for x in ws)],
                                           note="aero fit repeated with the wind at the four corners of its rule interval; reported only")
    say("wind sensitivity", OUT["wind_sensitivity_of_aero"]["CL0_range"], OUT["wind_sensitivity_of_aero"]["CD0_range"], OUT["wind_sensitivity_of_aero"]["k_c_range"])

    # ---------------------------------------------------------- attitude loop
    att = tl["ATT"]; tu = np.arange(att.t.values[0], att.t.values[-1], dt_att)
    th_l = np.interp(tu, att.t.values, att.ATT_Pitch.values); sp_l = Dm.interp(tl["ATSP"], "ATSP_PitchSP", tu); rot0 = Dm.interp(tl["OUT0"], "OUT0_Out0", tu)
    ATT = {}
    for nm, (span, win, cruise) in ATT_SEG.items():
        spans = span if isinstance(span, list) else [span]; idx = np.zeros(len(tu), bool)
        for a, b in spans: idx |= (tu > m(a)) & (tu < m(b))
        if cruise: idx &= ~(rot0 > 1200)
        ATT[nm] = dict(att_fit(th_l, sp_l, dt_att, idx, win), window_log=[[float(m(a)), float(m(b))] for a, b in spans])
        say("attitude", nm, round(ATT[nm]["tau"], 3), round(ATT[nm]["g"], 3), round(ATT[nm]["c"], 4), "R2", round(ATT[nm]["r2"], 3), "se", round(ATT[nm]["se_tau"], 4), round(ATT[nm]["se_g"], 4))
    OUT["attitude_fit"] = ATT

    # ---------------------------------------------------------- reproduction of code/ident_check.py (logged time base)
    icl = IC["aero"]["log"]; ica = IC["attitude"]["log"]
    OUT["reproduces_ident_check"] = dict(
        wind=[W[0] - IC["wind"]["log"]["wN"], W[1] - IC["wind"]["log"]["wE"]], CL0=AE["CL0"] - icl["CL0"], CD0=AE["CD0"] - icl["CD0"], k_c=AE["k_c"] - icl["k_c"],
        k_r=AE["k_r"] - icl["k_r"], cruise_tau=ATT["cruise_fw"]["tau"] - ica["cruise_fw_c"]["tau"], cruise_g=ATT["cruise_fw"]["g"] - ica["cruise_fw_c"]["g"],
        back_tau=ATT["back_mc"]["tau"] - ica["back_mc_c"]["tau"], back_g=ATT["back_mc"]["g"] - ica["back_mc_c"]["g"], note="differences to results/ident_check.json")
    say("reproduction differences", {k: (np.round(v, 6).tolist() if isinstance(v, list) else round(v, 6)) for k, v in OUT["reproduces_ident_check"].items() if k != "note"})

    # ---------------------------------------------------------- final hover (k_r, segment estimate for rule c)
    d6 = A.load("sess006"); W6, _ = A.wind_fit(d6); A.states(d6, W6["w"])
    hov = d6["rw"] & (~d6["tr"]) & (~d6["landed"]) & (np.hypot(d6["vn"], d6["ve"]) < 1.0) & (-d6["z"] > 5) & d6["rotors_on"]
    h2 = hov & (d6["t"] > T_BK_L); h1 = hov & (d6["t"] < T_FW_L)
    OUT["hover_segments"] = dict(final_hover=dict(seconds=float(h2.sum() * A.DT), throttle=float(d6["rot"][h2].mean()) if h2.any() else None,
                                                  k_r=float(M * G / d6["rot"][h2].mean()) if h2.sum() > 0 else None),
                                 takeoff_hover_archive_rule=dict(seconds=float(h1.sum() * A.DT), throttle=float(d6["rot"][h1].mean()) if h1.any() else None,
                                                                 k_r=float(M * G / d6["rot"][h1].mean()) if h1.any() else None),
                                 rule="archive.hover_cal: multicopter mode, airborne, horizontal ground speed below 1 m/s, above 5 m, rotors on; split at the rotor switches",
                                 in_scope_min_seconds=5.0)
    say("hover segments", OUT["hover_segments"])

    # ---------------------------------------------------------- nominal (R1) before the transition fits
    NOM = dict(CL0=AE["CL0"], CLa=float(CLA), CD0=AE["CD0"], k=float(K_IND), k_c=AE["k_c"], k_r=AE["k_r"], tau_c=0.5, tau_r=0.15,
               kappa=1.0 / ATT["cruise_fw"]["tau"], g=ATT["cruise_fw"]["g"], c_th=0.0, beta_c=1.0, beta_r=1.0)
    # anchor check (R4): flight estimates of C_Lalpha and k
    rCLa = rule("C_Lalpha (flight check)", AE["CLa_flight"], AE["se_CLa_flight"], AE["winsCLa"], [], "CLa")
    rK = rule("k (flight check)", AE["k_flight"], AE["se_k_flight"], AE["winsK"], [], "k")
    for r_, anc in ((rCLa, CLA), (rK, K_IND)):
        lo, hi = r_["interval_before_domain_clip"]; r_["anchor"] = float(anc); r_["excludes_anchor"] = bool(not (lo <= anc <= hi)); r_["excludes_zero"] = bool(lo > 0 or hi < 0)
        r_["data_say_otherwise"] = bool(r_["excludes_anchor"] and r_["excludes_zero"])
    OUT["anchor_check"] = dict(CLa=rCLa, k=rK, note="R4: the CFD anchor is replaced only if the flight interval excludes it (and excludes zero, so that the flight estimate is defined)")
    for key, r_ in (("CLa", rCLa), ("k", rK)):
        if r_["data_say_otherwise"]: NOM[key] = r_["nominal"]
    say("anchor check C_Lalpha", np.round(rCLa["interval_raw"], 3), "excl anchor", rCLa["excludes_anchor"], "| k", np.round(rK["interval_raw"], 4), "excl anchor", rK["excludes_anchor"])

    # ---------------------------------------------------------- transition fits (rule c) at the new nominal
    VS = val_setup(tl, m, W); TF = {}
    for name in ("front", "back"):
        for key, mode in (("k_c", "ratio"), ("k_r", "ratio"), ("tau_c", "lag"), ("tau_r", "lag")):
            TF[f"{key}|{name}"] = fit1(VS, NOM, name, key, mode); r = TF[f"{key}|{name}"]
            say("transition fit", key, name, "best", round(r["best"], 3), "value", round(r["value"], 3), "end hit", r["grid_end_hit"], "J", round(r["J"], 4), "J nom", round(r["J_at_nominal"], 4))
        TF[f"k_c|{name}|V_only"] = fit1(VS, NOM, name, "k_c", "ratio", cost="J_V"); say("transition fit k_c V only", name, round(TF[f"k_c|{name}|V_only"]["value"], 3))
    # the ident_check diagnostic (published parameters, V only) for comparison
    TF["k_c|front|V_only|published_params"] = fit1(VS, P_PUB, "front", "k_c", "ratio", cost="J_V")
    OUT["transition_fits"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("grid",)} for k, v in TF.items()}
    OUT["transition_windows"] = VS["win"]

    # ---------------------------------------------------------- the rule, parameter by parameter
    def seg(label, value, ok, extra=None):
        return dict(label=label, value=float(value), in_scope=bool(ok), **(extra or {}))
    def tf_est(key, name):
        r = TF[f"{key}|{name}"]; dom = "ratio" if r["mode"] == "ratio" else "lag"
        return seg(f"{name} transition fit", r["value"], (not r["grid_end_hit"]) and inside(dom, r["best"]), dict(ratio_or_lag=r["best"], grid_end_hit=r["grid_end_hit"]))
    def att_est(nm, par):
        f = ATT[nm]; ok = all(inside(p, f[p]) for p in (par,)) and f["r2"] > 0
        return seg(nm, f[par], ok, dict(r2=f["r2"], tau=f["tau"], g=f["g"], c=f["c"], all_params_interior=bool(all(inside(p, f[p]) for p in ("tau", "g", "c")))))
    R = {}
    R["CL0"] = rule("C_L0", AE["CL0"], AE["se_CL0"], AE["winsCL0"], [], "CL0")
    R["CD0"] = rule("C_D0", AE["CD0"], AE["se_CD0"], AE["winsCD0"], [], "CD0")
    R["k_c"] = rule("k_c [N]", AE["k_c"], AE["se_k_c"], AE["winsKc"], [tf_est("k_c", "front"), tf_est("k_c", "back")], "k_c")
    hs = OUT["hover_segments"]["final_hover"]
    R["k_r"] = rule("k_r [N]", AE["k_r"], AE["se_k_r"], AE["winsKr"], [tf_est("k_r", "front"), tf_est("k_r", "back")] +
                    ([seg("final hover", hs["k_r"], hs["seconds"] >= 5.0, dict(seconds=hs["seconds"]))] if hs["k_r"] else []), "k_r",
                    stated=[0.85 * AE["k_r"], 1.15 * AE["k_r"]])
    oth = [att_est(nm, "tau") for nm in ("front_mc", "front_fw", "back_mc")]
    R["tau"] = rule("1/kappa [s]", ATT["cruise_fw"]["tau"], ATT["cruise_fw"]["se_tau"], ATT["cruise_fw"]["tau_windows"], oth, "tau")
    oth = [att_est(nm, "g") for nm in ("front_mc", "front_fw", "back_mc")]
    R["g"] = rule("g", ATT["cruise_fw"]["g"], ATT["cruise_fw"]["se_g"], ATT["cruise_fw"]["g_windows"], oth, "g")
    R["tau"]["pooled_fit_not_used"] = dict(tau=ATT["mc_all_pooled"]["tau"], g=ATT["mc_all_pooled"]["g"], r2=ATT["mc_all_pooled"]["r2"])
    R["tau_c"] = dict(parameter="1/lambda_c [s]", nominal=0.5, stated=[0.25, 0.75], c_estimates=[tf_est("tau_c", "front"), tf_est("tau_c", "back")])
    R["tau_r"] = dict(parameter="1/lambda_r [s]", nominal=0.15, stated=[0.075, 0.225], c_estimates=[tf_est("tau_r", "front"), tf_est("tau_r", "back")])
    for k in ("tau_c", "tau_r"):
        c_in = [o["value"] for o in R[k]["c_estimates"] if o["in_scope"]]
        R[k]["interval_raw"] = [min([R[k]["stated"][0]] + c_in), max([R[k]["stated"][1]] + c_in)]
        R[k]["log_supports_a_fit"] = bool(len(c_in) > 0)
    OUT["rule_application"] = R
    for k, r_ in R.items(): say("rule", k, "nominal", round(r_["nominal"], 4), "raw interval", np.round(r_["interval_raw"], 4).tolist(), "set by", r_.get("set_by"),
                                "windows excluded", r_.get("n_windows_excluded"), "/", r_.get("n_windows"))

    # ---------------------------------------------------------- R3, R5, R6: the boxes in model.py form
    HALF = {}
    for k in ("CL0", "CD0"):
        lo, hi = R[k]["interval_raw"]; HALF[k] = ce(max(NOM[k] - lo, hi - NOM[k]), QR[k])
    HALF["CLa"] = 0.25 * NOM["CLa"]; HALF["k"] = 0.25 * NOM["k"]
    kc_lo, kc_hi = fl(R["k_c"]["interval_raw"][0], QR["k_c"]), ce(R["k_c"]["interval_raw"][1], QR["k_c"])
    kr_lo, kr_hi = fl(R["k_r"]["interval_raw"][0], QR["k_r"]), ce(R["k_r"]["interval_raw"][1], QR["k_r"])
    BETAC_INT = (fl(R["k_c"]["interval_raw"][0] / NOM["k_c"], QR["beta"]), ce(R["k_c"]["interval_raw"][1] / NOM["k_c"], QR["beta"]))
    BETAR_INT = (fl(min(0.85, R["k_r"]["interval_raw"][0] / NOM["k_r"]), QR["beta"]), ce(max(1.15, R["k_r"]["interval_raw"][1] / NOM["k_r"]), QR["beta"]))
    tau_lo, tau_hi = fl(R["tau"]["interval_raw"][0], QR["tau"]), ce(R["tau"]["interval_raw"][1], QR["tau"])
    KAPPA_INT = (1.0 / tau_hi, 1.0 / tau_lo)
    GAIN_INT = (fl(R["g"]["interval_raw"][0], QR["g"]), ce(R["g"]["interval_raw"][1], QR["g"]))
    tc_lo, tc_hi = fl(R["tau_c"]["interval_raw"][0], 0.001), ce(R["tau_c"]["interval_raw"][1], 0.001)
    tr_lo, tr_hi = fl(R["tau_r"]["interval_raw"][0], 0.001), ce(R["tau_r"]["interval_raw"][1], 0.001)
    LAMC_INT = (1.0 / tc_hi, 1.0 / tc_lo); LAMR_INT = (1.0 / tr_hi, 1.0 / tr_lo)
    ACT_INT = dict(kappa=list(KAPPA_INT), g=list(GAIN_INT), tau_c=[1 / l for l in LAMC_INT], beta_c=list(BETAC_INT), tau_r=[1 / l for l in LAMR_INT], beta_r=list(BETAR_INT))
    assert set(NOM) == set(Mo.NOM) and set(HALF) == set(Mo.HALF)
    OUT.update(NOM=NOM, HALF=HALF, ACT_INT=ACT_INT, KAPPA_INT=list(KAPPA_INT), GAIN_INT=list(GAIN_INT), BETAC_INT=list(BETAC_INT), BETAR_INT=list(BETAR_INT),
               LAMC_INT=list(LAMC_INT), LAMR_INT=list(LAMR_INT),
               interval_ends=dict(k_c=[kc_lo, kc_hi], k_r=[kr_lo, kr_hi], inv_kappa=[tau_lo, tau_hi], tau_c=[tc_lo, tc_hi], tau_r=[tr_lo, tr_hi],
                                  Theta_a={k: [NOM[k] - HALF[k], NOM[k] + HALF[k]] for k in HALF}),
               key_note="NOM, HALF use the keys of code/model.py; ACT_INT the keys of code/synth.py (tau_c = 1 / lambda_c); KAPPA_INT, GAIN_INT, BETAC_INT, BETAR_INT, LAMC_INT, LAMR_INT as in model.py (same order)")
    pub = dict(Theta_a={k: [Mo.NOM[k] - Mo.HALF[k], Mo.NOM[k] + Mo.HALF[k]] for k in Mo.HALF}, KAPPA_INT=list(Mo.KAPPA_INT), GAIN_INT=list(Mo.GAIN_INT),
               BETAC_INT=list(Mo.BETAC_INT), BETAR_INT=list(Mo.BETAR_INT), LAMC_INT=list(Mo.LAMC_INT), LAMR_INT=list(Mo.LAMR_INT), NOM=dict(Mo.NOM), HALF=dict(Mo.HALF))
    OUT["published"] = pub
    OUT["published_table6_rows"] = dict(IC["lemma2_check"]["table6_rows"], copied_from="results/ident_check.json lemma2_check.table6_rows")
    say("NOM", {k: round(v, 4) for k, v in NOM.items()}); say("HALF", {k: round(v, 4) for k, v in HALF.items()})
    say("KAPPA", np.round(KAPPA_INT, 3), "GAIN", GAIN_INT, "BETAC", BETAC_INT, "BETAR", BETAR_INT, "LAMC", np.round(LAMC_INT, 3), "LAMR", np.round(LAMR_INT, 3))

    # ---------------------------------------------------------- coverage checks of the new boxes
    cov = {}
    th = OUT["interval_ends"]["Theta_a"]
    cov["C_L0 cruise"] = bool(th["CL0"][0] <= AE["CL0"] <= th["CL0"][1]); cov["C_D0 cruise"] = bool(th["CD0"][0] <= AE["CD0"] <= th["CD0"][1])
    for nm in ("cruise_fw", "front_mc", "front_fw", "back_mc", "mc_all_pooled"):
        f = ATT[nm]; cov[f"attitude {nm}"] = dict(tau=f["tau"], g=f["g"], in_Z=bool(tau_lo <= f["tau"] <= tau_hi and GAIN_INT[0] <= f["g"] <= GAIN_INT[1]))
    w_t = [w for w in ATT["cruise_fw"]["tau_windows"]]; w_g = ATT["cruise_fw"]["g_windows"]
    cov["cruise windows"] = [dict(tau=a, g=b, tau_inside=bool(tau_lo <= a <= tau_hi), g_inside=bool(GAIN_INT[0] <= b <= GAIN_INT[1]),
                                  tau_at_bound=not inside("tau", a), g_at_bound=not inside("g", b)) for a, b in zip(w_t, w_g)]
    cov["cruise windows inside Z (tau and g)"] = int(sum(tau_lo <= a <= tau_hi and GAIN_INT[0] <= b <= GAIN_INT[1] for a, b in zip(w_t, w_g)))
    cov["cruise windows inside Z among windows with no parameter at a bound"] = [int(sum(tau_lo <= a <= tau_hi and GAIN_INT[0] <= b <= GAIN_INT[1] and inside("tau", a) and inside("g", b) and inside("c", cc)
                                                                                      for a, b, cc in zip(w_t, w_g, ATT["cruise_fw"]["c_windows"]))),
                                                                                  int(sum(inside("tau", a) and inside("g", b) and inside("c", cc) for a, b, cc in zip(w_t, w_g, ATT["cruise_fw"]["c_windows"])))]
    cov["cruise windows total"] = len(w_t)
    cov["cruise window tau inside"] = int(sum(tau_lo <= a <= tau_hi for a in w_t)); cov["cruise window g inside"] = int(sum(GAIN_INT[0] <= b <= GAIN_INT[1] for b in w_g))
    kcw = AE["k_c_from_power"]; cov["k_c power range [eta 0.45, 0.65]"] = [kcw["0.45"], kcw["0.65"]]
    cov["k_c power range overlaps k_c interval"] = bool(kcw["0.45"] <= kc_hi and kcw["0.65"] >= kc_lo)
    cov["k_c nominal inside power range"] = bool(kcw["0.45"] <= NOM["k_c"] <= kcw["0.65"])
    cov["k_c interval part inside power range"] = [max(kc_lo, kcw["0.45"]), min(kc_hi, kcw["0.65"])]
    OUT["coverage"] = cov
    # trim at the new nominal (Assumption 2) and the pusher gain needed at the corner of beta_c
    trims = []
    for Vv in np.arange(6.0, 15.0001, 1.0):
        xt, ut = Mo.trim(Vv, NOM); trims.append(dict(V=float(Vv), alpha_deg=float(np.degrees(xt[2] - xt[1])), Tc=float(xt[3]), Tr=float(xt[4]), theta_sp_deg=float(np.degrees(ut[0])),
                                                     Tc_over_kc=float(xt[3] / NOM["k_c"]), Tr_over_kr=float(xt[4] / NOM["k_r"]), resid=float(np.abs(Mo.f(xt, ut, NOM)).max())))
    Vwb = float(Mo.wing_borne_speed(NOM))
    OUT["trim_new_nominal"] = dict(points=trims, V_wing_borne=Vwb, max_Tc_over_kc=max(t["Tc_over_kc"] for t in trims),
                                   beta_c_needed_for_trim_thrust_at_full_command=max(t["Tc_over_kc"] for t in trims),
                                   beta_c_lower_end_below_that=bool(BETAC_INT[0] < max(t["Tc_over_kc"] for t in trims)),
                                   inputs_inside_U=bool(all(0 < t["Tc_over_kc"] < 1 and 0 < t["Tr_over_kr"] < 1 and abs(t["theta_sp_deg"]) < 30 for t in trims)),
                                   published_V_wing_borne=float(Mo.wing_borne_speed(Mo.NOM)))
    say("trim new nominal", "V_wb", round(Vwb, 2), "max Tc/k_c", round(OUT["trim_new_nominal"]["max_Tc_over_kc"], 3), "inside U", OUT["trim_new_nominal"]["inputs_inside_U"])

    # ---------------------------------------------------------- alternative rules (reported only, not used)
    alt = {}
    for k, r_ in R.items():
        if "windows_in_scope" not in r_ or r_["window_std"] is None: continue
        nw = len(r_["windows_in_scope"]); sd = r_["window_std"]; est = r_["nominal"]
        alt[k] = dict(published_style_2sd_windows=[est - 2 * sd, est + 2 * sd], three_hac_only=r_["a_3se"],
                      batch_means_3se=[est - 3 * max(r_["se_hac"], sd / np.sqrt(nw)), est + 3 * max(r_["se_hac"], sd / np.sqrt(nw))], batch_means_se=sd / np.sqrt(nw))
    OUT["alternative_rules_not_used"] = alt
    # alternative attitude-loop sets Z (reported only; the rule result above is in the main keys)
    def zset(t_lo, t_hi, g_lo, g_hi):
        t_lo, t_hi, g_lo, g_hi = fl(t_lo, QR["tau"]), ce(t_hi, QR["tau"]), fl(g_lo, QR["g"]), ce(g_hi, QR["g"])
        KI = [1.0 / t_hi, 1.0 / t_lo]; GI = [g_lo, g_hi]
        return dict(inv_kappa=[t_lo, t_hi], KAPPA_INT=KI, GAIN_INT=GI, ACT_INT=dict(ACT_INT, kappa=KI, g=GI))
    def hull_bc(r_):
        parts = ([r_["b_p10_p90"]] if r_["b_p10_p90"] else []) + [[o["value"], o["value"]] for o in r_["c_estimates"] if o["in_scope"]]
        return min(p[0] for p in parts), max(p[1] for p in parts)
    tb_lo, tb_hi = hull_bc(R["tau"]); gb_lo, gb_hi = hull_bc(R["g"])
    fk = ATT["cruise_fw"]; kw = [1 / t for t in R["tau"]["windows_in_scope"]]; kc_ = [1 / o["value"] for o in R["tau"]["c_estimates"] if o["in_scope"]]
    k_lo = max(fk["wald_3se_kappa"][0], 1 / DOM["tau"][1]); k_hi = min(fk["wald_3se_kappa"][1], 1 / DOM["tau"][0])
    k_lo = min([k_lo, np.percentile(kw, 10)] + kc_); k_hi = max([k_hi, np.percentile(kw, 90)] + kc_)
    OUT["Z_alternatives_not_used"] = dict(
        without_3se_term_for_output_error_fits=dict(zset(tb_lo, tb_hi, gb_lo, gb_hi), note="R2 with terms (b) and (c) only for 1/kappa and g"),
        three_se_term_in_kappa=dict(zset(1 / k_hi, 1 / k_lo, R["g"]["interval_raw"][0], R["g"]["interval_raw"][1]),
                                    kappa_wald=fk["wald_3se_kappa"], note="R2 with term (a) taken in kappa = 1 / time constant (same HAC error, delta method), clipped to the domain"),
        published=dict(KAPPA_INT=list(Mo.KAPPA_INT), GAIN_INT=list(Mo.GAIN_INT)))
    say("Z alternatives", {k: (v.get("inv_kappa"), v.get("GAIN_INT")) for k, v in OUT["Z_alternatives_not_used"].items()})

    # ---------------------------------------------------------- validation on sess006 (Section 2.6.4, logged pusher)
    VAL = {}
    for lab, P in (("published", P_PUB), ("new_nominal", NOM)):
        VAL[lab] = {n: val_run(VS, P, n) for n in ("front", "back")}
        say("validation sess006", lab, {n: (round(v["V_rmse"], 3), round(v["gamma_rmse_deg"], 2)) for n, v in VAL[lab].items()})
    OUT["validation_sess006"] = VAL
    json.dump(OUT, open(OUTF, "w"), indent=1, default=float); say("written (before the archive)", OUTF)

    # ---------------------------------------------------------- archive (Sections 8 and 9), 4 processes
    raw = json.load(open(RES + "archive_raw.json")); arc = json.load(open(RES + "archive.json")); kr_B = raw["k_r_hover"]["B"]
    P_A = {k: A.NOM[k] for k in ("CL0", "CLa", "CD0", "k", "k_c", "k_r", "tau_c", "tau_r")}
    Psets = dict(published=P_A, new={k: NOM[k] for k in P_A})
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(NPROC) as pool:
        rows = pool.map(archive_worker, [(s, kr_B, Psets) for s in A.FLIGHTS])
    say("archive sessions done", len(rows))
    flags = {(t["session"], t["kind"], t["t_start"]): t for t in arc["transitions"]}
    TR = []
    for r in rows:
        for t in r["transitions"]:
            key = [k for k in flags if k[0] == r["session"] and k[1] == t["kind"] and abs(k[2] - t["t_start"]) < 0.01]
            assert len(key) == 1, (r["session"], t)
            ref = flags[key[0]]
            TR.append(dict(session=r["session"], config=r["config"], kind=t["kind"], t_start=t["t_start"], in_scope=ref["in_scope"],
                           archive_V_rmse=ref["val_V_rmse"], archive_gam_rmse_deg=ref["val_gam_rmse_deg"],
                           **{f"{nm}_V_rmse": (t[nm]["V_rmse"] if nm in t else None) for nm in Psets}, **{f"{nm}_gam_rmse_deg": (t[nm]["gam_rmse_deg"] if nm in t else None) for nm in Psets}))
    med = lambda v: float(np.median(v)) if len(v) else None
    SUMM = {}
    for nm in Psets:
        s = {}
        for cfg in ("A", "B", "all"):
            for kind in ("front", "back", "all"):
                for sc in (False, True):
                    L = [t for t in TR if (cfg == "all" or t["config"] == cfg) and (kind == "all" or t["kind"] == kind) and (t["in_scope"] or not sc) and t[f"{nm}_V_rmse"] is not None]
                    s[f"{cfg}|{kind}|{'in_scope' if sc else 'all'}"] = dict(n=len(L), V_rmse_median=med([t[f"{nm}_V_rmse"] for t in L]), gam_rmse_median_deg=med([t[f"{nm}_gam_rmse_deg"] for t in L]))
        SUMM[nm] = s
    repro = max(abs(t["published_V_rmse"] - t["archive_V_rmse"]) for t in TR if t["published_V_rmse"] is not None and t["archive_V_rmse"] is not None)
    s006 = [t for t in TR if t["session"] == "sess006"]
    # Section 9: per-flight cruise C_L0, C_D0 against the boxes
    box_new = OUT["interval_ends"]["Theta_a"]; box_pub = pub["Theta_a"]
    FL = []
    for r in rows:
        if not r["aero"]: FL.append(dict(session=r["session"], config=r["config"], aero=None)); continue
        f = dict(session=r["session"], config=r["config"], aero=r["aero"])
        for nm, bx in (("new", box_new), ("published", box_pub)):
            for sig in ("pusher", "tsp"):
                a = r["aero"][f"{nm}|{sig}"]
                f[f"{nm}|{sig}|CL0_in"] = bool(bx["CL0"][0] <= a["CL0"] <= bx["CL0"][1]); f[f"{nm}|{sig}|CD0_in"] = bool(bx["CD0"][0] <= a["CD0"] <= bx["CD0"][1])
                f[f"{nm}|{sig}|both_in"] = f[f"{nm}|{sig}|CL0_in"] and f[f"{nm}|{sig}|CD0_in"]
        FL.append(f)
    withaero = [f for f in FL if f["aero"]]
    cnt = {f"{nm}|{sig}|{w}": int(sum(f[f"{nm}|{sig}|{w}"] for f in withaero)) for nm in ("new", "published") for sig in ("pusher", "tsp") for w in ("CL0_in", "CD0_in", "both_in")}
    box_new2 = {k: [NOM[k] - 2 * HALF[k], NOM[k] + 2 * HALF[k]] for k in ("CL0", "CD0")}
    for sig in ("pusher", "tsp"):
        cnt[f"new_doubled|{sig}|CL0_in"] = int(sum(box_new2["CL0"][0] <= f["aero"][f"new|{sig}"]["CL0"] <= box_new2["CL0"][1] for f in withaero))
        cnt[f"new_doubled|{sig}|CD0_in"] = int(sum(box_new2["CD0"][0] <= f["aero"][f"new|{sig}"]["CD0"] <= box_new2["CD0"][1] for f in withaero))
        for cfg in ("A", "B"):
            cnt[f"new|{sig}|both_in|config{cfg}"] = int(sum(f[f"new|{sig}|both_in"] for f in withaero if f["config"] == cfg)); cnt[f"flights|config{cfg}"] = int(sum(f["config"] == cfg for f in withaero))
    outside = [dict(session=f["session"], config=f["config"], CL0=f["aero"]["new|pusher"]["CL0"], CL0_win_std=f["aero"]["new|pusher"]["CL0_win_std"],
                    V_cruise=f["aero"]["new|pusher"]["V_cruise"], below_by=float(box_new["CL0"][0] - f["aero"]["new|pusher"]["CL0"]) if f["aero"]["new|pusher"]["CL0"] < box_new["CL0"][0] else None,
                    above_by=float(f["aero"]["new|pusher"]["CL0"] - box_new["CL0"][1]) if f["aero"]["new|pusher"]["CL0"] > box_new["CL0"][1] else None)
               for f in withaero if not f["new|pusher|CL0_in"]]
    repro9 = max(max(abs(f["aero"]["published|tsp"]["CL0"] - a["aero"]["CL0"]), abs(f["aero"]["published|tsp"]["CD0"] - a["aero"]["CD0"]))
                 for f in withaero for a in arc["flights"] if a["session"] == f["session"] and a.get("aero"))
    rng = lambda nm, sig, k: [min(f["aero"][f"{nm}|{sig}"][k] for f in withaero), max(f["aero"][f"{nm}|{sig}"][k] for f in withaero)]
    OUT["archive"] = dict(protocol="archive.md Section 8 (validation) and Section 9 (cruise C_L0, C_D0); archive.py functions load, wind_fit, states, simulate; k_r of configuration B = 176.4 N from the archive hover balance; in-scope flags from results/archive.json",
                          max_abs_diff_published_V_rmse_vs_archive_json=float(repro), max_abs_diff_section9_published_tsp_vs_archive_json=float(repro9),
                          validation_summary=SUMM, transitions=TR, sess006=s006, flights=FL, n_flights_with_cruise=len(withaero), counts_inside=cnt,
                          C_L0_outside_new_box=outside, doubled_new_box=box_new2,
                          ranges={f"{nm}|{sig}": dict(CL0=rng(nm, sig, "CL0"), CD0=rng(nm, sig, "CD0")) for nm in ("new", "published") for sig in ("pusher", "tsp")},
                          boxes=dict(new=box_new, published=box_pub),
                          signals="pusher = logged pusher command (actuator group 1 thrust), the signal of the new identification; tsp = ATSP thrust setpoint, the signal of archive.md Section 9")
    say("archive reproduction (published params) max |dV_rmse|", round(repro, 6), "section 9 max diff", round(repro9, 6))
    for nm in Psets:
        say("archive", nm, {k: (v["n"], round(v["V_rmse_median"], 3), round(v["gam_rmse_median_deg"], 2)) for k, v in SUMM[nm].items() if k.startswith("all|") or k.endswith("all|in_scope")})
    say("archive counts inside", cnt)
    # ---------------------------------------------------------- Table 3 strings (every entry from the numbers above)
    sb = lambda k: f"lower end: {R[k]['set_by']['lo']}; upper end: {R[k]['set_by']['hi']}"
    R_w = {k: WB["rule"][k]["interval_raw"] for k in ("wN", "wE")}
    th = OUT["interval_ends"]["Theta_a"]; f3 = lambda x: f"{x:.3f}"
    OUT["table3"] = [
        dict(parameter="m, S", estimate="8.0 kg, 0.584 m^2", interval="-", source="scale, CAD", rule="not estimated"),
        dict(parameter="wind (w_N, w_E) [m/s]", estimate=f"{W[0]:.2f}, {W[1]:.2f}", interval=f"{R_w['wN'][0]:.2f} to {R_w['wN'][1]:.2f}; {R_w['wE'][0]:.2f} to {R_w['wE'][1]:.2f}",
             source="airspeed sensor against position, cruise", rule="R2 (a, b); reconstruction only, not in Theta_a"),
        dict(parameter="C_L0", estimate=f3(NOM["CL0"]), interval=f"{f3(th['CL0'][0])} to {f3(th['CL0'][1])} (+-{HALF['CL0']:.3f})", source="cruise lift balance", rule="R2 (a, b), R3; " + sb("CL0")),
        dict(parameter="C_Lalpha [1/rad]", estimate=f"{NOM['CLa']:.2f}", interval=f"{th['CLa'][0]:.2f} to {th['CLa'][1]:.2f} (+-25 %)", source="CFD + lifting line",
             rule=f"R4: stated width kept; flight slope {AE['CLa_flight']:.2f} (interval {rCLa['interval_before_domain_clip'][0]:.2f} to {rCLa['interval_before_domain_clip'][1]:.2f}) contains zero, so the anchor stays"),
        dict(parameter="C_D0", estimate=f3(NOM["CD0"]), interval=f"{f3(th['CD0'][0])} to {f3(th['CD0'][1])} (+-{HALF['CD0']:.3f})", source="airspeed equation, logged pusher", rule="R2 (a, b), R3; " + sb("CD0")),
        dict(parameter="k", estimate=f3(NOM["k"]), interval=f"{f3(th['k'][0])} to {f3(th['k'][1])} (+-25 %)", source="CFD Oswald factor",
             rule=f"R4: stated width kept; flight value {AE['k_flight']:.3f} (interval {rK['interval_before_domain_clip'][0]:.3f} to {rK['interval_before_domain_clip'][1]:.3f}) contains zero and the anchor"),
        dict(parameter="k_c [N]", estimate=f"{NOM['k_c']:.1f}", interval=f"{kc_lo:.1f} to {kc_hi:.1f}", source="airspeed equation, logged pusher; transition fits",
             rule="R2 (a, b, c); " + sb("k_c") + f"; power check (efficiency 0.45 to 0.65): {kcw['0.45']:.1f} to {kcw['0.65']:.1f} N"),
        dict(parameter="k_r [N]", estimate=f"{NOM['k_r']:.1f}", interval=f"{kr_lo:.1f} to {kr_hi:.1f} (+-15 %)", source="hover balance; transition fits", rule="R2 (a, b, c), R4; " + sb("k_r")),
        dict(parameter="1/kappa [s]", estimate=f"{1 / NOM['kappa']:.2f}", interval=f"{tau_lo:.2f} to {tau_hi:.2f}", source="attitude fit, cruise; transition segments", rule="R2 (a, b, c) with the domain completion; " + sb("tau")),
        dict(parameter="g", estimate=f"{NOM['g']:.2f}", interval=f"{GAIN_INT[0]:.2f} to {GAIN_INT[1]:.2f}", source="attitude fit, cruise; transition segments", rule="R2 (a, b, c); " + sb("g")),
        dict(parameter="1/lambda_c [s]", estimate="0.5", interval=f"{tc_lo:.2f} to {tc_hi:.2f}", source="assumed", rule="R4: transition fits at the domain bound on both windows, so the assumed interval stays"),
        dict(parameter="1/lambda_r [s]", estimate="0.15", interval=f"{tr_lo:.3f} to {tr_hi:.3f}", source="assumed; transition fits", rule="R2 (c), R4: widened to the transition fits"),
        dict(parameter="beta_c", estimate="1", interval=f"{BETAC_INT[0]:.3f} to {BETAC_INT[1]:.3f}", source="from k_c", rule="R5"),
        dict(parameter="beta_r", estimate="1", interval=f"{BETAR_INT[0]:.3f} to {BETAR_INT[1]:.3f}", source="from k_r", rule="R5"),
    ]
    OUT["runtime_s"] = time.time() - T0
    json.dump(OUT, open(OUTF, "w"), indent=1, default=float); say("written", OUTF)

if __name__ == "__main__":
    main()
