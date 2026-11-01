"""Table 3 (model class) for the major revision of IFACSC-D-26-00899, version 5.

v5: copy of code_v4/ident/ident_v4.py.  The interval rule below is the v4 rule (its label "RULE (v4)" is kept, and so are
the keys "v4" of the v3 comparison and of the archive boxes: they name the v4 rule result).  Before the file is written,
rule_v5.apply_v5 replaces two ends by P1 and P2 (rule_v5.py).  This script was not rerun for v5: results/v5/ident_v5.json
was built by rule_v5.py from results/v4/ident_v4.json, which this script wrote in its v4 form.  A rerun gives the same
main keys.

Starts from the v3 rule result (results/v3/ident_v3.json, checked in results/v3/reident_verify.md). Every fit of v3 is
recomputed here from the raw log on the logged time stamps and compared with the stored v3 numbers. Two parameters that
the flight data do not bound get a stated bound by rules K and L below. Nothing else changes.

Reads (never writes): the raw log sess006/log001.px4log and the 14 other archive logs, the CSV export used for the window
map, results/v3/*.json, results/archive.json. Code: copies in code_v5/ident/ (reident_lib.py = code_v3_ident/reident.py,
data.py, px4log.py, archive.py, model_pub.py = code/model.py with the published Table 3).
Writes only results/v5/ident_v5.json and results/v5/ident_v5_work/*. At most 6 processes.

RULE (v4). Written here before this script computed any number. Applied in the same way to every parameter.
 R1 Nominal value = the primary fit on the logged time base: the cruise segment for C_L0, C_D0, k_c, kappa and g; the
    take-off hover for k_r. Parameters without a primary fit keep their anchor (CFD for C_Lalpha and k, assumed lags).
 R2 Interval = the smallest interval that contains
    (a) nominal +- 3 standard errors (Newey-West HAC, Bartlett kernel, 50 samples; sandwich form for nonlinear fits);
    (b) the 10th to 90th percentile of the same estimator on consecutive windows of the primary segment
        (20 s for C_L0 and the cruise attitude loop; 30 s for C_D0, k_c and k; 10 s for the hover; full 60 s windows
        for the wind);
    (c) every in-scope point estimate from the other segments of sess006: the attitude loop on the three single-phase
        transition segments; k_c, k_r and 1/lambda_c from one-parameter output-error fits on the two validation windows;
        1/lambda_r from the joint fit of rule L; k_r from the hover balance on any other hover segment.
    An estimate is in scope only if it lies strictly inside the admissible domain of its parameter (optimiser bounds:
    1/kappa 0.05 to 10 s, g 0.1 to 1.5, c -1 to 1 rad/s, gain ratio 0.3 to 3.0, lag 0.02 to 2.0 s; within 0.1 % of a
    bound counts as on it; physical sign for C_L0, C_Lalpha, C_D0, k, k_c, k_r).
    Every output-error segment fit also needs R^2 > 0. This holds for the attitude segments and for the transition fits.
    For a transition fit R^2 is pooled over airspeed and flight path: R^2 = 1 - J/2, with J the cost of the fit.
    A hover segment enters only if it lasts at least 20 s (the hover rule of archive.py).
    Data bound: an interval end is bounded by the flight data only if the R2 term that sets it lies inside the admissible
    domain. Where it does not, rule K (1/kappa) or rule L (1/lambda_r) sets the end. There is no domain completion.
 R3 Aerodynamic entries are symmetric about the nominal (model.HALF): half-width = the larger one-sided extent of R2.
 R4 Stated intervals (C_Lalpha and k +-25 %, k_r +-15 %, the assumed lags) are kept, and widened where R2 is wider.
    Condition for C_Lalpha and k: a flight interval from R2 replaces or widens the stated CFD interval only if it
    excludes zero. A flight interval that contains zero does not identify the parameter, so the stated interval is kept.
 R5 beta = k_true / k_nominal: the BETA interval is the interval of k divided by the nominal k. kappa = 1 / time constant.
 R6 Interval ends set by data are rounded outward: C_L0, C_D0, k 0.001; C_Lalpha 0.01; k_c, k_r 0.1 N; g 0.01;
    every time constant 0.01 s (1/kappa and both actuator lags); beta 0.001. A stated end is kept as stated.

 K  Lower end of 1/kappa (attitude-loop speed). Term (a) of R2 leaves the domain, so the data do not bound this end.
  K1 Read MC_PITCH_P, MC_PITCH_TC, FW_P_TC and the rate-loop integral gains MC_PITCHRATE_I and FW_PR_I from the PARM
     records of the raw log. Angle gain of the multicopter loop K_mc = MC_PITCH_P x (0.2 s / MC_PITCH_TC) (the PX4
     time-constant scaling; it equals MC_PITCH_P when MC_PITCH_TC = 0.2 s). Angle gain of the fixed-wing loop
     K_fw = 1 / FW_P_TC. kappa_phys = max(K_mc, K_fw).
  K2 Why. Each PX4 angle loop is proportional: the pitch-rate setpoint is K (theta_sp - theta). The rate loop has
     integral action, so its steady-state gain from rate setpoint to rate is one. Close the angle loop around any such
     rate loop, with any actuator and airframe lag. The pitch response to theta_sp then has DC gain one and mean delay
     (first moment of the impulse response divided by its integral) exactly 1/K. During a blend of the two controllers
     the low-frequency loop gain is a weighted mean of K_mc and K_fw, so the mean delay is at least 1/kappa_phys.
     Rate limits only lower the commanded rate. The model theta' = kappa (g theta_sp - theta) has mean delay 1/kappa.
     A first-order model with the mean delay of the cascade therefore has kappa <= kappa_phys.
  K3 The bound is used if every parameter of K1 is present with one value, both integral gains are positive, and
     1/kappa_phys is at most every in-scope point estimate of 1/kappa (the primary cruise fit and the in-scope segment
     fits of R2 (c)). Then the lower end of 1/kappa is 1/kappa_phys rounded down to 0.01 s.
  K4 Otherwise the lower end is the smallest of the published lower end 0.2 s and every in-scope point estimate,
     rounded down to 0.01 s.
  K5 The upper end of 1/kappa is the R2 result. It lies inside the domain.
  K6 Check, reported and not used: slope of the logged pitch-rate setpoint (ARSP) against the pitch error
     (ATSP - ATT) on each attitude segment, on the samples with |roll| < 5 deg (the fixed-wing rate setpoint has a turn
     term in bank).

 L  1/lambda_r (rotor lag). No primary segment excites it. In v3 the upper end came from one-parameter fits.
  L1 On each validation window (front, back), fit the rotor lag 1/lambda_r and the gain k_r of the rotor map of model.py
     (T_r,cmd = k_r r, r the normalised mean rotor output of OUT0) jointly, by the output-error fit of Section 2.6.4
     (logged pusher, measured pitch, the other parameters at the nominal). Cost J = sum over V and gamma of the mean
     squared error divided by the variance of the measured signal, as in v3. Profile: the lag on the v3 grid 0.02 to
     2.0 s (step 0.04 s); at each lag the gain ratio is minimised (grid 0.3 to 3.0, step 0.05, then bounded Brent).
     Then a joint bounded least-squares refinement from the best profile point. The lower cost is kept.
  L2 In scope: both estimates strictly inside their domains (lag 0.02 to 2.0 s, gain ratio 0.3 to 3.0, 0.1 % tolerance)
     and pooled R^2 > 0.
  L3 Identified (bounded by the data on that window): the profile minimum lies at an interior grid point, and the lag
     +- 3 HAC standard errors (sandwich form from the residual Jacobian, Bartlett kernel, 50 samples, scores summed over
     V and gamma at each sample) lies strictly inside the lag domain.
  L4 R2 (c) for 1/lambda_r uses the joint estimates that pass L2 and L3. The interval is the hull of the stated
     0.075 to 0.225 s (R4) and these estimates, rounded by R6. The nominal stays 0.15 s (R1).
  L5 The one-parameter lag fits of v3 are recomputed and reported. They are not used.
  L6 Check, reported and not used: the same joint fit with a curved rotor map T_r,cmd = k_r [(1 - f) r + f r^2 / r_h],
     f in [0, 1] (the thrust-model form of the PX4 parameter THR_MDL_FAC; r_h = m g / k_r is the take-off hover
     throttle, so the hover balance is unchanged). The log is searched for ESC and RPM rows; without them the rotor
     speed is not available, and the logged motor outputs are the PWM commands that define r.

 Kept from v3 (recomputed here and compared): every nominal value; the intervals of C_L0, C_D0, C_Lalpha, k, k_c, k_r,
 beta_c, beta_r, 1/lambda_c, g, and the upper end of 1/kappa.

Checks after the rule. They do not change any interval.
 - Trim schedule at the nominal values on 6 to 15 m/s (Definition 1, model.trim, T_idle = 10 N, alpha cap 0).
 - Assumption 2: trim inputs in the interior of U; trim in the interior of S_m (m_4 = 0 and m_4 = 3 N); the commanded
   pitch rate at the trim below 40 deg/s at every (kappa, g) corner, and the closed form
   kappa_max max|g/g_hat - 1| max|theta_t|.
 - Archive coverage: cruise C_L0 and C_D0 of the 14 flights with a cruise (archive.md Section 9 method) inside Theta_a.
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys
sys.dont_write_bytecode = True
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
import json, time, itertools
import numpy as np
HERE = IFAC + "code_v5/ident/"
BASE = IFAC + ""
sys.path.insert(0, HERE)
import reident_lib as RL
from reident_lib import Dm, px4log, A, rule, inside, DOM, QR, fl, ce, hac_meat
import model_pub as Mo
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, minimize_scalar, brentq

V3F = BASE + "results/v3/ident_v3.json"; V3K = BASE + "results/v3/ident_v3_model_keys.json"; V3V = BASE + "results/v3/reident_verify.json"
OUTD = BASE + "results/v5/"; OUTF = OUTD + "ident_v5.json"; WORK = OUTD + "ident_v5_work/"
LOGF = RL.LOGF
NPROC = 6
G, RHO, M, S = 9.81, 1.225, 8.0, 2.0 * 0.292
LAG_GRID = np.round(np.arange(0.02, 2.0001, 0.04), 2)
RATIO_GRID = np.round(np.arange(0.30, 3.0001, 0.05), 2)
QUICK = os.environ.get("IDENT_V5_QUICK") == "1"            # code-path test only: coarse grids, two archive flights, output to the work folder
if QUICK: LAG_GRID = np.array([0.22, 0.98, 1.5]); RATIO_GRID = np.round(np.arange(0.30, 3.0001, 0.35), 2); OUTF = WORK + "quick_test.json"
T0 = time.time()
def say(*a): print(f"[{time.time() - T0:7.1f} s]", *a, flush=True)
def jdump(obj, path): json.dump(obj, open(path, "w"), indent=1, default=float)

# ====================================================================== simulation on a validation window
def sim_win(VS, P, name, f=0.0, r_h=None):
    """Section 2.6.4 integration (reident_lib.val_run) with an optional curved rotor map; returns errors and R^2."""
    tg, d, th_s, pc = VS["tg"], VS["d"], VS["th_s"], VS["pc"]; t0, t1 = VS["win"][name]; mm = (tg >= t0) & (tg <= t1)
    rot = d["rot"] if f == 0.0 else (1.0 - f) * d["rot"] + f * d["rot"] ** 2 / r_h
    u = lambda t: (np.interp(t, tg, th_s), float(np.interp(t, tg, pc)), np.interp(t, tg, rot))
    x0 = [d["V"][mm][0], d["gam"][mm][0], P["k_c"] * float(np.interp(t0, tg, pc)), P["k_r"] * rot[mm][0]]
    sol = solve_ivp(RL.model_f, (t0, t1), x0, t_eval=tg[mm], args=(u, P), max_step=0.02)
    n = int(mm.sum()); ok = bool(sol.success and len(sol.t) == n)
    Vm, gm = d["V"][mm], d["gam"][mm]; vV, vg = float(np.var(Vm)), float(np.var(gm))
    if not ok: return dict(ok=False, n=n, J=1e6, vV=vV, vg=vg)
    eV = sol.y[0] - Vm; eg = sol.y[1] - gm; mV, mg = float(np.mean(eV ** 2)), float(np.mean(eg ** 2)); J = mV / vV + mg / vg
    return dict(ok=True, n=n, eV=eV, eg=eg, vV=vV, vg=vg, J=float(J), R2_V=1 - mV / vV, R2_gamma=1 - mg / vg, R2_pooled=1 - J / 2,
                V_rmse=float(np.sqrt(mV)), gamma_rmse_deg=float(np.degrees(np.sqrt(mg))))
def pset(NOM, th, model):
    P = dict(NOM, k_r=NOM["k_r"] * th[0], tau_r=th[1]); f = th[2] if model == "J2" else 0.0
    return P, f
def resid(VS, NOM, name, th, model, r_h):
    P, f = pset(NOM, th, model); s = sim_win(VS, P, name, f, r_h); n = s["n"]
    if not s["ok"]: return np.full(2 * n, np.sqrt(1e3 / (2 * n)))
    return np.concatenate([s["eV"] / np.sqrt(n * s["vV"]), s["eg"] / np.sqrt(n * s["vg"])])
def bounds_of(model): return (np.array([0.3, 0.02] + ([0.0] if model == "J2" else [])), np.array([3.0, 2.0] + ([1.0] if model == "J2" else [])))
def sandwich(VS, NOM, name, th, model, r_h, rel):
    """HAC sandwich covariance of the output-error estimate; central differences clipped to the bounds"""
    lb, ub = bounds_of(model); th = np.asarray(th, float); r0 = resid(VS, NOM, name, th, model, r_h); n = len(r0) // 2
    Jm = np.zeros((2 * n, len(th)))
    for i in range(len(th)):
        h = rel * max(abs(th[i]), 0.05); tp = th.copy(); tm = th.copy(); tp[i] = min(th[i] + h, ub[i]); tm[i] = max(th[i] - h, lb[i])
        Jm[:, i] = (resid(VS, NOM, name, tp, model, r_h) - resid(VS, NOM, name, tm, model, r_h)) / (tp[i] - tm[i])
    JV, Jg, rV, rg = Jm[:n], Jm[n:], r0[:n], r0[n:]
    sc = JV * rV[:, None] + Jg * rg[:, None]; B = JV.T @ JV + Jg.T @ Jg; Bi = np.linalg.pinv(B); C = Bi @ hac_meat(sc, 50) @ Bi
    se = np.sqrt(np.clip(np.diag(C), 0, None)); s2 = float(r0 @ r0 / max(2 * n - len(th), 1)); se_cl = np.sqrt(np.clip(np.diag(s2 * Bi), 0, None))
    return dict(se_hac=se.tolist(), se_classic=se_cl.tolist(), corr_hac=(C / np.outer(se, se)).tolist() if np.all(se > 0) else None, rel_step=rel)

# ====================================================================== worker pool (each worker builds the window setup once)
_W = {}
def _init(wind, NOM):
    tc, _ = Dm.load_all(); tl = RL.log_tops(); sw_c, _ = RL.rotor_switches(tc["OUT0"]); sw_l, _ = RL.rotor_switches(tl["OUT0"])
    m = RL.make_map(sw_c, sw_l); _W["VS"] = RL.val_setup(tl, m, wind); _W["NOM"] = NOM; _W["r_h"] = M * G / NOM["k_r"]
def task(args):
    kind = args[0]; VS, NOM, r_h = _W["VS"], _W["NOM"], _W["r_h"]
    if kind == "fit1":                                      # v3 one-parameter fit, recomputed, with its R^2
        _, name, key, mode = args; r = RL.fit1(VS, NOM, name, key, mode)
        P = dict(NOM, **{key: NOM[key] * r["best"]}) if mode == "ratio" else dict(NOM, **{key: r["best"]}); s = sim_win(VS, P, name)
        r.update(R2_V=s["R2_V"], R2_gamma=s["R2_gamma"], R2_pooled=s["R2_pooled"]); r.pop("grid", None); return ("fit1", f"{key}|{name}", r)
    if kind == "prof":                                      # profile point of the joint fit at a fixed lag
        _, model, name, lag = args
        if model == "J1":
            Jg = np.array([sim_win(VS, dict(NOM, k_r=NOM["k_r"] * s, tau_r=lag), name)["J"] for s in RATIO_GRID]); k = int(np.argmin(Jg)); best, Jb = float(RATIO_GRID[k]), float(Jg[k])
            if 0 < k < len(RATIO_GRID) - 1:
                r = minimize_scalar(lambda s: sim_win(VS, dict(NOM, k_r=NOM["k_r"] * s, tau_r=lag), name)["J"], bounds=(RATIO_GRID[k - 1], RATIO_GRID[k + 1]), method="bounded", options=dict(xatol=1e-3))
                if r.fun <= Jb: best, Jb = float(r.x), float(r.fun)
            return ("prof", (model, name, float(lag)), dict(lag=float(lag), ratio=best, f=0.0, J=Jb, ratio_grid_end=bool(k in (0, len(RATIO_GRID) - 1))))
        sg = np.round(np.arange(0.3, 3.0001, 0.1), 2); fg = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
        Jg = np.array([[sim_win(VS, dict(NOM, k_r=NOM["k_r"] * s, tau_r=lag), name, f, r_h)["J"] for f in fg] for s in sg]); i, j = np.unravel_index(int(np.argmin(Jg)), Jg.shape)
        best = np.array([sg[i], fg[j]]); Jb = float(Jg[i, j])
        sol = least_squares(lambda p: resid(VS, NOM, name, [p[0], lag, p[1]], "J2", r_h), best, bounds=([0.3, 0.0], [3.0, 1.0]), diff_step=1e-3, max_nfev=60)
        Js = float(sol.fun @ sol.fun)
        if Js < Jb: best, Jb = sol.x, Js
        return ("prof", (model, name, float(lag)), dict(lag=float(lag), ratio=float(best[0]), f=float(best[1]), J=Jb))
    if kind == "refine":                                    # joint bounded least squares from the best profile point, then the sandwich errors
        _, model, name, th0 = args; lb, ub = bounds_of(model); th0 = np.clip(np.asarray(th0, float), lb, ub)
        J0 = float(resid(VS, NOM, name, th0, model, r_h) @ resid(VS, NOM, name, th0, model, r_h))
        sol = least_squares(lambda p: resid(VS, NOM, name, p, model, r_h), th0, bounds=(lb, ub), diff_step=1e-3, max_nfev=200)
        Js = float(sol.fun @ sol.fun); th = sol.x if Js < J0 else th0; Jb = min(Js, J0)
        P, f = pset(NOM, th, model); s = sim_win(VS, P, name, f, r_h)
        out = dict(model=model, window=name, ratio=float(th[0]), k_r=float(NOM["k_r"] * th[0]), lag=float(th[1]), f=float(th[2]) if model == "J2" else 0.0,
                   J=float(s["J"]), J_check_vs_least_squares=float(Jb), R2_V=s["R2_V"], R2_gamma=s["R2_gamma"], R2_pooled=s["R2_pooled"], V_rmse=s["V_rmse"],
                   gamma_rmse_deg=s["gamma_rmse_deg"], refined_from=list(map(float, th0)), refinement_improved=bool(Js < J0), n_samples=s["n"],
                   J_at_nominal=float(sim_win(VS, NOM, name)["J"]))
        out["sandwich"] = sandwich(VS, NOM, name, th, model, r_h, 1e-3); out["sandwich_step_check"] = sandwich(VS, NOM, name, th, model, r_h, 3e-3)
        return ("refine", (model, name), out)
    raise ValueError(kind)
def arch_worker(args):
    sess, Psets = args
    d = A.load(sess); cfg = A.CFG(sess); W, mc = A.wind_fit(d); A.states(d, W["w"])
    out = dict(session=sess, config=cfg, wind_basis=W["basis"], n_cruise=int(mc.sum()), aero={})
    if mc.sum() > 500 and W["basis"].startswith("cruise"):
        for nm, P in Psets.items():
            for sig in ("pusher", "tsp"): out["aero"][f"{nm}|{sig}"] = RL.cruise_aero(d, mc, P, sig)
    return out

# ====================================================================== main
def main():
    os.makedirs(WORK, exist_ok=True)
    rule_text = __doc__.split("RULE (v4).")[1].split("Checks after the rule.")[0].strip()
    OUT = dict(script="code_v5/ident/ident_v5.py", log=LOGF, rule="RULE (v4). " + rule_text, nproc=NPROC)
    v3 = json.load(open(V3F)); v3k = json.load(open(V3K)); v3v = json.load(open(V3V))
    I = json.load(open(HERE + "ident.json")); P_PUB = dict(I["params"])

    # ------------------------------------------------------------------ 1. time base and the v3 fits, recomputed
    tc, _ = Dm.load_all(); tl = RL.log_tops(); say("CSV and log loaded")
    dt_att = tc["ATT"].t.values[1] - tc["ATT"].t.values[0]
    sw_c, sg_c = RL.rotor_switches(tc["OUT0"]); sw_l, sg_l = RL.rotor_switches(tl["OUT0"]); assert len(sw_c) == len(sw_l) == 6 and np.all(sg_c == sg_l)
    m = RL.make_map(sw_c, sw_l); T_FW_L, T_BK_L = float(sw_l[3]), float(sw_l[4])
    WB = RL.wind_block(tl, m); W = [WB["wN"], WB["wE"]]; say("wind", np.round(W, 4))
    AE = RL.aero_fit(tl, m, W); say("aero fit done")
    att = tl["ATT"]; tu = np.arange(att.t.values[0], att.t.values[-1], dt_att)
    th_l = np.interp(tu, att.t.values, att.ATT_Pitch.values); sp_l = Dm.interp(tl["ATSP"], "ATSP_PitchSP", tu); rot0 = Dm.interp(tl["OUT0"], "OUT0_Out0", tu)
    ph_l = np.interp(tu, att.t.values, att.ATT_Roll.values); qsp_l = Dm.interp(tl["ARSP"], "ARSP_PitchRateSP", tu)
    ATT = {}; SEGIDX = {}
    for nm, (span, win, cruise) in RL.ATT_SEG.items():
        spans = span if isinstance(span, list) else [span]; idx = np.zeros(len(tu), bool)
        for a, b in spans: idx |= (tu > m(a)) & (tu < m(b))
        if cruise: idx &= ~(rot0 > 1200)
        SEGIDX[nm] = idx; ATT[nm] = dict(RL.att_fit(th_l, sp_l, dt_att, idx, win), window_log=[[float(m(a)), float(m(b))] for a, b in spans])
        say("attitude", nm, round(ATT[nm]["tau"], 4), round(ATT[nm]["g"], 4), "R2", round(ATT[nm]["r2"], 3))
    d6 = A.load("sess006"); W6, _ = A.wind_fit(d6); A.states(d6, W6["w"])
    hov = d6["rw"] & (~d6["tr"]) & (~d6["landed"]) & (np.hypot(d6["vn"], d6["ve"]) < 1.0) & (-d6["z"] > 5) & d6["rotors_on"]
    h2 = hov & (d6["t"] > T_BK_L); h1 = hov & (d6["t"] < T_FW_L)
    HOV = dict(final_hover=dict(seconds=float(h2.sum() * A.DT), k_r=float(M * G / d6["rot"][h2].mean()) if h2.any() else None),
               takeoff_hover=dict(seconds=float(h1.sum() * A.DT), k_r=float(M * G / d6["rot"][h1].mean()) if h1.any() else None),
               min_seconds=20.0, rule="hover rule of archive.py (multicopter mode, airborne, horizontal ground speed below 1 m/s, above 5 m, rotors on), split at the rotor switches; a segment enters only if it lasts at least 20 s")
    NOM = dict(CL0=AE["CL0"], CLa=float(RL.CLA), CD0=AE["CD0"], k=float(RL.K_IND), k_c=AE["k_c"], k_r=AE["k_r"], tau_c=0.5, tau_r=0.15,
               kappa=1.0 / ATT["cruise_fw"]["tau"], g=ATT["cruise_fw"]["g"], c_th=0.0, beta_c=1.0, beta_r=1.0)
    NOM = {k: NOM[k] for k in Mo.NOM}                    # key order of model.py
    rep = dict(wind=max(abs(W[0] - v3["wind"]["wN"]), abs(W[1] - v3["wind"]["wE"])),
               NOM=max(abs(NOM[k] - v3["NOM"][k]) for k in NOM),
               aero={k: abs(AE[k] - v3["aero_fit"][k]) for k in ("CL0", "se_CL0", "CD0", "se_CD0", "k_c", "se_k_c", "k_r", "se_k_r", "CLa_flight", "se_CLa_flight", "k_flight", "se_k_flight")},
               aero_windows=max(max(abs(a - b) for a, b in zip(AE[k], v3["aero_fit"][k])) for k in ("winsCL0", "winsCD0", "winsKc", "winsKr")),
               attitude={nm: max(abs(ATT[nm][p] - v3["attitude_fit"][nm][p]) for p in ("tau", "g", "c", "se_tau", "se_g", "r2")) for nm in ATT},
               attitude_windows=max(max(abs(a - b) for a, b in zip(ATT[nm][k], v3["attitude_fit"][nm][k])) for nm in ATT for k in ("tau_windows", "g_windows")),
               hover_final_seconds=HOV["final_hover"]["seconds"] - v3["hover_segments"]["final_hover"]["seconds"])
    OUT["reproduction_of_v3"] = dict(max_abs_diff=rep, note="every v3 fit recomputed from the raw log in this script; differences to results/v3/ident_v3.json")
    say("reproduction", json.dumps(rep, default=float)[:400])
    jdump(dict(rep=rep, NOM=NOM, ATT={k: {kk: vv for kk, vv in v.items() if kk != "corr_hac"} for k, v in ATT.items()}, HOV=HOV), WORK + "stage1_fits.json")

    # ------------------------------------------------------------------ 2. PX4 parameters and the logged rate-gain check (rule K)
    LP = px4log.read(LOGF, {"PARM", "VER", "ESC", "RPM"})
    names, vals = LP["PARM"]["Name"], np.asarray(LP["PARM"]["Value"], float); PV = {}
    for n_, v_ in zip(names, vals): PV.setdefault(n_, []).append(float(v_))
    want = ["MC_PITCH_P", "MC_PITCH_TC", "MC_PITCHRATE_P", "MC_PITCHRATE_I", "MC_PITCHRATE_D", "MC_PITCHRATE_FF", "MC_PITCHRATE_MAX", "MC_PR_INT_LIM",
            "FW_P_TC", "FW_P_RMAX_POS", "FW_P_RMAX_NEG", "FW_PR_P", "FW_PR_I", "FW_PR_FF", "FW_PR_IMAX", "FW_P_LIM_MIN", "FW_P_LIM_MAX",
            "VT_TYPE", "VT_ARSP_BLEND", "VT_ARSP_TRANS", "VT_F_TRANS_DUR", "VT_B_TRANS_DUR", "VT_FW_PERM_STAB", "VT_FW_ATTC_EN", "VT_IDLE_PWM_MC",
            "THR_MDL_FAC", "PWM_MIN", "PWM_MAX", "MPC_THR_HOVER", "SYS_AUTOSTART"]
    PAR = {k: dict(values=PV.get(k, []), n_records=len(PV.get(k, [])), one_value=bool(len(set(PV.get(k, []))) == 1)) for k in want}
    ver = LP.get("VER", {}); esc_rows = len(LP["ESC"]["t"]) if "ESC" in LP else 0; rpm_rows = len(LP["RPM"]["t"]) if "RPM" in LP else 0
    pv = lambda k: PAR[k]["values"][0] if PAR[k]["n_records"] else None
    K1_ok = all(PAR[k]["n_records"] >= 1 and PAR[k]["one_value"] for k in ("MC_PITCH_P", "MC_PITCH_TC", "FW_P_TC", "MC_PITCHRATE_I", "FW_PR_I"))
    K_mc = pv("MC_PITCH_P") * 0.2 / pv("MC_PITCH_TC") if K1_ok else None; K_fw = 1.0 / pv("FW_P_TC") if K1_ok else None
    kappa_phys = max(K_mc, K_fw) if K1_ok else None; integ_ok = bool(K1_ok and pv("MC_PITCHRATE_I") > 0 and pv("FW_PR_I") > 0)
    RG = {}
    for nm, idx in SEGIDX.items():
        out_ = {}
        for lab, sel in (("roll_below_5deg", idx & (np.abs(ph_l) < np.radians(5.0))), ("all_samples", idx)):
            e = sp_l[sel] - th_l[sel]; y = qsp_l[sel]
            if sel.sum() < 20: out_[lab] = dict(n=int(sel.sum())); continue
            X = np.column_stack([e, np.ones_like(e)]); b = np.linalg.lstsq(X, y, rcond=None)[0]; r2 = 1 - np.var(y - X @ b) / np.var(y)
            out_[lab] = dict(n=int(sel.sum()), slope_per_s=float(b[0]), intercept_deg_s=float(np.degrees(b[1])), R2=float(r2))
        RG[nm] = out_
    OUT["px4_parameters"] = dict(firmware=dict(tag=ver.get("Tag", [None])[0], git=ver.get("FwGit", [None])[0], arch=ver.get("Arch", [None])[0]),
                                 parameters=PAR, n_PARM_records=int(len(names)), ESC_rows=int(esc_rows), RPM_rows=int(rpm_rows),
                                 K_mc_per_s=K_mc, K_fw_per_s=K_fw, kappa_phys_per_s=kappa_phys, inv_kappa_phys_s=(1.0 / kappa_phys if kappa_phys else None),
                                 parameters_usable=bool(K1_ok and integ_ok), logged_rate_gain_check=RG)
    say("PX4 parameters", {k: pv(k) for k in ("MC_PITCH_P", "MC_PITCH_TC", "FW_P_TC", "MC_PITCHRATE_I", "FW_PR_I", "THR_MDL_FAC")}, "kappa_phys", kappa_phys, "ESC rows", esc_rows, "RPM rows", rpm_rows)
    say("rate-gain check", {k: v.get("roll_below_5deg", {}).get("slope_per_s") for k, v in RG.items()})

    # ------------------------------------------------------------------ 3. transition fits: v3 one-parameter fits and the joint lag fits (rule L), 6 processes
    import multiprocessing as mp
    jobs = [("fit1", nm, key, mode) for nm in ("front", "back") for key, mode in (("k_c", "ratio"), ("k_r", "ratio"), ("tau_c", "lag"), ("tau_r", "lag"))]
    jobs += [("prof", mdl, nm, float(l)) for mdl in ("J1", "J2") for nm in ("back", "front") for l in LAG_GRID]
    F1, PROF = {}, {}
    with mp.get_context("spawn").Pool(NPROC, initializer=_init, initargs=(W, NOM)) as pool:
        for i, (kind, key, res) in enumerate(pool.imap_unordered(task, jobs)):
            (F1 if kind == "fit1" else PROF)[key] = res
            if (i + 1) % 50 == 0: say("transition jobs done", i + 1, "of", len(jobs))
        say("profiles done")
        PROFL = {}; ref_jobs = []
        for mdl in ("J1", "J2"):
            for nm in ("front", "back"):
                rows = sorted([PROF[(mdl, nm, float(l))] for l in LAG_GRID], key=lambda r: r["lag"]); PROFL[f"{mdl}|{nm}"] = rows
                k = int(np.argmin([r["J"] for r in rows])); b = rows[k]
                ref_jobs.append(("refine", mdl, nm, [b["ratio"], b["lag"]] + ([b["f"]] if mdl == "J2" else [])))
        REF = {key: res for _, key, res in pool.imap_unordered(task, ref_jobs)}
    say("refinement done")
    jdump(dict(F1=F1, PROFL=PROFL, REF={f"{k[0]}|{k[1]}": v for k, v in REF.items()}), WORK + "stage3_transition_fits.json")
    # check: with f = 0 the window integration equals reident_lib.val_run (same as v3)
    VS0 = RL.val_setup(tl, m, W); chk = max(abs(sim_win(VS0, dict(NOM, tau_r=t), nm)["J"] - RL.val_run(VS0, dict(NOM, tau_r=t), nm)["J"]) for nm in ("front", "back") for t in (0.15, 0.996))

    LAGF = {}
    for mdl in ("J1", "J2"):
        for nm in ("front", "back"):
            r = REF[(mdl, nm)]; rows = PROFL[f"{mdl}|{nm}"]; kmin = int(np.argmin([x["J"] for x in rows]))
            se = r["sandwich"]["se_hac"][1]; lo3, hi3 = r["lag"] - 3 * se, r["lag"] + 3 * se
            in_scope = bool(inside("lag", r["lag"]) and inside("ratio", r["ratio"]) and r["R2_pooled"] > 0)
            identified = bool(0 < kmin < len(rows) - 1 and DOM["lag"][0] < lo3 and hi3 < DOM["lag"][1])
            LAGF[f"{mdl}|{nm}"] = dict(r, lag_3se=[lo3, hi3], profile_argmin_lag=rows[kmin]["lag"], profile_min_interior=bool(0 < kmin < len(rows) - 1),
                                       profile_J_at_lag_ends=[rows[0]["J"], rows[-1]["J"]], in_scope_L2=in_scope, identified_L3=identified,
                                       enters_R2c=bool(mdl == "J1" and in_scope and identified),
                                       lag_3se_step_check=[r["lag"] - 3 * r["sandwich_step_check"]["se_hac"][1], r["lag"] + 3 * r["sandwich_step_check"]["se_hac"][1]])
            say("joint fit", mdl, nm, "lag", round(r["lag"], 4), "ratio", round(r["ratio"], 4), "f", round(r["f"], 3), "R2", round(r["R2_pooled"], 3),
                "se lag", round(se, 4), "in scope", in_scope, "identified", identified)

    # ------------------------------------------------------------------ 4. the rule, parameter by parameter
    def seg(label, value, ok, extra=None): return dict(label=label, value=float(value), in_scope=bool(ok), **(extra or {}))
    def tf_est(key, name):
        r = F1[f"{key}|{name}"]; dom = "ratio" if r["mode"] == "ratio" else "lag"; ok = (not r["grid_end_hit"]) and inside(dom, r["best"]) and r["R2_pooled"] > 0
        return seg(f"{name} transition fit", r["value"], ok, dict(ratio_or_lag=r["best"], grid_end_hit=r["grid_end_hit"], R2_pooled=r["R2_pooled"], R2_V=r["R2_V"], R2_gamma=r["R2_gamma"]))
    def att_est(nm, par):
        f = ATT[nm]; ok = inside(par, f[par]) and f["r2"] > 0
        return seg(nm, f[par], ok, dict(r2=f["r2"], tau=f["tau"], g=f["g"], c=f["c"]))
    R = {}
    R["CL0"] = rule("C_L0", AE["CL0"], AE["se_CL0"], AE["winsCL0"], [], "CL0")
    R["CD0"] = rule("C_D0", AE["CD0"], AE["se_CD0"], AE["winsCD0"], [], "CD0")
    R["k_c"] = rule("k_c [N]", AE["k_c"], AE["se_k_c"], AE["winsKc"], [tf_est("k_c", "front"), tf_est("k_c", "back")], "k_c")
    hs = HOV["final_hover"]
    R["k_r"] = rule("k_r [N]", AE["k_r"], AE["se_k_r"], AE["winsKr"], [tf_est("k_r", "front"), tf_est("k_r", "back")] +
                    ([seg("final hover", hs["k_r"], hs["seconds"] >= HOV["min_seconds"], dict(seconds=hs["seconds"]))] if hs["k_r"] else []), "k_r",
                    stated=[0.85 * AE["k_r"], 1.15 * AE["k_r"]])
    oth_tau = [att_est(nm, "tau") for nm in ("front_mc", "front_fw", "back_mc")]
    R["tau"] = rule("1/kappa [s]", ATT["cruise_fw"]["tau"], ATT["cruise_fw"]["se_tau"], ATT["cruise_fw"]["tau_windows"], oth_tau, "tau")
    R["g"] = rule("g", ATT["cruise_fw"]["g"], ATT["cruise_fw"]["se_g"], ATT["cruise_fw"]["g_windows"], [att_est(nm, "g") for nm in ("front_mc", "front_fw", "back_mc")], "g")
    R["tau_c"] = dict(parameter="1/lambda_c [s]", nominal=0.5, stated=[0.25, 0.75], c_estimates=[tf_est("tau_c", "front"), tf_est("tau_c", "back")])
    c_in = [o["value"] for o in R["tau_c"]["c_estimates"] if o["in_scope"]]
    R["tau_c"]["interval_raw"] = [min([0.25] + c_in), max([0.75] + c_in)]
    # R4 condition for C_Lalpha and k (anchor check)
    rCLa = rule("C_Lalpha (flight check)", AE["CLa_flight"], AE["se_CLa_flight"], AE["winsCLa"], [], "CLa")
    rK = rule("k (flight check)", AE["k_flight"], AE["se_k_flight"], AE["winsK"], [], "k")
    for r_, anc in ((rCLa, RL.CLA), (rK, RL.K_IND)):
        lo, hi = r_["interval_before_domain_clip"]; r_["anchor"] = float(anc); r_["contains_zero"] = bool(lo <= 0 <= hi); r_["contains_anchor"] = bool(lo <= anc <= hi)
        r_["R4_outcome"] = "stated interval kept (flight interval contains zero)" if r_["contains_zero"] else "flight interval used"
    R["CLa_anchor_check"] = rCLa; R["k_anchor_check"] = rK
    # rule K: lower end of 1/kappa
    tau_a = R["tau"]["a_3se"]; lower_term_a_outside = bool(tau_a[0] <= DOM["tau"][0])
    pts = [dict(label="cruise_fw (primary)", value=ATT["cruise_fw"]["tau"])] + [dict(label=o["label"], value=o["value"]) for o in oth_tau if o["in_scope"]]
    pmin = min(p["value"] for p in pts)
    K3_ok = bool(K1_ok and integ_ok and (1.0 / kappa_phys) <= pmin)
    if K3_ok: tau_lo = fl(1.0 / kappa_phys, QR["tau"]); K_branch = "K3: parameter bound"
    else: tau_lo = fl(min([0.2] + [p["value"] for p in pts]), QR["tau"]); K_branch = "K4: hull of the published lower end 0.2 s and the in-scope point estimates"
    tau_hi = ce(R["tau"]["interval_raw"][1], QR["tau"])
    R["tau"]["rule_K"] = dict(term_a=tau_a, lower_end_term_a_outside_domain=lower_term_a_outside, in_scope_point_estimates=pts, smallest_point_estimate=pmin,
                              kappa_phys=kappa_phys, inv_kappa_phys=(1.0 / kappa_phys if kappa_phys else None), parameter_bound_contains_every_point=bool(K1_ok and (1.0 / kappa_phys) <= pmin),
                              excluded_by_parameter_bound=[p for p in pts if K1_ok and p["value"] < 1.0 / kappa_phys], branch=K_branch, lower_end=tau_lo, upper_end=tau_hi,
                              upper_end_set_by=R["tau"]["set_by"]["hi"])
    say("rule K", K_branch, "1/kappa", tau_lo, "to", tau_hi)
    # rule L: 1/lambda_r
    entered = [dict(label=f"joint fit, {nm} window", value=LAGF[f'J1|{nm}']["lag"]) for nm in ("front", "back") if LAGF[f"J1|{nm}"]["enters_R2c"]]
    tr_raw = [min([0.075] + [e["value"] for e in entered]), max([0.225] + [e["value"] for e in entered])]
    tr_lo = 0.075 if tr_raw[0] == 0.075 else fl(tr_raw[0], QR["lag"]); tr_hi = 0.225 if tr_raw[1] == 0.225 else ce(tr_raw[1], QR["lag"])
    R["tau_r"] = dict(parameter="1/lambda_r [s]", nominal=0.15, stated=[0.075, 0.225], joint_fits=LAGF, entered_R2c=entered, interval_raw=tr_raw, interval=[tr_lo, tr_hi],
                      one_parameter_fits_v3_recomputed=[tf_est("tau_r", "front"), tf_est("tau_r", "back")],
                      set_by=dict(lo="stated" if tr_lo == 0.075 else "c", hi="stated" if tr_hi == 0.225 else "c"))
    say("rule L", "entered", entered, "1/lambda_r", tr_lo, "to", tr_hi)
    OUT["rule_application"] = R
    # comparison with the stored v3 rule result
    cmp3 = {}
    for k in ("CL0", "CD0", "k_c", "k_r", "tau", "g", "tau_c"):
        cmp3[k] = dict(v4=R[k]["interval_raw"], v3=v3["rule_application"][k]["interval_raw"], max_abs_diff=max(abs(a - b) for a, b in zip(R[k]["interval_raw"], v3["rule_application"][k]["interval_raw"])))
    OUT["rule_vs_v3"] = cmp3; say("rule vs v3", {k: v["max_abs_diff"] for k, v in cmp3.items()})

    # ------------------------------------------------------------------ 5. model.py keys (R3, R5, R6)
    HALF = {}
    for k in ("CL0", "CD0"):
        lo, hi = R[k]["interval_raw"]; HALF[k] = ce(max(NOM[k] - lo, hi - NOM[k]), QR[k])
    HALF["CLa"] = 0.25 * NOM["CLa"]; HALF["k"] = 0.25 * NOM["k"]; HALF = {k: HALF[k] for k in Mo.HALF}
    kc_lo, kc_hi = fl(R["k_c"]["interval_raw"][0], QR["k_c"]), ce(R["k_c"]["interval_raw"][1], QR["k_c"])
    kr_lo, kr_hi = fl(R["k_r"]["interval_raw"][0], QR["k_r"]), ce(R["k_r"]["interval_raw"][1], QR["k_r"])
    BETAC_INT = [fl(R["k_c"]["interval_raw"][0] / NOM["k_c"], QR["beta"]), ce(R["k_c"]["interval_raw"][1] / NOM["k_c"], QR["beta"])]
    BETAR_INT = [fl(min(0.85, R["k_r"]["interval_raw"][0] / NOM["k_r"]), QR["beta"]), ce(max(1.15, R["k_r"]["interval_raw"][1] / NOM["k_r"]), QR["beta"])]
    KAPPA_INT = [1.0 / tau_hi, 1.0 / tau_lo]
    GAIN_INT = [fl(R["g"]["interval_raw"][0], QR["g"]), ce(R["g"]["interval_raw"][1], QR["g"])]
    tc_lo, tc_hi = 0.25 if R["tau_c"]["interval_raw"][0] == 0.25 else fl(R["tau_c"]["interval_raw"][0], QR["lag"]), 0.75 if R["tau_c"]["interval_raw"][1] == 0.75 else ce(R["tau_c"]["interval_raw"][1], QR["lag"])
    LAMC_INT = [1.0 / tc_hi, 1.0 / tc_lo]; LAMR_INT = [1.0 / tr_hi, 1.0 / tr_lo]
    ACT_INT = dict(kappa=KAPPA_INT, g=GAIN_INT, tau_c=[tc_hi, tc_lo], beta_c=BETAC_INT, tau_r=[tr_hi, tr_lo], beta_r=BETAR_INT)
    TH = {k: [NOM[k] - HALF[k], NOM[k] + HALF[k]] for k in HALF}
    OUT.update(NOM=NOM, HALF=HALF, KAPPA_INT=KAPPA_INT, GAIN_INT=GAIN_INT, BETAC_INT=BETAC_INT, BETAR_INT=BETAR_INT, LAMC_INT=LAMC_INT, LAMR_INT=LAMR_INT, ACT_INT=ACT_INT,
               interval_ends=dict(k_c=[kc_lo, kc_hi], k_r=[kr_lo, kr_hi], inv_kappa=[tau_lo, tau_hi], tau_c=[tc_lo, tc_hi], tau_r=[tr_lo, tr_hi], Theta_a=TH),
               key_note="NOM, HALF: keys and order of code/model.py. KAPPA_INT, GAIN_INT, BETAC_INT, BETAR_INT, LAMC_INT, LAMR_INT: as in model.py (rates, increasing). ACT_INT: keys of synth.py (tau_c, tau_r are time constants, first entry the slow end).")
    pub = dict(NOM=dict(Mo.NOM), HALF=dict(Mo.HALF), Theta_a={k: [Mo.NOM[k] - Mo.HALF[k], Mo.NOM[k] + Mo.HALF[k]] for k in Mo.HALF}, KAPPA_INT=list(Mo.KAPPA_INT), GAIN_INT=list(Mo.GAIN_INT),
               BETAC_INT=list(Mo.BETAC_INT), BETAR_INT=list(Mo.BETAR_INT), LAMC_INT=list(Mo.LAMC_INT), LAMR_INT=list(Mo.LAMR_INT),
               k_c_interval=[Mo.NOM["k_c"] * Mo.BETAC_INT[0], Mo.NOM["k_c"] * Mo.BETAC_INT[1]], k_r_interval=[Mo.NOM["k_r"] * 0.85, Mo.NOM["k_r"] * 1.15])
    OUT["published"] = pub
    keysdiff = dict(HALF=max(abs(HALF[k] - v3k["HALF"][k]) for k in HALF), NOM=max(abs(NOM[k] - v3k["NOM"][k]) for k in NOM),
                    **{k: max(abs(a - b) for a, b in zip(OUT[k], v3k[k])) for k in ("GAIN_INT", "BETAC_INT", "BETAR_INT", "LAMC_INT")})
    OUT["kept_keys_vs_v3_corrected"] = dict(max_abs_diff=keysdiff, KAPPA_INT_v3=v3k["KAPPA_INT"], LAMR_INT_v3_corrected=v3k["LAMR_INT"], source=V3K)
    say("NOM", {k: round(v, 4) for k, v in NOM.items()}); say("keys vs v3", keysdiff)
    say("KAPPA_INT", np.round(KAPPA_INT, 4), "LAMR_INT", np.round(LAMR_INT, 4))

    # ------------------------------------------------------------------ 6. trim schedule and Assumption 2 (checks only)
    U_MAX = np.array([np.radians(30.0), NOM["k_c"], NOM["k_r"]]); U_MIN = np.array([-np.radians(30.0), 0.0, 0.0]); m4s = (0.0, 3.0)
    def trim_row(Vv):
        xt, ut = Mo.trim(Vv, NOM); h = Mo.barriers(xt, NOM)
        return dict(V=float(Vv), alpha_deg=float(np.degrees(xt[2] - xt[1])), theta_deg=float(np.degrees(xt[2])), Tc=float(xt[3]), Tr=float(xt[4]), theta_sp_deg=float(np.degrees(ut[0])),
                    Tc_over_kc=float(ut[1] / NOM["k_c"]), Tr_over_kr=float(ut[2] / NOM["k_r"]), h={k: float(v) for k, v in h.items()}, h4=float(h["lift"]),
                    input_interior=bool(np.all(ut > U_MIN) and np.all(ut < U_MAX)), input_margin=dict(theta_sp_deg=float(np.degrees(np.radians(30) - abs(ut[0]))), Tc_N=float(min(ut[1], NOM["k_c"] - ut[1])), Tr_N=float(min(ut[2], NOM["k_r"] - ut[2]))),
                    resid=float(np.abs(Mo.f(xt, ut, NOM)).max()), theta_rad=float(xt[2]), theta_sp_rad=float(ut[0]))
    fine = [trim_row(Vv) for Vv in np.round(np.arange(6.0, 15.0001, 0.01), 2)]
    table = [r for r in fine if abs(r["V"] - round(r["V"])) < 1e-9]
    ghat = NOM["g"]; qbar = Mo.QBAR; corners = list(itertools.product(KAPPA_INT, GAIN_INT))
    def qt(r, kap, g): return kap * (g * r["theta_sp_rad"] - r["theta_rad"])
    for r in fine: r["q_corners_deg_s"] = [float(np.degrees(qt(r, kap, g))) for kap, g in corners]; r["q_max_deg_s"] = max(abs(x) for x in r["q_corners_deg_s"])
    th_max = max(abs(r["theta_rad"]) for r in fine); gdev = max(abs(GAIN_INT[0] / ghat - 1), abs(GAIN_INT[1] / ghat - 1))
    q_closed = KAPPA_INT[1] * gdev * th_max; q_grid = max(r["q_max_deg_s"] for r in fine)
    fail = [r for r in fine if r["q_max_deg_s"] >= np.degrees(qbar)]
    def grid_pairs(step):
        Vs = np.round(np.arange(6.0, 15.0001, step), 2); out = []
        for Vv in Vs:
            r = next(x for x in fine if abs(x["V"] - Vv) < 1e-9)
            for (kap, g), q in zip(corners, r["q_corners_deg_s"]):
                if abs(q) >= np.degrees(qbar): out.append(dict(V=float(Vv), kappa=kap, g=g, q_deg_s=q))
        return dict(n_airspeeds=len(Vs), failing_pairs=out, n_failing_pairs=len(out), n_failing_vertices=256 * len(out), n_vertices=len(Vs) * 64 * 16)
    q_phys = (kappa_phys * gdev * th_max) if kappa_phys else None
    V_idle = float(np.sqrt(2 * (M * G - Mo.T_IDLE) / (RHO * S * NOM["CL0"])))
    A2 = dict(inputs_interior_all=bool(all(r["input_interior"] for r in fine)), smallest_input_margin=dict(theta_sp_deg=min(r["input_margin"]["theta_sp_deg"] for r in fine),
              Tc_N=min(r["input_margin"]["Tc_N"] for r in fine), Tr_N=min(r["input_margin"]["Tr_N"] for r in fine)),
              barriers_min={k: min(r["h"][k] for r in fine) for k in fine[0]["h"]},
              S_m_interior={f"m4={m4}": bool(all(min(v for kk, v in r["h"].items() if kk != "lift") > 0 and r["h4"] > m4 for r in fine)) for m4 in m4s},
              h4_min_N=min(r["h4"] for r in fine), h4_min_at_V=min(fine, key=lambda r: r["h4"])["V"],
              rate=dict(qbar_deg_s=float(np.degrees(qbar)), corners=[dict(kappa=k_, g=g_) for k_, g_ in corners], g_hat=ghat, kappa_max=KAPPA_INT[1],
                        max_abs_g_over_ghat_minus_1=gdev, max_abs_theta_t_deg=float(np.degrees(th_max)), theta_t_max_at_V=max(fine, key=lambda r: abs(r["theta_rad"]))["V"],
                        q_closed_form_deg_s=float(np.degrees(q_closed)), q_grid_max_deg_s=q_grid, holds_strictly=bool(q_grid < np.degrees(qbar)),
                        first_failing_V=(fail[0]["V"] if fail else None), last_passing_V=(max(r["V"] for r in fine if r["q_max_deg_s"] < np.degrees(qbar)) if fail else 15.0),
                        theta_t_deg_at_first_failing_V=(fail[0]["theta_deg"] if fail else None),
                        corner_values_at_15=dict(zip([f"kappa={k_:.4f},g={g_:.2f}" for k_, g_ in corners], next(r for r in fine if r["V"] == 15.0)["q_corners_deg_s"])),
                        grid_1ms=grid_pairs(1.0), grid_05ms=grid_pairs(0.5),
                        information_only_with_parameter_bound=dict(kappa_max=kappa_phys, q_closed_form_deg_s=(float(np.degrees(q_phys)) if q_phys else None),
                                                                     note="not the rule result; the parameter bound excludes an in-scope fit (rule K3)")),
              V_wing_borne_zero_rotor_alpha0=float(Mo.wing_borne_speed(NOM)), V_wing_borne_idle_rotor=V_idle,
              V_first_Tr_at_idle_on_grid=min(r["V"] for r in fine if r["Tr"] <= Mo.T_IDLE + 1e-6), max_Tc_over_kc=max(r["Tc_over_kc"] for r in fine),
              max_Tc_over_kc_at_V=max(fine, key=lambda r: r["Tc_over_kc"])["V"], max_resid=max(r["resid"] for r in fine), grid="6 to 15 m/s, step 0.01 m/s (901 points)",
              m4_values_N=list(m4s), bounds=dict(TH_MIN_deg=float(np.degrees(Mo.TH_MIN)), TH_MAX_deg=float(np.degrees(Mo.TH_MAX)), AL_MAX_deg=float(np.degrees(Mo.AL_MAX)),
                                                  GAM_deg=float(np.degrees(Mo.GAM_MAX)), KL=Mo.KL, T_IDLE=Mo.T_IDLE, ALPHA_CAP_deg=float(np.degrees(Mo.ALPHA_CAP))))
    OUT["trim_schedule"] = [{k: v for k, v in r.items() if k not in ("theta_rad", "theta_sp_rad")} for r in table]
    OUT["assumption2"] = A2
    jdump(dict(fine=fine), WORK + "trim_fine.json")
    say("Assumption 2", "inputs", A2["inputs_interior_all"], "S_m", A2["S_m_interior"], "q closed", round(A2["rate"]["q_closed_form_deg_s"], 2), "q grid", round(q_grid, 2), "first failing V", A2["rate"]["first_failing_V"])

    # ------------------------------------------------------------------ 7. archive coverage (archive.md Section 9 method), 6 processes
    Pn = {k: NOM[k] for k in ("CL0", "CLa", "CD0", "k", "k_c", "k_r", "tau_c", "tau_r")}; Pp = {k: A.NOM[k] for k in Pn}
    with mp.get_context("spawn").Pool(NPROC) as pool:
        rows = pool.map(arch_worker, [(s, dict(v4=Pn, published=Pp)) for s in (A.FLIGHTS[:2] if QUICK else A.FLIGHTS)])
    withaero = [r for r in rows if r["aero"]]
    boxes = dict(v4=TH, published=pub["Theta_a"]); cnt = {}
    for bx_name, bx in boxes.items():
        for nm in ("v4", "published"):
            for sig in ("pusher", "tsp"):
                c1 = [bx["CL0"][0] <= r["aero"][f"{nm}|{sig}"]["CL0"] <= bx["CL0"][1] for r in withaero]; c2 = [bx["CD0"][0] <= r["aero"][f"{nm}|{sig}"]["CD0"] <= bx["CD0"][1] for r in withaero]
                cnt[f"box={bx_name}|params={nm}|{sig}"] = dict(CL0_in=int(sum(c1)), CD0_in=int(sum(c2)), both_in=int(sum(a and b for a, b in zip(c1, c2))), n=len(withaero))
    flights = [dict(session=r["session"], config=r["config"], CL0=r["aero"]["v4|pusher"]["CL0"], CD0=r["aero"]["v4|pusher"]["CD0"], V_cruise=r["aero"]["v4|pusher"]["V_cruise"],
                    CL0_in=bool(TH["CL0"][0] <= r["aero"]["v4|pusher"]["CL0"] <= TH["CL0"][1]), CD0_in=bool(TH["CD0"][0] <= r["aero"]["v4|pusher"]["CD0"] <= TH["CD0"][1])) for r in withaero]
    v3c = v3["archive"]["counts_inside"]
    OUT["archive_coverage"] = dict(method="archive.md Section 9: cruise lift balance and airspeed equation per flight, k_c, C_Lalpha and k fixed at the parameter set; pusher = logged pusher command (primary), tsp = ATSP thrust setpoint",
                                   n_flights=len(rows), n_flights_with_cruise=len(withaero), flights_without_cruise=[r["session"] for r in rows if not r["aero"]],
                                   counts=cnt, flights_v5_pusher=flights, ranges_v5_pusher=dict(CL0=[min(f["CL0"] for f in flights), max(f["CL0"] for f in flights)], CD0=[min(f["CD0"] for f in flights), max(f["CD0"] for f in flights)]),
                                   v3_counts_for_comparison=dict(CL0_in=v3c["new|pusher|CL0_in"], CD0_in=v3c["new|pusher|CD0_in"], both_in=v3c["new|pusher|both_in"]),
                                   max_abs_diff_to_v3_per_flight=max(max(abs(f["aero"][f"new|pusher"]["CL0"] - r["aero"]["v4|pusher"]["CL0"]), abs(f["aero"][f"new|pusher"]["CD0"] - r["aero"]["v4|pusher"]["CD0"]))
                                                                     for r in withaero for f in v3["archive"]["flights"] if f["session"] == r["session"] and f.get("aero")))
    say("archive", cnt["box=v4|params=v4|pusher"], "diff to v3", OUT["archive_coverage"]["max_abs_diff_to_v3_per_flight"])

    # ------------------------------------------------------------------ 8. the rest of the record
    OUT["wind"] = dict(wN=W[0], wE=W[1], rule={k: WB["rule"][k]["interval_raw"] for k in ("wN", "wE")})
    OUT["attitude_fit"] = {k: {kk: vv for kk, vv in v.items() if kk != "corr_hac"} for k, v in ATT.items()}
    OUT["aero_fit"] = {k: AE[k] for k in ("CL0", "se_CL0", "CD0", "se_CD0", "k_c", "se_k_c", "k_r", "se_k_r", "CLa_flight", "se_CLa_flight", "k_flight", "se_k_flight", "k_c_from_power", "hover_throttle")}
    OUT["hover_segments"] = HOV
    OUT["transition_fits_one_parameter"] = F1
    OUT["joint_lag_fits"] = LAGF; OUT["joint_lag_profiles"] = PROFL; OUT["sim_win_equals_val_run_max_abs_J_diff"] = float(chk)
    OUT["transition_windows"] = VS0["win"]
    f2 = lambda x: f"{x:.2f}"; f3 = lambda x: f"{x:.3f}"
    b4 = lambda k: f"lower end: {R[k]['set_by']['lo']}; upper end: {R[k]['set_by']['hi']}"
    pubT = pub["Theta_a"]
    OUT["table3"] = [
        dict(parameter="m, S", estimate="8.0 kg, 0.584 m^2", interval="-", source="scale, CAD", rule="not estimated", published="-", changed="no"),
        dict(parameter="C_L0", estimate=f3(NOM["CL0"]), interval=f"{f3(TH['CL0'][0])} to {f3(TH['CL0'][1])} (+-{HALF['CL0']:.3f})", source="cruise lift balance",
             rule="R2 (a, b), R3; " + b4("CL0"), published=f"{f3(pubT['CL0'][0])} to {f3(pubT['CL0'][1])} (+-{pub['HALF']['CL0']:.3f}), estimate {f3(pub['NOM']['CL0'])}", changed="yes"),
        dict(parameter="C_Lalpha [1/rad]", estimate=f2(NOM["CLa"]), interval=f"{f2(TH['CLa'][0])} to {f2(TH['CLa'][1])} (+-25 %)", source="CFD and lifting line",
             rule=f"R4: flight interval {rCLa['interval_before_domain_clip'][0]:.2f} to {rCLa['interval_before_domain_clip'][1]:.2f} contains zero, so the stated interval is kept",
             published=f"{f2(pubT['CLa'][0])} to {f2(pubT['CLa'][1])} (+-25 %)", changed="no"),
        dict(parameter="C_D0", estimate=f3(NOM["CD0"]), interval=f"{f3(TH['CD0'][0])} to {f3(TH['CD0'][1])} (+-{HALF['CD0']:.3f})", source="airspeed equation, logged pusher",
             rule="R2 (a, b), R3; " + b4("CD0"), published=f"{f3(pubT['CD0'][0])} to {f3(pubT['CD0'][1])} (+-{pub['HALF']['CD0']:.3f}), estimate {f3(pub['NOM']['CD0'])}", changed="yes"),
        dict(parameter="k", estimate=f3(NOM["k"]), interval=f"{f3(TH['k'][0])} to {f3(TH['k'][1])} (+-25 %)", source="CFD Oswald factor",
             rule=f"R4: flight interval {rK['interval_before_domain_clip'][0]:.3f} to {rK['interval_before_domain_clip'][1]:.3f} contains zero, so the stated interval is kept",
             published=f"{f3(pubT['k'][0])} to {f3(pubT['k'][1])} (+-25 %)", changed="no"),
        dict(parameter="k_c [N]", estimate=f"{NOM['k_c']:.1f}", interval=f"{kc_lo:.1f} to {kc_hi:.1f}", source="airspeed equation, logged pusher; transition fits",
             rule="R2 (a, b, c); " + b4("k_c"), published=f"{pub['k_c_interval'][0]:.1f} to {pub['k_c_interval'][1]:.1f}, estimate {pub['NOM']['k_c']:.1f}", changed="yes"),
        dict(parameter="k_r [N]", estimate=f"{NOM['k_r']:.1f}", interval=f"{kr_lo:.1f} to {kr_hi:.1f} (+-15 %)", source="hover balance (take-off hover); transition fits",
             rule="R2 (a, b, c), R4; " + b4("k_r") + f"; final hover {HOV['final_hover']['seconds']:.1f} s, shorter than 20 s, out of scope",
             published=f"{pub['k_r_interval'][0]:.1f} to {pub['k_r_interval'][1]:.1f} (+-15 %), estimate {pub['NOM']['k_r']:.1f}", changed="estimate only"),
        dict(parameter="1/kappa [s]", estimate=f2(1.0 / NOM["kappa"]), interval=f"{tau_lo:.2f} to {tau_hi:.2f}", source="attitude fit, cruise; transition segments; PX4 parameters",
             rule=f"lower end: rule {K_branch}; upper end: R2 ({R['tau']['set_by']['hi']})", published=f"{1 / Mo.KAPPA_INT[1]:.2f} to {1 / Mo.KAPPA_INT[0]:.2f}, estimate {1 / Mo.NOM['kappa']:.2f}", changed="yes"),
        dict(parameter="g", estimate=f2(NOM["g"]), interval=f"{GAIN_INT[0]:.2f} to {GAIN_INT[1]:.2f}", source="attitude fit, cruise; transition segments",
             rule="R2 (a, b, c); " + b4("g"), published=f"{Mo.GAIN_INT[0]:.2f} to {Mo.GAIN_INT[1]:.2f}, estimate {Mo.NOM['g']:.2f}", changed="yes"),
        dict(parameter="1/lambda_c [s]", estimate="0.5", interval=f"{tc_lo:.2f} to {tc_hi:.2f}", source="assumed", rule="R4: both transition fits at the domain bound, so the stated interval stays",
             published=f"{1 / Mo.LAMC_INT[1]:.2f} to {1 / Mo.LAMC_INT[0]:.2f}", changed="no"),
        dict(parameter="1/lambda_r [s]", estimate="0.15", interval=f"{tr_lo:.3f} to {tr_hi:.3f}" if tr_lo == 0.075 else f"{tr_lo:.2f} to {tr_hi:.2f}", source="assumed; joint transition fits (rule L)",
             rule="rule L: " + ("no joint fit is in scope and identified, so the stated interval stays" if not entered else "hull of the stated interval and " + ", ".join(e["label"] for e in entered)),
             published=f"{1 / Mo.LAMR_INT[1]:.3f} to {1 / Mo.LAMR_INT[0]:.3f}", changed="no" if [tr_lo, tr_hi] == [0.075, 0.225] else "yes"),
        dict(parameter="beta_c", estimate="1", interval=f"{BETAC_INT[0]:.3f} to {BETAC_INT[1]:.3f}", source="from k_c", rule="R5", published=f"{Mo.BETAC_INT[0]:.3f} to {Mo.BETAC_INT[1]:.3f}", changed="yes"),
        dict(parameter="beta_r", estimate="1", interval=f"{BETAR_INT[0]:.3f} to {BETAR_INT[1]:.3f}", source="from k_r", rule="R5", published=f"{Mo.BETAR_INT[0]:.3f} to {Mo.BETAR_INT[1]:.3f}", changed="no"),
    ]
    OUT["changes_vs_v3"] = dict(inv_kappa=dict(v3=[v3["interval_ends"]["inv_kappa"][0], v3["interval_ends"]["inv_kappa"][1]], v4=[tau_lo, tau_hi]),
                                tau_r=dict(v3=v3["interval_ends"]["tau_r"], v3_corrected=[1.0 / v3k["LAMR_INT"][1], 1.0 / v3k["LAMR_INT"][0]], v4=[tr_lo, tr_hi]),
                                rule_text=["R2: R^2 > 0 applied to the transition fits (pooled)", "R2 (c): hover segments need 20 s (archive.py)", "R4: zero condition for C_Lalpha and k stated",
                                           "R6: every time constant rounded to 0.01 s", "domain completion replaced by rules K and L"])
    import rule_v5; rule_v5.apply_v5(OUT)                  # v5: P1 and P2 (rule_v5.py)
    OUT["runtime_s"] = time.time() - T0
    jdump(OUT, OUTF); say("written", OUTF)

if __name__ == "__main__":
    main()
