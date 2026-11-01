"""Algorithm 1 (lines 1 to 12) on the corrected model class results/v5/ident_v5.json, controller M1 of WRITING_GUIDE G.1
(measured lift and drag, common pitch gain, gated bypass, two-stage QP), with M3 (3 N lift tightening) as the worked case
of Corollary 2.  Writes only into results/v5/ (synth_v5_work/, synth_v5.json, controller_v5.json).
v5: copy of code_v4/synth_v4.py.  The rules S0 to S12 below are the v4 rules, word for word except the file names.
The only new input is the model class results/v5/ident_v5.json: the v4 intervals with P1 (1/lambda_r in [0.075, 0.225] s)
and P2 (lower end of 1/kappa = 0.16 s, so kappa <= 6.25 1/s), key rule_v5 of that file.  Reads results/v4/synth_v4.json
(read only) for the v4 column of the comparison table.  Implementation note (no rule changed): the pools use at most
5 workers (6 processes with the parent); the work is still cut into 4 x 6 chunks as in v4, so the seeds of S9 are those of v4.

RULES (v5).  Written here before this script computed any number.  No interval or bound is changed by any rule.
 S0 Inputs.  Model class: the main keys of results/v5/ident_v5.json, read by code_v5/model.py.  Bounds (pitch -15/20 deg,
    alpha 5 deg, flight path +-15 deg, kappa_L 0.15, qbar 40 deg/s), T_idle 10 N, alpha cap 0 deg and the input box U
    (k_c, k_r of ident_v5) are those of the submitted code.  Controller M1: measured-lift rows, m_4 = 0.  M3: m_4 = 3 N.
 S1 Line 2 (trims, Assumption 2).  Definition 1 at the nominal parameters, theta_sp^t = theta^t / g_hat.  g_hat starts at
    the nominal attitude-loop gain (submitted rule).  Assumption 2 is checked on the 0.01 m/s airspeed grid 6..15 m/s:
    trim inputs strictly inside U; trim strictly inside S_m for m_4 = 0 and 3 N; q^t = max |kappa (g theta_sp^t - theta^t)|
    over the four (kappa, g) corners strictly below qbar.  If only the rate check fails, remedy (a): g_hat = midpoint of the
    g interval (it minimises max |g/g_hat - 1|).  Then the check is repeated.  If any check still fails, stop.
    Lemma 1: condition (eq:mono) at the nominal polar on 91 airspeeds x 121 angles, for alpha in [-15, 0] deg (the
    hypothesis interval [alpha_l, alpha_t]) and for |alpha| <= 15 deg (the text); T_r(-15 deg) >= T_idle at every airspeed.
 S2 Lines 3 to 6 (vertex family, K, alpha_max, design loop).  Lemma 2 family on the 1 m/s grid: 10 airspeeds x 64 loop
    corners x 16 local aero corners = 10240 vertices, scaled coordinates of synth_final.py.  K = LQR at the nominal cruise
    vertex, Q = diag(4, 25, 0.5, 0.05, 0.05), R = s diag(4, 1, 1).  Common P test = synth_final.feasible (min tr P,
    1e-3 I <= P <= 1e4 I, A'P + PA + 2 alpha P <= -1e-3 I, Clarabel; optimal or optimal_inaccurate = feasible).
    Design loop (remedy (b)): s = 1, 2, 4, ..., 1024.  The smallest s with a common P at alpha = 0 is used; if none, stop.
    The scales may be solved in parallel; the choice is the same as in a sequential loop.  alpha_max: 5 bisection steps
    on [0, 1] (synth_final.py).
 S3 Line 7 (P).  Proposition 3 as written: maximise log det Q; vertex LMIs A Q + Q A' + 2 alpha Q <= -1e-4 I
    (+ eps delta^2 Q + eps^-1 E E' in pass 2); pairs: (K_k, d_k) with d_k the smallest input margin over the 46-point grid;
    (nu_g, qbar - q^t) for g = g_lo, g_hi; (nu_j(rho), b_j(rho)) of the five affine barriers at the 46 grid airspeeds;
    lift (-grad h_4(x^t), b_4 - m_4 - mu_4/2) at the 46 airspeeds, m_4 = 0.  mu_4 in the SDP: 0 in pass 1; in pass 2 the
    rule-S5 curvature bound of the pass-1 P.  Pass 1: alpha_d = alpha_max/2 (alpha_max/4 if infeasible), no remainder.
    delta_rho, delta_P: synth_final.py sampling (0.5 m/s grid, 5 interior airspeeds per interval, every 7th loop corner,
    16 aero corners) times 1.1.  Verified rate: 8 bisection steps on [0, alpha_d] of max_i lambda_max(M_i) < 0 on the
    0.5 m/s grid, eps on the 80-point log grid 1e-4 to 1e4.  Pass 2: remainder term at alpha_t = min(0.15, alpha_max/2) with
    the pass-1 eps; delta_P recomputed; bisection on [0, 1.5 alpha_t].  Final P from pass 2 if verified, else pass 1.
    If no rate is verified, the next R_u scale of S2 is used (Section 5 text).
 Implementation note added after the first volume run (no rule changed): Clarabel stops with InsufficientProgress on
    the exponential-cone form of log det; the volume SDP therefore maximises det(Q)^(1/5) in its PSD and power-cone form,
    which has the same maximiser (code_v5/cert_v5.volume_sdp).
 S4 Proposition 1 check at the final (P, alpha, eps, delta_P): eq:Mi on all vertices of the 1 m/s and 0.5 m/s grids;
    A'P + PA + 2 alpha P < 0 on the 0.1 m/s grid (93184 vertices, no remainder term).
 S5 Line 8 (c_sat, c_safe, c*, c).  Lemma 4 (eq:csat) with d_k, q^t over the 0.01 m/s grid and nu_g = kappa_hi (g K_1' + e_3).
    Lemma 5: affine conditions over the 0.01 m/s grid.  mu_4 = smallest mu >= 0 with x'(grad^2 h_4)(xi) x >= -mu x'P x on
    T(c_sat): grad^2 h_4 is affine in five entries (rho_a S C_L(alpha), rho_a V S C_Lalpha, -T_r cos alpha, -sin alpha,
    (1 - kappa_L) m g cos gamma); lambda_min(P^-1/2 H P^-1/2) is concave in H, so its minimum over the box of these entries
    is at one of its 32 corners; the box comes from the ranges of V, alpha, T_r, gamma over T(c_sat) (Lemma 3, 0.01 m/s
    grid, nominal polar).  Lift condition (eq:lift_incl) on the 0.01 m/s grid for m_4 = 0 and m_4 = 3 N, solved exactly as a
    quadratic in sqrt(c), and counted only up to c_sat.  c_safe = largest c meeting the six conditions (m_4 = 0);
    c* = min(c_sat, c_safe).  Operating level c = 0.5 c*.  It must satisfy c < c_safe for m_4 = 0 and for m_4 = 3 N;
    otherwise c = 0.5 min(c*, c_safe(m_4 = 3)).  Half extents sqrt(c (P^-1)_ii).
 S6 Lines 9 and 10 (gains, thresholds).  Lemma 6 at level c on the gains2.py tube (46 airspeeds x 600, exact schedule trim,
    half on the boundary of L_P(c), seed 5), u_des = u^t - K x~.  h_j^min in closed form: j = 1, 2, 3, 5, 6 by Lemma 3 on the
    0.01 m/s grid; lift by the Lemma 5 bound min_rho (b_4 - sqrt(c nu_4'P^-1 nu_4) - mu_4 c/2).  M_j = largest |hdot_j| over
    the samples, the row corners of Z and the 8 corners of the Theta_a hull at each sample's alpha.  a_j = 1.2 M_j/h_j^min
    (j = 1, 2, 3); flight path a_{j,1} = max(2 M_{j,1}/h_j^min, 5), psi_j^min and M_{j,2} sampled likewise,
    a_{j,2} = 1.2 M_{j,2}/psi_j^min; lift a_4 = 1.2 M_4/(h_4^min - m_4), threshold m_4 + M_4/a_4, for m_4 = 0 (M1) and 3 N
    (M3).  Pitch: a* = kappa_hi (1 - g_lo/g_hi) max(theta_max, |theta_min|)/(theta_max - theta_min);
    a_1 = a_2 = (floor(100 max(a*, a_1^L6, a_2^L6)) + 1)/100, the next 0.01 strictly above.  Remark rem:pitchrate in closed
    form and on the actual rows (0.05 deg grid).
 S7 Idleness (sim3_meas.verify_idle_meas): 20000 fresh tube samples on the interpolated 91-point schedule (seed 21 nominal
    plant, seed 31 random plants in Theta_a), M1 and M3, every row (barrier, rate, box) at u_des, measured (c_L, c_D) of
    the sample's plant.
 S8 Line 11 (hard-QP feasibility, M1 rows + rate rows + box, LP feasibility by HiGHS).  (A) 4000 samples of S
    (feas_lib.sample_S, seed 21; psi_5, psi_6 >= 0 with the M1 gains), measured coefficients of the nominal polar;
    (A') the same states, each with a random plant in Theta_a (seed 22); (B) the schedule x^t(rho) on the 0.01 m/s grid.
    Infeasible states: V, gamma, theta, alpha, T_c, T_r, h_4, distance to the schedule, IIS families, removal families, t*.
 S9 Corollary 2 for M3.  Lift shortfall parts (Dh, Dhdot) as sim3_meas.shortfall_parts_HT: max over the loop corners, the
    C_Lalpha ends, the 8 input vertices, the 16 error-box vertices and 4 random interior points; states: the 4000 S samples
    of S8 and 4000 tube samples at level c with random plants in Theta_a (seed 77).  Accelerometer error 0.05 g per axis.
    Thrust-state error (e_c, e_r): largest |T^ - T_z| between the nominal actuator-model estimate and the actuator models at
    the Z grid (5 rates x 2 gains per channel), driven by sat(u^t - K x~) along the nominal front and back transitions on the
    nominal plant (16 s, 10 s smooth step, 50 Hz).  H_T is assumed (its excess is not computed here).  Coverage by first-order
    scaling (meas_family.md): budget a_4 m_4; accelerometer alone budget/delta_per_g; with the thrust error
    (budget - delta_T)/delta_per_g.
 S10 Nominal-polar rows (response letter).  Lift parts of the shortfall of the nominal-polar lift row against the true
    polar: Dh = max(h_4^nom - h_4^true), Dhdot = max(hdot_4^nom - hdot_4^true), true (C_L, C_D, C_Lalpha) at the 8 corners of
    the Theta_a hull at alpha, loop corners of the lift family, the 8 input vertices, states of S9.  (i) m_4 = Dh + Dhdot/a_4
    at the M1 lift gain; (ii) the Lemma 6 fixed point m_4 = (Dh + Dhdot h_0/(1.2 M_4))/(1 + Dhdot/(1.2 M_4)), h_0 = h_4^min.
 S11 Constraint generation (code/scal_cg.py method) on the pass-2 SDP at the final (alpha_t, eps, delta_P input, pairs):
    start with the nominal model and the 20 one-at-a-time extremes at 15 m/s; add per grid airspeed the most violated
    vertex; repeat until no vertex of the 10240 is violated.  Report the active vertices, the solves, and eq:Mi on all
    10240 and 19456 vertices for the resulting P (delta_P recomputed, alpha bisected as in S3).
 S12 Proposition 4.  max_rho ||dx^t/drho||_P (exact trim, 1801 points, one-sided differences); ||f(x^t, u^t; nominal)||_P on
    the interpolated schedule (2001 points; contains the g_hat trim bias); max over the 2^10 corners of the aero and loop
    boxes of ||b||_P on the exact trim (91 airspeeds); budget alpha sqrt(c); admissible |rho_dot| =
    (alpha sqrt(c) - nominal residual)/max ||dx^t/drho||_P; ratio of the corner bias to the budget.
Usage (from code_v5, venv python, OPENBLAS_NUM_THREADS=1):
  python -B synth_v5.py trim | lmi0 <s> | lmibis <s> | volume | verify | region | feas | cor2 | cg | prop4 | report
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, sys, os, time, itertools, numpy as np
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from scipy.optimize import brentq
from model import *
import model as MD
import cert_v5 as C

RES = IFAC + "results/v5/"; WORK = RES + "synth_v5_work/"
os.makedirs(WORK, exist_ok=True)
NPROC = int(os.environ.get("V5_NPROC", 5))            # pool workers: at most 5, so at most 6 processes with the parent
NCHUNK = 6                                            # chunking of the v4 runs (4 x 6 chunks); fixes the S9 seeds
M4_TIGHT = 3.0
SCALES = [2.0 ** k for k in range(11)]               # design loop of S2: 1, 2, 4, ..., 1024

def _js(o):
    if isinstance(o, np.ndarray): return o.tolist()
    if hasattr(o, "item"): return o.item()
    if isinstance(o, tuple): return list(o)
    return str(o)
def jdump(obj, name): json.dump(obj, open(WORK + name, "w"), indent=1, default=_js)
def jload(name): return json.load(open(WORK + name))
def tag_of(s): return f"R{s:g}"

def load_ghat():
    """g_hat fixed in the trim stage (rule S1)."""
    MD.set_ghat(jload("trim.json")["g_hat_used"]); return MD.G_HAT

# ================================================================== S1: trims, Assumption 2, Lemma 1
def q_corners(V, g_hat):
    xt, ut = MD.trim_sched(V, g_hat); return {(k, g): k * (g * ut[0] - xt[2]) for k in KAPPA_INT for g in GAIN_INT}

def assumption2(g_hat):
    Vf = C.VFINE; rows = []; qmax = 0.0; qarg = None
    for V in Vf:
        xt, ut = MD.trim_sched(V, g_hat); hb = barriers(xt, NOM); qc = q_corners(V, g_hat); q = max(abs(v) for v in qc.values())
        if q > qmax: qmax, qarg = q, (float(V), max(qc, key=lambda kk: abs(qc[kk])))
        rows.append(dict(V=float(V), u_margin=[float(min(ut[j] - U_MIN[j], U_MAX[j] - ut[j])) for j in range(3)], h={k: float(v) for k, v in hb.items()}, q=float(q),
                         resid=float(np.abs(f(xt, trim(V, NOM)[1], NOM)).max())))
    ok_u = all(min(r["u_margin"]) > 0 for r in rows)
    ok_S = {f"m4={m4}": bool(all(min(r["h"][k] for k in ["th_hi", "th_lo", "al", "gam_hi", "gam_lo"]) > 0 and r["h"]["lift"] > m4 for r in rows)) for m4 in (0.0, M4_TIGHT)}
    ok_q = bool(qmax < QBAR)
    fail = [r["V"] for r in rows if r["q"] >= QBAR]
    th_max = max(abs(MD.trim_sched(V, g_hat)[0][2]) for V in Vf); gfac = max(abs(GAIN_INT[0] / g_hat - 1), abs(GAIN_INT[1] / g_hat - 1))
    return dict(g_hat=float(g_hat), inputs_interior=bool(ok_u), state_in_interior_of_S_m=ok_S, rate_strict_at_trim=ok_q,
                holds=bool(ok_u and all(ok_S.values()) and ok_q),
                min_input_margin=dict(theta_sp_deg=float(np.degrees(min(r["u_margin"][0] for r in rows))), Tc_N=min(r["u_margin"][1] for r in rows), Tr_N=min(r["u_margin"][2] for r in rows)),
                min_h={k: float(min(r["h"][k] for r in rows)) for k in rows[0]["h"]}, min_h4_minus_3=float(min(r["h"]["lift"] for r in rows) - M4_TIGHT),
                q_t_max_degps=float(np.degrees(qmax)), q_t_at=dict(V=qarg[0], kappa=float(qarg[1][0]), g=float(qarg[1][1])),
                q_closed_form_degps=float(np.degrees(KAPPA_INT[1] * gfac * th_max)), max_abs_g_over_ghat_minus_1=float(gfac), max_abs_theta_t_deg=float(np.degrees(th_max)),
                rate_first_failing_V=(min(fail) if fail else None), n_failing_grid_points=len(fail), qbar_degps=float(np.degrees(QBAR)),
                max_trim_resid_nominal_equilibrium=float(max(r["resid"] for r in rows)), grid="6 to 15 m/s, 0.01 m/s (901 points)")

def stage_trim():
    out = {}
    g0 = float(NOM["g"]); a0 = assumption2(g0); out["submitted_rule"] = a0
    print("Assumption 2 with g_hat = nominal g:", {k: a0[k] for k in ["g_hat", "inputs_interior", "state_in_interior_of_S_m", "rate_strict_at_trim", "q_t_max_degps"]}, flush=True)
    g_used = g0; out["remedy_a"] = None
    if not a0["holds"]:
        if a0["inputs_interior"] and all(a0["state_in_interior_of_S_m"].values()) and not a0["rate_strict_at_trim"]:
            g_used = 0.5 * (GAIN_INT[0] + GAIN_INT[1]); a1 = assumption2(g_used); out["remedy_a"] = a1
            print("remedy (a): g_hat =", g_used, {k: a1[k] for k in ["inputs_interior", "state_in_interior_of_S_m", "rate_strict_at_trim", "q_t_max_degps"]}, flush=True)
            out["holds_after_remedy"] = a1["holds"]
        else: out["holds_after_remedy"] = False
    else: out["holds_after_remedy"] = True
    out["g_hat_used"] = g_used
    MD.set_ghat(g_used)
    # trim table (0.5 m/s) with the g_hat used
    tab = []
    for V in np.arange(6.0, 15.01, 0.5):
        xt, ut = MD.trim_sched(V); tab.append(dict(V=float(V), alpha_deg=float(np.degrees(xt[2] - xt[1])), theta_deg=float(np.degrees(xt[2])), Tc=float(xt[3]), Tr=float(xt[4]),
                                                  thsp_deg=float(np.degrees(ut[0])), h4=float(barriers(xt, NOM)["lift"]), q_degps=float(np.degrees(max(abs(v) for v in q_corners(V, g_used).values())))))
    out["trim_table_0p5"] = tab
    # Lemma 1, condition (eq:mono)
    def mono(lo_deg, hi_deg):
        worst, arg = np.inf, None
        for V in np.linspace(C.V0, C.VC, 91):
            for al in np.radians(np.linspace(lo_deg, hi_deg, 121)):
                qb = 0.5 * RHO * V ** 2; L, D = aero(V, al, NOM); CL = NOM["CL0"] + NOM["CLa"] * al; dD = qb * S * 2 * NOM["k"] * CL * NOM["CLa"]
                lhs = qb * S * NOM["CLa"] * np.cos(al); rhs = D * np.cos(al) + abs(np.sin(al)) * (abs(M * G - L) + abs(dD))
                r_ = lhs / rhs if rhs > 0 else np.inf
                if r_ < worst: worst, arg = r_, (float(V), float(np.degrees(al)))
        return dict(min_ratio=float(worst), at_V_alphadeg=arg, holds=bool(worst > 1))
    def Tr_of(V, al):
        L, D = aero(V, al, NOM); return (M * G - L) * np.cos(al) - D * np.sin(al)
    out["lemma1"] = dict(alpha_m15_to_0=mono(-15.0, 0.0), alpha_abs_le_15=mono(-15.0, 15.0), alpha_abs_le_5=mono(-5.0, 5.0),
                         Tr_at_m15_min_N=float(min(Tr_of(V, np.radians(-15.0)) for V in np.linspace(C.V0, C.VC, 91))),
                         note="ratio of the left side to the right side of (eq:mono); it holds where the ratio exceeds 1")
    out["lemma1"]["Tr_at_m15_ge_Tidle"] = bool(out["lemma1"]["Tr_at_m15_min_N"] >= T_IDLE)
    out["V_wb_idle"] = float(brentq(lambda V: (M * G - aero(V, ALPHA_CAP, NOM)[0]) * np.cos(ALPHA_CAP) - aero(V, ALPHA_CAP, NOM)[1] * np.sin(ALPHA_CAP) - T_IDLE, 6.0, 15.0))
    out["V_wb_zero_rotor_alpha0"] = float(wing_borne_speed(NOM))
    out["trim_lift_margin_min_N"] = float(min(barriers(MD.trim_sched(V)[0], NOM)["lift"] for V in C.VFINE))
    jdump(out, "trim.json"); print("g_hat used:", g_used, "| Lemma 1:", out["lemma1"], "| V_wb", out["V_wb_idle"], flush=True)

# ================================================================== S2: vertex family, K, design loop, alpha_max
def stage_lmi0(s):
    load_ghat(); t0 = time.time(); verts, idx = C.family(C.V_VERT, with_index=True); tb = time.time() - t0
    Kbar, K = C.lqr(s); Acls = C.closed_loop(verts, Kbar)
    ev = np.linalg.eigvals(Acls).real.max(axis=1); iw = int(np.argmax(ev))
    xc = MD.trim_sched(C.VC)[0]; x6 = MD.trim_sched(C.V0)[0]
    res = dict(rscale=s, n_vert=len(verts), build_s=tb, K=K, Kbar=Kbar, wc_eig=float(ev.max()), n_unstable=int((ev >= 0).sum()),
               wc_vertex=dict(V=idx[iw][0], loop_corner=C.ACT_CORNERS[idx[iw][1]], aero_corner=idx[iw][2]),
               eig_by_V={str(V): float(ev[[i for i in range(len(ev)) if idx[i][0] == V]].max()) for V in C.V_VERT},
               aero_int_cruise=C.aero_intervals(xc[2] - xc[1]), aero_int_6=C.aero_intervals(x6[2] - x6[1]))
    print(f"s={s:g}: {len(verts)} vertices ({tb:.0f} s), slowest vertex mode {ev.max():.4f}", flush=True)
    P0, st, dt = C.lmi_feasible(Acls, 0.0); res["alpha0"] = dict(status=st, time_s=dt, feasible=P0 is not None)
    print(f"s={s:g}: common P at alpha = 0: {st} ({dt:.0f} s)", flush=True)
    jdump(res, f"lmi0_{tag_of(s)}.json")
    if P0 is not None: np.savez(WORK + f"lmi0_{tag_of(s)}.npz", K=K, Kbar=Kbar, P0_bar=P0)

def stage_lmibis(s):
    load_ghat(); verts = C.family(C.V_VERT); Kbar, K = C.lqr(s); Acls = C.closed_loop(verts, Kbar)
    lo, hi = 0.0, 1.0; Pb = np.load(WORK + f"lmi0_{tag_of(s)}.npz")["P0_bar"]; solves = []
    for _ in range(5):
        mid = 0.5 * (lo + hi); Pm, st, dt = C.lmi_feasible(Acls, mid); solves.append(dict(alpha=mid, status=st, time_s=dt)); print(f"  alpha {mid:.4f}: {st} ({dt:.0f} s)", flush=True)
        if Pm is not None: lo, Pb = mid, Pm
        else: hi = mid
    res = dict(rscale=s, alpha_max=lo, alpha_next_infeasible=hi, solves=solves); jdump(res, f"lmibis_{tag_of(s)}.json")
    np.savez(WORK + f"lmibis_{tag_of(s)}.npz", K=K, Kbar=Kbar, P_alpha_max_bar=Pb); print(f"s={s:g}: alpha_max = {lo}", flush=True)

def chosen_scale():
    """smallest s of the design loop with a common P at alpha = 0 (rule S2)."""
    for s in SCALES:
        fn = WORK + f"lmi0_{tag_of(s)}.json"
        if not os.path.exists(fn): return None
        if jload(f"lmi0_{tag_of(s)}.json")["alpha0"]["feasible"]: return s
    return None


# ================================================================== region helpers (Lemmas 3, 4, 5; rule S5)
NU_AFF = dict(th_hi=C.e5[2], th_lo=-C.e5[2], al=C.e5[2] - C.e5[1], gam_hi=C.e5[1], gam_lo=-C.e5[1])
def b_aff(nm, xt):
    return dict(th_hi=TH_MAX - xt[2], th_lo=xt[2] - TH_MIN, al=AL_MAX - (xt[2] - xt[1]), gam_hi=GAM_MAX - xt[1], gam_lo=xt[1] - GAM_MIN)[nm]
_SCHED = {}
def sched(grid_key="fine"):
    if grid_key not in _SCHED:
        grid = C.VFINE if grid_key == "fine" else C.V46
        _SCHED[grid_key] = (np.array(grid, float), np.array([MD.trim_sched(V)[0] for V in grid]), np.array([MD.trim_sched(V)[1] for V in grid]))
    return _SCHED[grid_key]
def q_t_value(grid_key="fine"):
    R, XT, UT = sched(grid_key)
    return float(max(abs(k * (g * u[0] - x[2])) for x, u in zip(XT, UT) for k in KAPPA_INT for g in GAIN_INT))

def c_sat_of(P, K, grid_key="fine"):
    Pinv = np.linalg.inv(P); R, XT, UT = sched(grid_key); lim = {}
    d = np.array([[min(u[j] - U_MIN[j], U_MAX[j] - u[j]) for j in range(3)] for u in UT]).min(axis=0)
    for j, nm in enumerate(["theta_sp", "Tc_cmd", "Tr_cmd"]): lim[f"sat_{nm}"] = float(d[j] ** 2 / (K[j] @ Pinv @ K[j]))
    qt = q_t_value(grid_key)
    for g in GAIN_INT:
        nu = KAPPA_INT[1] * (g * K[0] + C.e5[2]); lim[f"rate_g{g:g}"] = float((QBAR - qt) ** 2 / (nu @ Pinv @ nu)) if QBAR > qt else 0.0
    return float(min(lim.values())), lim, dict(d=d.tolist(), q_t=qt)

def ranges_over_tube(P, c, grid_key="fine"):
    """ranges of V, alpha, T_r, gamma over T(c) = U_rho x^t(rho) + L_P(c) (Lemma 3)."""
    Pinv = np.linalg.inv(P); R, XT, UT = sched(grid_key); ext = lambda nu: np.sqrt(c * nu @ Pinv @ nu)
    eV, eA, eT, eG = ext(C.e5[0]), ext(C.e5[2] - C.e5[1]), ext(C.e5[4]), ext(C.e5[1])
    al_t = XT[:, 2] - XT[:, 1]
    return dict(V=(float(R.min() - eV), float(R.max() + eV)), alpha=(float(al_t.min() - eA), float(al_t.max() + eA)),
                Tr=(float(XT[:, 4].min() - eT), float(XT[:, 4].max() + eT)), gamma=(float(XT[:, 1].min() - eG), float(XT[:, 1].max() + eG)))

def mu4_of(P, c):
    """rule S5: curvature bound of h_4 on T(c), corner bound over the box of the five Hessian entries."""
    rg = ranges_over_tube(P, c); Ps = np.real(__import__("scipy.linalg", fromlist=["sqrtm"]).sqrtm(np.linalg.inv(P)))
    al_lo, al_hi = rg["alpha"]; V_lo, V_hi = rg["V"]; T_lo, T_hi = rg["Tr"]; g_lo, g_hi = rg["gamma"]
    cos_al = [np.cos(al_lo), np.cos(al_hi)] + ([1.0] if al_lo < 0 < al_hi else [])
    cos_g = [np.cos(g_lo), np.cos(g_hi)] + ([1.0] if g_lo < 0 < g_hi else [])
    p1 = [RHO * S * (NOM["CL0"] + NOM["CLa"] * a) for a in (al_lo, al_hi)]
    p2 = [RHO * v * S * NOM["CLa"] for v in (max(V_lo, 1.0), V_hi)]
    p3v = [-t * ca for t in (T_lo, T_hi) for ca in cos_al]; p3 = [min(p3v), max(p3v)]
    p4 = [-np.sin(al_hi), -np.sin(al_lo)]
    p5 = [(1 - KL) * M * G * min(cos_g), (1 - KL) * M * G * max(cos_g)]
    d = np.array([0, -1.0, 1.0, 0, 0]); e0, e1, e4 = C.e5[0], C.e5[1], C.e5[4]
    worst = np.inf; arg = None
    for q in itertools.product(p1, p2, p3, p4, p5):
        H = q[0] * np.outer(e0, e0) + q[1] * (np.outer(e0, d) + np.outer(d, e0)) + q[2] * np.outer(d, d) + q[3] * (np.outer(e4, d) + np.outer(d, e4)) + q[4] * np.outer(e1, e1)
        lm = float(np.linalg.eigvalsh(Ps @ H @ Ps)[0])
        if lm < worst: worst, arg = lm, [float(v) for v in q]
    return float(max(0.0, -worst)), dict(ranges=rg, lambda_min=worst, at_corner=arg, entry_box=dict(p1=p1, p2=p2, p3=p3, p4=p4, p5=p5))

def c_safe_of(P, c_sat, mu4, m4, grid_key="fine"):
    Pinv = np.linalg.inv(P); R, XT, UT = sched(grid_key); lim = {}; ok_b = True
    for nm, nu in NU_AFF.items():
        b = np.array([b_aff(nm, x) for x in XT]); ok_b &= bool((b > 0).all()); lim[nm] = float((b ** 2).min() / (nu @ Pinv @ nu))
    best = np.inf
    for x in XT:
        b = barriers(x, NOM)["lift"] - m4; gl = grad_lift(x, NOM); s_ = np.sqrt(gl @ Pinv @ gl)
        if b <= 0: best = 0.0; break
        y = (b / s_) if mu4 <= 0 else (-s_ + np.sqrt(s_ ** 2 + 2 * mu4 * b)) / mu4
        best = min(best, y ** 2)
    lim["lift_raw"] = float(best); lim["lift"] = float(min(best, c_sat))
    c_safe = float(min(v for k, v in lim.items() if k != "lift_raw"))
    return c_safe, lim, ok_b

def h4min_closed(P, c, mu4, grid_key="fine"):
    Pinv = np.linalg.inv(P); R, XT, UT = sched(grid_key)
    v = [barriers(x, NOM)["lift"] - np.sqrt(c * grad_lift(x, NOM) @ Pinv @ grad_lift(x, NOM)) - 0.5 * mu4 * c for x in XT]
    i = int(np.argmin(v)); return float(v[i]), float(R[i])
def haff_min_closed(P, c, nm, grid_key="fine"):
    Pinv = np.linalg.inv(P); R, XT, UT = sched(grid_key); nu = NU_AFF[nm]
    v = np.array([b_aff(nm, x) for x in XT]) - np.sqrt(c * nu @ Pinv @ nu); i = int(np.argmin(v)); return float(v[i]), float(R[i])

def physP(Pbar): return C.Di.T @ Pbar @ C.Di

# ================================================================== S3: volume SDP (Proposition 3), passes 1 and 2
def inclusion_pairs(K, mu4, m4=0.0):
    pairs = []; R, XT, UT = sched("46")
    d = np.array([[min(u[j] - U_MIN[j], U_MAX[j] - u[j]) for j in range(3)] for u in UT]).min(axis=0)
    for j, nm in enumerate(["theta_sp", "Tc_cmd", "Tr_cmd"]): pairs.append((K[j], float(d[j]), f"sat_{nm}"))
    qt = q_t_value("fine")
    for g in GAIN_INT: pairs.append((KAPPA_INT[1] * (g * K[0] + C.e5[2]), float(QBAR - qt), f"rate_g{g:g}"))
    for V, xt in zip(R, XT):
        for nm, nu in NU_AFF.items(): pairs.append((nu, float(b_aff(nm, xt)), f"{nm}@{V:.1f}"))
        pairs.append((grad_lift(xt, NOM), float(barriers(xt, NOM)["lift"] - m4 - 0.5 * mu4), f"lift@{V:.1f}"))
    return pairs

def stage_volume():
    load_ghat(); s = chosen_scale(); assert s is not None, "no scale with a common P"
    B = jload(f"lmibis_{tag_of(s)}.json"); Z = np.load(WORK + f"lmibis_{tag_of(s)}.npz"); K, Kbar = Z["K"], Z["Kbar"]; alpha_max = B["alpha_max"]
    out = dict(rscale=s, alpha_max=alpha_max, objective="log det Q (Proposition 3 as written)")
    t0 = time.time(); verts = C.family(C.V_VERT); Acls = C.closed_loop(verts, Kbar)
    verts_f = C.family(C.GRID_FINE); AclsT = C.closed_loop(verts_f, Kbar); rs = C.remainder_samples(Kbar); np.save(WORK + "remainder_samples.npy", np.array(rs))
    pairs1 = inclusion_pairs(K, 0.0); out["pairs_pass1"] = dict(n=len(pairs1), nonpositive_b=[(nm, b) for _, b, nm in pairs1 if b <= 0], mu4=0.0, m4=0.0)
    a1 = 0.5 * alpha_max; Qv, st, dt = C.volume_sdp(Acls, a1, pairs1); out["pass1"] = dict(alpha_d=a1, status=st, time_s=dt); print(f"pass 1 alpha_d {a1}: {st} ({dt:.0f} s)", flush=True)
    if Qv is None:
        a1 = 0.25 * alpha_max; Qv, st, dt = C.volume_sdp(Acls, a1, pairs1); out["pass1_retry"] = dict(alpha_d=a1, status=st, time_s=dt); print(f"pass 1 retry alpha_d {a1}: {st}", flush=True)
    if Qv is None: jdump(out, "volume.json"); print("volume SDP failed"); return
    Pbar1 = np.linalg.inv(Qv); d_rho, dP1 = C.delta_from_samples(rs, Qv)
    av, ev_, v0 = C.bisect_verified(AclsT, Pbar1, dP1, a1)
    P1 = physP(Pbar1); cs1, _, _ = c_sat_of(P1, K); mu4_1, mu_info1 = mu4_of(P1, cs1)
    out["pass1"].update(delta_rho=d_rho, delta_P=dP1, verified_alpha=av, eps=ev_, verify_at_0=v0, n_rem_samples=len(rs), n_vert_fine=len(AclsT), c_sat=cs1, mu4=mu4_1, mu4_info=mu_info1)
    print(f"pass 1: delta_rho {d_rho:.4f}, delta_P {dP1:.4f}, verified alpha {av}, eps {ev_}, c_sat {cs1:.4f}, mu4 {mu4_1:.4f}", flush=True)
    np.savez(WORK + "volume_pass1.npz", Qv=Qv, Pbar=Pbar1)
    final = None
    if av is not None:
        alpha_t = min(0.15, 0.5 * alpha_max); pairs2 = inclusion_pairs(K, mu4_1); out["alpha_t"] = alpha_t
        out["pairs_pass2"] = dict(n=len(pairs2), nonpositive_b=[(nm, b) for _, b, nm in pairs2 if b <= 0], mu4=mu4_1, m4=0.0)
        Qv2, st, dt = C.volume_sdp(Acls, alpha_t, pairs2, eps=ev_, dP=dP1); out["pass2"] = dict(alpha_d=alpha_t, status=st, time_s=dt, eps_in=ev_, delta_P_in=dP1)
        print(f"pass 2 alpha_t {alpha_t}: {st} ({dt:.0f} s)", flush=True)
        if Qv2 is not None:
            Pbar2 = np.linalg.inv(Qv2); _, dP2 = C.delta_from_samples(rs, Qv2); av2, ev2, v02 = C.bisect_verified(AclsT, Pbar2, dP2, 1.5 * alpha_t)
            out["pass2"].update(delta_P=dP2, verified_alpha=av2, eps=ev2, verify_at_0=v02); np.savez(WORK + "volume_pass2.npz", Qv=Qv2, Pbar=Pbar2)
            print(f"pass 2: delta_P {dP2:.4f}, verified alpha {av2}, eps {ev2}", flush=True)
            if av2 is not None: final = dict(Pbar=Pbar2, alpha=av2, alpha_d=alpha_t, eps=ev2, delta_P=dP2, delta_rho=d_rho, source="pass2", mu4_sdp=mu4_1, pairs=pairs2)
        if final is None: final = dict(Pbar=Pbar1, alpha=av, alpha_d=a1, eps=ev_, delta_P=dP1, delta_rho=d_rho, source="pass1", mu4_sdp=0.0, pairs=pairs1)
    if final is None: out["final"] = None; jdump(out, "volume.json"); print("no verified rate: next R_u scale (rule S3)"); return
    P = physP(final["Pbar"]); Qf = np.linalg.inv(final["Pbar"])
    out["final"] = {k: v for k, v in final.items() if k not in ("Pbar", "pairs")}; out["final"]["cond_Pbar"] = float(np.linalg.cond(final["Pbar"]))
    out["tight_pairs"] = sorted([(float(b ** 2 - (C.Dsc @ a) @ Qf @ (C.Dsc @ a)), nm) for a, b, nm in final["pairs"]])[:10]
    out["time_s"] = time.time() - t0
    np.savez(WORK + "volume_final.npz", Pbar=final["Pbar"], P=P, K=K, Kbar=Kbar); jdump(out, "volume.json"); print("volume stage saved", flush=True)

# ================================================================== S4: Proposition 1 check
def stage_verify():
    load_ghat(); Vo = jload("volume.json"); Z = np.load(WORK + "volume_final.npz"); Pbar, Kbar = Z["Pbar"], Z["Kbar"]
    fin = Vo["final"]; alpha, eps, dP = fin["alpha"], fin["eps"], fin["delta_P"]; out = dict(alpha=alpha, eps=eps, delta_P=dP)
    for name, grid in [("grid_1mps", C.V_VERT), ("grid_0p5mps", C.GRID_FINE)]:
        verts, idx = C.family(grid, with_index=True); AclsT = C.closed_loop(verts, Kbar); vals = C.mi_max(AclsT, Pbar, alpha, eps, dP); iw = int(np.argmax(vals))
        out[name] = dict(n=len(vals), max_eig_Mi=float(vals.max()), n_violating=int((vals >= 0).sum()), worst=dict(V=idx[iw][0], loop_corner=C.ACT_CORNERS[idx[iw][1]], aero_corner=idx[iw][2]))
        print(name, out[name], flush=True)
    worst, wV, nviol, ntot = -np.inf, None, 0, 0
    for V in C.GRID_01:
        AclsT = C.closed_loop(C.family([V]), Kbar); vals = C.mi_max(AclsT, Pbar, alpha)
        ntot += len(vals); nviol += int((vals >= 0).sum())
        if vals.max() > worst: worst, wV = float(vals.max()), float(V)
    out["direct_0p1mps"] = dict(n=ntot, max_eig=worst, at_V=wV, n_violating=nviol); print("direct 0.1 m/s:", out["direct_0p1mps"], flush=True)
    jdump(out, "verify.json")


# ================================================================== S5 to S7: region, gains, idleness
def load_final():
    load_ghat(); Z = np.load(WORK + "volume_final.npz"); return Z["K"], Z["P"], Z["Pbar"], Z["Kbar"]

def pitch_closed_form():
    kmax = KAPPA_INT[1]; glo, ghi = GAIN_INT; f_ = kmax * (1 - glo / ghi) / (TH_MAX - TH_MIN)
    return dict(a_upper_row=float(f_ * (-TH_MIN)), a_lower_row=float(f_ * TH_MAX), common=float(f_ * max(TH_MAX, -TH_MIN)))

def pitchrate_closed(a1, a2):
    kmax = KAPPA_INT[1]; glo, ghi = GAIN_INT; dg = ghi - glo
    th_lo = -(ghi * QBAR + glo * a2 * (-TH_MIN)) / (dg * kmax + glo * a2); th_hi = (ghi * QBAR + glo * a1 * TH_MAX) / (dg * kmax + glo * a1)
    th_q = (ghi + glo) * QBAR / (dg * kmax)
    return dict(theta_lo_deg=float(np.degrees(th_lo)), theta_hi_deg=float(np.degrees(th_hi)), theta_q_deg=float(np.degrees(th_q)),
                joint_lo_deg=float(np.degrees(max(th_lo, -th_q))), joint_hi_deg=float(np.degrees(min(th_hi, th_q))))

def pitch_rows_check(gains, a_p):
    """common setpoint of the pitch rows (and pitch + rate rows) on a 0.05 deg grid, with the actual rows."""
    import filt_v5 as F
    th_grid = np.radians(np.arange(-15.0, 20.0 + 1e-9, 0.05)); g = json.loads(json.dumps(gains)); g["th_hi"]["a1"] = a_p; g["th_lo"]["a1"] = a_p
    def gap(th, with_rate, box):
        x = np.array([10.0, 0.0, th, 10.0, 40.0]); Gb, wb, lab = F.barrier_rows(x, g, "meas", a_meas=F.aero_nom(th)[:2]); lab = np.array(lab)
        sel = np.isin(lab, ["th_hi", "th_lo"]); Gp, wp = Gb[sel][:, 0], wb[sel]
        if with_rate: Gr, wr = F.rate_rows(x); Gp = np.concatenate([Gp, Gr[:, 0]]); wp = np.concatenate([wp, wr])
        hi = min([w / gg for gg, w in zip(Gp, wp) if gg > 0] + ([U_MAX[0]] if box else [np.inf])); lo = max([w / gg for gg, w in zip(Gp, wp) if gg < 0] + ([U_MIN[0]] if box else [-np.inf]))
        return hi - lo
    out = {}
    for tag, wr, box in [("pitch_rows", False, False), ("pitch_and_rate_rows", True, False), ("pitch_and_rate_rows_and_box", True, True)]:
        ok = np.array([gap(th, wr, box) >= -1e-12 for th in th_grid]); thd = np.degrees(th_grid)
        out[tag] = dict(all_feasible=bool(ok.all()), feasible_lo_deg=float(thd[ok].min()) if ok.any() else None, feasible_hi_deg=float(thd[ok].max()) if ok.any() else None,
                        contiguous=bool(ok.any() and ok[np.argmax(ok):len(ok) - np.argmax(ok[::-1])].all()), min_gap_deg=float(np.degrees(min(gap(th, wr, box) for th in th_grid))))
    return out

def _idle_job(a):
    import filt_v5 as F
    gains, shift, c, seed, theta, thr, K, P, g_hat = a; MD.set_ghat(g_hat); F.set_controller(K, P)
    return F.verify_idle_meas(gains, shift, c, n=20000, seed=seed, theta=theta, thr=thr)

def stage_region():
    import filt_v5 as F
    K, P, Pbar, Kbar = load_final(); Vo = jload("volume.json"); out = dict(rscale=Vo["rscale"], g_hat=MD.G_HAT)
    # ---- S5: c_sat, mu_4, c_safe, c*, c
    c_sat, lim_sat, info_sat = c_sat_of(P, K); mu4, mu_info = mu4_of(P, c_sat)
    cs0, lim0, okb = c_safe_of(P, c_sat, mu4, 0.0); cs3, lim3, _ = c_safe_of(P, c_sat, mu4, M4_TIGHT)
    c_star = min(c_sat, cs0); c_op = 0.5 * c_star; rule = "0.5 c*"
    if not (c_op < cs0 and c_op < cs3): c_op = 0.5 * min(c_star, cs3); rule = "0.5 min(c*, c_safe(m_4 = 3 N))"
    c46, lim46, _ = c_sat_of(P, K, "46"); cs46, l46, _ = c_safe_of(P, c46, mu4, 0.0, "46")
    Pinv = np.linalg.inv(P); ext = {nm: float(np.sqrt(c_op * Pinv[i, i])) for i, nm in enumerate(["V", "gamma", "theta", "Tc", "Tr"])}
    out.update(c_sat=c_sat, c_sat_limits=lim_sat, c_sat_info=info_sat, mu4=mu4, mu4_info=mu_info, c_safe=cs0, c_safe_limits=lim0, affine_b_positive=okb,
               c_safe_m4_3=cs3, c_safe_limits_m4_3=lim3, c_star=c_star, c_star_binding=("c_sat: " + min(lim_sat, key=lim_sat.get)) if c_sat <= cs0 else ("c_safe: " + min((k for k in lim0 if k != "lift_raw"), key=lambda k: lim0[k])),
               c=c_op, c_rule=rule, c_over_c_star=c_op / c_star, c_star_on_46_grid=min(c46, cs46),
               half_extents=dict(V_mps=ext["V"], gamma_deg=float(np.degrees(ext["gamma"])), theta_deg=float(np.degrees(ext["theta"])), Tc_N=ext["Tc"], Tr_N=ext["Tr"]),
               mu4_at_c=mu4_of(P, c_op)[0])
    print({k: out[k] for k in ["c_sat", "mu4", "c_safe", "c_safe_m4_3", "c_star", "c_star_binding", "c", "half_extents"]}, flush=True)
    # ---- S6: Lemma 6 gains at level c
    F.set_controller(K, P)
    X, Ud, Rr = F.tube_samples(c_op, np.linspace(C.V0, C.VC, 46), 600, np.random.default_rng(5))
    smp = F.lemma6_sampled(X, Ud); hmin = {nm: haff_min_closed(P, c_op, nm) for nm in NU_AFF}; h4min, h4arg = h4min_closed(P, c_op, out["mu4"])
    hmin["lift"] = (h4min, h4arg)
    g_base = {}
    for nm in ["th_hi", "th_lo", "al"]:
        hm = hmin[nm][0]; g_base[nm] = dict(order=1, hmin=hm, hmin_at_V=hmin[nm][1], hmin_sampled=smp[nm]["hmin_sampled_nominal"], M1=smp[nm]["M1"], a1=1.2 * smp[nm]["M1"] / hm, m=0.0)
    for nm in ["gam_hi", "gam_lo"]:
        hm = hmin[nm][0]; M1 = smp[nm]["M1"]; a1 = max(2 * M1 / hm, 5.0); psi_min, M2 = F.psi_layer(X, Ud, nm, a1)
        g_base[nm] = dict(order=2, hmin=hm, hmin_at_V=hmin[nm][1], hmin_sampled=smp[nm]["hmin_sampled_nominal"], M1=M1, a1=a1, psi_min=psi_min, psi_min_guaranteed=a1 * hm / 2, M2=M2, a2=1.2 * M2 / psi_min, m=0.0)
    pc = pitch_closed_form(); a6 = max(g_base["th_hi"]["a1"], g_base["th_lo"]["a1"]); a_p = (np.floor(100 * max(pc["common"], a6)) + 1) / 100
    for nm in ["th_hi", "th_lo"]: g_base[nm]["a1_lemma6"] = g_base[nm]["a1"]; g_base[nm]["a1"] = float(a_p)
    M4 = smp["lift"]["M1"]; variants = {}
    for vn, m4 in [("M1", 0.0), ("M3", M4_TIGHT)]:
        g = json.loads(json.dumps(g_base)); a4 = 1.2 * M4 / (h4min - m4)
        g["lift"] = dict(order=1, hmin=h4min, hmin_at_V=h4arg, hmin_sampled=smp["lift"]["hmin_sampled_nominal"], M1=M4, a1=a4, m=m4, idle_threshold=m4 + M4 / a4,
                         a1_dt=a4 * F.DT, note="h_4^min: Lemma 5 lower bound at level c (closed form); M_4 over the Theta_a hull; idle where the measured h_4 >= m_4 + M_4/a_4")
        mm = {nm: 0.0 for nm in F.BNAMES}; mm["lift"] = m4
        variants[vn] = dict(gains=g, m=mm, shift=({"lift": a4 * m4} if m4 > 0 else {}))
    out["lemma6"] = dict(tube="46 airspeeds x 600, exact schedule trim, half on the boundary, seed 5", n=len(X), sampled=smp, hmin_closed=hmin)
    out["pitch"] = dict(closed_form=pc, lemma6_hi=g_base["th_hi"]["a1_lemma6"], lemma6_lo=g_base["th_lo"]["a1_lemma6"], a_p=float(a_p),
                        remark_pitchrate=pitchrate_closed(a_p, a_p), rows_check=pitch_rows_check(variants["M1"]["gains"], a_p))
    out["variants"] = variants
    print("pitch:", out["pitch"]["closed_form"], "a_p", a_p, out["pitch"]["remark_pitchrate"], flush=True)
    print("gains M1:", {nm: (round(v["a1"], 3), round(v.get("a2", 0), 3)) for nm, v in variants["M1"]["gains"].items()}, "| lift thr M1", variants["M1"]["gains"]["lift"]["idle_threshold"],
          "| M3 a4", variants["M3"]["gains"]["lift"]["a1"], "thr", variants["M3"]["gains"]["lift"]["idle_threshold"], flush=True)
    # ---- S7: idleness on 20000 tube samples
    from multiprocessing import Pool
    jobs = []
    for vn in ("M1", "M3"):
        v = variants[vn]; thr = v["gains"]["lift"]["idle_threshold"]
        for theta, seed in (("nom", 21), ("random", 31)): jobs.append((v["gains"], v["shift"], c_op, seed, theta, thr, K, P, MD.G_HAT))
    t0 = time.time()
    with Pool(min(NPROC, 4)) as pool: res = pool.map(_idle_job, jobs)
    out["idle"] = {"M1": dict(nominal=res[0], random=res[1]), "M3": dict(nominal=res[2], random=res[3]), "time_s": time.time() - t0}
    for vn in ("M1", "M3"): print(vn, "idle nominal failures", out["idle"][vn]["nominal"]["failures"], "| random failures above threshold", out["idle"][vn]["random"]["failures_at_or_above_threshold"], flush=True)
    jdump(out, "region.json")


# ================================================================== S8: hard-QP feasibility of the M1 rows
def _ctrl_setup(K, P, g_hat):
    import filt_v5 as F
    MD.set_ghat(g_hat); F.set_controller(K, P); return F

def _feas_job(a):
    X, PS, gains, K, P, g_hat = a; F = _ctrl_setup(K, P, g_hat); XT = np.array([F.trim_interp(r)[0] for r in np.linspace(C.V0, C.VC, 901)]); out = []
    for x, p in zip(X, PS):
        am = F.aero_nom(x[2] - x[1], p)[:2]; G_, w, ns, lab = F.rows_meas(x, gains, am); ok = F.feasible(G_, w); lab_a = np.array(lab); rb = lab_a == "rate"
        d = x[None, :] - XT; lvl = float(np.einsum("ij,jk,ik->i", d, P, d).min())
        r = dict(feas=bool(ok), rate_box_feas=bool(F.feasible(G_[rb], w[rb])), V=float(x[0]), gam_deg=float(np.degrees(x[1])), th_deg=float(np.degrees(x[2])),
                 al_deg=float(np.degrees(x[2] - x[1])), Tc=float(x[3]), Tr=float(x[4]), h4_nom=float(barriers(x, NOM)["lift"]), h4_true=float(barriers(x, p)["lift"]), level=lvl)
        if not ok:
            il, _ = F.iis(G_, w, lab); r.update(tstar=F.tstar(G_, w, lab), iis=il, iis_fams=sorted(set(F.fam_of(l) for l in il)), removal=F.removal(G_, w, lab))
        out.append(r)
    return out

def feas_summary(rows, c_op):
    n = len(rows); bad = [r for r in rows if not r["feas"]]; out = dict(n=n, feasible=n - len(bad), feasible_frac=(n - len(bad)) / n if n else None)
    if bad:
        from collections import Counter
        out["infeasible"] = dict(n=len(bad), iis_family_sets=dict(Counter(", ".join(r["iis_fams"]) for r in bad).most_common()),
                                 removal_sets=dict(Counter(", ".join(r["removal"]) or "none" for r in bad).most_common()),
                                 rate_box_infeasible=int(sum(not r["rate_box_feas"] for r in bad)),
                                 ranges={k: [float(min(r[k] for r in bad)), float(max(r[k] for r in bad))] for k in ["V", "gam_deg", "th_deg", "al_deg", "Tc", "Tr", "h4_nom"]},
                                 level_over_c=dict(min=float(min(r["level"] for r in bad) / c_op), median=float(np.median([r["level"] for r in bad]) / c_op)),
                                 tstar=dict(max=float(np.nanmax([r["tstar"] for r in bad])), median=float(np.nanmedian([r["tstar"] for r in bad])), n_nan=int(np.sum(np.isnan([r["tstar"] for r in bad])))),
                                 th_deg_hist=np.histogram([r["th_deg"] for r in bad], bins=[-15, -10, -5, 0, 5, 10, 15, 20])[0].tolist(),
                                 th_deg_hist_all=np.histogram([r["th_deg"] for r in rows], bins=[-15, -10, -5, 0, 5, 10, 15, 20])[0].tolist(),
                                 h4_hist_bins=[-1e9, 0, 5, 10, 20, 40, 1e9], h4_hist=np.histogram([r["h4_nom"] for r in bad], bins=[-1e9, 0, 5, 10, 20, 40, 1e9])[0].tolist(),
                                 h4_hist_all=np.histogram([r["h4_nom"] for r in rows], bins=[-1e9, 0, 5, 10, 20, 40, 1e9])[0].tolist())
    return out

def stage_feas():
    import filt_v5 as F
    from multiprocessing import Pool
    K, P, Pbar, Kbar = load_final(); R = jload("region.json"); c_op = R["c"]; gains = R["variants"]["M1"]["gains"]; F.set_controller(K, P)
    XS = F.sample_S(4000, np.random.default_rng(21), gains); np.save(WORK + "S_samples.npy", XS)
    rr = np.random.default_rng(22); PR = [F.rand_theta(rr) for _ in range(len(XS))]
    R_, XTs, UTs = sched("fine"); out = {}; t0 = time.time()
    def run(X, PS):
        ch = int(np.ceil(len(X) / (4 * NCHUNK))); jobs = [(X[i:i + ch], PS[i:i + ch], gains, K, P, MD.G_HAT) for i in range(0, len(X), ch)]
        with Pool(NPROC) as pool: res = pool.map(_feas_job, jobs)
        return [r for rr_ in res for r in rr_]
    A = run(XS, [NOM] * len(XS)); Ar = run(XS, PR); Bs = run(XTs, [NOM] * len(XTs))
    out["A_S_nominal"] = feas_summary(A, c_op); out["A_S_random_plants"] = feas_summary(Ar, c_op); out["B_schedule"] = feas_summary(Bs, c_op)
    pr = R["pitch"]["remark_pitchrate"]; lo, hi = pr["joint_lo_deg"], pr["joint_hi_deg"]
    for key, rows in [("A_S_nominal", A), ("A_S_random_plants", Ar)]:
        ins = [r for r in rows if lo <= r["th_deg"] <= hi]; out[key]["feasible_frac_theta_in_joint_pitch_range"] = float(np.mean([r["feas"] for r in ins])) if ins else None
        out[key]["n_theta_in_joint_pitch_range"] = len(ins)
        near = [r for r in rows if r["level"] <= 100 * c_op]; out[key]["feasible_frac_level_le_100c"] = float(np.mean([r["feas"] for r in near])) if near else None; out[key]["n_level_le_100c"] = len(near)
    # u^t at the schedule against the M1 rows (idle at the trim?)
    worst = -np.inf
    for x, u in zip(XTs, UTs):
        G_, w, ns, lab = F.rows_meas(x, gains, F.aero_nom(x[2] - x[1])[:2]); worst = max(worst, float((G_ @ u - w).max()))
    out["B_schedule"]["u_t_largest_row_residual"] = worst; out["B_schedule"]["u_t_meets_all_rows"] = bool(worst <= 1e-9)
    out["sampler"] = "uniform on V in [6, 15], gamma, theta in their bounds, Tc in [0, k_c], Tr in [0, k_r]; kept if x in S (nominal) and psi_5, psi_6 >= 0 (M1 gains); seed 21; random plants seed 22"
    out["time_s"] = time.time() - t0
    jdump(out, "feas.json"); json.dump(dict(A=A, Ar=Ar, B=Bs), open(WORK + "feas_rows.json", "w"), default=_js)
    for k in ["A_S_nominal", "A_S_random_plants", "B_schedule"]: print(k, out[k]["feasible"], "of", out[k]["n"], flush=True)

# ================================================================== S9, S10: Corollary 2 for M3 and the nominal-polar margin
def thrust_error_nominal_runs(K, P):
    """rule S9: |T^ - T_z| along the nominal front and back transitions, Lyapunov command, nominal identified plant."""
    import filt_v5 as F
    def make_ref(Va, Vb, T_tr=10.0, t_start=1.0):
        return lambda t: Va + (Vb - Va) * (3 * np.clip((t - t_start) / T_tr, 0, 1) ** 2 - 2 * np.clip((t - t_start) / T_tr, 0, 1) ** 3)
    def fpl(x, u): return f(x, np.clip(u, U_MIN, U_MAX), NOM)
    LAMG = {0: np.linspace(*sorted(LAMC_INT), 5), 1: np.linspace(*sorted(LAMR_INT), 5)}; BET = {0: BETAC_INT, 1: BETAR_INT}; LH = np.array([1 / NOM["tau_c"], 1 / NOM["tau_r"]])
    out = {}
    for mode, (Va, Vb) in (("front", (C.V0, C.VC)), ("back", (C.VC, C.V0))):
        ref = make_ref(Va, Vb); x = F.trim_interp(ref(0.0))[0].copy(); u0 = x[3:5].copy(); Th = u0.copy()
        Tz = [np.array([[b * u0[i] for b in BET[i]] for _ in LAMG[i]]) for i in (0, 1)]; Bz = [np.array([[b for b in BET[i]] for _ in LAMG[i]]) for i in (0, 1)]
        Ez = [np.exp(-np.array([[l, l] for l in LAMG[i]]) * F.DT) for i in (0, 1)]; emax = np.zeros(2); umax = np.zeros(3); Vx_max = 0.0
        for k in range(int(round(16.0 / F.DT))):
            t = k * F.DT; xt, ut = F.trim_interp(ref(t)); xe = x - xt; u = np.clip(ut - K @ xe, U_MIN, U_MAX); Vx_max = max(Vx_max, float(xe @ P @ xe))
            for i in (0, 1): emax[i] = max(emax[i], float(np.abs(Tz[i] - Th[i]).max()))
            umax = np.maximum(umax, np.abs(u)); uu = u[1:3]
            for i in (0, 1): Th[i] = uu[i] + (Th[i] - uu[i]) * np.exp(-LH[i] * F.DT); Tz[i] = Bz[i] * uu[i] + (Tz[i] - Bz[i] * uu[i]) * Ez[i]
            k1 = fpl(x, u); k2 = fpl(x + F.DT / 2 * k1, u); k3 = fpl(x + F.DT / 2 * k2, u); k4 = fpl(x + F.DT * k3, u); x = x + F.DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out[mode] = dict(e_c=float(emax[0]), e_r=float(emax[1]), max_level=Vx_max)
    out["e_c"] = max(out["front"]["e_c"], out["back"]["e_c"]); out["e_r"] = max(out["front"]["e_r"], out["back"]["e_r"]); return out

def _parts_job(a):
    X, PS, eps_f, e_c, e_r, seed, K, P, g_hat = a; F = _ctrl_setup(K, P, g_hat); rng = np.random.default_rng(seed)
    W = dict(accel=[-np.inf, -np.inf], thrust=[-np.inf, -np.inf], both=[-np.inf, -np.inf], nompolar=[-np.inf, -np.inf])
    for x, p in zip(X, PS):
        for key, (ef, ec, er) in (("accel", (eps_f, 0.0, 0.0)), ("thrust", (0.0, e_c, e_r)), ("both", (eps_f, e_c, e_r))):
            dh, dhd = F.lift_parts_meas(x, p, ef, ec, er, rng); W[key] = [max(W[key][0], dh), max(W[key][1], dhd)]
        dh, dhd = F.lift_parts_nompolar(x); W["nompolar"] = [max(W["nompolar"][0], dh), max(W["nompolar"][1], dhd)]
    return W

def stage_cor2():
    import filt_v5 as F
    from multiprocessing import Pool
    K, P, Pbar, Kbar = load_final(); R = jload("region.json"); c_op = R["c"]; F.set_controller(K, P); EPS_F = 0.05 * G
    te = thrust_error_nominal_runs(K, P); print("thrust-state error:", te, flush=True)
    XS = np.load(WORK + "S_samples.npy"); rr = np.random.default_rng(77); Xt, _, _ = F.tube_samples(c_op, rr.uniform(C.V0, C.VC, 400), 10, rr, interp=True); PT = [F.rand_theta(rr) for _ in range(len(Xt))]
    sets = dict(S_samples=(XS, [NOM] * len(XS)), tube_random=(Xt, PT)); parts = {}
    for name, (X, PS) in sets.items():
        ch = int(np.ceil(len(X) / (4 * NCHUNK))); jobs = [(X[i:i + ch], PS[i:i + ch], EPS_F, te["e_c"], te["e_r"], 3000 + i, K, P, MD.G_HAT) for i in range(0, len(X), ch)]
        t0 = time.time()
        with Pool(NPROC) as pool: res = pool.map(_parts_job, jobs)
        W = {k: [max(r[k][0] for r in res), max(r[k][1] for r in res)] for k in res[0]}; parts[name] = dict(n=len(X), Dh_Dhd=W, time_s=time.time() - t0); print(name, W, flush=True)
    allp = {k: [max(parts[nm]["Dh_Dhd"][k][0] for nm in parts), max(parts[nm]["Dh_Dhd"][k][1] for nm in parts)] for k in parts["S_samples"]["Dh_Dhd"]}
    out = dict(eps_f=EPS_F, thrust_error=te, parts_by_set=parts, parts=allp, note="parts: [Dh (N), Dhdot (N/s)] of the lift condition; thrust-rate terms at the true thrust states (H_T)")
    V = R["variants"]; M4 = V["M1"]["gains"]["lift"]["M1"]; h0 = V["M1"]["gains"]["lift"]["hmin"]
    def dl(a, k): Dh, Dhd = max(allp[k][0], 0), max(allp[k][1], 0); return Dhd + a * Dh
    cov = {}
    for vn in ("M1", "M3"):
        a = V[vn]["gains"]["lift"]["a1"]; m = V[vn]["m"]["lift"]; da = dl(a, "accel"); dT = dl(a, "thrust"); db = dl(a, "both")
        cov[vn] = dict(a4=a, m4=m, budget=a * m, delta_accel=da, delta_thrust=dT, delta_both=db, prop5_bound_accel=m - da / a, prop5_bound_both=m - db / a,
                       accel_g_covered=(a * m / (da / 0.05)) if m > 0 else 0.0, accel_g_covered_with_thrust=(max(a * m - dT, 0) / (da / 0.05)) if m > 0 else 0.0)
    out["coverage"] = cov
    # S10: nominal-polar rows
    Dh, Dhd = max(allp["nompolar"][0], 0), max(allp["nompolar"][1], 0); aM1 = V["M1"]["gains"]["lift"]["a1"]
    m_fixed = Dh + Dhd / aM1; m_fp = (Dh + Dhd * h0 / (1.2 * M4)) / (1 + Dhd / (1.2 * M4)); a_fp = 1.2 * M4 / (h0 - m_fp) if h0 > m_fp else None
    out["nominal_polar"] = dict(Dh=Dh, Dhd=Dhd, by_set={nm: parts[nm]["Dh_Dhd"]["nompolar"] for nm in parts}, m4_at_M1_gain=m_fixed, a4_M1=aM1,
                                m4_fixed_point=m_fp, a4_fixed_point=a_fp, h4min_tube=h0, M4=M4,
                                m4_at_M1_gain_tube_only=parts["tube_random"]["Dh_Dhd"]["nompolar"][0] + max(parts["tube_random"]["Dh_Dhd"]["nompolar"][1], 0) / aM1,
                                trim_lift_margin_min=jload("trim.json")["trim_lift_margin_min_N"])
    jdump(out, "cor2.json"); print("coverage:", cov, "\nnominal polar:", out["nominal_polar"], flush=True)

# ================================================================== S11: constraint generation
def stage_cg():
    load_ghat(); Vo = jload("volume.json"); Z = np.load(WORK + "volume_final.npz"); K, Kbar = Z["K"], Z["Kbar"]
    fin = Vo["final"]; src = fin["source"]
    if src == "pass2": alpha_t, eps_in, dP_in, mu4_sdp = Vo["pass2"]["alpha_d"], Vo["pass2"]["eps_in"], Vo["pass2"]["delta_P_in"], fin["mu4_sdp"]
    else: alpha_t, eps_in, dP_in, mu4_sdp = Vo["pass1"]["alpha_d"], None, None, 0.0
    pairs = inclusion_pairs(K, mu4_sdp); Acl = C.closed_loop(C.family(C.V_VERT), Kbar); NV = len(Acl); GRID_OF = np.arange(NV) // 1024
    init = C.one_at_a_time(15.0); A_INIT = [A - B @ Kbar for A, B, _ in init]; active = []; log = []; t_start = time.time(); TOL = 1e-7; ETA = 1e-4
    for it in range(100):
        mats = A_INIT + [Acl[i] for i in active]; Qv, st, dt = C.volume_sdp(mats, alpha_t, pairs, eps=eps_in, dP=dP_in)
        if Qv is None: log.append(dict(it=it, n_mats=len(mats), status=st)); break
        v = C.lmax_Q(Acl, Qv, alpha_t, eps_in, dP_in) + ETA; bad = np.where(v > TOL)[0]; bad = bad[~np.isin(bad, active)]
        log.append(dict(it=it, n_mats=len(mats), n_active=len(active), status=st, solve_s=dt, max_v=float(v.max()), n_violated=int((v > TOL).sum())))
        print(f"  cg it {it}: {len(mats)} matrices, {st}, max v {v.max():+.2e}, violated {int((v > TOL).sum())}", flush=True)
        if (v > TOL).sum() == 0 or len(bad) == 0: break
        active += [int(bad[GRID_OF[bad] == g][np.argmax(v[bad][GRID_OF[bad] == g])]) for g in np.unique(GRID_OF[bad])]
    out = dict(alpha_t=alpha_t, eps_in=eps_in, delta_P_in=dP_in, n_init=len(A_INIT), active=active, n_active_vertices=len(active), n_matrices=len(A_INIT) + len(active),
               n_solves=len(log), log=log, total_s=time.time() - t_start, all_10240_pass_sdp_constraint=bool(Qv is not None and (v <= TOL).all()))
    if Qv is not None:
        Pbar = np.linalg.inv(Qv); rs = list(np.load(WORK + "remainder_samples.npy")); _, dP = C.delta_from_samples(rs, Qv)
        AclsT = C.closed_loop(C.family(C.GRID_FINE), Kbar); av, ev_, v0 = C.bisect_verified(AclsT, Pbar, dP, 1.5 * alpha_t)
        out.update(delta_P=dP, verified_alpha=av, eps=ev_)
        if av is not None:
            w10 = C.mi_max(Acl, Pbar, av, ev_, dP); w19 = C.mi_max(AclsT, Pbar, av, ev_, dP)
            out.update(max_eig_Mi_10240=float(w10.max()), n_pass_10240=int((w10 < 0).sum()), max_eig_Mi_19456=float(w19.max()), n_pass_19456=int((w19 < 0).sum()))
        Pf = Z["Pbar"]; out["rel_frobenius_diff_vs_full_family_P"] = float(np.linalg.norm(Pbar - Pf) / np.linalg.norm(Pf))
        out["active_vertices"] = [dict(index=i, V=C.V_VERT[i // 1024], loop_corner=C.ACT_CORNERS[(i % 1024) // 16], aero_corner=i % 16) for i in active]
    jdump(out, "cg.json"); print({k: out[k] for k in out if k not in ("log", "active", "active_vertices")}, flush=True)

# ================================================================== S12: Proposition 4
def stage_prop4():
    K, P, Pbar, Kbar = load_final(); R = jload("region.json"); c_op = R["c"]; Vo = jload("volume.json"); alpha = Vo["final"]["alpha"]
    import filt_v5 as F
    F.set_controller(K, P); from scipy.linalg import sqrtm; PS = np.real(sqrtm(P))
    rg = np.linspace(C.V0, C.VC, 1801); h = 1e-4; g = []
    for r in rg:
        x0 = MD.trim_sched(r)[0]; vals = []
        if r < C.VC: vals.append(np.linalg.norm(PS @ ((MD.trim_sched(min(r + h, C.VC))[0] - x0) / h)))
        if r > C.V0: vals.append(np.linalg.norm(PS @ ((x0 - MD.trim_sched(max(r - h, C.V0))[0]) / h)))
        g.append(max(vals))
    g = np.array(g); gmax = float(g.max())
    ri = np.linspace(C.V0, C.VC, 2001); e_nom = max(float(np.linalg.norm(PS @ f(*F.trim_interp(r), NOM))) for r in ri)
    e_nom_exact = max(float(np.linalg.norm(PS @ f(*MD.trim_sched(r), NOM))) for r in np.linspace(C.V0, C.VC, 901))
    keys = ["CL0", "CLa", "CD0", "k", "kappa", "g", "tau_c", "beta_c", "tau_r", "beta_r"]
    ivs = dict(CL0=(NOM["CL0"] - HALF["CL0"], NOM["CL0"] + HALF["CL0"]), CLa=(NOM["CLa"] - HALF["CLa"], NOM["CLa"] + HALF["CLa"]), CD0=(NOM["CD0"] - HALF["CD0"], NOM["CD0"] + HALF["CD0"]),
               k=(NOM["k"] - HALF["k"], NOM["k"] + HALF["k"]), kappa=KAPPA_INT, g=GAIN_INT, tau_c=tuple(1 / l for l in LAMC_INT), beta_c=BETAC_INT, tau_r=tuple(1 / l for l in LAMR_INT), beta_r=BETAR_INT)
    rb = np.linspace(C.V0, C.VC, 91); TR = [MD.trim_sched(r) for r in rb]; best = 0.0; arg = None
    for cvals in itertools.product(*[ivs[k] for k in keys]):
        p = dict(NOM, **dict(zip(keys, cvals)))
        for r, (xt, ut) in zip(rb, TR):
            v = float(np.linalg.norm(PS @ f(xt, ut, p)))
            if v > best: best, arg = v, (float(r), dict(zip(keys, map(float, cvals))))
    budget = alpha * np.sqrt(c_op)
    out = dict(alpha=alpha, c=c_op, budget_alpha_sqrt_c=float(budget), max_P_dxt_drho=gmax, rho_at_max=float(rg[int(np.argmax(g))]), nominal_residual_interp=e_nom, nominal_residual_exact_trim=e_nom_exact,
               rho_dot_admissible=float(max(budget - e_nom, 0.0) / gmax), provable=bool(budget > e_nom), corner_bias_max=best, corner_bias_at=arg, corner_bias_over_budget=float(best / budget),
               nominal_residual_over_budget=float(e_nom / budget), g_hat=MD.G_HAT, note="nominal residual contains the trim bias of g_hat != nominal g (theta row)")
    jdump(out, "prop4.json"); print(out, flush=True)


# ================================================================== post: per-set coverage (S9) and Proposition 4 below V_wb (S12)
def stage_post():
    """Adds to cor2.json the Corollary-2 coverage of M3 per state set (same formula as S9), and to prop4.json the admissible
    rate on [6, V_wb], where theta^t = 0 and the g_hat trim bias vanishes (information next to the rule-S12 numbers)."""
    import filt_v5 as F
    K, P, Pbar, Kbar = load_final(); R = jload("region.json"); c2 = jload("cor2.json"); V = R["variants"]
    a = V["M3"]["gains"]["lift"]["a1"]; m = V["M3"]["m"]["lift"]; byset = {}
    for nm, pr in c2["parts_by_set"].items():
        W = pr["Dh_Dhd"]; da = max(W["accel"][1], 0) + a * max(W["accel"][0], 0); dT = max(W["thrust"][1], 0) + a * max(W["thrust"][0], 0)
        byset[nm] = dict(delta_accel=da, delta_thrust=dT, accel_g_covered=a * m / (da / 0.05), accel_g_covered_with_thrust=max(a * m - dT, 0) / (da / 0.05))
    c2["coverage_M3_by_set"] = byset; jdump(c2, "cor2.json")
    p4 = jload("prop4.json"); F.set_controller(K, P); from scipy.linalg import sqrtm; PS = np.real(sqrtm(P)); vwb = jload("trim.json")["V_wb_idle"]
    ri = np.linspace(C.V0, vwb, 1501); e_b = max(float(np.linalg.norm(PS @ f(*F.trim_interp(r), NOM))) for r in ri)
    rg = np.linspace(C.V0, vwb - 1e-3, 1501); h = 1e-4
    g_b = max(float(np.linalg.norm(PS @ ((MD.trim_sched(r + h)[0] - MD.trim_sched(r)[0]) / h))) for r in rg)
    p4["below_V_wb"] = dict(V_wb=vwb, nominal_residual_interp=e_b, max_P_dxt_drho=g_b, rho_dot_admissible=float(max(p4["budget_alpha_sqrt_c"] - e_b, 0.0) / g_b), provable=bool(p4["budget_alpha_sqrt_c"] > e_b))
    jdump(p4, "prop4.json"); print(byset, p4["below_V_wb"])
    # checks asked by the Section 6 to 8 checkers (EDITOR_ISSUES 8.2 and 8.8)
    Vo = jload("volume.json"); th_q = np.radians(R["pitch"]["remark_pitchrate"]["theta_q_deg"]); kmax = KAPPA_INT[1]; glo, ghi = GAIN_INT
    def rate_box_interval(th):
        x = np.array([10.0, 0.0, th, 10.0, 40.0]); Gr, wr = F.rate_rows(x); Gp = Gr[:, 0]
        hi = min([w / g for g, w in zip(Gp, wr) if g > 0] + [U_MAX[0]]); lo = max([w / g for g, w in zip(Gp, wr) if g < 0] + [U_MIN[0]]); return lo, hi
    lo_q, hi_q = rate_box_interval(th_q * (1 - 1e-9)); lo_p, hi_p = rate_box_interval(th_q + np.radians(0.01))
    post = dict(delta_check=dict(delta_in_pass2_sdp=Vo["pass2"]["delta_P_in"], delta_P_final=Vo["final"]["delta_P"], holds=bool(Vo["pass2"]["delta_P_in"] >= Vo["final"]["delta_P"]),
                                 note="Proposition 3 needs delta >= delta_rho for W = P: the SDP delta (from pass 1) against delta_P of the final P"),
                theta_q_box=dict(theta_q_deg=float(np.degrees(th_q)), setpoint_at_theta_q_deg=float(np.degrees((th_q + QBAR / kmax) / ghi)),
                                 rate_box_interval_at_theta_q_deg=[float(np.degrees(lo_q)), float(np.degrees(hi_q))], rate_box_feasible_at_theta_q=bool(hi_q >= lo_q),
                                 rate_box_feasible_0p01deg_above=bool(hi_p >= lo_p), box_deg=30.0,
                                 note="at |theta| = theta_q the rate rows leave one setpoint, (theta_q + qbar/kappa_hi)/g_hi; the box stays hard if it is inside +-30 deg"))
    jdump(post, "post.json"); print(post)

# ================================================================== report: synth_v5.json and controller_v5.json
SUB = IFAC + ""          # submitted files, read only
def pitchrate_published(a_p):
    """Remark rem:pitchrate in closed form with the published attitude-loop intervals (ident_v5.json 'published') and a_p."""
    pub = IDENT_V5["published"]; kmax = pub["KAPPA_INT"][1]; glo, ghi = pub["GAIN_INT"]; dg = ghi - glo
    th_lo = -(ghi * QBAR + glo * a_p * (-TH_MIN)) / (dg * kmax + glo * a_p); th_hi = (ghi * QBAR + glo * a_p * TH_MAX) / (dg * kmax + glo * a_p); th_q = (ghi + glo) * QBAR / (dg * kmax)
    return dict(theta_lo_deg=float(np.degrees(th_lo)), theta_hi_deg=float(np.degrees(th_hi)), theta_q_deg=float(np.degrees(th_q)),
                joint_lo_deg=float(np.degrees(max(th_lo, -th_q))), joint_hi_deg=float(np.degrees(min(th_hi, th_q))), kappa_hi=kmax, g=[glo, ghi], a_p=a_p)

def submitted_values():
    sy = json.load(open(SUB + "code/synth.json")); gm = json.load(open(SUB + "results/design/meas_work/gains_meas.json"))
    fe = json.load(open(SUB + "results/feasibility.json")); sc = json.load(open(SUB + "results/scalability.json")); mf = json.load(open(SUB + "results/design/meas_family.json"))
    v3 = json.load(open(SUB + "results/v3/synth_v3_steps1to4.json"))
    g1, g3 = gm["M1"]["gains"], gm["M3"]["gains"]
    return dict(sources=["code/synth.json", "results/design/meas_work/gains_meas.json", "results/feasibility.json", "results/scalability.json", "results/design/meas_family.json", "results/v3/synth_v3_steps1to4.json"],
                n_vert=sy["n_vert"], n_vert_fine=sy["n_vert_fine"], wc_eig=sy["wc_eig"], q_t_degps=v3["submitted_q_t_max_degps"], g_hat=0.65, rscale=1.0,
                alpha_max=sy["alpha_max"], alpha_d=sy["alpha_d"], delta_rho=sy["delta_rho"], delta_P=sy["delta_P"], eps=sy["eps"], alpha=sy["alpha"],
                c_sat_code_form=min(sy["limits"][k] for k in ["sat_theta_sp", "sat_Tc_cmd", "sat_Tr_cmd", "rate"]), c_safe_code_form=min(sy["limits"][k] for k in sy["limits"] if k.startswith("safe")),
                c_star=sy["c_full"], c=sy["c_star"], binding=sy["binding"], half_extents=dict(V_mps=sy["extents"]["V"], gamma_deg=float(np.degrees(sy["extents"]["gamma"])), theta_deg=float(np.degrees(sy["extents"]["theta"])), Tc_N=sy["extents"]["Tc"], Tr_N=sy["extents"]["Tr"]),
                pitch_closed_form=gm["a_p_exact"], a_p=gm["a_p"], a3=g1["al"]["a1"], a4_M1=g1["lift"]["a1"], thr_M1=g1["lift"]["idle_threshold"], a4_M3=g3["lift"]["a1"], thr_M3=g3["lift"]["idle_threshold"],
                gam=dict(a51=g1["gam_hi"]["a1"], a52=g1["gam_hi"]["a2"], a61=g1["gam_lo"]["a1"], a62=g1["gam_lo"]["a2"]), M4=g1["lift"]["M1"],
                feas_A1_meas=fe["A1"]["feasible"]["meas"], cg_vertices=sc["summary_numbers"]["cg_final"]["vertices"],
                M3_accel_g=mf["prop5_bounds"]["M3_lift_coverage"]["eps_f_max_accel_only_g"], M3_accel_thrust_g=mf["prop5_bounds"]["M3_lift_coverage"]["eps_f_max_with_thrust_HT_g"],
                M3_budget=mf["prop5_bounds"]["M3_lift_coverage"]["budget"], nominal_polar_margin_old=-json.load(open(SUB + "results/design/judge.json"))["theory"]["prop5_lift"]["S_family"]["S1_bound_N"],
                h4_design_M1=gm["M1"]["gains"]["lift"]["hmin_design"],
                prop4=dict(budget=fe["B"]["B5"]["0.5"]["alpha_sqrt_c"], rho_dot_admissible=fe["B"]["B5"]["0.5"]["ignoring_r"]["rho_dot_admissible"], bias_ratio=fe["B"]["B5"]["0.5"]["trim_bias_over_alpha_sqrt_c"]),
                pitchrate_published=pitchrate_published(gm["a_p"]),
                note="submitted controller: K, P, c from code/synth.json; measured-lift gains (old model) from gains_meas.json; nominal_polar_margin_old from results/design/judge.json theory.prop5_lift.S_family.S1_bound_N")

V4_SYNTH = IFAC + "results/v4/synth_v4.json"   # read only: v4 column of the comparison

def cmp_values(S):
    """the quantities of the comparison table (synth_v5.md Section 13), from a synth_v4.json or synth_v5.json dictionary."""
    R = S["region"]; V = S["variants"]; T = S["line2_trim_assumption2"]; fe = S.get("feasibility", {}); c2 = S.get("corollary2", {})
    cg = S.get("constraint_generation", {}); p4 = S.get("prop4", {}); vol = S["volume"]; pr = R["pitch"]["remark_pitchrate"]; g1, g3 = V["M1"]["gains"], V["M3"]["gains"]
    ra, a0 = T.get("remedy_a"), T["submitted_rule"]; cov = c2.get("coverage", {}).get("M3", {})
    return dict(n_vert=S["vertex_family"]["n_vert"], n_vert_0p5=S["prop1_check"]["grid_0p5mps"]["n"], n_vert_0p1=S["prop1_check"]["direct_0p1mps"]["n"],
                g_hat=T["g_hat_used"], remedy_a_used=ra is not None, q_t_degps=(ra or a0)["q_t_max_degps"], q_t_submitted_rule_degps=a0["q_t_max_degps"],
                rscale=S["K"]["rscale"], wc_eig=S["vertex_family"]["wc_eig"], alpha_max=S["alpha_max"]["alpha_max"], alpha_d=vol["final"]["alpha_d"],
                delta_rho=vol["final"]["delta_rho"], delta_P=vol["final"]["delta_P"], eps=vol["final"]["eps"], alpha=vol["final"]["alpha"],
                mu4=R["mu4"], c_sat=R["c_sat"], c_safe=R["c_safe"], c_safe_m4_3=R["c_safe_m4_3"], c_star=R["c_star"], c_star_binding=R["c_star_binding"], c=R["c"],
                half_extents=R["half_extents"], pitch_closed=R["pitch"]["closed_form"]["common"], a_p=R["pitch"]["a_p"], theta_q_deg=pr["theta_q_deg"],
                joint_pitch_deg=[pr["joint_lo_deg"], pr["joint_hi_deg"]], a3=g1["al"]["a1"], h4min=g1["lift"]["hmin"], h4min_sampled=g1["lift"]["hmin_sampled"], M4=g1["lift"]["M1"],
                a4_M1=g1["lift"]["a1"], thr_M1=g1["lift"]["idle_threshold"], a4_M3=g3["lift"]["a1"], thr_M3=g3["lift"]["idle_threshold"],
                gam=dict(a51=g1["gam_hi"]["a1"], a52=g1["gam_hi"]["a2"], a61=g1["gam_lo"]["a1"], a62=g1["gam_lo"]["a2"]),
                idle_M1=[R["idle"]["M1"]["nominal"]["failures"], R["idle"]["M1"]["random"]["failures_at_or_above_threshold"]],
                feas_S=fe.get("A_S_nominal", {}).get("feasible_frac"), cg_vertices=cg.get("n_active_vertices"), M3_budget=cov.get("budget"),
                M3_accel_g=cov.get("accel_g_covered"), M3_accel_thrust_g=cov.get("accel_g_covered_with_thrust"),
                nominal_polar_margin=c2.get("nominal_polar", {}).get("m4_at_M1_gain"), trim_lift_margin=T["trim_lift_margin_min_N"],
                prop4_budget=p4.get("budget_alpha_sqrt_c"), prop4_rho_dot=p4.get("rho_dot_admissible"), prop4_provable=p4.get("provable"), prop4_bias_ratio=p4.get("corner_bias_over_budget"))

def stage_report():
    K, P, Pbar, Kbar = load_final(); T = jload("trim.json"); out = dict(script="code_v5/synth_v5.py", rules=__doc__.split("RULES (v5).")[1].split("Usage")[0].strip(), ident=IDENT_V5_PATH, nproc_max=NPROC)
    out["line2_trim_assumption2"] = T
    out["design_loop"] = {tag_of(s_): dict(rscale=s_, **{k: v for k, v in jload(f"lmi0_{tag_of(s_)}.json").items() if k in ("wc_eig", "alpha0", "n_unstable", "n_vert")}) for s_ in SCALES if os.path.exists(WORK + f"lmi0_{tag_of(s_)}.json")}
    s_ = chosen_scale(); L0 = jload(f"lmi0_{tag_of(s_)}.json"); LB = jload(f"lmibis_{tag_of(s_)}.json")
    out["vertex_family"] = dict(n_vert=L0["n_vert"], grid_mps=C.V_VERT, aero_int_cruise=L0["aero_int_cruise"], aero_int_6=L0["aero_int_6"], wc_eig=L0["wc_eig"], wc_vertex=L0["wc_vertex"], eig_by_V=L0["eig_by_V"])
    out["K"] = dict(rscale=s_, K=K, Kbar=Kbar, Q=np.diag(C.QW).tolist(), R=(s_ * np.diag(C.RW)).tolist())
    out["alpha_max"] = LB; out["volume"] = jload("volume.json"); out["prop1_check"] = jload("verify.json")
    out["P"] = dict(P=P, Pbar=Pbar, eig_P=np.linalg.eigvalsh(P).tolist(), cond_Pbar=float(np.linalg.cond(Pbar)))
    R = jload("region.json"); out["region"] = {k: v for k, v in R.items() if k not in ("variants",)}; out["variants"] = R["variants"]
    for nm, fn in [("feasibility", "feas.json"), ("corollary2", "cor2.json"), ("constraint_generation", "cg.json"), ("prop4", "prop4.json"), ("checks", "post.json")]:
        if os.path.exists(WORK + fn): out[nm] = jload(fn)
    out["submitted"] = submitted_values()
    S4 = json.load(open(V4_SYNTH)); out["comparison"] = dict(v4=cmp_values(S4), v5=cmp_values(out), v4_source="results/v4/synth_v4.json (read only)",
                                                          submitted="key 'submitted' (old-model values, see its note)")
    # macros of the revised parts (values only; names from revised/parts/macros_*.tex)
    V1, V3 = R["variants"]["M1"]["gains"], R["variants"]["M3"]["gains"]; cov = out.get("corollary2", {}).get("coverage", {}); pr = R["pitch"]["remark_pitchrate"]
    out["macros"] = dict(pitchGainMin=R["pitch"]["closed_form"]["common"], pitchGain=R["pitch"]["a_p"], pitchJointLo=pr["joint_lo_deg"], pitchJointHi=pr["joint_hi_deg"], rateFeasPitch=pr["theta_q_deg"],
                         alphaGain=V1["al"]["a1"], liftGain=V1["lift"]["a1"], liftThresh=V1["lift"]["idle_threshold"], liftGainTight=V3["lift"]["a1"], liftThreshTight=V3["lift"]["idle_threshold"],
                         gamGainOne=V1["gam_hi"]["a1"], gamGainTwoHi=V1["gam_hi"]["a2"], gamGainTwoLo=V1["gam_lo"]["a2"],
                         mrAfourMfour=V3["lift"]["a1"] * V3["lift"]["m"], mrAccelAlone=cov.get("M3", {}).get("accel_g_covered"), mrAccelThrust=cov.get("M3", {}).get("accel_g_covered_with_thrust"),
                         nomPolarMargin=out.get("corollary2", {}).get("nominal_polar", {}).get("m4_at_M1_gain"), trimLiftMargin=T["trim_lift_margin_min_N"], cgVert=out.get("constraint_generation", {}).get("n_active_vertices"),
                         nVert=L0["n_vert"], cStar=R["c_star"], cOp=R["c"], mrBudget=out.get("prop4", {}).get("budget_alpha_sqrt_c"), mrRateProof=out.get("prop4", {}).get("rho_dot_admissible"),
                         mrBiasRatio=out.get("prop4", {}).get("corner_bias_over_budget"), VwbIdle=T["V_wb_idle"], VwbZero=T["V_wb_zero_rotor_alpha0"])
    json.dump(out, open(RES + "synth_v5.json", "w"), indent=1, default=_js); print("saved results/v5/synth_v5.json")
    ctrl = dict(note="v5 controller (M1 main, M3 tightened case) for the simulator; physical units (rad, N, m/s); x = [V, gamma, theta, Tc, Tr], u = [theta_sp, Tc_cmd, Tr_cmd]",
                ident=IDENT_V5_PATH, NOM=NOM, HALF=HALF, KAPPA_INT=KAPPA_INT, GAIN_INT=GAIN_INT, LAMC_INT=LAMC_INT, LAMR_INT=LAMR_INT, BETAC_INT=BETAC_INT, BETAR_INT=BETAR_INT,
                CLA_INT=[NOM["CLa"] - HALF["CLa"], NOM["CLa"] + HALF["CLa"]], g_hat=MD.G_HAT, V0=C.V0, VC=C.VC,
                bounds=dict(QBAR=QBAR, TH_MIN=TH_MIN, TH_MAX=TH_MAX, AL_MAX=AL_MAX, GAM_MIN=GAM_MIN, GAM_MAX=GAM_MAX, KL=KL, T_IDLE=T_IDLE, ALPHA_CAP=ALPHA_CAP, U_MIN=U_MIN, U_MAX=U_MAX),
                K=K, P=P, Pbar=Pbar, Kbar=Kbar, Dsc=np.diag(C.Dsc).tolist(), Esc=np.diag(C.Esc).tolist(), rscale=s_, alpha=out["volume"]["final"]["alpha"], eps=out["volume"]["final"]["eps"],
                delta_P=out["volume"]["final"]["delta_P"], c_sat=R["c_sat"], c_safe=R["c_safe"], c_star=R["c_star"], c=R["c"], mu4=R["mu4"],
                schedule=dict(Vtab=np.linspace(C.V0, C.VC, 91).tolist(), XT=[MD.trim_sched(V)[0].tolist() for V in np.linspace(C.V0, C.VC, 91)], UT=[MD.trim_sched(V)[1].tolist() for V in np.linspace(C.V0, C.VC, 91)],
                              rule="Definition 1 at the nominal parameters, theta_sp^t = theta^t / g_hat; linear interpolation in rho (sim.trim_interp)"),
                variants=R["variants"], bypass="x~'P x~ <= c and measured h_4 >= idle_threshold of the lift gains (m_4 + M_4/a_4)", qp_weight_ESC=[0.1, 10.0, 30.0], DT=0.02,
                rows="filt_v5.rows_meas: barrier rows at the C_Lalpha ends x the row corners of Z (308 rows incl. 8 rate rows), normalised by the W^-1 norm; two-stage QP of code/sim2.two_stage")
    json.dump(ctrl, open(RES + "controller_v5.json", "w"), indent=1, default=_js); print("saved results/v5/controller_v5.json")

if __name__ == "__main__":
    what = sys.argv[1]
    if what == "trim": stage_trim()
    elif what == "lmi0": stage_lmi0(float(sys.argv[2]))
    elif what == "lmibis": stage_lmibis(float(sys.argv[2]))
    elif what == "volume": stage_volume()
    elif what == "verify": stage_verify()
    elif what == "region": stage_region()
    elif what == "feas": stage_feas()
    elif what == "cor2": stage_cor2()
    elif what == "cg": stage_cg()
    elif what == "prop4": stage_prop4()
    elif what == "report": stage_report()
    elif what == "post": stage_post()
    else: raise SystemExit("unknown stage " + what)
