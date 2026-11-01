"""Flight-archive analysis for the revision (R1.5, R2.5): every transition flown by the PX4 threshold logic in the 15 sessions
of the legacy archive, evaluated against the safe set of the paper and used for out-of-sample validation of the model.

Per session: parse the legacy .px4log (px4log.py, copied unchanged from the earlier project), place all topics on a 50 Hz grid
using the logged TIME stamps, fit a constant wind on the wing-borne cruise, reconstruct V, gamma, theta, alpha, Tc, Tr as in
Section 2.6 of the paper, evaluate the six barriers of Eq. (10) with the nominal aerodynamics of Table 3, integrate (1a), (1b),
(1d) with the measured pitch and the logged commands, and re-fit C_L0, C_D0 on the cruise with the procedure of Section 2.6.2.
Output: results/archive_raw.json (per session, per transition) and results/archive_traces.npz (aligned traces for the figure).
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys, os, json, numpy as np
from multiprocessing import Pool
from scipy.signal import savgol_filter
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import px4log
ARCH = ARCH + ""
RES_IN = IFAC + "results/"; RES = IFAC + "results/v5/"
IDENT = json.load(open(IFAC + "code_v5/ident/ident.json"))
SY = json.load(open(IFAC + "code_v5/ident/synth.json"))
G, RHO, M, S = 9.81, 1.225, 8.0, 2.0 * 0.292
NOM = SY["NOM"]; HALF = SY["HALF"]; B = SY["bounds"]
TH_MIN, TH_MAX, AL_MAX, GAM_MIN, GAM_MAX, KL, QBAR = B["TH_MIN"], B["TH_MAX"], B["AL_MAX"], B["GAM_MIN"], B["GAM_MAX"], B["KL"], B["QBAR"]
FLIGHTS = ["sess006", "sess009", "sess021", "sess023", "sess079", "sess088", "sess095", "sess098", "sess102", "sess115", "sess127", "sess129", "sess136", "sess139", "sess144"]
CFG = lambda s: "A" if s in ("sess006", "sess009", "sess021", "sess023") else "B"
KEEP = {"ATT", "ATSP", "ARSP", "LPOS", "AIRS", "OUT0", "OUT1", "ATC1", "VTOL", "STAT", "GPS", "BATT"}
DT = 0.02; V_MIN_AERO = 5.0        # alpha and flight-path barriers are evaluated where the airspeed is at least 5 m/s (as in Fig. 8 of the paper)
BNAMES = ["th_hi", "th_lo", "al", "gam_hi", "gam_lo", "lift"]

def modes(t, rw, tr):
    """0 = multicopter, 1 = fixed wing, 2 = transition (PX4 1.7 keeps RwMode = 1 during both transitions)"""
    mode = np.where(tr > 0.5, 2, np.where(rw > 0.5, 0, 1)); ch = np.where(np.diff(mode) != 0)[0] + 1
    seq = [(float(t[0]), int(mode[0]))] + [(float(t[i]), int(mode[i])) for i in ch]; ev = []
    for k in range(1, len(seq)):
        if seq[k][1] != 2: continue
        prev = seq[k - 1][1]; nxt = seq[k + 1] if k + 1 < len(seq) else (float(t[-1]), -1)
        if prev == 0 and nxt[1] == 1: ev.append(("front", seq[k][0], nxt[0]))          # transition start, rotor cut (fixed-wing mode reached)
        elif prev == 1 and nxt[1] == 0: ev.append(("back", seq[k][0], nxt[0]))         # pusher cut and rotors on, multicopter mode reached
        elif prev == 0 and nxt[1] == 0: ev.append(("aborted_front", seq[k][0], nxt[0]))
        else: ev.append(("other", seq[k][0], nxt[0]))
    return ev

def segments(mask, t, min_len):
    out = []; i = 0; n = len(mask)
    while i < n:
        if mask[i]:
            j = i
            while j + 1 < n and mask[j + 1]: j += 1
            if t[j] - t[i] >= min_len: out.append((t[i], t[j]))
            i = j + 1
        else: i += 1
    return out

def load(sess):
    L = px4log.read(os.path.join(ARCH, sess, "log001.px4log"), KEEP)
    for k, d in L.items():                                               # drop rows logged before the first TIME message
        if k != "_meta" and isinstance(d, dict) and "t" in d:
            ok = np.isfinite(d["t"])
            if not ok.all(): L[k] = {c: (np.asarray(v)[ok] if not isinstance(v, list) else [x for x, o in zip(v, ok) if o]) for c, v in d.items()}
    t0 = max(L["LPOS"]["t"][0], L["ATT"]["t"][0]) + 1; t1 = min(L["LPOS"]["t"][-1], L["ATT"]["t"][-1]) - 1; tg = np.arange(t0, t1, DT)
    I = lambda name, col: np.interp(tg, L[name]["t"], np.asarray(L[name][col], float))
    d = dict(t=tg, th=I("ATT", "Pitch"), phi=I("ATT", "Roll"), q=I("ATT", "PitchRate"), thsp=I("ATSP", "PitchSP"), tsp=I("ATSP", "ThrustSP"), qsp=I("ARSP", "PitchRateSP"),
             vn=I("LPOS", "VX"), ve=I("LPOS", "VY"), vd=I("LPOS", "VZ"), z=I("LPOS", "Z"), pusher=np.clip(I("ATC1", "Thrust"), 0, 1), pusher_pwm=I("OUT1", "Out4"),
             landed=np.interp(tg, L["STAT"]["t"], np.asarray(L["STAT"]["Landed"], float)) > 0.5)
    mot = np.stack([I("OUT0", "Out%d" % k) for k in range(4)], 1); d["rot"] = np.clip((mot.mean(1) - 1150.0) / 850.0, 0, 1); d["rot_max"] = np.clip((mot.max(1) - 1150.0) / 850.0, 0, 1); d["rotors_on"] = mot.max(1) > 1200
    v = L["VTOL"]; d["rw"] = np.interp(tg, v["t"], np.asarray(v["RwMode"], float)) > 0.5; d["tr"] = np.interp(tg, v["t"], np.asarray(v["TransMode"], float)) > 0.5
    d["events"] = modes(np.asarray(v["t"]), np.asarray(v["RwMode"]), np.asarray(v["TransMode"]))
    d["airs_t"] = np.asarray(L["AIRS"]["t"]); d["airs_tas"] = np.asarray(L["AIRS"]["TrueSpeed"], float)
    d["rates"] = {k: float(len(L[k]["t"]) / (L[k]["t"][-1] - L[k]["t"][0])) for k in ["ATT", "LPOS", "AIRS", "OUT0", "ATC1", "ARSP"]}
    return d

def wind_fit(d):
    tg = d["t"]; air = np.interp(tg, d["airs_t"], d["airs_tas"])
    cruise = (~d["rw"]) & (~d["tr"]) & (~d["rotors_on"]) & (air > 9.0) & (~d["landed"])
    for min_len, skip, label in ((15.0, 3.0, "cruise segments >= 15 s"), (4.0, 1.0, "fixed-wing segments >= 4 s (no cruise >= 15 s in this flight)")):
        segs = [(a + skip, b) for a, b in segments(cruise, tg, min_len)]
        mc = np.zeros_like(cruise)
        for a, b in segs: mc |= (tg >= a) & (tg <= b)
        ta = d["airs_t"][(d["airs_t"] > tg[0]) & (d["airs_t"] < tg[-1])]; ka = np.searchsorted(tg, ta).clip(0, len(tg) - 1); use = mc[ka]
        if use.sum() >= 10: break
    ta, ka = ta[use], ka[use]; va = np.interp(ta, d["airs_t"], d["airs_tas"]); vn, ve, vd = (np.interp(ta, tg, d[c]) for c in ("vn", "ve", "vd"))
    res = lambda p: np.sqrt((vn - p[0]) ** 2 + (ve - p[1]) ** 2 + vd ** 2) - va
    sol = least_squares(res, [0.0, 0.0]); r0 = np.sqrt(np.mean(res([0.0, 0.0]) ** 2))
    return dict(w=sol.x.tolist(), rms=float(np.sqrt(np.mean(sol.fun ** 2))), rms_no_wind=float(r0), n=int(use.sum()), basis=label), mc

def states(d, w):
    vna, vea = d["vn"] - w[0], d["ve"] - w[1]
    d["V"] = np.sqrt(vna ** 2 + vea ** 2 + d["vd"] ** 2); d["gam"] = np.arctan2(-d["vd"], np.hypot(vna, vea)); d["al"] = d["th"] - d["gam"]

def barriers(d, kr, p=NOM):
    V, gam, th = d["V"], d["gam"], d["th"]; al = th - gam; Tr = kr * d["rot"]; Vs = np.maximum(V, 1.0)
    L = 0.5 * RHO * Vs ** 2 * S * (p["CL0"] + p["CLa"] * al)
    H = dict(th_hi=TH_MAX - th, th_lo=th - TH_MIN, al=AL_MAX - al, gam_hi=GAM_MAX - gam, gam_lo=gam - GAM_MIN, lift=L + Tr * np.cos(al) - (1 - KL) * M * G * np.cos(gam))
    aero_ok = V >= V_MIN_AERO
    for k in ("al", "gam_hi", "gam_lo"): H[k] = np.where(aero_ok, H[k], np.nan)
    return H, L

def window_stats(d, H, m):
    """barrier minima, time and fraction with any barrier negative, on the samples of mask m"""
    Hm = np.stack([H[k][m] for k in BNAMES]); anyneg = np.nanmin(np.where(np.isnan(Hm), np.inf, Hm), 0) < 0
    out = dict(min_margin={k: (float(np.nanmin(H[k][m])) if np.isfinite(H[k][m]).any() else None) for k in BNAMES},
               frac_any_violated=float(anyneg.mean()), time_any_violated_s=float(anyneg.sum() * DT),
               violated=[k for k in BNAMES if np.isfinite(H[k][m]).any() and np.nanmin(H[k][m]) < 0])
    out["time_violated_s"] = {k: float(np.sum(np.nan_to_num(H[k][m], nan=1.0) < 0) * DT) for k in BNAMES}
    return out

def simulate(d, i0, i1, kr, p=NOM):
    """(1a), (1b), (1d) with the measured pitch (Savitzky-Golay smoothed, as in the paper) as input, the logged pusher command
    (actuator group 1 thrust, 84 Hz) and the logged rotor outputs as commands, nominal parameters, from the recorded initial state"""
    tg = d["t"][i0:i1]; th = d["th_s"][i0:i1]; tc = d["pusher"][i0:i1]; rot = d["rot"][i0:i1]
    def f(t, x):
        V, gam, Tc, Tr = x; a = np.interp(t, tg, th) - gam; Vs = max(V, 1.0); qb = 0.5 * RHO * Vs ** 2; CL = p["CL0"] + p["CLa"] * a
        Lw = qb * S * CL; D = qb * S * (p["CD0"] + p["k"] * CL ** 2)
        return [(Tc * np.cos(a) - D - Tr * np.sin(a) - M * G * np.sin(gam)) / M, (Lw + Tc * np.sin(a) + Tr * np.cos(a) - M * G * np.cos(gam)) / (M * Vs),
                (p["k_c"] * np.interp(t, tg, tc) - Tc) / p["tau_c"], (kr * np.interp(t, tg, rot) - Tr) / p["tau_r"]]
    x0 = [d["V"][i0], d["gam"][i0], p["k_c"] * tc[0], kr * rot[0]]
    sol = solve_ivp(f, (tg[0], tg[-1]), x0, t_eval=tg, max_step=DT, rtol=1e-6, atol=1e-8)
    Vm, gm = d["V"][i0:i1], d["gam"][i0:i1]; n = min(len(sol.t), len(Vm))
    eV = sol.y[0][:n] - Vm[:n]; eg = sol.y[1][:n] - gm[:n]
    return dict(V_rmse=float(np.sqrt(np.mean(eV ** 2))), gam_rmse_deg=float(np.degrees(np.sqrt(np.mean(eg ** 2)))), V_range=float(np.ptp(Vm)), gam_range_deg=float(np.degrees(np.ptp(gm))),
                duration_s=float(tg[-1] - tg[0]), completed=bool(sol.success and len(sol.t) == len(tg))), sol

def cruise_aero(d, mc):
    """Section 2.6.2: C_L0 from the cruise lift balance (bank included), C_D0 from the airspeed equation with k_c and k fixed at Table 3"""
    tg = d["t"]; V = savgol_filter(d["V"], 25, 3); gam = savgol_filter(d["gam"], 25, 3); gdot = savgol_filter(d["gam"], 25, 3, deriv=1, delta=DT)
    Vdot = savgol_filter(d["V"], 51, 3, deriv=1, delta=DT); th, phi, tsp = d["th"], d["phi"], d["tsp"]; al = th - gam; qb = 0.5 * RHO * V ** 2
    kc, CLa, k = NOM["k_c"], NOM["CLa"], NOM["k"]
    CLreq = (M * V * gdot + M * G * np.cos(gam) - kc * tsp * np.sin(al)) / (np.cos(phi) * qb * S); c0 = CLreq - CLa * al
    CL0 = float(np.mean(c0[mc])); CLm = CL0 + CLa * al
    cd = (kc * tsp * np.cos(al) - M * Vdot - M * G * np.sin(gam)) / (qb * S) - k * CLm ** 2; CD0 = float(np.mean(cd[mc]))
    wins = np.arange(tg[mc][0], tg[mc][-1], 20.0); wcl, wcd = [], []
    for a0 in wins:
        mm = mc & (tg >= a0) & (tg < a0 + 20.0)
        if mm.sum() > 300: wcl.append(float(np.mean(c0[mm]))); wcd.append(float(np.mean(cd[mm])))
    return dict(CL0=CL0, CD0=CD0, CL0_win_std=float(np.std(wcl, ddof=1)) if len(wcl) > 1 else None, CD0_win_std=float(np.std(wcd, ddof=1)) if len(wcd) > 1 else None, n_win=len(wcl),
                cruise_s=float(mc.sum() * DT), V_cruise=float(V[mc].mean()), alpha_cruise_deg=float(np.degrees(al[mc].mean())), tsp_cruise=float(tsp[mc].mean()),
                roll_rms_cruise_deg=float(np.degrees(np.sqrt(np.mean(phi[mc] ** 2)))))

def hover_cal(d):
    """hover balance as in the earlier project: multicopter mode, airborne, horizontal ground speed below 1 m/s, above 5 m, rotors on"""
    hov = d["rw"] & (~d["tr"]) & (~d["landed"]) & (np.hypot(d["vn"], d["ve"]) < 1.0) & (-d["z"] > 5) & d["rotors_on"]
    if hov.sum() < 100: return dict(hover_s=float(hov.sum() * DT))
    return dict(hover_s=float(hov.sum() * DT), rot_hover=float(d["rot"][hov].mean()), k_r_8kg=float(M * G / d["rot"][hov].mean()))

def one(sess, kr_cfg=None):
    d = load(sess); cfg = CFG(sess); W, mc = wind_fit(d); states(d, W["w"]); d["th_s"] = savgol_filter(d["th"], 11, 3)
    kr = NOM["k_r"] if cfg == "A" else kr_cfg
    H, Lw = barriers(d, kr); tg = d["t"]; idx = lambda t: int(np.clip(np.searchsorted(tg, t), 0, len(tg) - 1))
    r = dict(session=sess, config=cfg, k_r=kr, wind=W, rates_hz=d["rates"], hover=hover_cal(d), transitions=[], aborted=[], skipped=[])
    r["roll_trans_note"] = "the model assumes zero roll; roll extremes are reported per window"
    if mc.sum() > 500 and W["basis"].startswith("cruise"): r["aero"] = cruise_aero(d, mc)
    else: r["aero"] = None; r["aero_note"] = "no wing-borne cruise segment of 15 s or more: C_L0 and C_D0 not estimated"
    alt = -d["z"]; airs = lambda a, b: [(float(x - a), float(y)) for x, y in zip(d["airs_t"], d["airs_tas"]) if a <= x <= b]
    traces = []
    for kind, ta, tb in d["events"]:
        i_a = idx(ta)
        if kind in ("aborted_front", "other"):
            m = (tg >= ta) & (tg <= tb + 3); r["aborted"].append(dict(kind=kind, t_start=ta, t_end=tb, duration_s=tb - ta, V_max=float(d["V"][m].max()) if m.any() else None,
                                                                  airborne=bool(not d["landed"][i_a]), rotors_on_min=bool(d["rotors_on"][m].all()) if m.any() else None)); continue
        if kind == "front":
            t_cut = tb; m_all = (tg >= ta - 2.0) & (tg <= t_cut + 10.0); m_post = (tg >= t_cut) & (tg <= t_cut + 10.0); k = idx(t_cut)
            if d["landed"][i_a] or d["V"][m_all].max() < 8.0: r["skipped"].append(dict(kind=kind, t=ta, reason="on ground or below 8 m/s")); continue
            hl = H["lift"][m_post]; neg = hl < 0; first_neg = float(tg[m_post][np.argmax(neg)] - t_cut) if neg.any() else None
            # altitude change after the cut, and the lift deficit integrated over time (N s)
            post = dict(min_lift_margin=float(hl.min()), t_min_lift_after_cut=float(tg[m_post][np.argmin(hl)] - t_cut), time_lift_negative_s=float(neg.sum() * DT),
                        frac_post_window_lift_negative=float(neg.mean()), first_negative_after_cut_s=first_neg, lift_deficit_Ns=float(-np.sum(np.minimum(hl, 0)) * DT),
                        alpha_min_deg=float(np.degrees(np.nanmin(d["al"][m_post]))), theta_min_deg=float(np.degrees(d["th"][m_post].min())),
                        gamma_min_deg=float(np.degrees(d["gam"][m_post].min())), alt_change_m=float(alt[m_post].min() - alt[k]), V_min_after_cut=float(d["V"][m_post].min()))
            at_cut = dict(V=float(d["V"][k]), alpha_deg=float(np.degrees(d["al"][k])), gamma_deg=float(np.degrees(d["gam"][k])), theta_deg=float(np.degrees(d["th"][k])),
                          lift_margin=float(H["lift"][k]), wing_lift_frac=float(Lw[k] / (M * G)), rot_before_cut=float(d["rot"][idx(t_cut - 0.3)]), pusher=float(d["pusher"][k]),
                          last_airs_before_cut=[(float(x - t_cut), float(y)) for x, y in zip(d["airs_t"], d["airs_tas"]) if t_cut - 1.5 <= x <= t_cut][-1:] )
            rec = dict(kind="front", t_start=ta, t_cut=t_cut, duration_s=t_cut - ta, at_cut=at_cut, post_cut=post, window=window_stats(d, H, m_all), window_def="[start - 2 s, cut + 10 s]")
            i0, i1 = idx(ta - 0.5), idx(t_cut + 13.0)
            ref = t_cut; tr_m = (tg >= ref - 3.0) & (tg <= ref + 10.0)
        else:
            m_all = (tg >= ta - 2.0) & (tg <= ta + 12.0)
            if d["landed"][i_a] or d["V"][(tg >= ta - 2) & (tg <= ta + 0.5)].max() < 8.0: r["skipped"].append(dict(kind=kind, t=ta, reason="on ground or below 8 m/s at the switch")); continue
            aero = m_all & (d["V"] >= V_MIN_AERO); alm = np.where(aero, d["al"], np.nan)
            aero8 = m_all & (d["V"] >= 8.0); alm8 = np.where(aero8, d["al"], np.nan)
            ex = dict(alpha_max_deg=float(np.degrees(np.nanmax(alm[m_all]))), t_alpha_max=float(tg[m_all][np.nanargmax(alm[m_all])] - ta),
                      time_alpha_above_bound_s=float(np.sum(np.nan_to_num(alm[m_all], nan=-1) > AL_MAX) * DT), frac_aero_alpha_above_bound=float(np.mean(alm[aero] > AL_MAX)) if aero.any() else None,
                      time_alpha_above_10deg_s=float(np.sum(np.nan_to_num(alm[m_all], nan=-1) > np.radians(10)) * DT),
                      alpha_max_V8_deg=float(np.degrees(np.nanmax(alm8[m_all]))) if aero8.any() else None, time_alpha_above_bound_V8_s=float(np.sum(np.nan_to_num(alm8[m_all], nan=-1) > AL_MAX) * DT),
                      theta_max_deg=float(np.degrees(d["th"][m_all].max())), theta_min_deg=float(np.degrees(d["th"][m_all].min())), time_theta_above_bound_s=float(np.sum(d["th"][m_all] > TH_MAX) * DT),
                      gamma_min_deg=float(np.degrees(np.nanmin(np.where(aero, d["gam"], np.nan)[m_all]))), rot_max=float(d["rot_max"][m_all].max()), time_rot_saturated_s=float(np.sum(d["rot_max"][m_all] > 0.93) * DT),
                      V_at_switch=float(d["V"][i_a]), alpha_at_switch_deg=float(np.degrees(d["al"][i_a])), theta_at_switch_deg=float(np.degrees(d["th"][i_a])), alt_change_m=float(alt[m_all & (tg >= ta)].min() - alt[i_a]),
                      alpha_bound_exceeded_before_switch=bool(np.nanmax(np.where(aero & (tg < ta), d["al"], np.nan)[m_all]) > AL_MAX) if (aero & (tg < ta)).any() else None,
                      seconds_to_V5=float(tg[(tg >= ta) & (d["V"] < V_MIN_AERO)][0] - ta) if ((tg >= ta) & (d["V"] < V_MIN_AERO)).any() else None,
                      lift_margin_min=float(np.nanmin(H["lift"][aero])) if aero.any() else None)
            rec = dict(kind="back", t_start=ta, t_mc=tb, duration_s=tb - ta, excursion=ex, window=window_stats(d, H, m_all), window_def="[switch - 2 s, switch + 12 s]")
            i0 = idx(ta - 3.0); later = (tg > ta) & (tg <= ta + 12.0) & (((d["al"] > np.radians(10)) & (d["V"] >= V_MIN_AERO)) | (d["V"] < V_MIN_AERO))
            i1 = idx(tg[later][0]) if later.any() else idx(ta + 12.0)
            ref = ta; tr_m = (tg >= ref - 2.0) & (tg <= ref + 10.0)
        # pitch rate: commanded (rate setpoint of the attitude loop, 84 Hz) and measured, against q_bar; whole window and its wing-borne part (V >= 5 m/s)
        wb = m_all & (d["V"] >= V_MIN_AERO)
        rec["rate"] = dict(qsp_max_dps=float(np.degrees(np.abs(d["qsp"][m_all]).max())), q_max_dps=float(np.degrees(np.abs(d["q"][m_all]).max())),
                           qsp_max_wingborne_dps=float(np.degrees(np.abs(d["qsp"][wb]).max())) if wb.any() else None, q_max_wingborne_dps=float(np.degrees(np.abs(d["q"][wb]).max())) if wb.any() else None,
                           time_qsp_above_qbar_s=float(np.sum(np.abs(d["qsp"][m_all]) > QBAR) * DT), time_qsp_above_qbar_wingborne_s=float(np.sum(np.abs(d["qsp"][wb]) > QBAR) * DT),
                           time_q_above_qbar_wingborne_s=float(np.sum(np.abs(d["q"][wb]) > QBAR) * DT))
        rec["roll_max_deg"] = float(np.degrees(np.abs(d["phi"][m_all]).max())); rec["roll_max_wingborne_deg"] = float(np.degrees(np.abs(d["phi"][wb]).max())) if wb.any() else None
        rec["theta_max_wingborne_deg"] = float(np.degrees(d["th"][wb].max())) if wb.any() else None
        rec["alpha_range_wingborne_deg"] = [float(np.degrees(np.nanmin(d["al"][wb]))), float(np.degrees(np.nanmax(d["al"][wb])))] if wb.any() else None
        # scope flags (objective, fixed before the summary): the model is longitudinal (roll 0), the polar is linear (-15 to 10 deg), and the wind is fitted on a cruise
        fl = []
        if rec["roll_max_wingborne_deg"] is not None and rec["roll_max_wingborne_deg"] > 30: fl.append("roll above 30 deg while wing-borne")
        if not W["basis"].startswith("cruise"): fl.append("wind not fitted on a cruise of 15 s or more")
        prev_ev = [e for e in d["events"] if e[0] in ("front", "back") and e[2] <= ta]
        if kind == "back" and prev_ev and prev_ev[-1][0] == "front" and ta - prev_ev[-1][2] < 15: fl.append("back transition %.0f s after the rotor cut (short hop)" % (ta - prev_ev[-1][2]))
        if kind == "front":
            nxt = [e for e in d["events"] if e[0] == "back" and e[1] >= tb]
            if nxt and nxt[0][1] - tb < 15: fl.append("back transition %.0f s after this rotor cut (short hop)" % (nxt[0][1] - tb))
        rec["flags"] = fl
        ma = (d["airs_t"] >= tg[m_all][0]) & (d["airs_t"] <= tg[m_all][-1])
        rec["V_vs_airs_rms"] = float(np.sqrt(np.mean((np.interp(d["airs_t"][ma], tg, d["V"]) - d["airs_tas"][ma]) ** 2))) if ma.sum() >= 3 else None
        if i1 - i0 > 50:
            val, sol = simulate(d, i0, i1, kr); val["window"] = [float(tg[i0] - ref), float(tg[i1 - 1] - ref)]; val["after_ref_s"] = float(max(0.0, tg[i1 - 1] - ref)); rec["validation"] = val
            sim_tr = dict(t=sol.t - ref, V=sol.y[0], gam=sol.y[1])
            if kind == "front":      # diagnostic only: the pusher gain (beta_c x k_c) that best explains the airspeed of this front transition
                grid = np.round(np.arange(0.6, 2.41, 0.1), 2); ev = [simulate(d, i0, i1, kr, dict(NOM, k_c=NOM["k_c"] * b))[0]["V_rmse"] for b in grid]
                val["best_beta_c"] = float(grid[int(np.argmin(ev))]); val["V_rmse_best_beta_c"] = float(min(ev))
        else: rec["validation"] = None; sim_tr = None
        r["transitions"].append(rec)
        traces.append(dict(session=sess, config=cfg, kind=kind, t=tg[tr_m] - ref, V=d["V"][tr_m], al=np.where(d["V"][tr_m] >= V_MIN_AERO, d["al"][tr_m], np.nan), gam=d["gam"][tr_m],
                           th=d["th"][tr_m], lift=H["lift"][tr_m], rot=d["rot"][tr_m], pusher=d["pusher"][tr_m], alt=alt[tr_m] - alt[idx(ref)], sim=sim_tr,
                           Vm=d["V"][i0:i1], gm=d["gam"][i0:i1], tm=tg[i0:i1] - ref))
    return r, traces

def run_all(kr_B):
    with Pool(8) as pool: out = pool.starmap(one, [(s, kr_B) for s in FLIGHTS])
    return [o[0] for o in out], [tr for o in out for tr in o[1]]

def hover_only(sess):
    return sess, hover_cal(load(sess))

if __name__ == "__main__":
    # pass 1: rotor map of each configuration from the hover balance at 8 kg (flights with at least 20 s of steady hover)
    with Pool(8) as pool: hov = dict(pool.map(hover_only, FLIGHTS))
    rot_h = {c: [hov[s]["rot_hover"] for s in FLIGHTS if CFG(s) == c and hov[s].get("rot_hover") and hov[s]["hover_s"] >= 20] for c in "AB"}
    kr = {c: M * G / np.mean(rot_h[c]) for c in "AB"}
    print("hover throttle per configuration:", {c: np.round(v, 3).tolist() for c, v in rot_h.items()}, "k_r(8 kg):", {c: round(v, 1) for c, v in kr.items()}, "paper k_r (A):", round(NOM["k_r"], 1))
    rows, traces = run_all(kr["B"])
    json.dump(dict(k_r_hover=kr, rot_hover=rot_h, hover=hov, rows=rows), open(RES + "archive_raw.json", "w"), indent=1, default=float)
    np.save(RES + "archive_traces.npy", np.array(traces, dtype=object), allow_pickle=True)
    for r in rows:
        print(r["session"], r["config"], "wind", np.round(r["wind"]["w"], 2), "rms %.2f (%s, n=%d)" % (r["wind"]["rms"], r["wind"]["basis"][:20], r["wind"]["n"]), "aero", {k: round(v, 3) for k, v in (r.get("aero") or {}).items() if k in ("CL0", "CD0", "CL0_win_std", "CD0_win_std") and v is not None})
        for t in r["transitions"]:
            v = t["validation"] or {}
            if t["kind"] == "front":
                print("   F t=%7.1f dur %.1f | cut V %.1f al %.1f lift %.1f wing %.2f | post min lift %.1f N at +%.1f s, neg %.1f s, alt %.1f m | Vrmse %.2f grmse %.1f" % (
                    t["t_start"], t["duration_s"], t["at_cut"]["V"], t["at_cut"]["alpha_deg"], t["at_cut"]["lift_margin"], t["at_cut"]["wing_lift_frac"], t["post_cut"]["min_lift_margin"],
                    t["post_cut"]["t_min_lift_after_cut"], t["post_cut"]["time_lift_negative_s"], t["post_cut"]["alt_change_m"], v.get("V_rmse", np.nan), v.get("gam_rmse_deg", np.nan)))
            else:
                e = t["excursion"]
                print("   B t=%7.1f dur %.1f | V %.1f | al max %.1f (>5 for %.1f s) th max %.1f gam min %.1f rot max %.2f qsp %.0f | viol %.2f | Vrmse %.2f grmse %.1f over %.1f s" % (
                    t["t_start"], t["duration_s"], e["V_at_switch"], e["alpha_max_deg"], e["time_alpha_above_bound_s"], e["theta_max_deg"], e["gamma_min_deg"], e["rot_max"], t["rate"]["qsp_max_dps"],
                    t["window"]["frac_any_violated"], v.get("V_rmse", np.nan), v.get("gam_rmse_deg", np.nan), v.get("duration_s", np.nan)))
        for a in r["aborted"]: print("   aborted", a)
        for a in r["skipped"]: print("   skipped", a)
