"""Measured lift margin on every recorded hand-off of the 15-session archive (rule E7 of final_eval.py).  No file is
written here.  Uses the read-only copies code_v5/ident/px4log.py and code_v5/ident/archive.py (= code/archive, paths
repointed).  Logs are read only.
Identity (rotor thrust drops out): h_4 = m f_perp - T_c sin(alpha) - (1 - kappa_L) m g cos(gamma),
f_perp = f_x sin(alpha) - f_z cos(alpha) (body FRD specific force from the logged accelerometer, topic CMB)."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys, os, json, numpy as np
from scipy.signal import butter, filtfilt
sys.path.insert(0, IFAC + "code_v5/ident")
import px4log, archive as A
from model import NOM as NOM5, KL as KL5

G0, M0 = 9.81, 8.0
RAW_IN = IFAC + "results/archive_raw.json"      # read only: k_r of configuration B, scope flags
KC4 = float(NOM5["k_c"]); FC_MAIN = 2.0; FC_CHECK = (1.0, 5.0)

def cmb_on_grid(c, tg, fc):
    t = np.asarray(c["t"], float); ok = np.isfinite(t); t = t[ok]; ax = np.asarray(c["ax"], float)[ok]; az = np.asarray(c["az"], float)[ok]
    tu, inv = np.unique(t, return_inverse=True); cnt = np.bincount(inv); axu = np.bincount(inv, ax) / cnt; azu = np.bincount(inv, az) / cnt
    tf = np.arange(tu[0], tu[-1], 0.01); b, a = butter(4, fc / 50.0)
    axf = filtfilt(b, a, np.interp(tf, tu, axu)); azf = filtfilt(b, a, np.interp(tf, tu, azu))
    return np.interp(tg, tf, axf), np.interp(tg, tf, azf)

def h_meas(d, fx, fz, kc=KC4):
    al, gam = d["al"], d["gam"]; fperp = fx * np.sin(al) - fz * np.cos(al); Tc = kc * d["pusher"]
    return M0 * fperp - Tc * np.sin(al) - (1 - KL5) * M0 * G0 * np.cos(gam), fperp

def h_kin(d, kc=KC4, fc=FC_MAIN):
    """check E7b: the same margin from kinematics only (no accelerometer).  m f_perp = m (V gamma_dot + g cos(gamma)) in the
    vertical plane, with gamma and V from the wind-corrected local-position velocity, gamma low-passed like the
    accelerometer (zero-phase 4th-order Butterworth at fc on the 50 Hz grid) and differentiated."""
    b, a = butter(4, fc / (0.5 / A.DT)); gf = filtfilt(b, a, d["gam"]); Vf = filtfilt(b, a, d["V"]); gd = np.gradient(gf, A.DT)
    al = d["al"]; return M0 * (Vf * gd + G0 * np.cos(d["gam"])) - kc * d["pusher"] * np.sin(al) - (1 - KL5) * M0 * G0 * np.cos(d["gam"])

def cruise_windows(tg, lvl, hmeas, hkin, span=10.0):
    """check E7c: consecutive 10 s windows lying fully inside the level-cruise mask; share of windows in which the measured
    (and the kinematic) margin goes below zero somewhere, and the time below zero per window."""
    n = int(round(span / A.DT)); out = dict(n=0, measured_neg=0, kinematic_neg=0, measured_time_neg=[], kinematic_time_neg=[]); i = 0
    while i + n <= len(tg):
        if lvl[i:i + n].all():
            out["n"] += 1; a, b = hmeas[i:i + n], hkin[i:i + n]
            out["measured_neg"] += int((a < 0).any()); out["kinematic_neg"] += int((b < 0).any())
            out["measured_time_neg"].append(float(np.sum(a < 0) * A.DT)); out["kinematic_time_neg"].append(float(np.sum(b < 0) * A.DT)); i += n
        else: i += 1
    return out

def neg_stats(h, dt=A.DT):
    neg = h < 0; longest = run = 0
    for v in neg:
        run = run + 1 if v else 0; longest = max(longest, run)
    return dict(min=float(np.min(h)), time_neg_s=float(neg.sum() * dt), longest_neg_s=float(longest * dt), any_neg=bool(neg.any()))

def ground_residual(d, fx, fz):
    """static check (not used): on the ground before the first take-off, f_x - g sin(theta) and f_z + g cos(theta) cos(phi)."""
    tg = d["t"]; land = d["landed"]; first_air = np.argmax(~land) if (~land).any() else len(tg)
    m = land & (np.arange(len(tg)) < first_air)
    if m.sum() < 50: return None
    return dict(n=int(m.sum()), fx_res=float(np.mean(fx[m] - G0 * np.sin(d["th"][m]))), fz_res=float(np.mean(fz[m] + G0 * np.cos(d["th"][m]) * np.cos(d["phi"][m]))))

def one(sess):
    raw = json.load(open(RAW_IN)); krB = float(raw["k_r_hover"]["B"]); rows_old = {r["session"]: r for r in raw["rows"]}
    d = A.load(sess); cfg = A.CFG(sess); W, mc = A.wind_fit(d); A.states(d, W["w"])
    C = px4log.read(os.path.join(A.ARCH, sess, "log001.px4log"), {"CMB"})["CMB"]
    tg = d["t"]; fs = {fc: cmb_on_grid(C, tg, fc) for fc in (FC_MAIN,) + FC_CHECK}
    hm = {fc: h_meas(d, *fs[fc])[0] for fc in fs}; fperp = h_meas(d, *fs[FC_MAIN])[1]; hk = h_kin(d)
    kr_sub = A.NOM["k_r"] if cfg == "A" else krB; kr_v5 = float(NOM5["k_r"]) if cfg == "A" else krB
    Hs, _ = A.barriers(d, kr_sub, A.NOM); H4, Lw4 = A.barriers(d, kr_v5, NOM5)
    idx = lambda t: int(np.clip(np.searchsorted(tg, t), 0, len(tg) - 1)); old = rows_old[sess]
    out = dict(session=sess, config=cfg, k_r_sub=float(kr_sub), k_r_v5=float(kr_v5), wind=W["w"], ground_residual=ground_residual(d, *fs[FC_MAIN]), handoffs=[])
    lvl = mc & (np.abs(d["phi"]) < np.radians(10))
    out["cruise_check"] = dict(n=int(lvl.sum()), measured_median=float(np.median(hm[FC_MAIN][lvl])) if lvl.any() else None, nominal_v5_median=float(np.median(H4["lift"][lvl])) if lvl.any() else None,
                               kinematic_median=float(np.median(hk[lvl])) if lvl.any() else None,
                               measured_std=float(np.std(hm[FC_MAIN][lvl])) if lvl.any() else None, kinematic_std=float(np.std(hk[lvl])) if lvl.any() else None,
                               measured_frac_below_0=float(np.mean(hm[FC_MAIN][lvl] < 0)) if lvl.any() else None, kinematic_frac_below_0=float(np.mean(hk[lvl] < 0)) if lvl.any() else None,
                               windows_10s=cruise_windows(tg, lvl, hm[FC_MAIN], hk),
                               diff_std_g=float(np.std(hm[FC_MAIN][lvl] - hk[lvl]) / (M0 * G0)) if lvl.any() else None,
                               level_flight_value=float(KL5 * M0 * G0), note="wind-fit cruise samples with roll below 10 deg")
    traces = []
    for kind, ta, tb in d["events"]:
        if kind not in ("front", "back"): continue
        i_a = idx(ta)
        if kind == "front":
            t_ref = tb; m_all = (tg >= ta - 2.0) & (tg <= tb + 10.0)
            if d["landed"][i_a] or d["V"][m_all].max() < 8.0: continue
            m = (tg >= tb) & (tg <= tb + 10.0); tr = (tg >= tb - 3.0) & (tg <= tb + 10.0)
        else:
            t_ref = ta; m_all = (tg >= ta - 2.0) & (tg <= ta + 12.0)
            if d["landed"][i_a] or d["V"][(tg >= ta - 2) & (tg <= ta + 0.5)].max() < 8.0: continue
            m = m_all & (d["V"] >= A.V_MIN_AERO); tr = m_all
        match = [t for t in old["transitions"] if t["kind"] == kind and abs(t["t_start"] - ta) < 0.05]
        flags = match[0]["flags"] if match else None
        old_min = (match[0]["post_cut"]["min_lift_margin"] if kind == "front" else match[0]["excursion"]["lift_margin_min"]) if match else None
        wb = m_all & (d["V"] >= A.V_MIN_AERO)
        rec = dict(kind=kind, t_start=float(ta), t_ref=float(t_ref), in_scope=(flags is not None and len(flags) == 0), flags=flags,
                   n_samples=int(m.sum()), roll_max_wingborne_deg=float(np.degrees(np.abs(d["phi"][wb]).max())) if wb.any() else None,
                   measured=neg_stats(hm[FC_MAIN][m]), measured_t_min_from_ref=float(tg[m][np.argmin(hm[FC_MAIN][m])] - t_ref),
                   measured_check={f"{fc:g}Hz": neg_stats(hm[fc][m]) for fc in FC_CHECK},
                   nominal_submitted=neg_stats(Hs["lift"][m]), nominal_v5=neg_stats(H4["lift"][m]),
                   archive_json_min=old_min, alpha_range_deg=[float(np.degrees(d["al"][m].min())), float(np.degrees(d["al"][m].max()))],
                   V_range=[float(d["V"][m].min()), float(d["V"][m].max())], wing_lift_frac_v5_at_ref=float(Lw4[idx(t_ref)] / (M0 * G0)),
                   measured_at_ref=float(hm[FC_MAIN][idx(t_ref)]), nominal_v5_at_ref=float(H4["lift"][idx(t_ref)]))
        rec["measured_minus_nominal_v5_median"] = float(np.median(hm[FC_MAIN][m] - H4["lift"][m]))
        rec["kinematic_check"] = dict(neg_stats(hk[m]), rms_diff_to_measured=float(np.sqrt(np.mean((hk[m] - hm[FC_MAIN][m]) ** 2))),
                                      corr_with_measured=float(np.corrcoef(hk[m], hm[FC_MAIN][m])[0, 1]) if m.sum() > 2 else None)
        out["handoffs"].append(rec)
        traces.append(dict(session=sess, config=cfg, kind=kind, t_ref=float(t_ref), in_scope=rec["in_scope"], t=(tg[tr] - t_ref).tolist(),
                           h_meas=hm[FC_MAIN][tr].tolist(), h_nom_v5=H4["lift"][tr].tolist(), h_kin=hk[tr].tolist(), V=d["V"][tr].tolist(), fperp=fperp[tr].tolist()))
    return out, traces
