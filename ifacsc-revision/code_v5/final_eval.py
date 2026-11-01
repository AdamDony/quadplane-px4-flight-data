"""Final evaluation of the v5 controller for the paper (major revision of IFACSC-D-26-00899).
One evaluation.  No design change, no tuning, no extra variant.  Writes only results/v5/final_eval.json,
results/v5/final_eval.md, results/v5/final_eval_work/ and figures/v5/.

RULES (final evaluation).  Written here before this script computed any number reported below.
 E0 Inputs.  Controller: results/v5/controller_v5.json (K, P, c, g_hat, the schedule, the M1 and M3 gains,
    thresholds and shifts).  Model class: results/v5/ident_v5.json through code_v5/model.py.  Rows: code_v5/filt_v5.py.
    Simulator: code_v5/sim_v5.py (copies of sim.py, sim2.py, montecarlo.py, sim3_meas.py).  At most 6 processes.
 E1 Plant and run.  The sim.py plant: the linear polar of the run's parameters blended to the flat plate (sigmoid at
    8 deg, width 2 deg), inputs clipped to U, RK4 at 50 Hz, 16 s.  Reference: smooth step from the start airspeed to the
    end airspeed over 10 s from t = 1 s (front 6 to 15 m/s, back 15 to 6 m/s), as code/montecarlo.py.  Start: the true
    trim of the run's plant at the start airspeed in level flight (montecarlo.trim_true), plus the stated offset of a
    near-boundary case.  The six barriers (pitch up, pitch down, angle of attack, flight path up, flight path down, lift
    margin) are evaluated on the TRUE plant (its polar with the stall blend and the lift scale) at every tick, before the
    step.
 E2 Test set.  Seed 20261102, 500 plants.  C_L0, C_Lalpha, C_D0, k uniform on nominal +- half width (ident_v5 HALF).
    kappa, g, tau_c, beta_c, tau_r, beta_r uniform on their v5 intervals (tau = 1/lambda, uniform in tau), the order and
    rule of montecarlo.sample_params.  The same plant for every controller and both transitions.
 E3 Controllers.  c of controller_v5.json for all filters.
    lyap   sat(u^t(rho) - K x~), the schedule of controller_v5 (theta_sp^t = theta^t / g_hat).  No filter.
    stock  sim.ctrl_stock (PX4-like threshold logic), unchanged.
    sub    submitted rows: nominal polar triple at the state, row corners of Z, rate rows, two-stage QP.  Gains by Lemma 6
           on the v5 certificate: the Lemma 6 values of controller_v5 for angle of attack, lift and flight path, and the
           Lemma 6 values of the two pitch rows (a1_lemma6, the submitted rule without the pitch-row lemma).  Bypass
           x~'P x~ <= c only (no lift gate, as submitted).
    M1     measured-lift rows (filt_v5.rows_meas) with the exact specific force of the true plant and the true thrust
           states; M1 gains; bypass x~'P x~ <= c and measured h_4 >= idle_threshold of controller_v5 (4.979 N); two-stage QP.
    M3     as M1 with the M3 gains, the lift rows shifted by a_4 m_4 (m_4 = 3 N), bypass threshold 5.479 N (controller_v5).
 E4 Statistics per controller and transition (n = 500).  A run violates if any true barrier is below zero at any tick.
    Clopper-Pearson exact one-sided 95 % upper bound betainv(0.95; k + 1, n - k) (1 if k = n) and the two-sided 95 %
    interval.  McNemar exact test against lyap: two-sided binomial test of the discordant pairs at 1/2.  Worst values
    over the runs: smallest true lift margin; smallest and largest flight path; smallest and largest pitch; largest angle
    of attack; time with the true lift margin below zero (largest, and mean over the runs with any).
    Filter metrics (sub, M1, M3), pooled over all ticks of the 500 runs: QP fraction (bypass not taken); barrier-active
    fraction (largest normalised barrier-row residual at the applied input >= -1e-6); changed fraction
    (max_i |u_i - sat(u_des)_i| / ESC_i > 1e-6, ESC = (0.1 rad, 10 N, 30 N)); largest change per input
    |u_i - sat(u_des)_i|; stage-2 and stage-3 ticks and the runs with any; solver failures; stage 2 without an
    infeasibility certificate; QP time = row build plus two-stage solve, wall clock per QP tick, mean and max, measured
    while 5 worker processes run in parallel (FE_NPROC = 5, 6 processes with the parent).  Inside fraction: share of the ticks of a run with x~'P x~ <= c,
    x~ = x - x^t(rho(t)); mean and min over the runs, all five controllers.
    Added after the first 50-plant chunk had run (no controller, plant or metric above changed; the chunk was rerun):
    per run, the barriers negative at the first violating tick; the ticks where the local lift slope of the true plant
    (stall blend included) lies outside the C_Lalpha interval; for the filters, the first stage-2 tick and whether the
    hypotheses of Theorem 1(b) held at every tick before the first violation (no stage-2, stage-3 or failed tick, local
    slope inside the interval).  Counts of violating filter runs with and without these hypotheses.
 E5 Near-boundary cases.  Nominal plant unless stated, true-trim start, 10 s ramp.  Controllers lyap, M1, M3.
    (a) front, start in a 4 deg climb: (gamma, theta) + (4, 4) deg at the same angle of attack (mc_near.near_cases rule);
    (b, c, d) back, start in a 4, 6 and 8 deg climb, same rule;
    (e) lift loss: back, lift scale 0.67 for t in [5, 7) s (the 33 % case of the submitted paper);
    (f) worst low-lift corner: all 1024 corners of Theta_a x Z (montecarlo.corner_params, v5 intervals), Lyapunov only,
        both 10 s transitions; the case is the corner and transition with the smallest true lift margin under lyap
        (ties: lowest corner index, front before back).
    Reported per case and controller: smallest true lift margin, time with the true lift margin below zero, the other
    barriers violated, stage-2 ticks.  Also the nominal front and back transitions without offset (figure 1 and a table).
    The near-boundary figure shows case (d), fixed here.
 E6 Feasibility map (M1 rows).  States: (A) 4000 samples of S (filt_v5.sample_S: uniform box, kept if x in S and
    psi_5, psi_6 >= 0 with the M1 gains), seed 20261102; (B) 6000 states near the schedule: rho uniform on [6, 15] m/s,
    r log-uniform on [0.1, 1e4], d uniform on the unit sphere, x = x^t(rho) + sqrt(r c) P^(-1/2) d, kept if x in S,
    psi_5, psi_6 >= 0 and 0 <= T_c <= k_c, 0 <= T_r <= k_r (the thrust box of the sampler of (A); this condition was
    added before the stage ran), seed 20261103 (draws continue until 6000 are kept).  Level V/c = min over the 901-point schedule
    (0.01 m/s) of x~'P x~ / c.  Hard QP feasible = the LP of the M1 rows (C_Lalpha ends x row corners of Z, measured
    coefficients = nominal polar at the state) + rate rows + input box is feasible (HiGHS).  Map: fraction feasible in
    bins of log10(V/c) with edges -1, -0.5, 0, 0.5, ..., 5, and one bin above 5; count per bin; the same restricted to
    |theta| <= theta_q (synth_v5.json macro rateFeasPitch, 8.50 deg).
 E7 Archive.  Sessions and hand-offs: code/archive/archive.py (FLIGHTS, modes; skipped as archive.one: on the ground or
    below 8 m/s).  Grid: archive.load on the logged TIME stamps, 50 Hz; wind and states (V, gamma, alpha) by
    archive.wind_fit and archive.states.  Accelerometer: the logged CMB topic (body FRD specific force ax, az in m/s^2,
    about 84 Hz).  It is resampled linearly onto a uniform 100 Hz grid, low-pass filtered with a zero-phase fourth-order
    Butterworth filter at 2 Hz, and interpolated onto the 50 Hz grid.  f_perp = f_x sin(alpha) - f_z cos(alpha).
    T_c = k_c x logged pusher command (ATC1.Thrust clipped to [0, 1], static map), k_c = v5 nominal 37.42 N (the v4 value).
    Measured margin h_4 = m f_perp - T_c sin(alpha) - (1 - kappa_L) m g cos(gamma), m = 8 kg, kappa_L = 0.15.
    Nominal-model margin (archive.barriers, T_r = k_r x mean rotor throttle): (i) the submitted Table 3 values with the
    archive k_r (reproduces results/archive.json); (ii) the v5 nominal values, k_r = v5 nominal for configuration A and
    the archive hover value 176.4 N for configuration B.  Windows: front [cut, cut + 10 s] (archive post_cut); back
    [switch - 2 s, switch + 12 s] on the samples with V >= 5 m/s (archive lift_margin_min).  Per hand-off: smallest
    margin, time below zero (samples x 0.02 s), longest continuous stretch below zero.  Counts for all hand-offs and for
    the in-scope ones (archive flags).  Check, not used for the counts: the same with 1 Hz and 5 Hz cut-off.
 E7b Check added after the archive stage had run once (not used for the counts): the same margin from kinematics only,
    m (V gamma_dot + g cos(gamma)) - T_c sin(alpha) - (1 - kappa_L) m g cos(gamma), gamma and V from the wind-corrected
    local-position velocity, low-passed like the accelerometer (2 Hz) and differentiated; per hand-off: its minimum,
    time below zero, RMS difference and correlation with the measured margin.
 E7c Check added after the archive figure was first drawn (not used for the counts): the same margins in level cruise
    (wind-fit cruise samples with roll below 10 deg): spread, share of samples below zero, and the share of consecutive
    10 s cruise windows with a negative margin somewhere (the baseline for the 10 s hand-off windows), and the spread of
    (measured - kinematic) in g.
 E8 Figures (figures/v5, PDF, one style, 3.5 in wide): nominal front and back transitions (M1); lift loss with the true
    lift margin (lyap, M1, M3); near-boundary case (d); the feasibility map; the certified region (projections of the
    tube U_rho x^t(rho) + L_P(c) on (gamma, theta) and (V, T_r) with the safe-set bounds); the archive measured margin.
 E9 Every reported number is stored in results/v5/final_eval.json.
Note: before these rules were written, one timing check of sim_v5.run (nominal plant, the five controllers) was run to
size the job.  No rule depends on it.
Usage (from code_v5, venv python, OPENBLAS_NUM_THREADS=1):
  python -B final_eval.py mc | corners | near | feas | archive | figs | report
"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, os, sys, time, itertools, numpy as np
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from scipy.stats import beta as _beta, binomtest
import sim_v5 as SV
from model import *
import model as MD
import filt_v5 as F

RES5 = IFAC + "results/v5/"; WORK = RES5 + "final_eval_work/"
FIG5 = IFAC + "figures/v5/"
os.makedirs(WORK, exist_ok=True); os.makedirs(FIG5, exist_ok=True)
NPROC = int(os.environ.get("FE_NPROC", 6)); assert NPROC <= 6
SEED_MC, SEED_S, SEED_SHELL = 20261102, 20261102, 20261103
N_MC = 500; CTRLS = ["lyap", "stock", "sub", "M1", "M3"]; FILTERS = ["sub", "M1", "M3"]

def _js(o):
    if isinstance(o, np.ndarray): return o.tolist()
    if hasattr(o, "item"): return o.item()
    return str(o)
def jdump(obj, path): json.dump(obj, open(path, "w"), indent=1, default=_js)

# ================================================================== E2, E3, E4: paired Monte Carlo
_PL = None
def plants():
    global _PL
    if _PL is None: _PL = SV.sample_params(N_MC, SEED_MC)
    return _PL
def x0_of(mode, p, off=None):
    x0 = SV.trim_true(SV.V0 if mode == "front" else SV.VC, p)
    return x0 if off is None else x0 + np.asarray(off, float)

def _mc_job(a):
    i, mode, c = a; p = plants()[i]; t0 = time.time(); L = SV.run(c, mode, p, x0_of(mode, p)); s = SV.summarise(L, c); s["wall_s"] = time.time() - t0
    return dict(i=i, mode=mode, ctrl=c, **s)

def stage_mc(chunk=50):
    from multiprocessing import Pool
    with Pool(NPROC) as pool:
        for c0 in range(0, N_MC, chunk):
            fn = WORK + f"mc_{c0:04d}.json"
            if os.path.exists(fn): continue
            jobs = [(i, mode, c) for i in range(c0, min(c0 + chunk, N_MC)) for mode in ("front", "back") for c in CTRLS]
            jobs.sort(key=lambda j: j[2] in ("lyap", "stock"))           # long jobs first
            t0 = time.time(); out = pool.map(_mc_job, jobs, chunksize=1); jdump(out, fn)
            print(f"chunk {c0}: {len(jobs)} runs in {time.time() - t0:.0f} s", flush=True)

def load_mc():
    rows = []
    for c0 in range(0, N_MC, 50):
        fn = WORK + f"mc_{c0:04d}.json"
        if os.path.exists(fn): rows += json.load(open(fn))
    return rows

def cp_upper(k, n, conf=0.95): return 1.0 if k >= n else float(_beta.ppf(conf, k + 1, n - k))
def cp_two(k, n, conf=0.95):
    a = 1 - conf; return (0.0 if k == 0 else float(_beta.ppf(a / 2, k, n - k + 1)), 1.0 if k == n else float(_beta.ppf(1 - a / 2, k + 1, n - k)))

def aggregate_mc(rows):
    cells, paired = {}, {}
    for mode in ("front", "back"):
        for c in CTRLS:
            R = sorted([r for r in rows if r["mode"] == mode and r["ctrl"] == c], key=lambda r: r["i"])
            if not R: continue
            n = len(R); k = int(sum(r["any_viol"] for r in R)); worst = min(R, key=lambda r: r["lift_min"]); neg = [r["lift_neg_s"] for r in R if r["lift_neg_s"] > 0]
            cell = dict(n=n, runs_with_violation=k, cp95_upper_one_sided=cp_upper(k, n), cp95_two_sided=cp_two(k, n),
                        runs_with_violation_by_barrier={nm: int(sum(r["viol_by_barrier"][nm] for r in R)) for nm in SV.HNAMES},
                        worst_lift_margin=float(worst["lift_min"]), worst_lift_plant=int(worst["i"]),
                        gam_min_deg=float(min(r["gam_min_deg"] for r in R)), gam_max_deg=float(max(r["gam_max_deg"] for r in R)),
                        theta_min_deg=float(min(r["theta_min_deg"] for r in R)), theta_max_deg=float(max(r["theta_max_deg"] for r in R)),
                        alpha_max_deg=float(max(r["alpha_max_deg"] for r in R)),
                        lift_neg_s_max=float(max(r["lift_neg_s"] for r in R)), lift_neg_s_mean_over_runs_with_any=float(np.mean(neg)) if neg else 0.0,
                        inside_frac_mean=float(np.mean([r["inside_frac"] for r in R])), inside_frac_min=float(min(r["inside_frac"] for r in R)),
                        inside_frac_max=float(max(r["inside_frac"] for r in R)), Vc_max=float(max(r["Vc_max"] for r in R)),
                        V_end_min=float(min(r["V_end"] for r in R)), V_end_max=float(max(r["V_end"] for r in R)))
            if c in FILTERS:
                nt = sum(r["n_ticks"] for r in R); nq = sum(r["qp_ticks"] for r in R)
                cell.update(ticks=int(nt), qp_ticks=int(nq), qp_frac=nq / nt, barrier_active_frac=sum(r["bact_ticks"] for r in R) / nt,
                            changed_frac=sum(r["chg_ticks"] for r in R) / nt, runs_with_change=int(sum(r["chg_ticks"] > 0 for r in R)),
                            du_max=dict(theta_sp_deg=float(np.degrees(max(r["du_max"][0] for r in R))), Tc_N=float(max(r["du_max"][1] for r in R)), Tr_N=float(max(r["du_max"][2] for r in R))),
                            stage2_ticks=int(sum(r["stage2_ticks"] for r in R)), stage2_runs=int(sum(r["stage2_ticks"] > 0 for r in R)),
                            stage3_ticks=int(sum(r["stage3_ticks"] for r in R)), stage3_runs=int(sum(r["stage3_ticks"] > 0 for r in R)),
                            solver_fail_ticks=int(sum(r["fail_ticks"] for r in R)), stage2_without_certificate=int(sum(r["s2_without_cert"] for r in R)),
                            stage1_retried_ticks=int(sum(r["s1_retried"] for r in R)), gate_ticks=int(sum(r["gate_ticks"] for r in R)),
                            tstar_max=float(max(r["tstar_max"] for r in R)),
                            qp_ms_mean=float(1e3 * sum(r["tq_sum"] for r in R) / max(nq, 1)), qp_ms_max=float(1e3 * max(r["tq_max"] for r in R)),
                            violating_runs_with_hypotheses_held=int(sum(r["any_viol"] and r["hyp_ok_before_first_viol"] for r in R)),
                            violating_runs_with_stage2_before=int(sum(r["any_viol"] and r["stage2_before_first_viol"] for r in R)),
                            violating_runs_with_slope_outside_before=int(sum(r["any_viol"] and r["cla_out_before_first_viol"] for r in R)),
                            plants_violating_with_hypotheses_held=[r["i"] for r in R if r["any_viol"] and r["hyp_ok_before_first_viol"]][:50])
            from collections import Counter
            cell["first_violation_barriers"] = dict(Counter(", ".join(r["first_viol_barriers"]) for r in R if r["any_viol"]).most_common())
            cell["runs_slope_outside_interval"] = int(sum(r["cla_out_ticks"] > 0 for r in R))
            cells[f"{mode}_{c}"] = cell
        Vd = {c: {r["i"]: r["any_viol"] for r in rows if r["mode"] == mode and r["ctrl"] == c} for c in CTRLS}
        for c in CTRLS:
            if c == "lyap": continue
            ids = sorted(set(Vd["lyap"]) & set(Vd[c]))
            if not ids: continue
            a = [i for i in ids if Vd["lyap"][i] and not Vd[c][i]]; b = [i for i in ids if Vd[c][i] and not Vd["lyap"][i]]; both = [i for i in ids if Vd[c][i] and Vd["lyap"][i]]
            p_ = float(binomtest(len(a), len(a) + len(b), 0.5).pvalue) if a or b else 1.0
            paired[f"{mode}_lyap_vs_{c}"] = dict(n_pairs=len(ids), lyap_only=len(a), other_only=len(b), both=len(both), neither=len(ids) - len(a) - len(b) - len(both),
                                                 mcnemar_exact_p=p_, plants_other_only=b[:50])
    return cells, paired

# ================================================================== E5: corner scan and near-boundary cases
def _corner_job(a):
    j, mode = a; p = CORNERS()[j]; L = SV.run("lyap", mode, p, x0_of(mode, p)); s = SV.summarise(L, "lyap")
    return dict(j=j, mode=mode, lift_min=s["lift_min"], lift_neg_s=s["lift_neg_s"], any_viol=s["any_viol"], hmin=s["hmin"], alpha_max_deg=s["alpha_max_deg"])
_CN = None
def CORNERS():
    global _CN
    if _CN is None: _CN = SV.corner_params()
    return _CN
def corner_desc(j):
    p = CORNERS()[j]; return {k: ("lo" if p[k] < NOM[k] else "hi") for k in HALF} | {k: float(p[k]) for k in SV.ACT_INT} | {k: float(p[k]) for k in HALF}

def stage_corners():
    from multiprocessing import Pool
    jobs = [(j, mode) for j in range(1024) for mode in ("front", "back")]; t0 = time.time()
    with Pool(NPROC) as pool: out = pool.map(_corner_job, jobs, chunksize=8)
    best = min(out, key=lambda r: (r["lift_min"], r["j"], r["mode"] != "front"))
    res = dict(n_runs=len(out), time_s=time.time() - t0, worst=dict(best, corner=corner_desc(best["j"])),
               runs_with_violation={m: int(sum(r["any_viol"] for r in out if r["mode"] == m)) for m in ("front", "back")},
               lift_negative={m: int(sum(r["lift_min"] < 0 for r in out if r["mode"] == m)) for m in ("front", "back")},
               rows=out)
    jdump(res, WORK + "corners.json"); print("worst corner:", best, flush=True)

def near_cases():
    r = np.radians; W = json.load(open(WORK + "corners.json"))["worst"]
    return {"nominal_front": dict(mode="front", p=NOM), "nominal_back": dict(mode="back", p=NOM),
            "a_front_climb4": dict(mode="front", p=NOM, off=[0, r(4), r(4), 0, 0]),
            "b_back_climb4": dict(mode="back", p=NOM, off=[0, r(4), r(4), 0, 0]),
            "c_back_climb6": dict(mode="back", p=NOM, off=[0, r(6), r(6), 0, 0]),
            "d_back_climb8": dict(mode="back", p=NOM, off=[0, r(8), r(8), 0, 0]),
            "e_lift_loss": dict(mode="back", p=NOM, gust=dict(t0=5.0, dur=2.0, scale=0.67)),
            f"f_corner{W['j']}_{W['mode']}": dict(mode=W["mode"], p=CORNERS()[W["j"]], corner=W["j"])}
NEAR_CTRLS = ["lyap", "M1", "M3"]
KEEP = ("t", "x", "u", "ude", "hT", "Vc", "stage", "bact", "chg", "ls", "h4m")
def _near_job(a):
    name, c = a; spec = near_cases()[name]; x0 = x0_of(spec["mode"], spec["p"], spec.get("off"))
    L = SV.run(c, spec["mode"], spec["p"], x0, gust=spec.get("gust")); s = SV.summarise(L, c)
    s["other_barriers_violated"] = [nm for nm in SV.HNAMES if nm != "lift" and s["viol_by_barrier"][nm]]
    return name, c, s, {k: L[k] for k in KEEP}

def stage_near():
    from multiprocessing import Pool
    cases = near_cases(); jobs = [(n, c) for n in cases for c in NEAR_CTRLS]
    with Pool(NPROC) as pool: out = pool.map(_near_job, jobs, chunksize=1)
    res = {}; arr = {}
    for n, c, s, L in out:
        res.setdefault(n, {})[c] = s
        for k, v in L.items(): arr[f"{n}__{c}__{k}"] = v
    meta = {n: dict(mode=v["mode"], offset_deg=None if v.get("off") is None else [float(np.degrees(v["off"][1])), float(np.degrees(v["off"][2]))],
                    gust=v.get("gust"), corner=v.get("corner"), params={k: float(v["p"][k]) for k in list(HALF) + list(SV.ACT_INT)}) for n, v in cases.items()}
    jdump(dict(cases=meta, results=res), WORK + "near.json"); np.savez_compressed(WORK + "near_logs.npz", **arr)
    for n in res: print(n, {c: (round(res[n][c]["lift_min"], 2), res[n][c]["lift_neg_s"], res[n][c]["other_barriers_violated"]) for c in res[n]}, flush=True)

# ================================================================== E6: feasibility map of the M1 rows
THETA_Q = None
def _feas_rows(X):
    g = SV.GAINS["M1"]; XT = np.array([F.trim_interp(r)[0] for r in np.linspace(SV.V0, SV.VC, 901)]); out = []
    for x in X:
        Gm, hm, ns, lab = F.rows_meas(x, g, F.aero_nom(x[2] - x[1])[:2]); d = x[None, :] - XT
        out.append(dict(feas=bool(F.feasible(Gm, hm)), level_c=float(np.einsum("ij,jk,ik->i", d, SV.P, d).min() / SV.C_OP), th_deg=float(np.degrees(x[2]))))
    return out

def shell_samples(n, rng):
    g = SV.GAINS["M1"]; Psq = F.CTRL["Psq"]; X = []; R = []; draws = 0
    while len(X) < n:
        draws += 1; rho = rng.uniform(SV.V0, SV.VC); r = 10 ** rng.uniform(-1, 4); d = rng.standard_normal(5); d /= np.linalg.norm(d)
        x = F.trim_interp(rho)[0] + np.sqrt(r * SV.C_OP) * Psq @ d
        if 0 <= x[3] <= U_MAX[1] and 0 <= x[4] <= U_MAX[2] and F.in_S(x) and F.psi_ok(x, g): X.append(x); R.append(r)
    return np.array(X), np.array(R), draws

EDGES = list(np.arange(-1.0, 5.01, 0.5)) + [np.inf]
def binmap(rows, theta_q=None):
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        sel = [r for r in rows if lo <= np.log10(max(r["level_c"], 1e-12)) < hi and (theta_q is None or abs(r["th_deg"]) <= theta_q)]
        out.append(dict(log10_lo=float(lo), log10_hi=float(hi) if np.isfinite(hi) else None, n=len(sel), feasible=int(sum(r["feas"] for r in sel)),
                        frac=(sum(r["feas"] for r in sel) / len(sel)) if sel else None))
    return out

def stage_feas():
    from multiprocessing import Pool
    t0 = time.time(); g = SV.GAINS["M1"]
    XA = F.sample_S(4000, np.random.default_rng(SEED_S), g); XB, RB, draws = shell_samples(6000, np.random.default_rng(SEED_SHELL))
    X = np.vstack([XA, XB]); ch = int(np.ceil(len(X) / (4 * NPROC))); jobs = [X[i:i + ch] for i in range(0, len(X), ch)]
    with Pool(NPROC) as pool: rows = [r for part in pool.map(_feas_rows, jobs) for r in part]
    A_, B_ = rows[:len(XA)], rows[len(XA):]; thq = float(json.load(open(RES5 + "synth_v5.json"))["macros"]["rateFeasPitch"])
    res = dict(theta_q_deg=thq, n_A=len(A_), n_B=len(B_), shell_draws=int(draws), time_s=time.time() - t0,
               A=dict(feasible=int(sum(r["feas"] for r in A_)), frac=float(np.mean([r["feas"] for r in A_])), level_c_min=float(min(r["level_c"] for r in A_)),
                      level_c_median=float(np.median([r["level_c"] for r in A_]))),
               B=dict(feasible=int(sum(r["feas"] for r in B_)), frac=float(np.mean([r["feas"] for r in B_]))),
               map_all=binmap(rows), map_theta_q=binmap(rows, thq), map_A=binmap(A_), map_B=binmap(B_),
               level_c_le_1=dict(n=int(sum(r["level_c"] <= 1 for r in rows)), feasible=int(sum(r["feas"] for r in rows if r["level_c"] <= 1))),
               level_c_le_2=dict(n=int(sum(r["level_c"] <= 2 for r in rows)), feasible=int(sum(r["feas"] for r in rows if r["level_c"] <= 2))),
               smallest_infeasible_level_c=float(min([r["level_c"] for r in rows if not r["feas"]], default=np.nan)),
               smallest_infeasible_level_c_theta_q=float(min([r["level_c"] for r in rows if not r["feas"] and abs(r["th_deg"]) <= thq], default=np.nan)))
    jdump(res, WORK + "feas.json"); jdump(dict(rows=rows), WORK + "feas_rows.json")
    print("feas A", res["A"], "B", res["B"], "smallest infeasible level/c", res["smallest_infeasible_level_c"], flush=True)

# ================================================================== E7: archive
def _arch_job(sess):
    import archive_v5 as AR
    return AR.one(sess)

def stage_archive():
    from multiprocessing import Pool
    import archive_v5 as AR
    A_DT = AR.A.DT
    t0 = time.time()
    with Pool(NPROC) as pool: out = pool.map(_arch_job, AR.A.FLIGHTS, chunksize=1)
    sessions = [o for o, tr in out]; traces = [t for o, tr in out for t in tr]
    H = [dict(session=s["session"], config=s["config"], **h) for s in sessions for h in s["handoffs"]]
    def count(kind, key, scope=None):
        R = [h for h in H if h["kind"] == kind and (scope is None or h["in_scope"] == scope)]; neg = [h for h in R if h[key]["any_neg"]]
        return dict(n=len(R), negative=len(neg), time_neg_s_median=float(np.median([h[key]["time_neg_s"] for h in neg])) if neg else 0.0,
                    time_neg_s_max=float(max([h[key]["time_neg_s"] for h in neg], default=0.0)), longest_neg_s_max=float(max([h[key]["longest_neg_s"] for h in neg], default=0.0)),
                    min_median=float(np.median([h[key]["min"] for h in R])) if R else None)
    summ = {}
    for kind in ("front", "back"):
        summ[kind] = {key: dict(all=count(kind, key), in_scope=count(kind, key, True)) for key in ("measured", "nominal_v5", "nominal_submitted")}
        for fc in ("1Hz", "5Hz"):
            R = [h for h in H if h["kind"] == kind]; summ[kind][f"measured_{fc}"] = dict(negative=int(sum(h["measured_check"][fc]["any_neg"] for h in R)), n=len(R))
        R = [h for h in H if h["kind"] == kind]
        summ[kind]["both_negative"] = int(sum(h["measured"]["any_neg"] and h["nominal_v5"]["any_neg"] for h in R))
        summ[kind]["measured_only"] = int(sum(h["measured"]["any_neg"] and not h["nominal_v5"]["any_neg"] for h in R))
        summ[kind]["nominal_only"] = int(sum(h["nominal_v5"]["any_neg"] and not h["measured"]["any_neg"] for h in R))
        summ[kind]["kinematic_check"] = dict(all=count(kind, "kinematic_check"), in_scope=count(kind, "kinematic_check", True),
                                             rms_diff_median=float(np.median([h["kinematic_check"]["rms_diff_to_measured"] for h in R])),
                                             corr_median=float(np.median([h["kinematic_check"]["corr_with_measured"] for h in R if h["kinematic_check"]["corr_with_measured"] is not None])),
                                             both_negative=int(sum(h["measured"]["any_neg"] and h["kinematic_check"]["any_neg"] for h in R)))
        summ[kind]["reproduces_archive_json_max_abs_N"] = float(max(abs(h["nominal_submitted"]["min"] - h["archive_json_min"]) for h in R if h["archive_json_min"] is not None))
    CW = [s["cruise_check"]["windows_10s"] for s in sessions if s["cruise_check"]["n"] > 0]
    summ["cruise_baseline"] = dict(windows=int(sum(w["n"] for w in CW)), measured_neg=int(sum(w["measured_neg"] for w in CW)), kinematic_neg=int(sum(w["kinematic_neg"] for w in CW)),
                                   measured_time_neg_median=float(np.median(sum([w["measured_time_neg"] for w in CW], []))) if CW else None,
                                   kinematic_time_neg_median=float(np.median(sum([w["kinematic_time_neg"] for w in CW], []))) if CW else None,
                                   measured_std_median=float(np.median([s["cruise_check"]["measured_std"] for s in sessions if s["cruise_check"]["n"] > 0])),
                                   kinematic_std_median=float(np.median([s["cruise_check"]["kinematic_std"] for s in sessions if s["cruise_check"]["n"] > 0])),
                                   diff_std_g_median=float(np.median([s["cruise_check"]["diff_std_g"] for s in sessions if s["cruise_check"]["n"] > 0])),
                                   diff_std_g_range=[float(min(s["cruise_check"]["diff_std_g"] for s in sessions if s["cruise_check"]["n"] > 0)), float(max(s["cruise_check"]["diff_std_g"] for s in sessions if s["cruise_check"]["n"] > 0))],
                                   measured_frac_below_0_median=float(np.median([s["cruise_check"]["measured_frac_below_0"] for s in sessions if s["cruise_check"]["n"] > 0])),
                                   kinematic_frac_below_0_median=float(np.median([s["cruise_check"]["kinematic_frac_below_0"] for s in sessions if s["cruise_check"]["n"] > 0])))
    for kind in ("front", "back"):
        R = [h for h in H if h["kind"] == kind]
        summ[kind]["frac_time_below_0"] = dict(measured_median=float(np.median([h["measured"]["time_neg_s"] / (h["n_samples"] * A_DT) for h in R])),
                                               kinematic_median=float(np.median([h["kinematic_check"]["time_neg_s"] / (h["n_samples"] * A_DT) for h in R])))
    res = dict(time_s=time.time() - t0, n_sessions=len(sessions), summary=summ, handoffs=H,
               cruise_check={s["session"]: s["cruise_check"] for s in sessions}, ground_residual={s["session"]: s["ground_residual"] for s in sessions},
               k_c=AR.KC4, filter_hz=AR.FC_MAIN)
    jdump(res, WORK + "archive.json"); jdump(traces, WORK + "archive_traces.json")
    for kind in ("front", "back"): print(kind, {k: summ[kind][k] for k in ("measured", "nominal_v5")}, flush=True)

if __name__ == "__main__":
    what = sys.argv[1]
    if what == "mc": stage_mc()
    elif what == "corners": stage_corners()
    elif what == "near": stage_near()
    elif what == "feas": stage_feas()
    elif what == "archive": stage_archive()
    elif what == "figs":
        import final_figs; final_figs.main()
    elif what == "report":
        import final_report; final_report.main()
