"""Closed-loop simulator for the final evaluation of the v5 controller (major revision of IFACSC-D-26-00899).
No file is written here.  Copies (not imports) of the pieces needed from code/:
  sim.py        aero_plant (linear polar blended to the flat plate above 8 deg), f_plant, rk4, make_ref, ctrl_stock
  sim2.py       two_stage (two-stage QP: hard QP; on a primal-infeasibility certificate t* then the closest input),
                barriers_true (the six barriers on the true plant)
  montecarlo.py trim_true (true-trim start), sample_params, corner_params (same sampling rule, v5 intervals)
  sim3_meas.py  run3 logic (measured lift and drag from the specific force, gated bypass)
The controller (K, P, c, g_hat, schedule, M1 and M3 gains) is read from results/v5/controller_v5.json.  The model class
comes from results/v5/ident_v5.json through code_v5/model.py.  The barrier rows are code_v5/filt_v5.py."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, os, time, itertools, copy, numpy as np, scipy.sparse as sp, clarabel
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from scipy.optimize import brentq
from model import *
import model as MD
import filt_v5 as F

RES5 = IFAC + "results/v5/"
CTRLJ = json.load(open(RES5 + "controller_v5.json"))
K = np.array(CTRLJ["K"]); P = np.array(CTRLJ["P"]); C_OP = float(CTRLJ["c"]); G_HAT = float(CTRLJ["g_hat"])
MD.set_ghat(G_HAT); F.set_controller(K, P)
assert np.allclose(F.CTRL["XT"], np.array(CTRLJ["schedule"]["XT"])) and np.allclose(F.CTRL["UT"], np.array(CTRLJ["schedule"]["UT"]))
V0, VC = float(CTRLJ["V0"]), float(CTRLJ["VC"]); DT = 0.02
ESC = F.ESC; VMIN, VMAX = U_MIN / ESC, U_MAX / ESC
HNAMES = ["th_hi", "th_lo", "al", "gam_hi", "gam_lo", "lift"]          # column order of the true barriers
ACT_TOL = 1e-6; CHG_TOL = 1e-6

# ---------------------------------------------------------------- controller variants (rule E3 of final_eval.py)
GAINS = {v: copy.deepcopy(CTRLJ["variants"][v]["gains"]) for v in ("M1", "M3")}
SHIFT = {v: dict(CTRLJ["variants"][v]["shift"]) for v in ("M1", "M3")}
GSUB = copy.deepcopy(GAINS["M1"])
for _nm in ("th_hi", "th_lo"): GSUB[_nm]["a1"] = float(GSUB[_nm]["a1_lemma6"])
GSUB["lift"].pop("idle_threshold", None)

# ---------------------------------------------------------------- plant (sim.py)
AL_STALL, STALL_W = np.radians(8.0), np.radians(2.0)
def aero_plant(V, al, p, ls=1.0):
    qb = 0.5 * RHO * V ** 2; CLl = p["CL0"] + p["CLa"] * al; CDl = p["CD0"] + p["k"] * CLl ** 2
    sig = 1 / (1 + np.exp(-(al - AL_STALL) / STALL_W)); CLfp = 2 * np.sin(al) * np.cos(al); CDfp = 2 * np.sin(al) ** 2
    CL = (1 - sig) * CLl + sig * CLfp; CD = (1 - sig) * CDl + sig * CDfp
    return ls * qb * S * CL, qb * S * CD

def f_plant(x, u, p, ls=1.0):
    V, gam, th, Tc, Tr = x; thsp, Tcc, Trc = np.clip(u, U_MIN, U_MAX); al = th - gam; Vs = max(V, 1.0); L, D = aero_plant(Vs, al, p, ls)
    return np.array([(Tc * np.cos(al) - D - Tr * np.sin(al) - M * G * np.sin(gam)) / M, (L + Tc * np.sin(al) + Tr * np.cos(al) - M * G * np.cos(gam)) / (M * Vs),
                     p["kappa"] * (p["g"] * thsp - th) + p["c_th"], (p["beta_c"] * Tcc - Tc) / p["tau_c"], (p["beta_r"] * Trc - Tr) / p["tau_r"]])

def rk4(x, u, p, ls):
    k1 = f_plant(x, u, p, ls); k2 = f_plant(x + DT / 2 * k1, u, p, ls); k3 = f_plant(x + DT / 2 * k2, u, p, ls); k4 = f_plant(x + DT * k3, u, p, ls)
    return x + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

def barriers_true(x, p, ls=1.0):
    V, gam, th, Tc, Tr = x; al = th - gam; L, _ = aero_plant(max(V, 1.0), al, p, ls)
    return np.array([TH_MAX - th, th - TH_MIN, AL_MAX - al, GAM_MAX - gam, gam - GAM_MIN, L + Tr * np.cos(al) - (1 - KL) * M * G * np.cos(gam)])

def specific_force(x, p, ls=1.0):
    """body-axis specific force of the true plant: f_x forward, f_up = -f_z (an exact accelerometer at the CG)."""
    V, gam, th, Tc, Tr = x; al = th - gam; L, D = aero_plant(max(V, 1.0), al, p, ls)
    return np.array([(Tc + L * np.sin(al) - D * np.cos(al)) / M, (Tr + L * np.cos(al) + D * np.sin(al)) / M])

def trim_true(V, p, gam=0.0):
    """lift-sharing trim of the true plant (stall blend included), as montecarlo.trim_true."""
    def sol(al):
        L, D = aero_plant(V, al, p); A = np.array([[np.cos(al), -np.sin(al)], [np.sin(al), np.cos(al)]])
        return np.linalg.solve(A, [D + M * G * np.sin(gam), M * G * np.cos(gam) - L])
    al = ALPHA_CAP
    if sol(ALPHA_CAP)[1] - T_IDLE < 0: al = brentq(lambda a: sol(a)[1] - T_IDLE, np.radians(-15), ALPHA_CAP, xtol=1e-12)
    Tc, Tr = sol(al); return np.array([V, gam, al + gam, Tc, max(Tr, T_IDLE)])

def make_ref(Va, Vb, T_tr=10.0, t_start=1.0):
    def ref(t):
        s = np.clip((t - t_start) / T_tr, 0, 1); return Va + (Vb - Va) * (3 * s ** 2 - 2 * s ** 3)
    return ref
def ref_of(mode, T_tr=10.0): return make_ref(V0, VC, T_tr) if mode == "front" else make_ref(VC, V0, T_tr)

# ---------------------------------------------------------------- parameter sampling (montecarlo.py, v5 intervals)
ACT_INT = dict(kappa=KAPPA_INT, g=GAIN_INT, tau_c=tuple(1 / l for l in LAMC_INT), beta_c=BETAC_INT, tau_r=tuple(1 / l for l in LAMR_INT), beta_r=BETAR_INT)
def sample_params(N, seed):
    rng = np.random.default_rng(seed); out = []
    for _ in range(N):
        p = dict(NOM)
        for k in HALF: p[k] = NOM[k] + HALF[k] * rng.uniform(-1, 1)
        for k, iv in ACT_INT.items(): lo, hi = sorted(iv); p[k] = rng.uniform(lo, hi)
        out.append(p)
    return out

def corner_params():
    out = []
    for sa in itertools.product((-1, 1), repeat=4):
        for lc in itertools.product(*[sorted(ACT_INT[k]) for k in ACT_INT]):
            p = dict(NOM)
            for k, s in zip(HALF, sa): p[k] = NOM[k] + s * HALF[k]
            for k, v in zip(ACT_INT, lc): p[k] = v
            out.append(p)
    return out

# ---------------------------------------------------------------- PX4-like threshold logic (sim.ctrl_stock, verbatim)
def ctrl_stock(x, t, ref, st, mode):
    V, gam, th, Tc, Tr = x; vz = V * np.sin(gam)
    if int(t) != st.get("last_s", -1): st["last_s"] = int(t); st["V_meas"] = V
    Vm = st.get("V_meas", V)
    if mode == "front":
        if not st.get("fw", False) and Vm >= 12.0 and t > 2.0: st["fw"] = True
        if not st["fw"] if "fw" in st else True:
            thsp = 0.0; Tcc = U_MAX[1] * np.clip((t - 1.0) / 4.0, 0, 1); Trc = M * G / max(np.cos(th), 0.5) - 25.0 * vz - 8.0 * st.setdefault("iz", 0.0); st["iz"] += vz * DT
        else: thsp = np.clip(2.0 * (0.0 - gam), np.radians(-10), np.radians(10)); Tcc = np.clip(14.0 + 4.0 * (15.0 - V), 0, U_MAX[1]); Trc = 0.0
    else:
        if t < 1.0: thsp, Tcc, Trc = 0.0, 14.0, 0.0
        elif V > 7.0 and not st.get("hover", False): thsp = np.radians(20.0); Tcc = 0.0; Trc = M * G / max(np.cos(th), 0.5) - 25.0 * vz - 8.0 * st.setdefault("iz", 0.0); st["iz"] += vz * DT
        else: st["hover"] = True; thsp = 0.0; Tcc = 0.0; Trc = M * G / max(np.cos(th), 0.5) - 25.0 * vz - 8.0 * st.setdefault("iz", 0.0); st["iz"] += vz * DT
    return np.clip(np.array([thsp, Tcc, Trc]), U_MIN, U_MAX)

# ---------------------------------------------------------------- two-stage QP (sim2.two_stage, verbatim)
_SET = clarabel.DefaultSettings(); _SET.verbose = False
_SET_RETRY = clarabel.DefaultSettings(); _SET_RETRY.verbose = False; _SET_RETRY.max_iter = 1000
_SET_RETRY.tol_feas = 1e-10; _SET_RETRY.tol_gap_abs = 1e-10; _SET_RETRY.tol_gap_rel = 1e-10
_P3 = sp.csc_matrix(2 * np.eye(3)); _P4 = sp.csc_matrix((4, 4)); _I3 = np.eye(3)
S_SOLVED = ("Solved", "AlmostSolved"); S_INFEAS = ("PrimalInfeasible", "AlmostPrimalInfeasible"); FEAS_TOL = 1e-6
S1_CODE = {"Solved": 1, "AlmostSolved": 2, "PrimalInfeasible": 3, "AlmostPrimalInfeasible": 4}
def _solve(Pm, q, A, b):
    return clarabel.DefaultSolver(Pm, q, sp.csc_matrix(A), b, [clarabel.NonnegativeConeT(A.shape[0])], _SET).solve()
def _ok(r): return str(r.status) in S_SOLVED
def _stage1(q, A1, b1, Gs, hm):
    retried = False
    for settings in (_SET, _SET_RETRY):
        r = clarabel.DefaultSolver(_P3, q, sp.csc_matrix(A1), b1, [clarabel.NonnegativeConeT(A1.shape[0])], settings).solve(); s = str(r.status)
        if s in S_SOLVED:
            v = np.array(r.x)
            if (Gs @ v - hm).max() <= FEAS_TOL: return v, s, retried
        elif s in S_INFEAS: return None, s, retried
        retried = True
    return None, s, retried

def _relax(Gs, hm, ns, q, tol):
    """Minimal common relaxation t* of the first ns rows (box and remaining rows hard), then the closest input."""
    m = len(hm); e = np.zeros((m, 1)); e[:ns] = -1.0
    A1 = np.vstack([Gs, -_I3, _I3]); b1 = np.concatenate([hm, -VMIN, VMAX])
    A2 = np.vstack([np.hstack([Gs, e]), np.hstack([-_I3, np.zeros((3, 1))]), np.hstack([_I3, np.zeros((3, 1))]), np.array([[0, 0, 0, -1.0]])])
    b2 = np.concatenate([hm, -VMIN, VMAX, [0.0]]); r2 = _solve(_P4, np.array([0, 0, 0, 1.0]), A2, b2)
    if not _ok(r2): return None, None, 0
    tstar = max(float(r2.x[3]), 0.0); relax = np.zeros(m); relax[:ns] = tstar + tol * (1 + tstar)
    r3 = _solve(_P3, q, A1, b1 + np.concatenate([relax, np.zeros(6)]))
    if _ok(r3): return np.array(r3.x), tstar, 0
    return np.array(r2.x[:3]), tstar, 1

def two_stage(u_des, Gm, hm, n_soft, tol=1e-7):
    """Algorithm 2.  Stage 1: hard QP (barrier rows, rate rows, box).  Stage 2: smallest common relaxation t* of the
    barrier rows with the rate rows and the box hard.  If the rate rows and the box have no common solution (this happens
    exactly for |theta| > theta_q), the rate rows carry no information for the loops of Z and are dropped: stage 1 and
    stage 2 are applied to the barrier rows and the box (logged as stage 3).  Fix of 1 Nov 2026: the earlier stage 3
    relaxed every row by one common amount, so the conflicting rate rows steered the pitch setpoint nose down
    (old version in sim_v5_stage3_relaxall.py.bak)."""
    Gs = Gm * ESC; vd = u_des / ESC; m = len(hm); q = -2 * vd
    A1 = np.vstack([Gs, -_I3, _I3]); b1 = np.concatenate([hm, -VMIN, VMAX])
    v, s1, retried = _stage1(q, A1, b1, Gs, hm)
    base = dict(s1=S1_CODE.get(s1, 5), s1_retried=int(retried), s1_cert=int(s1 in S_INFEAS), s3_fallback=0)
    if v is not None: return np.clip(v * ESC, U_MIN, U_MAX), dict(base, stage=1, tstar=0.0)
    v, tstar, fb = _relax(Gs, hm, n_soft, q, tol)
    if v is not None: return np.clip(v * ESC, U_MIN, U_MAX), dict(base, stage=2, tstar=tstar, s3_fallback=fb)
    Gb, hb = Gs[:n_soft], hm[:n_soft]
    A1b = np.vstack([Gb, -_I3, _I3]); b1b = np.concatenate([hb, -VMIN, VMAX])
    v, _, _ = _stage1(q, A1b, b1b, Gb, hb)
    if v is not None: return np.clip(v * ESC, U_MIN, U_MAX), dict(base, stage=3, tstar=0.0)
    v, tstar, fb = _relax(Gb, hb, n_soft, q, tol)
    if v is not None: return np.clip(v * ESC, U_MIN, U_MAX), dict(base, stage=3, tstar=tstar, s3_fallback=fb)
    return np.clip(u_des, U_MIN, U_MAX), dict(base, stage=9, tstar=np.nan)

def rows_sub(x):
    """submitted rows: nominal polar triple, row corners of Z, rate rows, normalised (filt_v5 'nom' mode = sim.constraints)."""
    Gb, wb, lab = F.barrier_rows(x, GSUB, "nom"); Gr, wr = F.rate_rows(x)
    Gm, hm = F.normalise(np.vstack([Gb, Gr]), np.concatenate([wb, wr])); return Gm, hm, len(wb)

def lift_meas(x, am):
    """measured lift margin: qbar S c_L(measured) + T_r cos(alpha) - (1 - kappa_L) m g cos(gamma)."""
    al = x[2] - x[1]; return 0.5 * RHO * max(x[0], 1.0) ** 2 * S * am[0] + x[4] * np.cos(al) - (1 - KL) * M * G * np.cos(x[1])

def local_slope(x, p, ls=1.0, h=1e-6):
    """local lift-curve slope dC_L/dalpha of the true plant at the state (stall blend and lift scale included)."""
    V = max(x[0], 1.0); al = x[2] - x[1]; qS = 0.5 * RHO * V ** 2 * S
    return (aero_plant(V, al + h, p, ls)[0] - aero_plant(V, al - h, p, ls)[0]) / (2 * h * qS)
CLA_LO, CLA_HI = F.CLA_INT

# ---------------------------------------------------------------- one closed-loop run
def run(cname, mode, p, x0, gust=None, T_end=16.0, T_tr=10.0):
    """cname in lyap, stock, sub, M1, M3.  Every barrier is evaluated on the true plant p (stall blend, lift scale)."""
    ref = ref_of(mode, T_tr); x = np.array(x0, float); N = int(round(T_end / DT)); st = {}
    filt = cname in ("sub", "M1", "M3")
    if cname in ("M1", "M3"): gains, shift = GAINS[cname], SHIFT[cname]; thr = float(gains["lift"]["idle_threshold"])
    L = {k: np.zeros((N,) + s) for k, s in dict(t=(), x=(5,), u=(3,), ude=(3,), hT=(6,), Vc=(), stage=(), bact=(), chg=(), tq=(), tstar=(), gate=(), ls=(),
                                                 s1_retried=(), s1_cert=(), h4m=(), cla=()).items()}
    for k in range(N):
        t = k * DT; ls = 1.0 if gust is None else (gust["scale"] if gust["t0"] <= t < gust["t0"] + gust["dur"] else 1.0)
        xt, ut = F.trim_interp(ref(t)); xe = x - xt; ude = ut - K @ xe; uc = np.clip(ude, U_MIN, U_MAX); Vx = float(xe @ P @ xe)
        stage, bact, tq, tstar, gate, h4m = 0, 0, 0.0, 0.0, 0, np.nan; s1r = s1c = 0
        if cname == "lyap": u = uc
        elif cname == "stock": u = ctrl_stock(x, t, ref, st, mode)
        else:
            gate_ok = True
            if cname != "sub":
                am = F.coeffs_from_sf(x, specific_force(x, p, ls)); h4m = lift_meas(x, am); gate_ok = h4m >= thr
            if Vx <= C_OP and gate_ok: u = uc
            else:
                gate = int(Vx <= C_OP and not gate_ok); t0 = time.perf_counter()
                if cname == "sub": Gm, hm, ns = rows_sub(x)
                else: Gm, hm, ns, _ = F.rows_meas(x, gains, am, shift)
                u, qi = two_stage(ude, Gm, hm, ns); tq = time.perf_counter() - t0
                res = Gm @ u - hm; stage = qi["stage"]; tstar = qi["tstar"]; bact = int(res[:ns].max() >= -ACT_TOL); s1r = qi["s1_retried"]; s1c = qi["s1_cert"]
        for kk, v in (("t", t), ("x", x), ("u", u), ("ude", ude), ("hT", barriers_true(x, p, ls)), ("Vc", Vx / C_OP), ("stage", stage), ("bact", bact),
                      ("chg", float(np.abs((u - uc) / ESC).max())), ("tq", tq), ("tstar", tstar), ("gate", gate), ("ls", ls), ("s1_retried", s1r), ("s1_cert", s1c), ("h4m", h4m), ("cla", local_slope(x, p, ls))):
            L[kk][k] = v
        x = rk4(x, u, p, ls)
    return L

def summarise(L, cname):
    x, hT, t = L["x"], L["hT"], L["t"]; al = x[:, 2] - x[:, 1]; neg = hT.min(axis=1) < 0
    s = dict(any_viol=bool(neg.any()), viol_by_barrier={nm: bool(hT[:, j].min() < 0) for j, nm in enumerate(HNAMES)},
             hmin={nm: float(hT[:, j].min()) for j, nm in enumerate(HNAMES)}, lift_min=float(hT[:, 5].min()), t_lift_min=float(t[np.argmin(hT[:, 5])]),
             lift_neg_s=float(DT * np.sum(hT[:, 5] < 0)), any_neg_s=float(DT * np.sum(neg)), t_first_viol=float(t[np.argmax(neg)]) if neg.any() else None,
             alpha_max_deg=float(np.degrees(al.max())), theta_max_deg=float(np.degrees(x[:, 2].max())), theta_min_deg=float(np.degrees(x[:, 2].min())),
             gam_max_deg=float(np.degrees(x[:, 1].max())), gam_min_deg=float(np.degrees(x[:, 1].min())), inside_frac=float(np.mean(L["Vc"] <= 1.0)),
             Vc_max=float(L["Vc"].max()), V_end=float(x[-1, 0]), n_ticks=int(len(t)))
    k1 = int(np.argmax(neg)) if neg.any() else len(t)                                  # first violating tick (or the end)
    cla_out = (L["cla"] < CLA_LO - 1e-9) | (L["cla"] > CLA_HI + 1e-9)
    s.update(first_viol_barriers=[nm for j, nm in enumerate(HNAMES) if hT[k1, j] < 0] if neg.any() else [],
             cla_out_ticks=int(cla_out.sum()), cla_out_before_first_viol=bool(cla_out[:k1].any()))
    if cname in ("sub", "M1", "M3"):
        qp = L["stage"] > 0; du = np.abs(L["u"] - np.clip(L["ude"], U_MIN, U_MAX))
        s.update(qp_ticks=int(qp.sum()), bact_ticks=int(np.sum(L["bact"] > 0)), chg_ticks=int(np.sum(L["chg"] > CHG_TOL)),
                 du_max=[float(v) for v in du.max(0)], stage2_ticks=int(np.sum(L["stage"] == 2)), stage3_ticks=int(np.sum(L["stage"] == 3)),
                 fail_ticks=int(np.sum(L["stage"] == 9)), s2_without_cert=int(np.sum((L["stage"] >= 2) & (L["s1_cert"] == 0))), s1_retried=int(np.sum(L["s1_retried"] > 0)),
                 gate_ticks=int(np.sum(L["gate"] > 0)), tstar_max=float(np.nanmax(L["tstar"])), tq_sum=float(L["tq"][qp].sum()), tq_max=float(L["tq"][qp].max()) if qp.any() else 0.0)
        s2 = L["stage"] >= 2
        s.update(t_first_stage2=float(t[np.argmax(s2)]) if s2.any() else None, stage2_before_first_viol=bool(s2[:k1].any()),
                 hyp_ok_before_first_viol=bool(not s2[:k1].any() and not cla_out[:k1].any()))
    return s
