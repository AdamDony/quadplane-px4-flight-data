"""Certificate pieces of Algorithm 1 (lines 3 to 7) for the v5 rebuild (copy of code_v4/cert_v4.py, unchanged except the
file names).  Originally copied from code_v3/synth_v3.py and
code/scal_common.py (vertex family, LQR, the two SDPs of synth_final.py, remainder sampling, Proposition 1 check) with
the paths repointed to the version folders.  The only change of substance: the volume SDP maximises log det Q, as
Proposition 3 of revised/parts/06_filter.tex states (synth_final.py used the trace surrogate).
Nothing here writes a file."""
import itertools, time, numpy as np, cvxpy as cp
from scipy.linalg import solve_continuous_are, sqrtm
from model import *
import model as MD

n, m = 5, 3
V_VERT = [float(v) for v in np.arange(6.0, 15.01, 1.0)]; V0, VC = 6.0, 15.0
GRID_FINE = [float(v) for v in np.arange(6.0, 15.01, 0.5)]
GRID_01 = [float(v) for v in np.round(np.arange(V0, VC + 1e-9, 0.1), 1)]
V46 = np.linspace(V0, VC, 46)
VFINE = np.round(np.linspace(V0, VC, 901), 2)              # 0.01 m/s grid of Lemmas 4 and 5 (rule S5)
Dsc = np.diag([3.0, 0.1, 0.1, 10.0, 30.0]); Esc = np.diag([0.1, 10.0, 30.0]); Di, Ei = np.linalg.inv(Dsc), np.linalg.inv(Esc)
QW = np.diag([4.0, 25.0, 0.5, 0.05, 0.05]); RW = np.diag([4.0, 1.0, 1.0])     # LQR weights of synth_final.py
ACT_KEYS = ["kappa", "g", "tau_c", "beta_c", "tau_r", "beta_r"]
ACT_INT = dict(kappa=KAPPA_INT, g=GAIN_INT, tau_c=tuple(1 / l for l in LAMC_INT), beta_c=BETAC_INT, tau_r=tuple(1 / l for l in LAMR_INT), beta_r=BETAR_INT)
ACT_CORNERS = [dict(zip(ACT_KEYS, c)) for c in itertools.product(*[ACT_INT[k] for k in ACT_KEYS])]
AERO_KEYS = ["CLt", "CLa", "CDt", "CDa"]
EE = np.zeros((5, 5)); EE[0, 0] = EE[1, 1] = 1.0
e5 = np.eye(5)

# ------------------------------------------------------------------ vertex family (verbatim from synth_final.py)
def aero_intervals(al_t):
    lo = {k: NOM[k] - HALF[k] for k in HALF}; hi = {k: NOM[k] + HALF[k] for k in HALF}
    CLt = sorted([lo["CL0"] + (lo["CLa"] if al_t >= 0 else hi["CLa"]) * al_t, hi["CL0"] + (hi["CLa"] if al_t >= 0 else lo["CLa"]) * al_t])
    CDt = [lo["CD0"] + lo["k"] * min(abs(CLt[0]), abs(CLt[1])) ** 2 * (0 if CLt[0] < 0 < CLt[1] else 1), hi["CD0"] + hi["k"] * max(abs(CLt[0]), abs(CLt[1])) ** 2]
    CDa = sorted([2 * lo["k"] * CLt[0] * lo["CLa"], 2 * hi["k"] * CLt[1] * hi["CLa"], 2 * lo["k"] * CLt[1] * lo["CLa"], 2 * hi["k"] * CLt[0] * hi["CLa"]])
    return dict(CLt=tuple(CLt), CLa=(lo["CLa"], hi["CLa"]), CDt=tuple(CDt), CDa=(CDa[0], CDa[-1]))

def f_local(x, u, p, loc, al_t):
    V, gam, th, Tc, Tr = x; thsp, Tcc, Trc = u; al = th - gam; Vs = max(V, 1.0); qb = 0.5 * RHO * Vs ** 2
    L = qb * S * (loc["CLt"] + loc["CLa"] * (al - al_t)); D = qb * S * (loc["CDt"] + loc["CDa"] * (al - al_t))
    return np.array([(Tc * np.cos(al) - D - Tr * np.sin(al) - M * G * np.sin(gam)) / M, (L + Tc * np.sin(al) + Tr * np.cos(al) - M * G * np.cos(gam)) / (M * Vs),
                     p["kappa"] * (p["g"] * thsp - th) + p["c_th"], (p["beta_c"] * Tcc - Tc) / p["tau_c"], (p["beta_r"] * Trc - Tr) / p["tau_r"]])

def jac_local(x, u, p, loc, al_t, h=1e-5):
    A = np.zeros((n, n)); B = np.zeros((n, m))
    for i in range(n): d = np.zeros(n); d[i] = h; A[:, i] = (f_local(x + d, u, p, loc, al_t) - f_local(x - d, u, p, loc, al_t)) / (2 * h)
    for i in range(m): d = np.zeros(m); d[i] = h; B[:, i] = (f_local(x, u + d, p, loc, al_t) - f_local(x, u - d, p, loc, al_t)) / (2 * h)
    return A, B

def family(grid, with_index=False):
    """scaled vertex matrices (Abar, Bbar): grid x 64 loop corners x 16 local aero corners, index = iV*1024 + i_loop*16 + i_aero.
    The Jacobians do not depend on theta_sp^t, so the trim pitch setpoint gain G_HAT does not enter."""
    out, idx = [], []
    for V in grid:
        xt, ut = trim_sched(V); al_t = xt[2] - xt[1]; iv = aero_intervals(al_t)
        for ci, pa in enumerate(ACT_CORNERS):
            p = dict(NOM, **pa)
            for ai, ac in enumerate(itertools.product(*[iv[k] for k in AERO_KEYS])):
                A, B = jac_local(xt, ut, p, dict(zip(AERO_KEYS, ac)), al_t); out.append((Di @ A @ Dsc, Di @ B @ Esc)); idx.append((V, ci, ai))
    return (out, idx) if with_index else out

def lqr(rscale=1.0):
    """LQR at the nominal cruise vertex (15 m/s), scaled coordinates; rscale multiplies R_u (Algorithm 1, line 5 design loop)."""
    xt_c, ut_c = trim_sched(VC); Ac, Bc = jac(xt_c, ut_c, NOM); Abar, Bbar = Di @ Ac @ Dsc, Di @ Bc @ Esc; R = rscale * RW
    Pi = solve_continuous_are(Abar, Bbar, QW, R); Kbar = np.linalg.solve(R, Bbar.T @ Pi); return Kbar, Esc @ Kbar @ Di

def closed_loop(verts, Kbar): return np.array([A - B @ Kbar for A, B in verts])

# ------------------------------------------------------------------ the SDPs
def lmi_feasible(Acls, alpha, eta=1e-3, ub=1e4):
    """synth_final.feasible: min tr P s.t. eta I <= P <= ub I, A'P + PA + 2 alpha P <= -eta I (Clarabel)."""
    P = cp.Variable((n, n), symmetric=True); cons = [P >> eta * np.eye(n), P << ub * np.eye(n)] + [A.T @ P + P @ A + 2 * alpha * P << -eta * np.eye(n) for A in Acls]
    pr = cp.Problem(cp.Minimize(cp.trace(P)), cons); t0 = time.time()
    try: pr.solve(solver=cp.CLARABEL); st = pr.status
    except Exception as ex: st = "exception: " + str(ex)[:80]
    return (0.5 * (P.value + P.value.T) if st in ("optimal", "optimal_inaccurate") else None), st, time.time() - t0

def volume_sdp(Acls, alpha, pairs, eta=1e-4, eps=None, dP=None, objective="logdet"):
    """Proposition 3: max log det Q s.t. A Q + Q A' + 2 alpha Q [+ eps dP^2 Q + eps^-1 E E'] <= -eta I, n'Q n <= b^2 (n scaled)."""
    Qv = cp.Variable((n, n), symmetric=True)
    rem = 0 if eps is None else (eps * dP ** 2 * Qv + (1 / eps) * EE)
    cons = [Qv >> eta * np.eye(n)] + [A @ Qv + Qv @ A.T + 2 * alpha * Qv + rem << -eta * np.eye(n) for A in Acls]
    cons += [cp.quad_form(Dsc @ a, Qv) <= b ** 2 for a, b, _ in pairs]
    if objective == "logdet":
        # log det Q is maximised through det(Q)^(1/n) (same maximiser): [[Q, L], [L', diag(L)]] >= 0, L lower triangular,
        # maximise the geometric mean of diag(L) (Ben-Tal and Nemirovski).  Clarabel stops with InsufficientProgress on the
        # exponential-cone form cp.log_det on this family (31 Oct 2026 run); the root form uses PSD and power cones only.
        Lt = cp.Variable((n, n))
        cons += [cp.bmat([[Qv, Lt], [Lt.T, cp.diag(cp.diag(Lt))]]) >> 0] + [Lt[i, j] == 0 for i in range(n) for j in range(n) if j > i]
        obj = cp.geo_mean(cp.diag(Lt))
    else: obj = cp.trace(Qv)
    pr = cp.Problem(cp.Maximize(obj), cons); t0 = time.time()
    try: pr.solve(solver=cp.CLARABEL); st = pr.status
    except Exception as ex: st = "exception: " + str(ex)[:80]
    return (0.5 * (Qv.value + Qv.value.T) if st in ("optimal", "optimal_inaccurate") else None), st, time.time() - t0

# ------------------------------------------------------------------ remainder (Lemma 2(iii)) and Proposition 1 check
def remainder_samples(Kbar):
    """synth_final.py: deviation of (A, B)(rho) from linear interpolation on the 0.5 m/s grid, rows 1-2, 5 interior
    airspeeds per interval, every 7th loop corner (rows 1-2 do not depend on the loop parameters), all 16 aero corners."""
    out = []; tc = {}
    def tr(V):
        if V not in tc: tc[V] = trim_sched(V)
        return tc[V]
    for k in range(len(GRID_FINE) - 1):
        xa, ua = tr(GRID_FINE[k]); xb, ub = tr(GRID_FINE[k + 1]); ia = aero_intervals(xa[2] - xa[1]); ib = aero_intervals(xb[2] - xb[1])
        for s in np.linspace(0.1, 0.9, 5):
            V = GRID_FINE[k] + s * 0.5; xt, ut = tr(V); al_t = xt[2] - xt[1]; iv = aero_intervals(al_t)
            for pa in ACT_CORNERS[::7]:
                p = dict(NOM, **pa)
                for ac in itertools.product(*[iv[kk] for kk in AERO_KEYS]):
                    loc = dict(zip(AERO_KEYS, ac)); A, B = jac_local(xt, ut, p, loc, al_t); Ab, Bb = Di @ A @ Dsc, Di @ B @ Esc
                    sel = [0 if ac[i] == iv[kk][0] else 1 for i, kk in enumerate(AERO_KEYS)]
                    la = dict(zip(AERO_KEYS, [ia[kk][sel[i]] for i, kk in enumerate(AERO_KEYS)])); lb = dict(zip(AERO_KEYS, [ib[kk][sel[i]] for i, kk in enumerate(AERO_KEYS)]))
                    Aa, Ba = jac_local(xa, ua, p, la, xa[2] - xa[1]); Ab2, Bb2 = jac_local(xb, ub, p, lb, xb[2] - xb[1])
                    Ai = (1 - s) * Di @ Aa @ Dsc + s * Di @ Ab2 @ Dsc; Bi = (1 - s) * Di @ Ba @ Esc + s * Di @ Bb2 @ Esc
                    D_ = (Ab - Ai) - (Bb - Bi) @ Kbar; assert np.abs(D_[2:]).max() < 1e-6; out.append(D_[:2].copy())
    return out

def delta_from_samples(rs, Qv):
    Qsq = np.real(sqrtm(Qv)); return 1.1 * max(np.linalg.norm(D_, 2) for D_ in rs), 1.1 * max(np.linalg.norm(D_ @ Qsq, 2) for D_ in rs)

EPS_GRID = np.logspace(-4, 4, 80)
def mi_max(AclsT, Pbar, alpha, eps=None, dP=None):
    """largest eigenvalue of M_i (eq:Mi) per vertex; without eps: A'P + PA + 2 alpha P."""
    base = np.transpose(AclsT, (0, 2, 1)) @ Pbar + Pbar @ AclsT + 2 * alpha * Pbar
    if eps is not None: base = base + eps * dP ** 2 * Pbar + Pbar @ EE @ Pbar / eps
    return np.linalg.eigvalsh(base)[:, -1]

def verify_max(AclsT, Pbar, alpha, dP):
    """min over the 80-point eps grid of max_i lambda_max(M_i) (synth_final.verify)."""
    base = np.transpose(AclsT, (0, 2, 1)) @ Pbar + Pbar @ AclsT + 2 * alpha * Pbar; PEEP = Pbar @ EE @ Pbar; best, beps = np.inf, None
    for eps in EPS_GRID:
        w = np.linalg.eigvalsh(base + eps * dP ** 2 * Pbar + PEEP / eps)[:, -1].max()
        if w < best: best, beps = w, eps
    return best, beps

def bisect_verified(AclsT, Pbar, dP, hi, steps=8):
    v0, e0 = verify_max(AclsT, Pbar, 0.0, dP)
    if v0 >= 0: return None, None, v0
    lo = 0.0
    for _ in range(steps):
        mid = 0.5 * (lo + hi); v, _ = verify_max(AclsT, Pbar, mid, dP)
        if v < 0: lo = mid
        else: hi = mid
    return lo, verify_max(AclsT, Pbar, lo, dP)[1], v0

# ------------------------------------------------------------------ constraint generation pieces (code/scal_common.py)
def nominal_loc(al_t):
    CLt = NOM["CL0"] + NOM["CLa"] * al_t
    return dict(CLt=CLt, CLa=NOM["CLa"], CDt=NOM["CD0"] + NOM["k"] * CLt ** 2, CDa=2 * NOM["k"] * CLt * NOM["CLa"])

def one_at_a_time(V):
    """nominal model plus the 2 x 10 one-at-a-time extremes at airspeed V (scal_common.one_at_a_time)."""
    xt, ut = trim_sched(V); al_t = xt[2] - xt[1]; iv = aero_intervals(al_t); loc0 = nominal_loc(al_t)
    pts = [(dict(NOM), dict(loc0), "nominal")]
    for k in ACT_KEYS:
        for j, val in enumerate(ACT_INT[k]): pts.append((dict(NOM, **{k: val}), dict(loc0), f"{k}_{'lo' if j == 0 else 'hi'}"))
    for k in AERO_KEYS:
        for j, val in enumerate(iv[k]): pts.append((dict(NOM), dict(loc0, **{k: val}), f"{k}_{'lo' if j == 0 else 'hi'}"))
    out = []
    for p, loc, name in pts:
        A, B = jac_local(xt, ut, p, loc, al_t); out.append((Di @ A @ Dsc, Di @ B @ Esc, f"V{V:.0f}_{name}"))
    return out

def lmax_Q(AclsT, Qv, alpha, eps=None, dP=None):
    Mx = AclsT @ Qv + Qv @ np.transpose(AclsT, (0, 2, 1)) + 2 * alpha * Qv
    if eps is not None: Mx = Mx + eps * dP ** 2 * Qv + EE / eps
    return np.linalg.eigvalsh(Mx)[:, -1]
